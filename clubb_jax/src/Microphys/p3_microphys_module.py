"""p3_microphys_module: connect the P3 microphysics scheme to CLUBB.

Follows p3_microphys_module.F90. P3 (Predicted Particle Properties) is a bulk
microphysics scheme with two-moment cloud droplets and rain and free ice
categories whose particle properties evolve with time. The P3 source lives in
P3_microphys/module_mp_p3.py; this module converts CLUBB's fields to P3's
inputs, calls P3 for all columns, and returns P3's changes to CLUBB as time
tendencies.

Usage:
  - p3_microphys_init(): read the P3 lookup table and set the warm-rain
    scheme. Call once during microphysics initialization.
  - p3_microphys_driver(): call P3 for one timestep and return microphysics
    tendencies. Call each timestep in place of another microphysics scheme,
    or pass it to lh_microphys_driver, which calls it for each SILHS sample.

Understanding the coupling:
  - Configuration: one ice category with two-moment ice. Rain mass and
    number (rrm, Nrm) are always CLUBB hydrometeors. With l_ice_microphys,
    P3's ice mass, number, rime mass and rime volume are the hydrometeors
    rim, Nim, qirim and birim; rime mass is part of rim. Without it, ice is
    passed to P3 as zero and p3_microphys_driver stops if P3 forms ice. P3
    only forms ice below 269 K (freezing) or 258 K (deposition nucleation).
  - Cloud fraction: P3 runs without its subgrid cloud and precipitation
    fraction option (SCPF), as in CM1. It treats each grid box as fully
    cloudy, so cloud processes such as autoconversion use the grid means
    as in-cloud values, and condensation and rain evaporation use the
    grid-mean supersaturation. In partly cloudy layers this underestimates
    autoconversion: for given grid means, the Seifert and Beheng (2001)
    rate grows about as 1 / cloud fraction. CLUBB's cloud fraction is not
    used. init_microphys prints a warning unless SILHS is interactive.
  - SILHS: with lh_microphys_type = "interactive", SILHS draws sample
    subcolumns from CLUBB's subgrid PDF and P3 runs on each. A sample is
    fully cloudy or clear at each level, as a grid box in CM1, so P3 gets
    in-cloud values and separate cloudy and clear vapor without a cloud
    fraction. The tendencies are averaged with the sample weights. P3
    sediments within each sample subcolumn. With ice enabled, sample rime
    mass and volume follow sampled total ice at the grid-mean rime fraction
    and density. Ice number is sampled separately. Cloud droplet number
    must be prescribed (l_predict_Nc = .false.); the predicted-droplet-number
    budget with SILHS has not been validated.
  - Cloud water: CLUBB diagnoses rcm from its subgrid PDF every timestep.
    P3 receives the grid-mean rcm, and its changes to cloud water and vapor
    return as rcm_mc and rvm_mc. clubb_driver adds both to rtm_forcing at
    the start of the next timestep, before advancing rtm. Condensation and
    evaporation of cloud water therefore cancel in CLUBB's variables; only
    conversion to rain, rain evaporation and droplet sedimentation change
    rtm and thlm.
  - Droplet number: P3 predicts droplet number and receives the grid-mean
    Ncm, Nc_in_cloud times cloud_frac. Ncm_mc is used only when CLUBB predicts Ncm
    (l_predict_Nc). Otherwise P3's change to droplet number is discarded,
    and each timestep starts again from the prescribed Nc_in_cloud.
  - Sedimentation: P3 sediments cloud droplets, rain and ice itself, so
    hydromet_vel_zt is returned as zero and CLUBB adds no sedimentation.
  - Precision: P3 uses default (single precision) reals. Inputs are
    converted to that kind and results back to core_rknd.

JAX adaptation: the source's error stop when P3 forms ice without
l_ice_microphys cannot stop compiled code. The driver prints the source
message and returns non-finite tendencies for that column, which
advance_microphys reports as a fatal error.

References:
  Morrison, H. and J. A. Milbrandt, 2015: Parameterization of cloud
  microphysics based on the prediction of bulk ice particle properties.
  Part I: Scheme description and idealized tests. J. Atmos. Sci., 72,
  287-311.
"""
import sys

import jax
import jax.numpy as jnp

from clubb_jax.src.CLUBB_core.clubb_precision import core_rknd
from clubb_jax.src.CLUBB_core.constants_clubb import (
    Lv, Lf, Cp, sec_per_day, mm_per_m, micron_per_m, one, one_half, zero, cloud_frac_min,
)
from clubb_jax.src.CLUBB_core.error_code import clubb_at_least_debug_level
from clubb_jax.src.CLUBB_core.grid_class import zm2zt
from clubb_jax.src.CLUBB_core.T_in_K_module import thlm2T_in_K
from clubb_jax.src.Microphys import parameters_microphys as parameters
from clubb_jax.src.Microphys.P3_microphys import module_mp_p3
from clubb_jax.src.SILHS.parameters_silhs import single_prec_thresh
from clubb_jax.src.SILHS.generate_uniform_sample_module import (
    rand_permute, choose_permuted_random, deterministic_uniform_sample,
)
from clubb_jax.src.SILHS.transform_to_pdf_module import cdfnorminv

# Smallest ice mass mixing ratio P3 keeps (qsmall in module_mp_p3.F90).
# Newly nucleated ice is far below CLUBB's ri_tol, so P3's ice tolerances use
# this value instead [kg/kg]
p3_ice_tol = 1.0e-14

# Warm-rain scheme P3 was initialized with; P3 initializes only once per process
p3_iparam_initialized = -1


# =============================================================================
def p3_microphys_init(p3_iparam, p3_lookup_table_dir, l_p3_turbcoal):
    """Set P3's warm-rain scheme and turbulent coalescence switch and read its
    ice lookup table. P3 initializes only once per process, so a later call
    must use the same warm-rain scheme.

    Arguments:
        p3_iparam: Warm-rain scheme: 1 = SB2001, 2 = Beheng 1994, 3 = KK2000 [-]
        p3_lookup_table_dir: Directory holding the P3 ice lookup table
        l_p3_turbcoal: Apply SO16 turbulent coalescence in P3
    """
    global p3_iparam_initialized

    # P3 applies turbulent coalescence wherever log_turbcoal is set, and then
    # requires the dissipation rate in every call
    module_mp_p3.log_turbcoal = l_p3_turbcoal

    if p3_iparam_initialized > 0:

        if p3_iparam != p3_iparam_initialized:
            print(
                "P3 was already initialized with p3_iparam = ", p3_iparam_initialized,
                " and cannot change to ", p3_iparam, file=sys.stderr,
            )
            raise SystemExit("Fatal error in p3_microphys_init.")

        return

    module_mp_p3.iparam_host = p3_iparam

    p3_status = module_mp_p3.p3_init(
        str(p3_lookup_table_dir).strip(), 1, False, "WRF",  # In
        True,                                               # In
        clubb_at_least_debug_level(1),                      # In
    )

    if p3_status != 0:
        print(
            "p3_init failed with status ", p3_status,
            " reading the lookup table from ", str(p3_lookup_table_dir).strip(),
            file=sys.stderr,
        )
        raise SystemExit("Fatal error in p3_microphys_init.")

    p3_iparam_initialized = p3_iparam


# =============================================================================
def calc_p3_mean_eddy_diss_rate(
    gr, ngrdcol, p3_diss_coef,    # In
    wp2, up2, vp2, invrs_tau_zm,  # In
    cloud_frac,                   # In
):
    """Compute the in-cloud mean eddy dissipation rate for P3's turbulent
    coalescence: p3_diss_coef times CLUBB's turbulent kinetic energy,
    (wp2 + up2 + vp2)/2, times its inverse dissipation time, interpolated
    from momentum to thermodynamic levels and divided by cloud fraction.
    Negative values are set to zero.

    The division assumes that all of the grid-mean dissipation happens
    inside the cloud. Turbulent coalescence acts only in cloud, so this
    gives the sparse cumulus of RICO a large in-cloud rate and the
    overcast stratocumulus of DYCOMS-II RF02 a small one, as in CM1 large-
    eddy simulations. Cloud fraction is limited below by cloud_frac_min.

    Arguments:
        gr: CLUBB vertical grid
        ngrdcol: Number of columns [-]
        p3_diss_coef: Tuning factor on CLUBB's TKE dissipation rate [-]
        wp2: Vertical velocity variance [m^2/s^2]
        up2: Zonal velocity variance [m^2/s^2]
        vp2: Meridional velocity variance [m^2/s^2]
        invrs_tau_zm: Inverse TKE dissipation time [1/s]
        cloud_frac: Cloud fraction [-]

    Returns:
        in_cloud_eddy_diss_rate: In-cloud mean eddy dissipation rate on
                                 thermodynamic levels [m^2/s^3]
    """
    mean_eddy_diss_rate_zm = jnp.maximum(
        zero, p3_diss_coef * one_half * (wp2 + up2 + vp2) * invrs_tau_zm
    )

    in_cloud_eddy_diss_rate = (
        jnp.maximum(zero, zm2zt(gr.nzm, gr.nzt, ngrdcol, gr, mean_eddy_diss_rate_zm, zero))
        / jnp.maximum(cloud_frac, cloud_frac_min)
    )

    return in_cloud_eddy_diss_rate


# =============================================================================
def sample_p3_eddy_diss_rate(
    nzt, ngrdcol, num_samples,            # In
    itime, lh_seed, p3_dissp2_on_dissm2,  # In
    l_lh_deterministic_test,              # In
    in_cloud_eddy_diss_rate,              # In
):
    """Sample a lognormal eddy dissipation rate for each SILHS sample, for P3's
    turbulent coalescence. The rates are independent of the other sampled
    fields: each sample is assumed to be equally likely to be turbulent or
    calm, whether it is cloudy or not.

    Each sample gets one uniform variate per column, used at every level, so
    a sample is turbulent or calm throughout its depth. This matches SILHS's
    default maximum vertical overlap in cloud (l_max_overlap_in_cloud). The
    variates form a Latin hypercube sample: (0,1) is split into num_samples
    equal strata, each sample gets one stratum in random order and a random
    point within it. With z the standard normal value of the variate and
    s2 the variance of ln(eddy dissipation rate),

      lh_eddy_diss_rate = in_cloud_eddy_diss_rate * exp( sqrt(s2) * z - s2/2 ),
      s2 = ln( 1 + p3_dissp2_on_dissm2 ).

    Subtracting s2/2 in the exponent keeps the mean of the samples equal to
    in_cloud_eddy_diss_rate, and their variance divided by the squared mean is
    p3_dissp2_on_dissm2. The default 1.72 (s2 = 1) follows the CAMP2Ex
    analysis in issue #1359.

    The random numbers are seeded from lh_seed and itime, so they are
    reproducible, including in restarted runs, and differ from SILHS's own
    random numbers.

    With l_lh_deterministic_test, the variates use no random numbers: sample
    j gets stratum j-1 and a fixed point in it from
    deterministic_uniform_sample, as in SILHS's generate_uniform_lh_sample, so
    that other implementations can be compared with this one.

    JAX adaptation: native JAX random keys replace the source's MT95
    generator, as in SILHS, so the random samples differ from the source's.
    The key starts from lh_seed and folds in the tag 3 and then itime; SILHS's
    keys start from lh_seed * itime and fold in 1, 2 or nothing, so they differ
    from this one. lh_eddy_diss_rate has shape (level, sample, column).

    Arguments:
        nzt: Number of thermodynamic levels [-]
        ngrdcol: Number of columns [-]
        num_samples: Number of SILHS samples [-]
        itime: Timestep index [-]
        lh_seed: SILHS random number seed [-]
        p3_dissp2_on_dissm2: Variance of the eddy dissipation rate / squared mean [-]
        l_lh_deterministic_test: Ordered strata and repeating draws for repeatable testing
        in_cloud_eddy_diss_rate: In-cloud mean eddy dissipation rate [m^2/s^3]

    Returns:
        lh_eddy_diss_rate: Eddy dissipation rate of each sample [m^2/s^3]
    """
    # --------------------------- Begin Code ---------------------------

    if l_lh_deterministic_test:

        # Repeatable testing only; numerically acceptable sampling is not guaranteed.
        # Sample j gets stratum j-1 in every column and an offset cycled with the
        # sum of the zero-based sample and timestep indices.
        sample = jnp.arange(num_samples, dtype=jnp.int32)
        X_u = deterministic_uniform_sample(sample, num_samples, sample + (itime - 1))
        X_u = jnp.broadcast_to(X_u[:, None], (num_samples, ngrdcol))

    else:

        # A key separate from SILHS's (see the JAX adaptation above).
        key = jax.random.fold_in(jax.random.fold_in(jax.random.PRNGKey(lh_seed), 3), itime)

        # Latin hypercube sample of one uniform variate per sample and column,
        # kept away from 0 and 1 where the normal quantile is infinite. Scaling a
        # uniform variate into the top stratum can round it to exactly 1.
        def column_variates(column_key):
            perm_key, draw_key = jax.random.split(column_key)
            strata = rand_permute(num_samples, perm_key)
            return choose_permuted_random(num_samples, strata, draw_key)

        X_u = jax.vmap(column_variates, out_axes=-1)(jax.random.split(key, ngrdcol))
        X_u = jnp.maximum(single_prec_thresh, jnp.minimum(one - single_prec_thresh, X_u))

    stdized_normal_sample = cdfnorminv(
        1, 1, ngrdcol, num_samples, X_u[None, None, :, :],  # In
    )[:, 0, :, 0]

    # For a lognormal variable, variance / squared mean = exp(s2) - 1, where s2
    # is the variance of its logarithm. Invert this for s2.
    ln_var = jnp.log(one + p3_dissp2_on_dissm2)

    # Same variate at every level (maximum vertical overlap)
    lh_eddy_diss_rate = in_cloud_eddy_diss_rate[:, None, :] * jnp.exp(
        jnp.sqrt(ln_var) * stdized_normal_sample[None, :, :] - one_half * ln_var
    )

    return lh_eddy_diss_rate


# =============================================================================
def p3_microphys_driver(
    gr, ngrdcol, dt, nzt,                 # In
    hydromet_dim, hm_metadata,            # In
    l_latin_hypercube,                    # In
    thlm, wm_zt, p_in_Pa,                 # In
    exner, rho, cloud_frac, w_std_dev,    # In
    dzq_in, rcm, Ncm, chi, rvm, hydromet, # In
    saturation_formula,                   # In
    sample_weight, stats,                 # In, InOut
    eddy_diss_rate=None,                  # Optional In
):
    """Call P3 for all columns for one timestep and return its changes as
    tendencies of CLUBB's fields. P3 updates the fields by process rates and
    sedimentation over dt; each tendency is (P3 result - input) / dt.

    The argument list follows microphys_interface.inc, so SILHS can call
    this routine once per sample subcolumn (l_latin_hypercube = .true.).
    A sample is either fully cloudy or clear at each level, which is what
    P3 assumes without its cloud fraction option. SILHS averages the
    tendencies over the samples; statistics are then accumulated as
    weighted sub-timestep averages.

    The thlm tendency is computed with CLUBB's constants from the change in
    vapor plus cloud water and from the water that freezes,
      thlm_mc = - Lv / ( Cp * exner ) * ( rcm_mc + rvm_mc )
                + Lf / ( Cp * exner ) * ri_frz.
    Liquid phase changes alter theta_l only when water enters or leaves
    vapor plus cloud water (rain formation, rain evaporation and droplet
    sedimentation). This matches the KK form, thlm_mc = Lv / ( Cp * exner )
    * rrm_mc, and avoids a spurious theta_l change from cloud condensation
    that would follow from P3's slightly different latent heat. The freezing
    rate ri_frz, the net rate at which vapor and liquid turn into ice, cannot
    be taken from the change in ice mass, which includes ice falling between
    levels. It follows from P3's heat budget, Cp_P3 * dT = -Lv_P3 * dqv +
    Lf_P3 * dri_frz, using P3's temperature and vapor changes.

    References:
    Morrison and Milbrandt (2015), see the module description.

    Arguments:
        gr: CLUBB grid
        ngrdcol: Number of grid columns [-]
        dt: Model timestep [s]
        nzt: Number of thermodynamic levels [-]
        hydromet_dim: Number of hydrometeor species [-]
        hm_metadata: Hydrometeor indices and properties
        l_latin_hypercube: Called by SILHS for one sample subcolumn
        thlm: Liquid water potential temperature [K]
        wm_zt: Vertical velocity [m/s]
        p_in_Pa: Pressure [Pa]
        exner: Exner function [-]
        rho: Air density; unused [kg/m^3]
        cloud_frac: Cloud fraction; unused (P3 runs without SCPF) [-]
        w_std_dev: Standard deviation of w; unused [m/s]
        dzq_in: Distance between thermodynamic levels; unused, since
                P3 needs the layer thickness gr.dzt [m]
        rcm: Cloud water mixing ratio (grid mean or sample) [kg/kg]
        Ncm: Cloud droplet number (grid mean or sample) [num/kg]
        chi: Extended liquid water mixing ratio; unused [kg/kg]
        rvm: Vapor water mixing ratio [kg/kg]
        hydromet: Hydrometeors (rain, and ice with l_ice_microphys) [units vary]
        saturation_formula: Saturation formula; unused (P3 uses its own) [-]
        sample_weight: SILHS sample weight; unity for an ordinary call [-]
        stats: Statistics output; the updated state is returned
        eddy_diss_rate: Eddy dissipation rate for turbulent coalescence [m^2/s^3]

    Returns:
        (stats, hydromet_mc, hydromet_vel_zt, Ncm_mc, rcm_mc, rvm_mc, thlm_mc,
          rrm_auto_diag, rrm_accr_diag, rrm_evap_diag, Nrm_auto_diag,
          Nrm_evap_diag)
    """
    # Fortran internal procedures use host association; nonlocal assignment
    # carries the immutable statistics object.
    def update_p3_stat(name, value):
        # Output a profile statistic. For a SILHS sample, add the weighted value
        # to a sub-timestep average over the samples. For SILHS without feedback
        # (non-interactive), only the rates are output, under their lh_ names,
        # since the ordinary call outputs the rest.
        nonlocal stats

        output_name = name

        if l_latin_hypercube and parameters.lh_microphys_type == parameters.lh_microphys_non_interactive:
            if name not in ("rrm_auto", "rrm_accr"):
                return
            output_name = "lh_" + name

        # est_silhs_tndcy performs the source sub-timestep average after sampling.
        if l_latin_hypercube:
            value = value * sample_weight
        stats = stats.update(output_name, value)

    def update_p3_stat_sfc(name, value):
        # Output a surface statistic, averaged over SILHS samples as in
        # update_p3_stat with the weight of the lowest level. Not output by
        # SILHS without feedback.
        nonlocal stats

        if l_latin_hypercube and parameters.lh_microphys_type == parameters.lh_microphys_non_interactive:
            return

        if l_latin_hypercube:
            value = value * sample_weight[0, :]
        stats = stats.update(name, value)

    # --------------------------- Local Constants ---------------------------
    nCat = 1  # Number of P3 ice categories [-]
    n_diag_2d = 1  # Number of P3 user-defined 2D diagnostics [-]
    it_p3 = 2  # P3 timestep counter; any value > 1 skips P3's initial
               # saturation adjustment, which CLUBB's diagnosed rcm makes
               # unnecessary [-]

    # P3's heat capacity and latent heats (module_mp_p3.F90: cp in p3_init,
    # xxlv and xlf in p3_main), used to recover the freezing rate
    Cp_P3 = 1005.0  # [J/(kg K)]
    Lv_P3 = 3.1484e6 - 2370.0 * 273.15  # [J/kg]
    Lf_P3 = 0.3337e6  # [J/kg]

    # --------------------------- Begin Code ---------------------------

    iirr = hm_metadata.iirr
    iiNr = hm_metadata.iiNr
    iiri = hm_metadata.iiri
    iiNi = hm_metadata.iiNi
    iiqirim = hm_metadata.iiqirim
    iibirim = hm_metadata.iibirim

    l_ice = iiri >= 0

    # Convert CLUBB's fields to P3's inputs. P3 updates th and qv; th_old and
    # qv_old give the start-of-step values.
    T_in_K = thlm2T_in_K(thlm, exner, rcm)

    th = (T_in_K / exner).astype(jnp.float32)
    th_old = th
    qv = rvm.astype(jnp.float32)
    qv_old = qv
    qc = rcm.astype(jnp.float32)
    nc = Ncm.astype(jnp.float32)
    qr = hydromet[iirr].astype(jnp.float32)
    nr = hydromet[iiNr].astype(jnp.float32)
    uzpl = wm_zt.astype(jnp.float32)
    pres = p_in_Pa.astype(jnp.float32)
    dzq = jnp.broadcast_to(gr.dzt, rcm.shape).astype(jnp.float32)
    th_in = th
    qv_in = qv

    if l_ice:
        qitot = hydromet[None, iiri].astype(jnp.float32)
        nitot = hydromet[None, iiNi].astype(jnp.float32)
        qirim = hydromet[None, iiqirim].astype(jnp.float32)
        birim = hydromet[None, iibirim].astype(jnp.float32)
    else:
        # Without l_ice_microphys, P3 starts each timestep without ice
        qitot = jnp.zeros((nCat,) + rcm.shape, jnp.float32)
        qirim = jnp.zeros((nCat,) + rcm.shape, jnp.float32)
        nitot = jnp.zeros((nCat,) + rcm.shape, jnp.float32)
        birim = jnp.zeros((nCat,) + rcm.shape, jnp.float32)

    diss = None
    if eddy_diss_rate is not None:
        diss = eddy_diss_rate.astype(jnp.float32)

    ssat = jnp.zeros_like(qc)

    log_predictNc = True
    typeDiags_ON = False
    debug_on = False
    scpf_on = False
    p3 = module_mp_p3.p3_main(
        qc, nc, qr, nr,                                  # InOut
        th_old, th, qv_old, qv,                          # InOut
        dt,                                              # In
        qitot, qirim, nitot, birim,                      # InOut
        ssat,                                            # InOut
        uzpl, pres, dzq, it_p3,                          # In
        1, ngrdcol, 1, nzt, nCat,                        # In
        n_diag_2d, module_mp_p3.n_p3diag_3d,             # In
        log_predictNc, typeDiags_ON,                     # In
        "WRF", 1.0, 1.0,                                 # In
        debug_on, scpf_on,                               # In
        0.0, 0.0,                                        # In
        diss=diss,                                       # Optional In
    )
    qc, nc, qr, nr = p3["qc"], p3["nc"], p3["qr"], p3["nr"]
    th, qv = p3["th"], p3["qv"]
    qitot, qirim, nitot, birim = p3["qitot"], p3["qirim"], p3["nitot"], p3["birim"]
    prt_liq, prt_sol = p3["prt_liq"], p3["prt_sol"]
    diag_effc, diag_effi, diag_3d = p3["diag_effc"], p3["diag_effi"], p3["diag_3d"]

    l_ice_error = None
    if not l_ice:
        l_ice_error = jnp.any(qitot > 0.0, axis=(0, 1)) | jnp.any(nitot > 0.0, axis=(0, 1))
        jax.lax.cond(
            jnp.any(l_ice_error),
            lambda _: jax.debug.print(
                "P3 formed ice; set l_ice_microphys to carry P3's ice in CLUBB.\n"
                "Maximum ice mass mixing ratio [kg/kg]: {qi}\n"
                "Maximum ice number [num/kg]: {ni}\n"
                "Fatal error in p3_microphys_driver.",
                qi=jnp.max(qitot), ni=jnp.max(nitot), ordered=True,
            ),
            lambda _: None,
            operand=None,
        )

    # Return P3's changes as tendencies. Sedimentation is included in
    # hydromet_mc, rcm_mc and Ncm_mc, so no sedimentation velocity is returned.
    # P3 overwrites th_old and qv_old, so th_in and qv_in hold the inputs.
    hydromet_mc = jnp.zeros_like(hydromet)
    hydromet_vel_zt = jnp.zeros_like(hydromet)

    hydromet_mc = hydromet_mc.at[iirr].set(
        (qr.astype(jnp.float64) - hydromet[iirr]) / dt
    )
    hydromet_mc = hydromet_mc.at[iiNr].set(
        (nr.astype(jnp.float64) - hydromet[iiNr]) / dt
    )

    if l_ice:
        hydromet_mc = hydromet_mc.at[iiri].set(
            (qitot[0].astype(jnp.float64) - hydromet[iiri]) / dt
        )
        hydromet_mc = hydromet_mc.at[iiNi].set(
            (nitot[0].astype(jnp.float64) - hydromet[iiNi]) / dt
        )
        hydromet_mc = hydromet_mc.at[iiqirim].set(
            (qirim[0].astype(jnp.float64) - hydromet[iiqirim]) / dt
        )
        hydromet_mc = hydromet_mc.at[iibirim].set(
            (birim[0].astype(jnp.float64) - hydromet[iibirim]) / dt
        )

    Ncm_mc = (nc.astype(jnp.float64) - Ncm) / dt
    rcm_mc = (qc.astype(jnp.float64) - rcm) / dt
    rvm_mc = (qv.astype(jnp.float64) - rvm) / dt

    thlm_mc = - Lv / (Cp * exner) * (rcm_mc + rvm_mc)

    if l_ice:
        ri_frz = (Cp_P3 * (th - th_in).astype(jnp.float64) * exner
                  + Lv_P3 * (qv - qv_in).astype(jnp.float64)) / (Lf_P3 * dt)
        thlm_mc = thlm_mc + Lf / (Cp * exner) * ri_frz

    if l_ice_error is not None:
        # Source error stop: see the module description.
        hydromet_mc = jnp.where(l_ice_error[None, None, :], jnp.nan, hydromet_mc)

    rrm_auto_diag = diag_3d[2].astype(jnp.float64)
    rrm_accr_diag = diag_3d[3].astype(jnp.float64)
    rrm_evap_diag = jnp.zeros_like(rcm)
    Nrm_auto_diag = jnp.zeros_like(rcm)
    Nrm_evap_diag = jnp.zeros_like(rcm)

    update_p3_stat("rrm_auto", rrm_auto_diag)
    update_p3_stat("rrm_accr", rrm_accr_diag)

    update_p3_stat("eff_rad_cloud", diag_effc.astype(jnp.float64) * micron_per_m)

    # P3 gives the solid rate as liquid-equivalent depth
    update_p3_stat_sfc(
        "precip_rate_sfc", (prt_liq + prt_sol).astype(jnp.float64) * mm_per_m * sec_per_day
    )

    if l_ice:
        update_p3_stat("eff_rad_ice", diag_effi[0].astype(jnp.float64) * micron_per_m)

    return (
        stats,
        hydromet_mc,
        hydromet_vel_zt,
        Ncm_mc,
        rcm_mc,
        rvm_mc,
        thlm_mc,
        rrm_auto_diag,
        rrm_accr_diag,
        rrm_evap_diag,
        Nrm_auto_diag,
        Nrm_evap_diag,
    )
