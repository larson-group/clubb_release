"""Compute CLUBB mixing distances and turbulence dissipation time scales.

The mixing length estimates how far turbulent air motions exchange heat,
water, and momentum. This port follows ``src/CLUBB_core/mixing_length.F90``:
``Lscale_method`` selects the legacy buoyant-parcel method (1), length
from a dissipation time scale (2), or coherence-weighted parcel travel (3).

Usage:
  - ``calc_Lscale`` computes the complete timestep diagnosis and statistics.
  - ``set_Lscale_max`` returns the length cap from host horizontal grid spacing,
    or 100000 m for standalone runs.
  - ``calc_Lscale_directly`` selects parcel method 1 or 3, including the
    source-controlled optional perturbed-launch calculation.
  - ``diagnose_Lscale_from_tau`` computes method 2 and its individual inverse
    damping-time contributions.
  - ``compute_mixing_length`` and ``compute_coherent_mixing_length`` implement
    the parcel kernels; ``sat_mixrat_liq_flatau`` supplies method 3 saturation.
    These three routines are private in the Fortran module.

Understanding:
  Fields have shape ``(nzt, ngrdcol)`` on thermodynamic levels or
  ``(nzm, ngrdcol)`` on momentum levels. Lengths are in m, time scales in s,
  inverse times in 1/s, temperatures in K, and water mixing ratios in kg/kg.
  The parameter table has axes (parameter, column). Callers provide initialized grid,
  PDF (probability density function), statistics, and error structures.
  Updated statistics and per-column errors are returned as immutable state;
  callers must retain them. Parcel histories are local to each call.

JAX adaptations:
  The parcel kernels use fixed-length scans and masks for source early exits.
  A scan offset counts level moves from launch, not meters. Physical-height
  ordering supports either grid orientation; interpolation retains native
  grid weights. The standalone constructor currently allows ascending grids.
  Launch grouping and GPU prefix sums change floating-point addition order
  relative to Fortran's atomic updates and serial aggregation. Local callbacks
  implement JAX scan/conditional boundaries; public signatures and routine
  order follow Fortran, with outputs and inout state returned functionally.
  Fatal masks remain per column. Ordered host callbacks reproduce source
  error messages and bad-column array dumps without leaving JAX physics.
  The enclosing driver supplies the calc_Lscale timing region.

References:
  ``doc/coherence_mixing_length.md`` defines the coherent survival law and
  aggregation. Golaz et al. (2002), JAS 59, 3540--3551 gives parcel-method
  background; Guo et al. (2021, JAMES) describes length diagnosed from tau.
"""

from __future__ import annotations

import jax
import sys

import jax.numpy as jnp

from clubb_jax.src import VERTICAL_UNROLL
from clubb_jax.src.CLUBB_core.advance_helper_module import (
    sqrt_clipped,
    calc_Ri_zm,
    smooth_heaviside_peskin,
    smooth_max,
    smooth_min,
)
from clubb_jax.src.CLUBB_core.constants_clubb import (
    Cp,
    Lv,
    Rd,
    em_min,
    ep,
    ep1,
    ep2,
    eps,
    grav,
    min_max_smth_mag,
    one,
    one_fourth,
    one_half,
    one_third,
    T_freeze_K,
    rt_tol,
    thl_tol,
    two,
    unused_var,
    vonk,
    zero,
    zero_threshold,
)
from clubb_jax.src.CLUBB_core.parameter_indices import (
    iC_invrs_tau_N2,
    iC_invrs_tau_N2_clear_wp3,
    iC_invrs_tau_N2_wp2,
    iC_invrs_tau_N2_wpxp,
    iC_invrs_tau_N2_xp2,
    iC_invrs_tau_bkgnd,
    iC_invrs_tau_sfc,
    iC_invrs_tau_shear,
    iC_invrs_tau_wpxp_N2_thresh,
    iC_invrs_tau_wpxp_Ri,
    ialtitude_threshold,
    iLscale_mu_entrain,
    iLscale_mu_coef,
    iLscale_pert_coef,
    iLscale_tke_multiplier,
    iLscale_pdf_launch_frac,
    iLscale_up_weight,
    itaumax,
    iwpxp_Ri_exp,
    iz_displace,
)
from clubb_jax.src.CLUBB_core.model_flags import Lscale_direct, Lscale_tau, Lscale_coherence
from clubb_jax.src.CLUBB_core.error_code import CLUBB_FATAL_ERROR, clubb_at_least_debug_level
from clubb_jax.src.CLUBB_core.grid_class import zm2zt, zm2zt2zm, zt2zm
from clubb_jax.src.CLUBB_core.saturation import sat_mixrat_liq


# JAX execution layout, not physics parameters. Zero launch group size batches
# every launch together. These are read while tracing: change them before JIT,
# or start a fresh process/recompile after editing. Small CPU batches avoid the
# serial-group overhead; GPU defaults retain full launch parallelism.
COHERENT_CPU_LAUNCH_GROUP_SIZE = 8
COHERENT_CPU_GROUP_MIN_COLUMNS = 5
COHERENT_CPU_OFFSET_BLOCK_SIZE = 8
COHERENT_GPU_LAUNCH_GROUP_SIZE = 0
COHERENT_GPU_GROUP_MIN_COLUMNS = 1
# Check whether any parcels remain active once per block on the GPU.
# Each parcel still stops at its own layer within the block.
COHERENT_GPU_OFFSET_BLOCK_SIZE = 16
COHERENT_TAIL_LAUNCH_WIDTH = 16


#===============================================================================

def calc_Lscale(
    nzm, nzt, ngrdcol, gr, l_implemented, host_dx, host_dy,
    p_in_Pa, exner, rtm, thlm, thvm, thlp2, rtp2, rtpthlp,
    pdf_params, em, thv_ds_zt, lmin,
    upwp_sfc, vpwp_sfc, ddzt_umvm_sqd, ice_supersat_frac,
    ufmin, tau_const, sfc_elevation, clubb_params,
    saturation_formula, l_Lscale_plume_centered,
    Lscale_method,
    l_e3sm_config,
    l_smooth_Heaviside_tau_wpxp,
    l_modify_limiters_for_cnvg_test,
    l_use_invrs_tau_N2_iso,
    brunt_vaisala_freq_sqd_smth,
    stats, err_info,
):
    """Compute CLUBB's mixing length and dissipation time scales, including
    Richardson-number-dependent damping terms and Lscale-related stats.
    Read thermodynamic fields on nzt levels, moments on nzm levels, and
    per-column tunable parameters; Lscale_method selects methods 1--3.
    Return lengths [m], time scales [s], and inverse times [1/s], and update
    stats and err_info. Grid and PDF state must be initialized by the caller.

    References:
    Guo et al. (2021, JAMES) for the diagnosed Lscale-from-tau option.

    Returns:
        (err_info, invrs_tau_zt, invrs_tau_zm, invrs_tau_xp2_zm,
          invrs_tau_wp3_zt, invrs_tau_C1_zm, invrs_tau_C4_zm, invrs_tau_C6_zm,
          invrs_tau_C14_zm, tau_max_zm, tau_max_zt, tau_zm, Lscale, Lscale_zm,
          Lscale_up, Lscale_down, stats)

    Vertical fields and returned profiles have JAX axes (level, column).
    The tunable parameter table has axes (parameter, column).

    Fortran declarations (calc_Lscale in src/CLUBB_core/mixing_length.F90):

        !--------------------------- Input Variables ---------------------------
        integer, intent(in) :: &
          nzm,    & ! Number of momentum levels
          nzt,    & ! Number of thermodynamic levels
          ngrdcol   ! Number of grid columns

        type(grid), intent(in) :: &
          gr   ! Grid structure

        logical, intent(in) :: &
          l_implemented,                    & ! True when current configuration is implemented
          l_Lscale_plume_centered,          & ! Whether to use plume-centered Lscale calculation
          l_e3sm_config,                    & ! Whether E3SM configuration options are active
          l_smooth_Heaviside_tau_wpxp,      & ! Whether to smooth Heaviside functions in wpxp tau
          l_modify_limiters_for_cnvg_test,  & ! Whether to modify limiters for convergence tests
          l_use_invrs_tau_N2_iso              ! Whether to use isotropic N2 inverse tau

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          host_dx,        & ! Host-model grid spacing in x direction [m]
          host_dy,        & ! Host-model grid spacing in y direction [m]
          upwp_sfc,       & ! Surface value of u'w' [m^2/s^2]
          vpwp_sfc,       & ! Surface value of v'w' [m^2/s^2]
          sfc_elevation     ! Surface elevation [m]

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(in) :: &
          p_in_Pa,           & ! Pressure [Pa]
          exner,             & ! Exner function [-]
          rtm,               & ! Total water mixing ratio [kg/kg]
          thlm,              & ! Liquid water potential temperature [K]
          thvm,              & ! Virtual potential temperature [K]
          thv_ds_zt,         & ! Reference-state virtual potential temperature [K]
          ice_supersat_frac    ! Ice supersaturation fraction [-]

        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(in) :: &
          thlp2,                       & ! Variance of thl [K^2]
          rtp2,                        & ! Variance of rt [(kg/kg)^2]
          rtpthlp,                     & ! Covariance of rt and thl [K kg/kg]
          em,                          & ! Turbulent kinetic energy [m^2/s^2]
          ddzt_umvm_sqd,               & ! Squared vertical shear of horizontal wind [s^-2]
          brunt_vaisala_freq_sqd_smth    ! Smoothed Brunt-Vaisala frequency squared [s^-2]

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          lmin ! Minimum mixing length [m]

        real( kind = core_rknd ), intent(in) :: &
          ufmin, & ! Minimum velocity scale [m/s]
          tau_const ! Constant eddy dissipation time scale [s]

        real( kind = core_rknd ), dimension(ngrdcol,nparams), intent(in) :: &
          clubb_params   ! Tunable CLUBB parameters

        integer, intent(in) :: &
          saturation_formula, & ! Saturation vapor pressure formula selector
          Lscale_method         ! Mixing-length formulation

        type(pdf_parameter), intent(in) :: &
          pdf_params   ! PDF parameters

        !----------------------- Input/Output Variables ------------------------
        type(stats_type), intent(inout) :: &
          stats   ! Statistics accumulator

        type(err_info_type), intent(inout) :: &
          err_info   ! Error information

        !--------------------------- Output Variables --------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(out) :: &
          invrs_tau_zm,      & ! Inverse time scale on momentum levels [1/s]
          invrs_tau_xp2_zm,  & ! Inverse time scale for xp2 terms on momentum levels [1/s]
          invrs_tau_C1_zm,   & ! Inverse time scale used for C1 term on momentum levels [1/s]
          invrs_tau_C4_zm,   & ! Inverse time scale used for C4 terms on momentum levels [1/s]
          invrs_tau_C6_zm,   & ! Inverse time scale used for C6 term on momentum levels [1/s]
          invrs_tau_C14_zm,  & ! Inverse time scale used for C14 terms on momentum levels [1/s]
          tau_max_zm,        & ! Maximum allowable eddy dissipation time scale on momentum levels [s]
          tau_zm,            & ! Eddy dissipation time scale on momentum levels [s]
          Lscale_zm            ! Turbulent mixing length on momentum levels [m]

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(out) :: &
          invrs_tau_zt,      & ! Inverse time scale on thermodynamic levels [1/s]
          invrs_tau_wp3_zt,  & ! Inverse time scale for wp3 terms on thermodynamic levels [1/s]
          tau_max_zt,        & ! Maximum allowable eddy dissipation time scale on thermodynamic levels [s]
          Lscale,            & ! Turbulent mixing length on thermodynamic levels [m]
          Lscale_up,         & ! Upward component of turbulent mixing length [m]
          Lscale_down          ! Downward component of turbulent mixing length [m]
    """
    l_smooth_min_max = False  # Fortran compile-time parameter; retain both branches.

    # Determine the maximum allowable value for Lscale (in meters).
    Lscale_max = set_Lscale_max(ngrdcol, l_implemented, host_dx, host_dy)

    # Interpolate rtpthlp here so the diagnostic stats value is generated at
    # the same point as the Lscale calculation that consumes it.
    rtpthlp_zt = zm2zt(nzm, nzt, ngrdcol, gr, rtpthlp)
    def accumulate_stats(stats):
        """Collect this diagnostic block only on sampled timesteps."""
        stats = stats.update("rtpthlp_zt", rtpthlp_zt)

        return stats

    stats = stats.sampled(accumulate_stats)

    # Calculate Richardson number Ri_zm.
    if l_modify_limiters_for_cnvg_test:
        Ri_zm = calc_Ri_zm(
            nzm, ngrdcol, brunt_vaisala_freq_sqd_smth, ddzt_umvm_sqd,
            0.0, 1.0e-12,
        )
        Ri_zm = zm2zt2zm(nzm, nzt, ngrdcol, gr, Ri_zm)
    else:
        if l_smooth_min_max:
            brunt_vaisala_freq_clipped = smooth_max(
                nzm, ngrdcol, 1.0e-7,
                brunt_vaisala_freq_sqd_smth,
                1.0e-4 * min_max_smth_mag,
            )
            ddzt_umvm_sqd_clipped = smooth_max(
                nzm, ngrdcol, ddzt_umvm_sqd,
                1.0e-7,
                1.0e-6 * min_max_smth_mag,
            )
            Ri_zm = calc_Ri_zm(
                nzm, ngrdcol, brunt_vaisala_freq_clipped,
                ddzt_umvm_sqd_clipped, 0.0, 0.0,
            )
        else:
            Ri_zm = calc_Ri_zm(
                nzm, ngrdcol, brunt_vaisala_freq_sqd_smth, ddzt_umvm_sqd,
                1.0e-7, 1.0e-7,
            )

    def accumulate_stats(stats):
        """Collect this diagnostic block only on sampled timesteps."""
        stats = stats.update("Ri_zm", Ri_zm)

        return stats

    stats = stats.sampled(accumulate_stats)

    if Lscale_method != Lscale_tau:
        # Compute Lscale first using the buoyant parcel calculation.

        # Interpolate thlp2 and rtp2 to thermodynamic levels.
        thlp2_zt = zm2zt(nzm, nzt, ngrdcol, gr, thlp2,
                       thl_tol**2)  # Positive definite quantity
        rtp2_zt = zm2zt(nzm, nzt, ngrdcol, gr, rtp2,
                      rt_tol**2)   # Positive definite quantity

        err_info, Lscale, Lscale_up, Lscale_down, stats = calc_Lscale_directly(
            ngrdcol, nzm, nzt, gr,  # In
            l_implemented, p_in_Pa,  # In
            exner, rtm, thlm, thvm,  # In
            rtp2_zt, thlp2_zt, rtpthlp_zt, pdf_params,  # In
            em, thv_ds_zt, Lscale_max, lmin,  # In
            clubb_params,  # In
            saturation_formula,  # In
            l_Lscale_plume_centered,  # In
            Lscale_method,  # In
            stats, err_info,  # InOut
        )
        # JAX adaptation: propagate per-column fatal status to the driver
        # instead of returning the whole batch at a host debug/print boundary.

        # Calculate CLUBB's turbulent eddy-turnover time scale as CLUBB's
        # length scale divided by a velocity scale.
        em_zt = zm2zt(nzm, nzt, ngrdcol, gr, em, em_min)
        tau_zt = jnp.minimum(
            Lscale / jnp.sqrt(em_zt),
            clubb_params[itaumax],
        )

        Lscale_zm = zt2zm(nzm, nzt, ngrdcol, gr, Lscale, zero_threshold)
        tau_zm = jnp.minimum(
            Lscale_zm / jnp.sqrt(jnp.maximum(em_min, em)),
            clubb_params[itaumax],
        )

        invrs_tau_zm = one / tau_zm
        invrs_tau_wp2_zm = invrs_tau_zm
        invrs_tau_xp2_zm = invrs_tau_zm
        invrs_tau_wpxp_zm = invrs_tau_zm
        invrs_tau_wp3_zm = invrs_tau_zm
        tau_max_zm = jnp.broadcast_to(clubb_params[itaumax], (nzm, ngrdcol))

        invrs_tau_zt = one / tau_zt
        invrs_tau_wp3_zt = invrs_tau_zt
        tau_max_zt = jnp.broadcast_to(clubb_params[itaumax], (nzt, ngrdcol))

        invrs_tau_N2_iso = jnp.zeros((nzm, ngrdcol))
    else:
        # Diagnose simple tau and Lscale.
        (
            err_info, invrs_tau_zt, invrs_tau_zm,
            invrs_tau_sfc, invrs_tau_no_N2_zm, invrs_tau_bkgnd,
            invrs_tau_shear, invrs_tau_N2_iso,
            invrs_tau_wp2_zm, invrs_tau_xp2_zm,
            invrs_tau_wp3_zm, invrs_tau_wp3_zt, invrs_tau_wpxp_zm,
            tau_max_zm, tau_max_zt, tau_zm, tau_zt,
            Lscale, Lscale_up, Lscale_down, stats,
        ) = diagnose_Lscale_from_tau(
            nzm, nzt, ngrdcol, gr,  # In
            upwp_sfc, vpwp_sfc, ddzt_umvm_sqd,  # In
            ice_supersat_frac,  # In
            em,  # In
            ufmin, tau_const,  # In
            sfc_elevation, Lscale_max,  # In
            clubb_params,  # In
            stats,  # InOut
            l_e3sm_config,  # In
            l_smooth_Heaviside_tau_wpxp,  # In
            brunt_vaisala_freq_sqd_smth, Ri_zm,  # In
            err_info,  # InOut
        )
        # The same per-column error propagation applies to the tau method.

    Lscale_zm = zt2zm(nzm, nzt, ngrdcol, gr, Lscale)

    invrs_tau_C6_zm = invrs_tau_wpxp_zm
    invrs_tau_C1_zm = invrs_tau_wp2_zm
    invrs_tau_C14_zm = invrs_tau_wp2_zm

    if (Lscale_method != Lscale_tau) and l_use_invrs_tau_N2_iso:
        jax.debug.callback(
            lambda: print("calc_Lscale: l_use_invrs_tau_N2_iso requires Lscale_method=2.",
                          file=sys.stderr), ordered=True,
        )
        err_info = err_info.set_fatal()

    if not l_use_invrs_tau_N2_iso:
        invrs_tau_C4_zm = invrs_tau_wp2_zm
    else:
        invrs_tau_C4_zm = invrs_tau_N2_iso

    def accumulate_stats(stats):
        """Collect this diagnostic block only on sampled timesteps."""
        stats = stats.update("Lscale", Lscale)
        stats = stats.update("Lscale_up", Lscale_up)
        stats = stats.update("Lscale_down", Lscale_down)
        stats = stats.update("tau_zm", tau_zm)
        stats = stats.update("invrs_tau_zm", invrs_tau_zm)
        stats = stats.update("invrs_tau_xp2_zm", invrs_tau_xp2_zm)
        stats = stats.update("invrs_tau_wp2_zm", invrs_tau_wp2_zm)
        stats = stats.update("invrs_tau_wpxp_zm", invrs_tau_wpxp_zm)
        stats = stats.update("invrs_tau_wp3_zm", invrs_tau_wp3_zm)
        stats = stats.update("tau_zt", tau_zt)

        if Lscale_method == Lscale_tau:
            stats = stats.update("invrs_tau_no_N2_zm", invrs_tau_no_N2_zm)
            stats = stats.update("invrs_tau_bkgnd", invrs_tau_bkgnd)
            stats = stats.update("invrs_tau_sfc", invrs_tau_sfc)
            stats = stats.update("invrs_tau_shear", invrs_tau_shear)

        return stats

    stats = stats.sampled(accumulate_stats)

    return (
        err_info,
        invrs_tau_zt,
        invrs_tau_zm,
        invrs_tau_xp2_zm,
        invrs_tau_wp3_zt,
        invrs_tau_C1_zm,
        invrs_tau_C4_zm,
        invrs_tau_C6_zm,
        invrs_tau_C14_zm,
        tau_max_zm,
        tau_max_zt,
        tau_zm,
        Lscale,
        Lscale_zm,
        Lscale_up,
        Lscale_down,
        stats,
    )


#===============================================================================

def set_Lscale_max(ngrdcol, l_implemented, host_dx, host_dy):
    """This subroutine sets the value of Lscale_max, which is the maximum
    allowable value of Lscale.  For standard CLUBB, it is set to a very large
    value so that Lscale will not be limited.  However, when CLUBB is running
    as part of a host model, the value of Lscale_max is dependent on the size
    of the host model's horizontal grid spacing.  The smaller the host model's
    horizontal grid spacing, the smaller the value of Lscale_max.  When Lscale
    is limited to a small value, the value of time-scale Tau is reduced, which
    in turn produces greater damping on CLUBB's turbulent parameters.  This
    is the desired effect on turbulent parameters for a host model with small
    horizontal grid spacing, for small areas usually contain much less
    variation in meteorological quantities than large areas.

    Fortran declarations (set_Lscale_max in src/CLUBB_core/mixing_length.F90):

        !----------------------- Input Variables -----------------------
        integer, intent(in) :: &
          ngrdcol

        logical, intent(in) :: &
          l_implemented     ! True if CLUBB is being implemented and run in a host model

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          host_dx, & ! Host model's east-west horizontal grid spacing     [m]
          host_dy    ! Host model's north-south horizontal grid spacing   [m]

        !----------------------- Output Variable -----------------------
        real( kind = core_rknd ), dimension(ngrdcol), intent(out) :: &
          Lscale_max    ! Maximum allowable value for Lscale   [m]
    """
    # Determine the maximum allowable value for Lscale (in meters).
    if l_implemented:
        Lscale_max = 0.25 * jnp.minimum(host_dx, host_dy)
        return Lscale_max
    return jnp.full((ngrdcol,), 1.0e5)


#===============================================================================

def compute_mixing_length(
    nzm, nzt, ngrdcol, gr, thvm, thlm,
    rtm, em, Lscale_max, p_in_Pa,
    exner, thv_ds, Lscale_mu_entrain, lmin,
    saturation_formula,
    l_implemented,
    err_info,
):
    """Larson's 5th moist, nonlocal length scale

    References:
    Section 3b ( /Eddy length formulation/ ) of
    ``A PDF-Based Model for Boundary Layer Clouds. Part I:
    Method and Model Description'' Golaz, et al. (2002)
    JAS, Vol. 59, pp. 3540--3551.

    Notes:

    The equation for the rate of change of theta_l and r_t of the parcel with
    respect to height, due to entrainment, is:

            d(thl_par)/dz = - Lscale_mu_entrain * ( thl_parcel - thl_environment );

            d(rt_par)/dz = - Lscale_mu_entrain * ( rt_parcel - rt_environment );

    where Lscale_mu_entrain is the entrainment rate,
    such that:

            Lscale_mu_entrain = (1/m)*(dm/dz);

    where m is the mass of the parcel.  The value of Lscale_mu_entrain is set to be a
    constant.

    The differential equations are solved for given the boundary condition
    and given the fact that the value of thl_environment and rt_environment
    are treated as changing linearly for a parcel of air from one grid level
    to the next.

    For the special case where entrainment rate, Lscale_mu_entrain, is set to 0,
    thl_parcel and rt_parcel remain constant

    The equation for Lscale_up is:

        INT(z_i:z_i+Lscale_up) g * ( thv_par - thvm ) / thvm dz = -em(z_i);

    and for Lscale_down

        INT(z_i-Lscale_down:z_i) g * ( thv_par - thvm ) / thvm dz = em(z_i);

    where thv_par is theta_v of the parcel, thvm is the mean
    environmental value of theta_v, z_i is the altitude that the parcel
    started from, and em is the mean value of TKE at
    altitude z_i (which gives the parcel its initial boost)

    The increment of CAPE (convective air potential energy) for any two
    successive vertical levels is:

        Upwards:
            CAPE_incr = INT(z_0:z_1) g * ( thv_par - thvm ) / thvm dz

        Downwards:
            CAPE_incr = INT(z_(-1):z_0) g * ( thv_par - thvm ) / thvm dz

    Thus, the derivative of CAPE with respect to height is:

            dCAPE/dz = g * ( thv_par - thvm ) / thvm.

    A purely trapezoidal rule is used between levels, and is considered
    to vary linearly at all altitudes.  Thus, dCAPE/dz is considered to be
    of the form:  A * (z-zo) + dCAPE/dz|_(z_0),
    where A = ( dCAPE/dz|_(z_1) - dCAPE/dz|_(z_0) ) / ( z_1 - z_0 )

    The integral is evaluated to find the CAPE increment between two
    successive vertical levels.  The result either adds to or depletes
    from the total amount of energy that keeps the parcel ascending/descending.

    JAX adaptation:
      Fixed-length scans advance independent column/launch pairs by a common
      offset in grid levels. Masks retain the first energy-exhaustion result;
      scalar conditionals skip inactive work without changing scan length.
      Each carry holds parcel properties, remaining TKE, previous buoyancy,
      live/exit masks, and the level/energy/buoyancy data for the stopping root.
      Prefix extrema replace serial endpoint coupling. Forward working state is
      O(columns*levels); no launch-by-target trajectory matrix is returned.
      Checkpoints recompute layer intermediates during reverse differentiation.
      Blocks of eight offsets skip inactive tails. CPU batches above four columns
      use groups of four launches; accelerators evaluate all launches together.

    Returns:
        (err_info, Lscale, Lscale_up, Lscale_down)

    Vertical fields and returned profiles have JAX axes (level, column).

    Fortran declarations (compute_mixing_length in src/CLUBB_core/mixing_length.F90):

        !--------------------------------- Input Variables ---------------------------------
        integer, intent(in) :: &
          nzm, & ! Number of momentum levels
          nzt, & ! Number of thermodynamic levels
          ngrdcol ! Number of grid columns

        type (grid), intent(in) :: &
          gr ! Grid heights, interpolation weights, and orientation

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(in) ::  &
          thvm,    & ! Virtual potential temp. on themodynamic level  [K]
          thlm,    & ! Liquid potential temp. on themodynamic level   [K]
          rtm,     & ! Total water mixing ratio on themodynamic level [kg/kg]
          exner,   & ! Exner function on thermodynamic level          [-]
          p_in_Pa, & ! Pressure on thermodynamic level                [Pa]
          thv_ds     ! Dry, base-state theta_v on thermodynamic level [K]
        ! Note:  thv_ds used as a reference theta_l here

        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(in) ::  &
          em         ! em = 3/2 * w'^2; on momentum level             [m^2/s^2]

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          Lscale_max ! Maximum allowable value for Lscale             [m]

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          Lscale_mu_entrain      ! Fractional entrainment rate per unit altitude [1/m]

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          lmin ! CLUBB tunable parameter lmin

        integer, intent(in) :: &
          saturation_formula ! Integer that stores the saturation formula to be used

        logical, intent(in) :: &
          l_implemented ! True if CLUBB is being implemented and run in a host model

        !--------------------------------- InOut Variables ---------------------------------
        type(err_info_type), intent(inout) :: &
          err_info      ! err_info struct containing err_code and err_header

        !--------------------------------- Output Variables ---------------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(out) ::  &
          Lscale,    & ! Mixing length      [m]
          Lscale_up, & ! Mixing length up   [m]
          Lscale_down  ! Mixing length down [m]
    """
    zlmin = 0.1
    Lscale_sfclyr_depth = 500.0
    invrs_Lscale_sfclyr_depth = one / Lscale_sfclyr_depth

    # Error in grid column i -> set ith entry to clubb_fatal_error.
    mu_bad = jnp.abs(Lscale_mu_entrain) < eps
    err_info = err_info.set_fatal(mask=mu_bad)
    def print_mu_error(values, info):
        """Print source column headers and invalid entrainment values at the host boundary."""
        import numpy as np
        for i in np.flatnonzero(np.abs(values) < eps):
            print(info.column_error_header_host(int(i)), file=sys.stderr)
            print("Lscale_mu_entrain = ", values[i], file=sys.stderr)
        print("Entrainment rate Lscale_mu_entrain cannot be 0", file=sys.stderr)
        print("Fatal error in subroutine compute_mixing_length", file=sys.stderr)
    jax.lax.cond(
        jnp.any(mu_bad),
        lambda _: jax.debug.callback(print_mu_error, Lscale_mu_entrain, err_info, ordered=True),
        lambda _: None, operand=None,
    )
    # JAX adaptation: preserve healthy columns rather than host-returning the
    # batch at debug >= 0. Fatal columns still need finite traced arithmetic.
    Lscale_mu_entrain = jnp.where(mu_bad, one, Lscale_mu_entrain)

    # Calculate initial turbulent kinetic energy for each grid level.
    tke_i = zm2zt(nzm, nzt, ngrdcol, gr, em)

    # Index adaptation: traverse physical height bottom-to-top on either storage
    # orientation. Interpolation above uses the original grid's native weights.
    step = gr.grid_dir_indx
    tke_i = tke_i[::step]
    thvm = thvm[::step]
    thlm = thlm[::step]
    rtm = rtm[::step]
    p_in_Pa = p_in_Pa[::step]
    exner = exner[::step]
    thv_ds = thv_ds[::step]
    zt = gr.zt[::step]
    dzm = gr.grid_dir * gr.dzm[::step]
    invrs_dzm = gr.grid_dir * gr.invrs_dzm[::step]

    # Initialize arrays and precalculate values for computational efficiency.
    Lscale_up = jnp.full((nzt, ngrdcol), zlmin)
    Lscale_down = jnp.full((nzt, ngrdcol), zlmin)
    grav_on_thvm = grav / thvm
    Lv_coef = Lv / (exner * Cp) - ep2 * thv_ds
    exp_mu_dzm = jnp.exp(-Lscale_mu_entrain * dzm)
    invrs_dzm_on_mu = invrs_dzm / Lscale_mu_entrain
    entrain_coef = (one - exp_mu_dzm) * invrs_dzm_on_mu
    Lv2_coef = ep * Lv**2 / (Rd * Cp)

    # ---------------- Upwards Length Scale Calculation ----------------

    # Precalculate values for upward Lscale, useful only beyond the first layer.
    thl_par_j_precalc = thlm[1:-1] - thlm[:-2] * exp_mu_dzm[1:nzt-1] \
        - (thlm[1:-1] - thlm[:-2]) * entrain_coef[1:nzt-1]
    rt_par_j_precalc = rtm[1:-1] - rtm[:-2] * exp_mu_dzm[1:nzt-1] \
        - (rtm[1:-1] - rtm[:-2]) * entrain_coef[1:nzt-1]

    # Calculate the initial change in TKE for each level in parallel.
    thl_par_1 = thlm[1:-1] \
        - (thlm[1:-1] - thlm[:-2]) * entrain_coef[1:nzt-1]
    tl_par_1 = thl_par_1 * exner[1:-1]
    rt_par_1 = rtm[1:-1] \
        - (rtm[1:-1] - rtm[:-2]) * entrain_coef[1:nzt-1]
    # The source start_index selects this same subarray for saturation. Shared
    # saturation supports selectors 1--3; selector 4's lookup table remains
    # explicitly gated in saturation.py, outside this module's ownership.
    rsatl_par_1 = sat_mixrat_liq(p_in_Pa[1:-1], tl_par_1, saturation_formula)
    tl_par_j_sqd = tl_par_1**2
    # Lewellen and Yoh (1993): multiply by tl^2 to avoid a division.
    s_par_1 = (rt_par_1 - rsatl_par_1) * tl_par_j_sqd \
        / (tl_par_j_sqd + Lv2_coef * rsatl_par_1)
    rc_par_1 = jnp.maximum(s_par_1, zero_threshold)
    thv_par_1 = thl_par_1 + ep1 * thv_ds[1:-1] * rt_par_1 \
        + Lv_coef[1:-1] * rc_par_1
    dCAPE_dz_1 = grav_on_thvm[1:-1] * (thv_par_1 - thvm[1:-1])
    # Trapezoidal estimate with dCAPE at the launch point equal to zero.
    CAPE_incr_1 = one_half * dCAPE_dz_1 * dzm[1:nzt-1]

    if nzt > 2:
        k = jnp.arange(nzt - 2)[:, None]
        tke = tke_i[:-2] + CAPE_incr_1
        alive = tke > zero
        j_last = jnp.broadcast_to(k + 1, (nzt - 2, ngrdcol))
        initial = (tke, thl_par_1, rt_par_1, dCAPE_dz_1, alive, j_last,
                   jnp.zeros_like(alive), j_last, tke, dCAPE_dz_1, dCAPE_dz_1)

        def upward_launch_group(group):
            """Track one batch of upward launches; return their final first-passage data."""
            k, initial = group
            initial = (*initial, jnp.any(initial[4] & (k + 2 < nzt - 1)))
            def upward_layer(state, offset):
                """Advance the legacy carry by one upward level offset; return carry and
                no scan output.
                """
                tke, thl_par_j, rt_par_j, dCAPE_dz_j_minus_1, alive, j_last, \
                    exhausted, exit_j, tke_exit, dcape_exit_prev, dcape_exit_j = state[:-1]
                j = jnp.broadcast_to(jnp.minimum(k + offset, nzt - 2), state[4].shape)
                active = alive & (k + offset < nzt - 1)

                def advance(_):
                    """Return masked upward parcel updates and the first energy-exhaustion data."""
                    # thl, rt of parcel are conserved except for entrainment in a
                    # layer-linear environment: d(thl_par)/dz = -mu*(thl_par-thl_env).
                    thl_next = jnp.take_along_axis(thl_par_j_precalc, j-1, axis=0)
                    thl_next = thl_next + thl_par_j * jnp.take_along_axis(exp_mu_dzm, j, axis=0)
                    rt_next = jnp.take_along_axis(rt_par_j_precalc, j-1, axis=0) \
                        + rt_par_j * jnp.take_along_axis(exp_mu_dzm, j, axis=0)
                    # Include latent heating using Bougeault (1981), then Lewellen/Yoh.
                    tl_par_j = thl_next * jnp.take_along_axis(exner, j, axis=0)
                    rsatl_par_j = sat_mixrat_liq(
                        jnp.take_along_axis(p_in_Pa, j, axis=0), tl_par_j, saturation_formula,
                    )
                    tl_par_j_sqd = tl_par_j**2
                    s_par_j = (rt_next - rsatl_par_j) * tl_par_j_sqd \
                        / (tl_par_j_sqd + Lv2_coef * rsatl_par_j)
                    rc_par_j = jnp.maximum(s_par_j, zero_threshold)
                    thv_par_j = thl_next + ep1 * jnp.take_along_axis(thv_ds, j, axis=0) * rt_next \
                        + jnp.take_along_axis(Lv_coef, j, axis=0) * rc_par_j
                    dCAPE_dz_j = jnp.take_along_axis(grav_on_thvm, j, axis=0) \
                        * (thv_par_j - jnp.take_along_axis(thvm, j, axis=0))
                    CAPE_incr = one_half * (dCAPE_dz_j + dCAPE_dz_j_minus_1) * jnp.take_along_axis(dzm, j, axis=0)
                    # Preserve the first layer that exhausts TKE; later trips are masked.
                    stops = active & (tke + CAPE_incr <= zero)
                    passes = active & ~stops
                    return (
                        jnp.where(passes, tke + CAPE_incr, tke),
                        jnp.where(passes, thl_next, thl_par_j),
                        jnp.where(passes, rt_next, rt_par_j),
                        jnp.where(passes, dCAPE_dz_j, dCAPE_dz_j_minus_1),
                        alive & ~stops,
                        jnp.where(passes, j, j_last), exhausted | stops,
                        jnp.where(stops, j, exit_j), jnp.where(stops, tke, tke_exit),
                        jnp.where(stops, dCAPE_dz_j_minus_1, dcape_exit_prev),
                        jnp.where(stops, dCAPE_dz_j, dcape_exit_j),
                        jnp.any(passes & (k + offset + 1 < nzt - 1)),
                    ), None

                return jax.lax.cond(state[-1], advance, lambda _: (state, None), operand=None)

            def offset_block(state, start):
                """Skip an inactive eight-offset block, or return the carry after its
                upward steps.
                """
                def advance(s):
                    """Scan eight upward offsets from start and return the final parcel carry."""
                    return jax.lax.scan(
                        jax.checkpoint(upward_layer, prevent_cse=False),
                        s, start + jnp.arange(8), unroll=VERTICAL_UNROLL,
                    )[0]
                return jax.lax.cond(state[-1], advance, lambda s: s, state), None

            final, _ = jax.lax.scan(
                offset_block, initial, jnp.arange(2, nzt - 1, 8), unroll=VERTICAL_UNROLL,
            )
            return final[:-1]

        # CPU launch groups avoid evaluating all stopped parcels whenever one
        # launch still has energy. Keep accelerator launches fully batched.
        if ngrdcol > 4 and jax.default_backend() == "cpu":
            launch_block = 4
            groups = (nzt - 2 + launch_block - 1) // launch_block
            padding = groups * launch_block - (nzt - 2)

            def pack_launches(a):
                """Pad column/launch data and return it as (group, launch-within-group, column)."""
                return jnp.pad(a, ((0, padding), (0, 0))).reshape(
                    groups, launch_block, a.shape[-1])

            grouped = jax.tree.map(pack_launches, (k, initial))
            final = jax.lax.map(jax.checkpoint(upward_launch_group, prevent_cse=False), grouped)
            final = jax.tree.map(lambda a: a.reshape(
                groups * launch_block, ngrdcol)[:nzt-2], final)
        else:
            final = upward_launch_group((k, initial))
        _, _, _, _, _, j_last, exhausted, j, tke_exit, dCAPE_prev, dCAPE_j = final
        dCAPE_diff = dCAPE_j - dCAPE_prev
        linear = jnp.abs(dCAPE_diff) * two <= jnp.abs(dCAPE_j + dCAPE_prev) * eps
        # Guard operands before selecting: inactive sqrt/division derivatives
        # must not contaminate the first-passage gradient.
        invrs_dCAPE_diff = one / jnp.where(exhausted & ~linear, dCAPE_diff, one)
        frac_linear = -tke_exit / jnp.where(exhausted & linear, dCAPE_j, one)
        discriminant = dCAPE_prev**2 - two * tke_exit * jnp.take_along_axis(invrs_dzm, j, axis=0) * dCAPE_diff
        frac_quadratic = (-dCAPE_prev - sqrt_clipped(discriminant)) \
            * invrs_dCAPE_diff * jnp.take_along_axis(dzm, j, axis=0)
        frac_exhausted = jnp.where(exhausted, jnp.where(linear, frac_linear, frac_quadratic), zero)
        # Full passed distance plus the fractional impassable layer.
        full_length = zlmin + jnp.take_along_axis(zt, j_last, axis=0) - zt[:-2] + frac_exhausted
        frac_first = -sqrt_clipped(-two * tke_i[:-2] * dzm[1:nzt-1] * dCAPE_dz_1) \
            / jnp.where(dCAPE_dz_1 != zero, dCAPE_dz_1, one)
        values = jnp.where(tke_i[:-2] + CAPE_incr_1 > zero, full_length, zlmin + frac_first)

        # If a lower-starting parcel can rise higher, extend this one's endpoint.
        parcel_top = zt[:-2] + values
        previous_top = jnp.maximum.accumulate(
            jnp.concatenate((jnp.zeros((1, ngrdcol)), parcel_top), axis=0), axis=0,
        )[:-1]
        values = jnp.where(parcel_top < previous_top, previous_top - zt[:-2], values)
        Lscale_up = jnp.concatenate((values, Lscale_up[-2:]), axis=0)

    # ---------------- Downwards Length Scale Calculation ----------------

    # Precalculate values for downward Lscale beyond the first layer.
    thl_par_j_precalc = thlm[:-1] - thlm[1:] * exp_mu_dzm[1:nzt] \
        - (thlm[:-1] - thlm[1:]) * entrain_coef[1:nzt]
    rt_par_j_precalc = rtm[:-1] - rtm[1:] * exp_mu_dzm[1:nzt] \
        - (rtm[:-1] - rtm[1:]) * entrain_coef[1:nzt]
    thl_par_1 = thlm[:-1] - (thlm[:-1] - thlm[1:]) * entrain_coef[1:nzt]
    tl_par_1 = thl_par_1 * exner[:-1]
    rt_par_1 = rtm[:-1] - (rtm[:-1] - rtm[1:]) * entrain_coef[1:nzt]
    rsatl_par_1 = sat_mixrat_liq(p_in_Pa[:-1], tl_par_1, saturation_formula)
    tl_par_j_sqd = tl_par_1**2
    s_par_1 = (rt_par_1 - rsatl_par_1) * tl_par_j_sqd \
        / (tl_par_j_sqd + Lv2_coef * rsatl_par_1)
    rc_par_1 = jnp.maximum(s_par_1, zero_threshold)
    thv_par_1 = thl_par_1 + ep1 * thv_ds[:-1] * rt_par_1 + Lv_coef[:-1] * rc_par_1
    dCAPE_dz_1 = grav_on_thvm[:-1] * (thv_par_1 - thvm[:-1])
    CAPE_incr_1 = one_half * dCAPE_dz_1 * dzm[1:nzt]

    k = jnp.arange(1, nzt)[:, None]
    tke = tke_i[1:] - CAPE_incr_1
    alive = tke > zero
    j_last = jnp.broadcast_to(k - 1, (nzt - 1, ngrdcol))
    initial = (tke, thl_par_1, rt_par_1, dCAPE_dz_1, alive, j_last,
               jnp.zeros_like(alive), j_last, tke, dCAPE_dz_1, dCAPE_dz_1)

    def downward_launch_group(group):
        """Track one batch of downward launches; return their final first-passage data."""
        k, initial = group
        initial = (*initial, jnp.any(initial[4] & (k - 2 >= 0)))
        def downward_layer(state, offset):
            """Advance the legacy carry by one downward level offset; return carry and
            no scan output.
            """
            tke, thl_par_j, rt_par_j, dCAPE_dz_j_plus_1, alive, j_last, \
                exhausted, exit_j, tke_exit, dcape_exit_next, dcape_exit_j = state[:-1]
            j = jnp.broadcast_to(jnp.maximum(k - offset, 0), state[4].shape)
            active = alive & (k - offset >= 0)

            def advance(_):
                """Return masked downward parcel updates and the first energy-exhaustion data."""
                # d(thl_par)/dz and d(rt_par)/dz conserve properties except entrainment.
                thl_next = jnp.take_along_axis(thl_par_j_precalc, j, axis=0) \
                    + thl_par_j * jnp.take_along_axis(exp_mu_dzm, j+1, axis=0)
                rt_next = jnp.take_along_axis(rt_par_j_precalc, j, axis=0) \
                    + rt_par_j * jnp.take_along_axis(exp_mu_dzm, j+1, axis=0)
                tl_par_j = thl_next * jnp.take_along_axis(exner, j, axis=0)
                rsatl_par_j = sat_mixrat_liq(
                    jnp.take_along_axis(p_in_Pa, j, axis=0), tl_par_j, saturation_formula,
                )
                tl_par_j_sqd = tl_par_j**2
                s_par_j = (rt_next - rsatl_par_j) * tl_par_j_sqd \
                    / (tl_par_j_sqd + Lv2_coef * rsatl_par_j)
                rc_par_j = jnp.maximum(s_par_j, zero_threshold)
                thv_par_j = thl_next + ep1 * jnp.take_along_axis(thv_ds, j, axis=0) * rt_next + jnp.take_along_axis(Lv_coef, j, axis=0) * rc_par_j
                dCAPE_dz_j = jnp.take_along_axis(grav_on_thvm, j, axis=0) \
                    * (thv_par_j - jnp.take_along_axis(thvm, j, axis=0))
                CAPE_incr = one_half * (dCAPE_dz_j + dCAPE_dz_j_plus_1) * jnp.take_along_axis(dzm, j+1, axis=0)
                stops = active & (tke - CAPE_incr <= zero)
                passes = active & ~stops
                return (
                    jnp.where(passes, tke - CAPE_incr, tke),
                    jnp.where(passes, thl_next, thl_par_j),
                    jnp.where(passes, rt_next, rt_par_j),
                    jnp.where(passes, dCAPE_dz_j, dCAPE_dz_j_plus_1), alive & ~stops,
                    jnp.where(passes, j, j_last), exhausted | stops,
                    jnp.where(stops, j, exit_j), jnp.where(stops, tke, tke_exit),
                    jnp.where(stops, dCAPE_dz_j_plus_1, dcape_exit_next),
                    jnp.where(stops, dCAPE_dz_j, dcape_exit_j),
                    jnp.any(passes & (k - offset - 1 >= 0)),
                ), None

            return jax.lax.cond(state[-1], advance, lambda _: (state, None), operand=None)

        def offset_block(state, start):
            """Skip an inactive eight-offset block, or return the carry after its downward steps."""
            def advance(s):
                """Scan eight downward offsets from start and return the final parcel carry."""
                return jax.lax.scan(
                    jax.checkpoint(downward_layer, prevent_cse=False),
                    s, start + jnp.arange(8), unroll=VERTICAL_UNROLL,
                )[0]
            return jax.lax.cond(state[-1], advance, lambda s: s, state), None

        final, _ = jax.lax.scan(
            offset_block, initial, jnp.arange(2, nzt, 8), unroll=VERTICAL_UNROLL,
        )
        return final[:-1]

    if ngrdcol > 4 and jax.default_backend() == "cpu":
        launch_block = 4
        groups = (nzt - 1 + launch_block - 1) // launch_block
        padding = groups * launch_block - (nzt - 1)

        def pack_launches(a):
            """Pad column/launch data and return it as (group, launch-within-group, column)."""
            return jnp.pad(a, ((0, padding), (0, 0))).reshape(
                groups, launch_block, a.shape[-1])

        grouped = jax.tree.map(pack_launches, (k, initial))
        final = jax.lax.map(jax.checkpoint(downward_launch_group, prevent_cse=False), grouped)
        final = jax.tree.map(lambda a: a.reshape(
            groups * launch_block, ngrdcol)[:nzt-1], final)
    else:
        final = downward_launch_group((k, initial))
    _, _, _, _, _, j_last, exhausted, j, tke_exit, dCAPE_next, dCAPE_j = final
    dCAPE_diff = dCAPE_j - dCAPE_next
    linear = jnp.abs(dCAPE_diff) * two <= jnp.abs(dCAPE_j + dCAPE_next) * eps
    invrs_dCAPE_diff = one / jnp.where(exhausted & ~linear, dCAPE_diff, one)
    frac_linear = tke_exit / jnp.where(exhausted & linear, dCAPE_j, one)
    discriminant = dCAPE_next**2 + two * tke_exit * jnp.take_along_axis(invrs_dzm, j+1, axis=0) * dCAPE_diff
    frac_quadratic = (-dCAPE_next + sqrt_clipped(discriminant)) \
        * invrs_dCAPE_diff * jnp.take_along_axis(dzm, j+1, axis=0)
    frac_exhausted = jnp.where(exhausted, jnp.where(linear, frac_linear, frac_quadratic), zero)
    full_length = zlmin + zt[1:] - jnp.take_along_axis(zt, j_last, axis=0) + frac_exhausted
    frac_first = sqrt_clipped(two * tke_i[1:] * dzm[1:nzt] * dCAPE_dz_1) \
        / jnp.where(dCAPE_dz_1 != zero, dCAPE_dz_1, one)
    values = jnp.where(tke_i[1:] - CAPE_incr_1 > zero, full_length, zlmin + frac_first)
    # Extend downward endpoints from higher launches, starting at the top lid.
    parcel_bottom = zt[1:] - values
    previous_bottom = jnp.minimum.accumulate(
        jnp.concatenate((zt[-1:], parcel_bottom[::-1]), axis=0), axis=0,
    )[:-1][::-1]
    values = jnp.where(parcel_bottom > previous_bottom, zt[1:] - previous_bottom, values)
    Lscale_down = jnp.concatenate((Lscale_down[:1], values), axis=0)

    # ---------------- Final Lscale Calculation ----------------

    # Make lminh linear from lmin at the bottom to zero at 500 m altitude.
    if l_implemented:
        # Within a host model, measure height above ground.
        lminh = jnp.maximum(zero_threshold, Lscale_sfclyr_depth - (zt - gr.zm[gr.k_lb_zm])) \
            * lmin * invrs_Lscale_sfclyr_depth
    else:
        # In standalone mode, measure height above mean sea level.
        lminh = jnp.maximum(zero_threshold, Lscale_sfclyr_depth - zt) * lmin * invrs_Lscale_sfclyr_depth
    Lscale_up = jnp.maximum(lminh, Lscale_up)
    Lscale_down = jnp.maximum(lminh, Lscale_down)
    # A geometric mean becomes small if either directional length is small.
    Lscale = jnp.sqrt(Lscale_up * Lscale_down)
    Lscale = Lscale.at[-1].set(Lscale[-2])
    # Allow the host model to take over deep convection (Larson, 13 Feb 2008).
    Lscale = jnp.minimum(Lscale, Lscale_max)
    Lscale, Lscale_up, Lscale_down = Lscale[::step], Lscale_up[::step], Lscale_down[::step]

    # Ensure that no Lscale values are NaN. Keep the JAX finite predicate
    # per column; the source array dump runs only at the host I/O boundary.
    if clubb_at_least_debug_level(1):
        invalid_length = (~jnp.all(jnp.isfinite(Lscale), axis=0)
                          | ~jnp.all(jnp.isfinite(Lscale_up), axis=0)
                          | ~jnp.all(jnp.isfinite(Lscale_down), axis=0))
        err_info = err_info.set_fatal(mask=invalid_length)
        def print_length_errors(info, inputs, outputs):
            """Print source nonfinite-field messages and full bad-column arrays on the host."""
            import numpy as np
            from clubb_jax.src.CLUBB_core.numerical_check import length_check
            with np.printoptions(threshold=np.inf):
                for i in range(ngrdcol):
                    length_check(outputs["Lscale"][:, i], outputs["Lscale_up"][:, i], outputs["Lscale_down"][:, i])
                    if info.err_code[i] != CLUBB_FATAL_ERROR:
                        continue
                    print(info.column_error_header_host(i), file=sys.stderr)
                    print("Errors in compute_mixing_length subroutine in grid column ", i+1, file=sys.stderr)
                    print("Intent(in)", file=sys.stderr)
                    for name in ("thvm", "thlm", "rtm", "em", "exner", "p_in_Pa", "thv_ds"):
                        print(name + " = ", inputs[name][:, i], file=sys.stderr)
                    print("Intent(out)", file=sys.stderr)
                    for name in ("Lscale", "Lscale_up", "Lscale_down"):
                        print(name + " = ", outputs[name][:, i], file=sys.stderr)
        jax.lax.cond(
            err_info.any_fatal(),
            lambda _: jax.debug.callback(
                print_length_errors, err_info,
                {"thvm": thvm[::step], "thlm": thlm[::step],
                 "rtm": rtm[::step], "em": em, "exner": exner[::step],
                 "p_in_Pa": p_in_Pa[::step], "thv_ds": thv_ds[::step]},
                {"Lscale": Lscale, "Lscale_up": Lscale_up, "Lscale_down": Lscale_down},
                ordered=True,
            ),
            lambda _: None, operand=None,
        )
    return err_info, Lscale, Lscale_up, Lscale_down


#===============================================================================

def calc_Lscale_directly(
    ngrdcol, nzm, nzt, gr,
    l_implemented, p_in_Pa, exner, rtm,
    thlm, thvm, rtp2_zt, thlp2_zt, rtpthlp_zt,
    pdf_params, em, thv_ds_zt, Lscale_max, lmin,
    clubb_params,
    saturation_formula,
    l_Lscale_plume_centered,
    Lscale_method,
    stats, err_info,
):
    """Select the legacy or coherent parcel calculation (methods 1 or 3)
    using environmental profiles, momentum-level TKE, PDF properties, and
    per-column parameters. Return thermodynamic-level combined, upward,
    and downward lengths [m], updating stats and err_info.
    If source constant l_avg_Lscale is enabled, compute perturbed launches
    before the mean launch so the directional outputs describe the mean.

    Vertical fields and returned profiles have JAX axes (level, column).
    The tunable parameter table has axes (parameter, column).

    Fortran declarations (calc_Lscale_directly in src/CLUBB_core/mixing_length.F90):

        !--------------------------------- Input Variables ---------------------------------
        integer, intent(in) :: &
          nzm, &
          nzt, &
          ngrdcol

        type (grid), intent(in) :: &
          gr

        logical, intent(in) ::  &
          l_implemented ! True if CLUBB is being implemented and run in a host model

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(in) ::  &
          rtp2_zt,    & ! Total-water variance [(kg/kg)^2]
          thlp2_zt,   & ! Liquid-water potential-temperature variance [K^2]
          rtpthlp_zt, & ! Total-water/temperature covariance [K kg/kg]
          thlm,       & ! Mean liquid-water potential temperature [K]
          thvm,       & ! Mean virtual potential temperature [K]
          rtm,        & ! Mean total-water mixing ratio [kg/kg]
          p_in_Pa,    & ! Air pressure (thermodynamic levels)       [Pa]
          exner,      & ! Exner function [-]
          thv_ds_zt      ! Reference-state virtual potential temperature [K]

        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(in) ::  &
          em   ! Turbulent kinetic energy [m^2/s^2]

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) ::  &
          Lscale_max ! Per-column cap on combined mixing length [m]

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          lmin ! Surface value of the height-dependent length floor [m]

        type (pdf_parameter), intent(in) :: &
          pdf_params    ! PDF Parameters  [units vary]

        real( kind = core_rknd ), dimension(ngrdcol,nparams), intent(in) :: &
          clubb_params    ! Array of CLUBB's tunable parameters    [units vary]

        integer, intent(in) :: &
          saturation_formula, & ! Integer that stores the saturation formula to be used
          Lscale_method         ! Mixing-length formulation

        logical, intent(in) :: &
          l_Lscale_plume_centered ! Alternate that uses the PDF to compute the perturbed values

        !----------------------- Input/Output Variables ------------------------
        type(stats_type), intent(inout) :: &
          stats ! Statistics accumulator

        type(err_info_type), intent(inout) :: &
          err_info      ! err_info struct containing err_code and err_header

        !--------------------------------- Output Variables ---------------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(out) ::  &
          Lscale,    & ! Mixing length      [m]
          Lscale_up, & ! Mixing length up   [m]
          Lscale_down  ! Mixing length down [m]
    """
    # This mirrors the Fortran compile-time parameter, not a runtime option.
    l_avg_Lscale = False
    if l_avg_Lscale and Lscale_method != Lscale_direct:
        jax.debug.callback(
            lambda: print("calc_Lscale_directly: l_avg_Lscale requires Lscale_method=1.",
                          file=sys.stderr), ordered=True,
        )
        err_info = err_info.set_fatal()
        return (err_info, jnp.zeros((nzt, ngrdcol)), jnp.zeros((nzt, ngrdcol)),
                jnp.zeros((nzt, ngrdcol)), stats)
    if clubb_at_least_debug_level(0):
        if l_Lscale_plume_centered and not l_avg_Lscale:
            # l_Lscale_plume_centered requires l_avg_Lscale.
            jax.debug.callback(
                lambda info: print(info.global_error_header_host(),
                                   "l_Lscale_plume_centered requires l_avg_Lscale",
                                   "Fatal error in calc_Lscale_directly",
                                   sep="\n", file=sys.stderr),
                err_info, ordered=True,
            )
            err_info = err_info.set_fatal()
            return (err_info, jnp.zeros((nzt, ngrdcol)), jnp.zeros((nzt, ngrdcol)),
                    jnp.zeros((nzt, ngrdcol)), stats)

    if l_avg_Lscale and not l_Lscale_plume_centered:
        # Call compute length twice with perturbed rtm/thlm before the mean call.
        sign_rtpthlp_zt = jnp.where(rtpthlp_zt >= zero, one, -one)
        rtm_pert_1 = rtm + clubb_params[iLscale_pert_coef] * jnp.sqrt(jnp.maximum(rtp2_zt, rt_tol**2))
        thlm_pert_1 = thlm + sign_rtpthlp_zt * clubb_params[iLscale_pert_coef] * jnp.sqrt(jnp.maximum(thlp2_zt, thl_tol**2))
        mu_pert_1 = clubb_params[iLscale_mu_entrain] / clubb_params[iLscale_mu_coef]
        err_info, Lscale_pert_1, Lscale_up, Lscale_down = compute_mixing_length(
            nzm, nzt, ngrdcol, gr, thvm, thlm_pert_1,  # In
            rtm_pert_1, em, Lscale_max, p_in_Pa,  # In
            exner, thv_ds_zt, mu_pert_1, lmin,  # In
            saturation_formula, l_implemented,  # In
            err_info,  # InOut
        )
        rtm_pert_2 = rtm - clubb_params[iLscale_pert_coef] * jnp.sqrt(jnp.maximum(rtp2_zt, rt_tol**2))
        thlm_pert_2 = thlm - sign_rtpthlp_zt * clubb_params[iLscale_pert_coef] * jnp.sqrt(jnp.maximum(thlp2_zt, thl_tol**2))
        mu_pert_2 = clubb_params[iLscale_mu_entrain] * clubb_params[iLscale_mu_coef]
        err_info, Lscale_pert_2, Lscale_up, Lscale_down = compute_mixing_length(
            nzm, nzt, ngrdcol, gr, thvm, thlm_pert_2,  # In
            rtm_pert_2, em, Lscale_max, p_in_Pa,  # In
            exner, thv_ds_zt, mu_pert_2, lmin,  # In
            saturation_formula, l_implemented,  # In
            err_info,  # InOut
        )
    elif l_avg_Lscale and l_Lscale_plume_centered:
        # Take values of thl/rt from the wetter/drier PDF plume respectively.
        sign_rtpthlp_zt = jnp.where(rtpthlp_zt >= zero, one, -one)
        Lscale_pert_coef = clubb_params[iLscale_pert_coef]
        first_wetter = pdf_params.rt_1 > pdf_params.rt_2
        rtm_pert_pos_rt = jnp.where(first_wetter,
            pdf_params.rt_1 + Lscale_pert_coef * jnp.sqrt(jnp.maximum(pdf_params.varnce_rt_1, rt_tol**2)),
            pdf_params.rt_2 + Lscale_pert_coef * jnp.sqrt(jnp.maximum(pdf_params.varnce_rt_2, rt_tol**2)))
        thlm_pert_pos_rt = jnp.where(first_wetter,
            pdf_params.thl_1 + sign_rtpthlp_zt * Lscale_pert_coef * jnp.sqrt(jnp.maximum(pdf_params.varnce_thl_1, thl_tol**2)),
            pdf_params.thl_2 + sign_rtpthlp_zt * Lscale_pert_coef * jnp.sqrt(jnp.maximum(pdf_params.varnce_thl_2, thl_tol**2)))
        thlm_pert_neg_rt = jnp.where(first_wetter,
            pdf_params.thl_2 - sign_rtpthlp_zt * Lscale_pert_coef * jnp.sqrt(jnp.maximum(pdf_params.varnce_thl_2, thl_tol**2)),
            pdf_params.thl_1 - sign_rtpthlp_zt * Lscale_pert_coef * jnp.sqrt(jnp.maximum(pdf_params.varnce_thl_1, thl_tol**2)))
        rtm_pert_neg_rt = jnp.where(first_wetter,
            pdf_params.rt_2 - Lscale_pert_coef * jnp.sqrt(jnp.maximum(pdf_params.varnce_rt_2, rt_tol**2)),
            pdf_params.rt_1 - Lscale_pert_coef * jnp.sqrt(jnp.maximum(pdf_params.varnce_rt_1, rt_tol**2)))
        mu_pert_pos_rt = clubb_params[iLscale_mu_entrain] / clubb_params[iLscale_mu_coef]
        mu_pert_neg_rt = clubb_params[iLscale_mu_entrain] * clubb_params[iLscale_mu_coef]
        err_info, Lscale_pert_1, Lscale_up, Lscale_down = compute_mixing_length(
            nzm, nzt, ngrdcol, gr, thvm, thlm_pert_pos_rt,  # In
            rtm_pert_pos_rt, em, Lscale_max, p_in_Pa,  # In
            exner, thv_ds_zt, mu_pert_pos_rt, lmin,  # In
            saturation_formula, l_implemented,  # In
            err_info,  # InOut
        )
        err_info, Lscale_pert_2, Lscale_up, Lscale_down = compute_mixing_length(
            nzm, nzt, ngrdcol, gr, thvm, thlm_pert_neg_rt,  # In
            rtm_pert_neg_rt, em, Lscale_max, p_in_Pa,  # In
            exner, thv_ds_zt, mu_pert_neg_rt, lmin,  # In
            saturation_formula, l_implemented,  # In
            err_info,  # InOut
        )
    else:
        Lscale_pert_1 = jnp.full((nzt, ngrdcol), unused_var)  # Undefined
        Lscale_pert_2 = jnp.full((nzt, ngrdcol), unused_var)  # Undefined

    def accumulate_stats(stats):
        """Collect this diagnostic block only on sampled timesteps."""
        stats = stats.update("Lscale_pert_1", Lscale_pert_1)
        stats = stats.update("Lscale_pert_2", Lscale_pert_2)

        return stats

    stats = stats.sampled(accumulate_stats)

    # ********** NOTE: **********
    # The mean call must be last, so directional stats describe the mean length.
    if Lscale_method == Lscale_coherence:
        err_info, Lscale, Lscale_up, Lscale_down = compute_coherent_mixing_length(
            nzm, nzt, ngrdcol, gr, thvm, thlm,  # In
            rtm, pdf_params, em, Lscale_max, p_in_Pa,  # In
            exner, thv_ds_zt, clubb_params[iLscale_mu_entrain],  # In
            clubb_params[iLscale_tke_multiplier],  # In
            clubb_params[iLscale_pdf_launch_frac],  # In
            clubb_params[iLscale_up_weight],  # In
            lmin, l_implemented,  # In
            err_info,  # InOut
        )
    elif Lscale_method == Lscale_direct:
        err_info, Lscale, Lscale_up, Lscale_down = compute_mixing_length(
            nzm, nzt, ngrdcol, gr, thvm, thlm,  # In
            rtm, em, Lscale_max, p_in_Pa,  # In
            exner, thv_ds_zt, clubb_params[iLscale_mu_entrain], lmin,  # In
            saturation_formula, l_implemented,  # In
            err_info,  # InOut
        )
    else:
        jax.debug.callback(
            lambda: print("calc_Lscale_directly cannot diagnose the selected Lscale_method.",
                          file=sys.stderr), ordered=True,
        )
        err_info = err_info.set_fatal()
        Lscale = jnp.zeros((nzt, ngrdcol))
        Lscale_up = jnp.zeros((nzt, ngrdcol))
        Lscale_down = jnp.zeros((nzt, ngrdcol))

    if l_avg_Lscale:
        if l_Lscale_plume_centered:
            Lscale = one_half * (Lscale_pert_1 + Lscale_pert_2)
        else:
            Lscale = one_third * (Lscale + Lscale_pert_1 + Lscale_pert_2)
    return err_info, Lscale, Lscale_up, Lscale_down, stats


#===============================================================================

def diagnose_Lscale_from_tau(
    nzm, nzt, ngrdcol, gr,
    upwp_sfc, vpwp_sfc, ddzt_umvm_sqd,
    ice_supersat_frac,
    em,
    ufmin, tau_const,
    sfc_elevation, Lscale_max,
    clubb_params,
    stats,
    l_e3sm_config,
    l_smooth_Heaviside_tau_wpxp,
    brunt_vaisala_freq_sqd_smth, Ri_zm,
    err_info,
):
    """Diagnose inverse damping times and mixing length from surface stress,
    momentum-level TKE, shear, and stability profiles (method 2). Return the
    separate inverse-time contributions [1/s], bounded time scales [s], and
    thermodynamic-level lengths [m]; update statistics and error information.

    References:
    Guo et al.(2021, JAMES)

    Returns:
        (err_info, invrs_tau_zt, invrs_tau_zm, invrs_tau_sfc,
          invrs_tau_no_N2_zm, invrs_tau_bkgnd, invrs_tau_shear,
          invrs_tau_N2_iso, invrs_tau_wp2_zm, invrs_tau_xp2_zm,
          invrs_tau_wp3_zm, invrs_tau_wp3_zt, invrs_tau_wpxp_zm, tau_max_zm,
          tau_max_zt, tau_zm, tau_zt, Lscale, Lscale_up, Lscale_down, stats)

    Vertical fields and returned profiles have JAX axes (level, column).
    The tunable parameter table has axes (parameter, column).

    Fortran declarations (diagnose_Lscale_from_tau in src/CLUBB_core/mixing_length.F90):

        !--------------------------------- Input Variables ---------------------------------
        integer, intent(in) :: &
          nzm, &
          nzt, &
          ngrdcol

        type (grid), intent(in) :: &
          gr

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          upwp_sfc,      &
          vpwp_sfc

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(in) :: &
          ice_supersat_frac

        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(in) :: &
          em,                           &
          ddzt_umvm_sqd,                &
          brunt_vaisala_freq_sqd_smth,  &     ! smoothed Buoyancy frequency squared, N^2     [s^-2]
          Ri_zm                               ! Richardson number

        real(kind = core_rknd), intent(in) :: &
          ufmin,         &
          tau_const

        real(kind = core_rknd), dimension(ngrdcol), intent(in) :: &
          sfc_elevation, &
          Lscale_max

        real( kind = core_rknd ), dimension(ngrdcol,nparams), intent(in) :: &
          clubb_params    ! Array of CLUBB's tunable parameters    [units vary]

        type(stats_type), intent(inout) :: &
          stats

        logical, intent(in) :: &
          l_e3sm_config,              &
          l_smooth_Heaviside_tau_wpxp   ! Use the smoothed Heaviside 'Peskin' function
                                        ! to compute invrs_tau_wpxp_zm

        !--------------------------- Input/Output Variables ---------------------------
        type(err_info_type), intent(inout) :: &
          err_info      ! err_info struct containing err_code and err_header

        !--------------------------------- Output Variables ---------------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(out) :: &
          invrs_tau_zm,                 &
          invrs_tau_sfc,                &
          invrs_tau_no_N2_zm,           &
          invrs_tau_bkgnd,              &
          invrs_tau_shear,              &
          invrs_tau_N2_iso,             &
          invrs_tau_wp2_zm,             &
          invrs_tau_xp2_zm,             &
          invrs_tau_wp3_zm,             &
          invrs_tau_wpxp_zm,            &
          tau_max_zm,                   &
          tau_zm

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(out) :: &
          invrs_tau_zt,                 &
          invrs_tau_wp3_zt,             &
          tau_max_zt,                   &
          tau_zt,                       &
          Lscale,                       &
          Lscale_up,                    &
          Lscale_down
    """
    l_smooth_min_max = False  # Fortran compile-time parameter; retain both branches.
    heaviside_smth_range = 1.0

    em_zt = zm2zt(nzm, nzt, ngrdcol, gr, em, em_min)

    # Error in grid column i -> set ith entry to clubb_fatal_error
    lowest_zm_below_ground = (
        gr.zm[gr.k_lb_zm]
        - sfc_elevation
        + clubb_params[iz_displace]
        < eps
    )
    err_info = err_info.set_fatal(mask=lowest_zm_below_ground)
    def print_below_ground(mask, info):
        """Print source error headers for columns whose lowest momentum level is below ground."""
        import numpy as np
        for i in np.flatnonzero(mask):
            print(info.column_error_header_host(int(i)), file=sys.stderr)
    jax.lax.cond(
        jnp.any(lowest_zm_below_ground),
        lambda _: jax.debug.callback(print_below_ground, lowest_zm_below_ground, err_info, ordered=True),
        lambda _: None, operand=None,
    )
    if clubb_at_least_debug_level(0):
        jax.lax.cond(
            err_info.any_fatal(),
            lambda _: jax.debug.callback(lambda: print(
                "Lowest zm grid level is below ground in CLUBB.",
                file=sys.stderr,
            ), ordered=True),
            lambda _: None, operand=None,
        )

    surface_stress = upwp_sfc**2 + vpwp_sfc**2
    # Guard the inactive fourth-root operand so zero stress has a finite
    # reverse derivative before applying the friction-velocity floor.
    tmp_calc_ngrdcol = jnp.where(surface_stress > zero,
        jnp.where(surface_stress > zero, surface_stress, one)**one_fourth, zero)

    if l_smooth_min_max:
        # tmp_calc_ngrdcol used here because openacc has an issue with
        #  a variable being both input and output of a function
        # JAX smooth_max shares one metadata signature across array ranks;
        # the source rank-one overload supplies ngrdcol in both size slots.
        ustar = smooth_max(
            ngrdcol, ngrdcol, tmp_calc_ngrdcol, ufmin, min_max_smth_mag,
        )
    else:
        ustar = jnp.maximum(tmp_calc_ngrdcol, ufmin)

    invrs_tau_bkgnd = (
        clubb_params[iC_invrs_tau_bkgnd] / tau_const
        + jnp.zeros((nzm, ngrdcol))
    )

    norm_ddzt_umvm = sqrt_clipped(ddzt_umvm_sqd)
    smooth_norm_ddzt_umvm = zm2zt2zm(nzm, nzt, ngrdcol, gr, norm_ddzt_umvm)

    invrs_tau_shear_smooth = (
        clubb_params[iC_invrs_tau_shear] * smooth_norm_ddzt_umvm
    )

    # Enforce that invrs_tau_shear is positive.
    invrs_tau_shear = smooth_max(
        nzm, ngrdcol, invrs_tau_shear_smooth,
        zero_threshold, min_max_smth_mag,
    )

    z_eff = (
        gr.zm
        - sfc_elevation
        + clubb_params[iz_displace]
    )
    # Fatal ground-level columns still pass through traced arithmetic; guard
    # the denominator shared by the surface and E3SM inverse-time terms.
    z_eff = jnp.where(jnp.abs(z_eff) < eps, eps, z_eff)
    invrs_tau_sfc = (
        clubb_params[iC_invrs_tau_sfc]
        * (ustar / vonk)
        / z_eff
    )
    # C_invrs_tau_sfc * ( wp2 / vonk /ustar ) / ( gr%zm(1,:) -sfc_elevation + z_displace )

    invrs_tau_no_N2_zm = invrs_tau_bkgnd + invrs_tau_sfc + invrs_tau_shear

    if l_smooth_min_max:
        brunt_vaisala_freq_clipped = smooth_max(
            nzm, ngrdcol, zero_threshold,
            brunt_vaisala_freq_sqd_smth,
            1.0e-4 * min_max_smth_mag,
        )
        brunt_freq_pos = jnp.sqrt(brunt_vaisala_freq_clipped)
    else:
        brunt_freq_pos = sqrt_clipped(jnp.maximum(zero_threshold, brunt_vaisala_freq_sqd_smth))

    ice_supersat_frac_zm = zt2zm(
        nzm, nzt, ngrdcol, gr, ice_supersat_frac, zero_threshold,
    )

    if l_smooth_min_max:
        tmp_calc = one - ice_supersat_frac_zm / 0.001
        tmp_calc_max = smooth_max(nzm, ngrdcol, zero_threshold, tmp_calc,
                                  min_max_smth_mag)
        tmp_calc_min_max = smooth_min(nzm, ngrdcol, one,
                                      tmp_calc_max, min_max_smth_mag)
        brunt_freq_out_cloud = brunt_freq_pos * tmp_calc_min_max
    else:
        brunt_freq_out_cloud = brunt_freq_pos * jnp.minimum(
            one,
            jnp.maximum(zero_threshold, one - ice_supersat_frac_zm / 0.001),
        )

    brunt_freq_out_cloud = jnp.where(
        gr.zm < clubb_params[ialtitude_threshold],
        zero,
        brunt_freq_out_cloud,
    )

    # Write both bv extra terms to invrs_taus to disk
    def accumulate_stats(stats):
        """Collect this diagnostic block only on sampled timesteps."""
        stats = stats.update("bv_freq_pos", brunt_freq_pos)
        stats = stats.update("bv_freq_out_cloud", brunt_freq_out_cloud)

        return stats

    stats = stats.sampled(accumulate_stats)

    # This time scale is used optionally for the return-to-isotropy term. It
    # omits invrs_tau_sfc based on the rationale that the isotropization
    # rate shouldn't be enhanced near the ground.
    invrs_tau_N2_iso = (
        invrs_tau_bkgnd
        + invrs_tau_shear
        + clubb_params[iC_invrs_tau_N2_wp2] * brunt_freq_pos
    )

    invrs_tau_wp2_zm = (
        invrs_tau_no_N2_zm
        + clubb_params[iC_invrs_tau_N2] * brunt_freq_pos
        + clubb_params[iC_invrs_tau_N2_wp2] * brunt_freq_out_cloud
    )

    invrs_tau_zm = (
        invrs_tau_no_N2_zm
        + clubb_params[iC_invrs_tau_N2] * brunt_freq_pos
    )

    if l_e3sm_config:
        invrs_tau_zm = one_half * invrs_tau_zm
        invrs_tau_xp2_zm = (
            invrs_tau_no_N2_zm
            + clubb_params[iC_invrs_tau_N2_xp2] * brunt_freq_pos
            + clubb_params[iC_invrs_tau_sfc]
            * two
            * sqrt_clipped(em)
            / z_eff
        )
        if l_smooth_min_max:
            brunt_vaisala_freq_clipped = smooth_max(
                nzm, ngrdcol, 1.0e-7,
                brunt_vaisala_freq_sqd_smth,
                1.0e-4 * min_max_smth_mag,
            )
            tmp_calc = sqrt_clipped(ddzt_umvm_sqd / brunt_vaisala_freq_clipped)
            tmp_calc_max = smooth_max(nzm, ngrdcol, tmp_calc,
                                      0.3, 0.3 * min_max_smth_mag)
            tmp_calc_min_max = smooth_min(nzm, ngrdcol, tmp_calc_max,
                                          one, min_max_smth_mag)
            invrs_tau_xp2_zm = tmp_calc_min_max * invrs_tau_xp2_zm
        else:
            invrs_tau_xp2_zm = (
                jnp.minimum(
                    jnp.maximum(
                        sqrt_clipped(
                            ddzt_umvm_sqd
                            / jnp.maximum(1.0e-7, brunt_vaisala_freq_sqd_smth)
                        ),
                        0.3,
                    ),
                    one,
                )
                * invrs_tau_xp2_zm
            )
        invrs_tau_wpxp_zm = (
            two * invrs_tau_zm
            + clubb_params[iC_invrs_tau_N2_wpxp]
            * brunt_freq_out_cloud
        )
    else:
        # l_e3sm_config = false
        invrs_tau_xp2_zm = (
            invrs_tau_no_N2_zm
            + clubb_params[iC_invrs_tau_N2] * brunt_freq_pos
            + clubb_params[iC_invrs_tau_N2_xp2] * brunt_freq_out_cloud
        )
        ice_supersat_frac_zm = zt2zm(
            nzm, nzt, ngrdcol, gr, ice_supersat_frac, zero_threshold,
        )
        invrs_tau_wpxp_zm = (
            invrs_tau_no_N2_zm
            + clubb_params[iC_invrs_tau_N2] * brunt_freq_pos
            + clubb_params[iC_invrs_tau_N2_wpxp]
            * brunt_freq_out_cloud
        )

    if l_smooth_Heaviside_tau_wpxp:
        bvf_thresh = (
            brunt_vaisala_freq_sqd_smth
            / clubb_params[iC_invrs_tau_wpxp_N2_thresh]
            - one
        )
        H_invrs_tau_wpxp_N2 = smooth_heaviside_peskin(
            nzm, ngrdcol, bvf_thresh,
            heaviside_smth_range,
        )
    else:
        # l_smooth_Heaviside_tau_wpxp = .false.
        H_invrs_tau_wpxp_N2 = jnp.where(
            brunt_vaisala_freq_sqd_smth
            > clubb_params[iC_invrs_tau_wpxp_N2_thresh],
            one,
            zero,
        )

    if l_smooth_min_max:
        tmp_calc = clubb_params[iC_invrs_tau_wpxp_Ri] \
            * Ri_zm**clubb_params[iwpxp_Ri_exp]
        Ri_zm_smooth = smooth_min(nzm, ngrdcol, tmp_calc,
                                 12.0, 12.0 * min_max_smth_mag)
        invrs_tau_wpxp_zm = jnp.where(
            gr.zm > clubb_params[ialtitude_threshold],
            invrs_tau_wpxp_zm * (one + H_invrs_tau_wpxp_N2 * Ri_zm_smooth), invrs_tau_wpxp_zm)
    else:
        # Choose a zero boundary derivative for a clipped nonpositive Ri.
        # Guard the base before the power, including differentiation of its exponent.
        Ri_positive = Ri_zm > zero
        Ri_power = jnp.where(Ri_positive,
            jnp.where(Ri_positive, Ri_zm, one)**clubb_params[iwpxp_Ri_exp],
            jnp.where(clubb_params[iwpxp_Ri_exp] == zero, one, zero))
        invrs_tau_wpxp_zm = jnp.where(
            gr.zm > clubb_params[ialtitude_threshold],
            invrs_tau_wpxp_zm
            * (
                one
                + H_invrs_tau_wpxp_N2
                * jnp.minimum(
                    clubb_params[iC_invrs_tau_wpxp_Ri]
                    * Ri_power,
                    12.0,
                )
            ),
            invrs_tau_wpxp_zm,
        )

    invrs_tau_wp3_zm = (
        invrs_tau_wp2_zm
        + clubb_params[iC_invrs_tau_N2_clear_wp3]
        * brunt_freq_out_cloud
    )

    # Calculate the maximum allowable value of time-scale tau,
    # which depends of the value of Lscale_max.
    if l_smooth_min_max:
        em_clipped = smooth_max(nzm, ngrdcol, em, em_min, min_max_smth_mag)
        tau_max_zt = Lscale_max / jnp.sqrt(em_zt)
        tau_max_zm = Lscale_max / jnp.sqrt(em_clipped)
    else:
        tau_max_zt = Lscale_max / jnp.sqrt(em_zt)
        tau_max_zm = Lscale_max / jnp.sqrt(jnp.maximum(em, em_min))

    if l_smooth_min_max:
        tau_zm_unclipped = one / invrs_tau_zm
        tau_zm = smooth_min(nzm, ngrdcol, tau_zm_unclipped,
                           tau_max_zm, 1.0e3 * min_max_smth_mag)
        tau_zt_unclipped = zm2zt(nzm, nzt, ngrdcol, gr, tau_zm)
        tau_zt = smooth_min(nzt, ngrdcol, tau_zt_unclipped,
                           tau_max_zt, 1.0e3 * min_max_smth_mag)
    else:
        tau_zm = jnp.minimum(one / invrs_tau_zm, tau_max_zm)
        tau_zt = zm2zt(nzm, nzt, ngrdcol, gr, tau_zm)
        tau_zt = jnp.minimum(tau_zt, tau_max_zt)

    invrs_tau_zt = zm2zt(nzm, nzt, ngrdcol, gr, invrs_tau_zm)
    invrs_tau_wp3_zt = zm2zt(nzm, nzt, ngrdcol, gr, invrs_tau_wp3_zm)

    Lscale = tau_zt * jnp.sqrt(em_zt)

    # Lscale_up and Lscale_down aren't calculated with this option. They are
    # set to 0 for stats output.
    Lscale_up = jnp.zeros((nzt, ngrdcol))
    Lscale_down = jnp.zeros((nzt, ngrdcol))

    return (
        err_info,
        invrs_tau_zt,
        invrs_tau_zm,
        invrs_tau_sfc,
        invrs_tau_no_N2_zm,
        invrs_tau_bkgnd,
        invrs_tau_shear,
        invrs_tau_N2_iso,
        invrs_tau_wp2_zm,
        invrs_tau_xp2_zm,
        invrs_tau_wp3_zm,
        invrs_tau_wp3_zt,
        invrs_tau_wpxp_zm,
        tau_max_zm,
        tau_max_zt,
        tau_zm,
        tau_zt,
        Lscale,
        Lscale_up,
        Lscale_down,
        stats,
    )


#===============================================================================

def compute_coherent_mixing_length(
    nzm, nzt, ngrdcol, gr, thvm, thlm,
    rtm, pdf_params, em, Lscale_max, p_in_Pa,
    exner, thv_ds, Lscale_mu_entrain,
    Lscale_tke_multiplier,
    Lscale_pdf_launch_frac,
    Lscale_up_weight, lmin,
    l_implemented,
    err_info,
):
    """Diagnose mixing length by weighting entraining moist-parcel travel with
    the fraction of assumed launch energies able to cross each energy barrier.
    Read thermodynamic-level environmental and PDF properties, momentum-level
    TKE, positive entrainment rates [1/m], and per-column launch/mixing weights.
    Return combined, upward, and downward lengths on thermodynamic levels [m];
    err_info is passed through unchanged.

    Analytic layer updates advance each trajectory in path order. With launch
    energy scale E and running adverse-work barrier H [m^2/s^2], endpoint
    coherence is (E/(E+H))^2. Integrate this weight assuming H is linear across
    the layer, include the first layer at mean coherence <= 0.01, then stop.
    A source constant selects local, maximum-endpoint, or arrival-weighted
    directional lengths before floors, geometric mixing, and the final cap.
    Parcel saturation always uses the local Flatau polynomial.

    References:
    doc/coherence_mixing_length.md: survival law and aggregation equations.
    Golaz et al. (2002), J. Atmos. Sci., 59, 3540--3551: parcel background.

    JAX adaptation:
      Fixed-length scans and masks include the first layer at mean coherence
      <= 0.01, then freeze that launch, even within a partially active block.
      Each carry holds parcel thl/rt, previous buoyancy/work/barrier, live masks,
      raw travel distances, crossing/arrival sums, and a group-activity flag.
      CPU batches of at least five columns use groups of eight launch levels.
      Other batches evaluate the first offset across all launches. If the
      surviving launches fit within 16 adjacent levels, subsequent offsets
      use that interval. Wider spans retain the full set of launch levels.
      The COHERENT_* module constants set the group and offset widths.

      Grouped scans skip inactive layers and blocks. The full-grid path checks
      activity at offset-block boundaries. The forward working state grows
      linearly with columns and levels. Reverse differentiation recomputes
      checkpointed blocks. CPU aggregation follows the source recurrence.
      GPU prefix sums and launch grouping change floating-point addition order.

    Vertical fields and returned profiles have JAX axes (level, column).

    Fortran declarations (compute_coherent_mixing_length in src/CLUBB_core/mixing_length.F90):

        !--------------------------- Input Variables ---------------------------
        integer, intent(in) :: &
          nzm,     & ! Number of momentum levels
          nzt,     & ! Number of thermodynamic levels
          ngrdcol    ! Number of grid columns

        type(grid), intent(in) :: &
          gr   ! Grid structure

        type(pdf_parameter), intent(in) :: &
          pdf_params   ! PDF parameters used for directional launch properties

        logical, intent(in) :: &
          l_implemented   ! True when CLUBB is run within a host model

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(in) :: &
          thvm,     & ! Environmental virtual potential temperature [K]
          thlm,     & ! Environmental liquid-water potential temperature [K]
          rtm,      & ! Environmental total-water mixing ratio [kg/kg]
          p_in_Pa,  & ! Pressure [Pa]
          exner,    & ! Exner function [-]
          thv_ds      ! Reference-state virtual potential temperature [K]

        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(in) :: &
          em   ! Turbulent kinetic energy on momentum levels [m^2/s^2]

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          Lscale_max,  & ! Maximum allowable mixing length [m]
          Lscale_mu_entrain,                    & ! Fractional entrainment rate [1/m]
          Lscale_tke_multiplier, & ! Mean launch energy divided by TKE [-]
          Lscale_pdf_launch_frac,    & ! PDF departure retained in launch properties [-]
          Lscale_up_weight           ! Upward weight in directional geometric mixing [-]

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          lmin ! Surface minimum mixing length [m]

        !----------------------- Input/Output Variables ------------------------
        type(err_info_type), intent(inout) :: &
          err_info   ! Error information

        !--------------------------- Output Variables --------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(out) :: &
          Lscale,      & ! Turbulent mixing length [m]
          Lscale_up,   & ! Upward component of turbulent mixing length [m]
          Lscale_down    ! Downward component of turbulent mixing length [m]
    """
    no_overwrite = 0                 # Retain each locally launched reach
    legacy_max_overwrite = 1         # Extend the most distant parcel endpoint
    coherence_average_overwrite = 2  # Average remaining reach by arrival coherence
    overwrite_mode = coherence_average_overwrite  # Selected overwrite method
    zlmin = 0.1                      # Directional floor after aggregation [m]
    surface_layer_depth = 500.0      # Depth of surface floor [m]
    invs_sfclyr_depth = one / surface_layer_depth  # Inverse surface-floor depth [1/m]

    # Interpolate launch TKE to thermodynamic levels.
    coherence_energy = zm2zt(nzm, nzt, ngrdcol, gr, em)
    liquid_coef = ep * Lv**2 / (Rd * Cp)

    # Index adaptation: operate in physical bottom-to-top order on either grid.
    step = gr.grid_dir_indx
    coherence_energy = coherence_energy[::step]
    thvm = thvm[::step]
    thlm = thlm[::step]
    rtm = rtm[::step]
    p_in_Pa = p_in_Pa[::step]
    exner = exner[::step]
    thv_ds = thv_ds[::step]
    zt = gr.zt[::step]

    # Precompute the inverse-square energy scale and buoyancy coefficients.
    # The inverse-square launch distribution has mean energy equal to this scale.
    coherence_energy = jnp.maximum(coherence_energy, zero) * Lscale_tke_multiplier
    # These coefficients reconstruct parcel thv and scale its buoyancy.
    grav_coef = grav / thvm
    vapor_coef = ep1 * thv_ds
    latent_coef = Lv / (exner * Cp) - ep2 * thv_ds
    # Zero-energy launches do not enter the path integral. Safe operands prevent
    # their inactive 0/0 derivative from poisoning the other launch gradients.
    energy_safe = jnp.where(coherence_energy > zero, coherence_energy, one)
    k = jnp.arange(nzt)[:, None]

    cpu_backend = jax.default_backend() == "cpu"
    launch_group_size = COHERENT_CPU_LAUNCH_GROUP_SIZE if cpu_backend else COHERENT_GPU_LAUNCH_GROUP_SIZE
    group_min_columns = COHERENT_CPU_GROUP_MIN_COLUMNS if cpu_backend else COHERENT_GPU_GROUP_MIN_COLUMNS
    use_launch_groups = launch_group_size > 0 and ngrdcol >= group_min_columns
    launch_block = launch_group_size or nzt
    groups = (nzt + launch_block - 1) // launch_block
    padding = groups * launch_block - nzt
    offset_block_size = COHERENT_CPU_OFFSET_BLOCK_SIZE if cpu_backend else COHERENT_GPU_OFFSET_BLOCK_SIZE

    # JAX layout adapter: zero padding disables incomplete launch groups.
    def pack_launches(a):
        """Pad column/launch data and return it as (group, launch-within-group, column)."""
        return jnp.pad(a, ((0, padding), (0, 0))).reshape(
            groups, launch_block, a.shape[-1])

    # The coherence-average mode needs directional crossing sums. At each target,
    # its own local launch contributes unit arrival coherence, even at zero TKE.
    # JAX keeps these fixed-shape carries in all three compile-time modes.
    crossed_length_up = jnp.zeros((nzt, ngrdcol))
    crossed_length_down = jnp.zeros((nzt, ngrdcol))
    arrival_coherence_up = jnp.ones((nzt, ngrdcol))
    arrival_coherence_down = jnp.ones((nzt, ngrdcol))

    # -------------------- Upward calculation ---------------------

    # Precompute the upward entrainment update for every layer.
    layer_depth = jnp.abs(zt[1:] - zt[:-1])
    # Integrate entrainment analytically through a layer-linear environment.
    retention = jnp.exp(-Lscale_mu_entrain * layer_depth)
    response = (one - retention) / (Lscale_mu_entrain * layer_depth)
    layer_retention = retention
    thl_entrainment = thlm[1:] - retention * thlm[:-1] \
        - response * (thlm[1:] - thlm[:-1])
    rt_entrainment = rtm[1:] - retention * rtm[:-1] \
        - response * (rtm[1:] - rtm[:-1])

    # Diagnose every upward launch state and buoyancy in parallel.
    # Blend toward PDF component 1 to define the upward launch state.
    thl_launch = thlm + Lscale_pdf_launch_frac * (pdf_params.thl_1[::step] - thlm)
    rt_launch = rtm + Lscale_pdf_launch_frac * (pdf_params.rt_1[::step] - rtm)
    # Saturation-adjust the launch state before diagnosing its buoyancy.
    liquid_temperature = thl_launch * exner
    saturation_rt = sat_mixrat_liq_flatau(p_in_Pa, liquid_temperature)
    liquid_temperature = liquid_temperature**2
    rc_parcel = jnp.maximum((rt_launch - saturation_rt) * liquid_temperature \
        / (liquid_temperature + liquid_coef * saturation_rt), zero_threshold)
    launch_buoyancy = grav_coef * (thl_launch + vapor_coef * rt_launch + latent_coef * rc_parcel) - grav

    # With zero launch TKE, skip the path integral and apply the floor afterward.
    # Initialize the parcel state and path-integral trackers at launch.
    initial = (thl_launch, rt_launch, launch_buoyancy,
               jnp.zeros((nzt, ngrdcol)), jnp.zeros((nzt, ngrdcol)),
               coherence_energy > zero, jnp.zeros((nzt, ngrdcol)))

    # All launches advance by the same offset. A complete launch group reads
    # contiguous environmental levels, with the inactive end clamped to an
    # interior level as in the indexed parcel loop.
    full_launch_block = not use_launch_groups and nzt > 2
    up_environment = (
        thl_entrainment, rt_entrainment, layer_retention, exner[1:],
        p_in_Pa[1:], grav_coef[1:], vapor_coef[1:], latent_coef[1:],
        layer_depth,
    )
    if full_launch_block:
        up_environment = tuple(
            jnp.pad(field[:-1], ((0, nzt), (0, 0)), mode="edge") for field in up_environment
        )

    def at_layer(fields, first, indices):
        """Select the environmental layer reached by each column and parcel launch."""
        if full_launch_block:
            return tuple(jax.lax.dynamic_slice_in_dim(
                field, first, indices.shape[0], axis=0,
            ) for field in fields)
        return tuple(jnp.take_along_axis(field, indices, axis=0) for field in fields)

    def continue_launches(group, k, state, energy, l_reached):
        """Continue the parcel sweep over the levels that reached the second layer.

        A narrow interval can include inactive launches. The parcel mask still
        determines every contribution. A wider interval uses all launch levels.
        """
        active = jnp.any(l_reached & state[5], axis=1)
        first = jnp.min(jnp.where(active, k[:, 0], nzt))
        last = jnp.max(jnp.where(active, k[:, 0], -1))
        width = COHERENT_TAIL_LAUNCH_WIDTH

        def narrow(_):
            start = jnp.minimum(first, nzt - width)

            def at_launch(x):
                return jax.lax.dynamic_slice_in_dim(x, start, width, axis=0)

            accumulated, lengths = group(
                state[7:9], jax.tree.map(at_launch, (k, state[:7], energy)), first_offset=2,
            )
            return accumulated, jax.lax.dynamic_update_slice_in_dim(state[6], lengths, start, axis=0)

        def wide(_):
            return group(state[7:9], (k, state[:7], energy), first_offset=2)

        def continue_sweep(_):
            return jax.lax.cond(last - first < width, narrow, wide, operand=None)

        return jax.lax.cond(last >= 0, continue_sweep, lambda _: (state[7:9], state[6]), operand=None)

    def advance_offsets(layer, initial, first_offset, stop, in_bounds):
        """Advance parcels in order until no launch can reach another layer."""
        advance_layer = jax.checkpoint(layer, prevent_cse=False)

        def has_active(state, offset):
            """Check both the coherence cutoff and the direction's grid boundary."""
            return state[9] if use_launch_groups else jnp.any(state[5] & in_bounds(offset))

        def offset_block(state, first):
            """Skip blocks after the last active parcel stops."""
            def advance(s):
                """Advance one block, still testing each parcel at every layer."""
                return jax.lax.scan(
                    advance_layer, s, first + jnp.arange(offset_block_size), unroll=VERTICAL_UNROLL,
                )[0]

            return jax.lax.cond(has_active(state, first), advance, lambda s: s, state), None

        # A launch-group checkpoint already bounds its layer tape. Without
        # grouping, checkpoint blocks as well to retain only block boundaries.
        scan_block = offset_block if use_launch_groups else jax.checkpoint(offset_block, prevent_cse=False)

        def finish(state):
            """Scan the remaining offsets in blocks."""
            return jax.lax.scan(
                scan_block, state, jnp.arange(next_offset, stop, offset_block_size), unroll=VERTICAL_UNROLL,
            )[0]

        # After continue_launches selects a launch interval, most parcels
        # stop within a few layers. Avoid entering the long scan in that case.
        if first_offset == 2:
            next_offset = first_offset + 4  # known magic number
            state, _ = jax.lax.scan(
                advance_layer, initial, jnp.arange(first_offset, next_offset), unroll=VERTICAL_UNROLL,
            )
            return jax.lax.cond(has_active(state, next_offset), finish, lambda s: s, state)

        next_offset = first_offset
        return finish(initial)

    def upward_launch_group(accumulated, launch, first_offset=1):
        """Track an upward launch batch and add its target contributions.

        Return updated (crossing-length, arrival-weight) sums and raw launch lengths
        [m]; accumulated target arrays include contributions from earlier groups.
        """
        k, initial, energy_safe = launch
        if use_launch_groups:
            energy_safe = jnp.where(energy_safe > zero, energy_safe, one)
        initial = (*initial, *accumulated, jnp.any(initial[5] & (k < nzt - 2)))

        def upward_layer(state, offset):
            """Advance the coherent carry at one upward level offset; return carry and
            no scan output.
            """
            thl_parcel, rt_parcel, prev_buoyancy, prev_work, prev_barrier, alive, Lscale_tmp = state[:7]
            target = k + offset
            j = jnp.broadcast_to(jnp.minimum(target, nzt - 2), alive.shape)
            # The upper boundary is outside the active mixing-length domain.
            active = alive & (target < nzt - 1)

            def advance(_):
                """Return masked parcel, work, barrier, distance, and upward target-sum updates."""
                (thl_env, rt_env, retention_j, exner_j, pressure_j,
                 grav_j, vapor_j, latent_j, depth_j) = at_layer(up_environment, k[0, 0] + offset - 1, j - 1)
                # Entrain layer-mean air into the parcel as it rises.
                thl_next = thl_env + retention_j * thl_parcel
                rt_next = rt_env + retention_j * rt_parcel
                # Diagnose cloud liquid water for the parcel buoyancy calculation.
                liquid_temperature = thl_next * exner_j
                saturation_rt = sat_mixrat_liq_flatau(pressure_j, liquid_temperature)
                liquid_temperature = liquid_temperature**2
                rc_parcel = (rt_next - saturation_rt) * liquid_temperature \
                    / (liquid_temperature + liquid_coef * saturation_rt)
                rc_parcel = jnp.maximum(rc_parcel, zero_threshold)
                # Diagnose upward-oriented buoyancy: B = g*(thv_parcel/thvm - 1).
                oriented_buoyancy = grav_j \
                    * (thl_next + vapor_j * rt_next
                       + latent_j * rc_parcel) - grav
                # Integrate buoyancy over the layer to update cumulative parcel work.
                work = prev_work + one_half * (prev_buoyancy + oriented_buoyancy) \
                    * depth_j
                # The barrier is the greatest energy deficit encountered along the path.
                max_barrier = jnp.maximum(prev_barrier, -work)
                # Integrate survival exactly for a barrier linear between these endpoints.
                layer_coherence = energy_safe**2 / ((energy_safe + prev_barrier) * (energy_safe + max_barrier))
                layer_length = jnp.where(active, layer_coherence * depth_j, zero)
                endpoint_coherence = energy_safe**2 / (energy_safe + max_barrier)**2
                # Each launch reaches a distinct target at this offset. For a
                # full set of launches, shifting the masked contributions places
                # them at their target levels. Values wrapping past the top are zero.
                arrival_at_target = jnp.where(active, endpoint_coherence, zero)
                if use_launch_groups or k.shape[0] != nzt:
                    i = jnp.arange(ngrdcol)
                    crossed = state[7].at[target, i].add(layer_length, mode="drop")
                    arrival = state[8].at[target, i].add(arrival_at_target, mode="drop")
                else:
                    crossed = state[7] + jnp.roll(layer_length, offset, axis=0)
                    arrival = state[8] + jnp.roll(arrival_at_target, offset, axis=0)
                # Accumulate coherence-weighted distance. Coherence is one without a
                # barrier and cannot increase because the running barrier cannot decrease.
                # Include this layer, then neglect the remaining low-coherence tail.
                has_active_next_layer = (jnp.any(active & (layer_coherence > 0.01)
                                                    & (k + offset + 1 < nzt - 1))
                                         if use_launch_groups else state[9])
                return (
                    jnp.where(active, thl_next, thl_parcel),
                    jnp.where(active, rt_next, rt_parcel),
                    jnp.where(active, oriented_buoyancy, prev_buoyancy),
                    jnp.where(active, work, prev_work),
                    jnp.where(active, max_barrier, prev_barrier),
                    alive & ~(active & (layer_coherence <= 0.01)), Lscale_tmp + layer_length,
                    crossed, arrival,
                    has_active_next_layer,
                ), None

            if use_launch_groups:
                return jax.lax.cond(state[9], advance, lambda _: (state, None), operand=None)
            return advance(None)

        if (not use_launch_groups and first_offset == 1
                and 0 < COHERENT_TAIL_LAUNCH_WIDTH < nzt):
            first, _ = upward_layer(initial, 1)
            return continue_launches(upward_launch_group, k, first, energy_safe, k + 2 < nzt - 1)

        final = advance_offsets(
            upward_layer, initial, first_offset, nzt - 1, lambda offset: k + offset < nzt - 1,
        )
        return final[7:9], final[6]

    if use_launch_groups:
        grouped = jax.tree.map(pack_launches, (k, initial, energy_safe))
        (crossed_length_up, arrival_coherence_up), raw_lengths = jax.lax.scan(
            jax.checkpoint(upward_launch_group, prevent_cse=False),
            (crossed_length_up, arrival_coherence_up), grouped, unroll=VERTICAL_UNROLL)
        Lscale_up = raw_lengths.reshape(-1, ngrdcol)[:nzt]
    else:
        (crossed_length_up, arrival_coherence_up), Lscale_up = upward_launch_group(
            (crossed_length_up, arrival_coherence_up), (k, initial, energy_safe))

    # ------------------- Downward calculation --------------------

    # Reuse the same scratch arrays for the downward layer updates.
    thl_entrainment = thlm[:-1] - retention * thlm[1:] \
        - response * (thlm[:-1] - thlm[1:])
    rt_entrainment = rtm[:-1] - retention * rtm[1:] \
        - response * (rtm[:-1] - rtm[1:])
    # Diagnose every downward launch state and buoyancy in parallel.
    # Blend toward PDF component 2 to define the downward launch state.
    thl_launch = thlm + Lscale_pdf_launch_frac * (pdf_params.thl_2[::step] - thlm)
    rt_launch = rtm + Lscale_pdf_launch_frac * (pdf_params.rt_2[::step] - rtm)
    # Saturation-adjust the launch state before diagnosing its buoyancy.
    liquid_temperature = thl_launch * exner
    saturation_rt = sat_mixrat_liq_flatau(p_in_Pa, liquid_temperature)
    liquid_temperature = liquid_temperature**2
    rc_parcel = jnp.maximum((rt_launch - saturation_rt) * liquid_temperature \
        / (liquid_temperature + liquid_coef * saturation_rt), zero_threshold)
    launch_buoyancy = grav - grav_coef * (thl_launch + vapor_coef * rt_launch + latent_coef * rc_parcel)

    # With zero launch TKE, skip the path integral and apply the floor afterward.
    # Initialize the parcel state and path-integral trackers at launch.
    initial = (thl_launch, rt_launch, launch_buoyancy,
               jnp.zeros((nzt, ngrdcol)), jnp.zeros((nzt, ngrdcol)),
               coherence_energy > zero, jnp.zeros((nzt, ngrdcol)))

    down_environment = (
        thl_entrainment, rt_entrainment, layer_retention, exner[:-1],
        p_in_Pa[:-1], grav_coef[:-1], vapor_coef[:-1], latent_coef[:-1],
        layer_depth,
    )
    if full_launch_block:
        down_environment = tuple(
            jnp.pad(field, ((nzt, 0), (0, 0)), mode="edge") for field in down_environment
        )

    def downward_launch_group(accumulated, launch, first_offset=1):
        """Track a downward launch batch and add its target contributions.

        Return updated (crossing-length, arrival-weight) sums and raw launch lengths
        [m]; the top-boundary launch is excluded from the target sums.
        """
        k, initial, energy_safe = launch
        if use_launch_groups:
            energy_safe = jnp.where(energy_safe > zero, energy_safe, one)
        initial = (*initial, *accumulated, jnp.any(initial[5] & (k > 0)))

        def downward_layer(state, offset):
            """Advance the coherent carry at one downward level offset; return carry and
            no scan output.
            """
            thl_parcel, rt_parcel, prev_buoyancy, prev_work, prev_barrier, alive, Lscale_tmp = state[:7]
            target = k - offset
            j = jnp.broadcast_to(jnp.maximum(target, 0), alive.shape)
            active = alive & (target >= 0)

            def advance(_):
                """Return masked parcel, work, barrier, distance, and downward
                target-sum updates.
                """
                (thl_env, rt_env, retention_j, exner_j, pressure_j,
                 grav_j, vapor_j, latent_j, depth_j) = at_layer(
                    down_environment, jnp.maximum(nzt + k[0, 0] - offset, 0), j,
                )
                # Entrain layer-mean air into the parcel as it descends.
                thl_next = thl_env + retention_j * thl_parcel
                rt_next = rt_env + retention_j * rt_parcel
                # Diagnose cloud liquid water for the parcel buoyancy calculation.
                liquid_temperature = thl_next * exner_j
                saturation_rt = sat_mixrat_liq_flatau(pressure_j, liquid_temperature)
                liquid_temperature = liquid_temperature**2
                rc_parcel = jnp.maximum((rt_next - saturation_rt) * liquid_temperature \
                    / (liquid_temperature + liquid_coef * saturation_rt), zero_threshold)
                # Reverse the physical buoyancy sign to orient it along downward travel.
                oriented_buoyancy = grav - grav_j \
                    * (thl_next + vapor_j * rt_next
                       + latent_j * rc_parcel)
                # Integrate oriented buoyancy to update cumulative parcel work.
                work = prev_work + one_half * (prev_buoyancy + oriented_buoyancy) \
                    * depth_j
                # The barrier is the greatest energy deficit encountered along the path.
                max_barrier = jnp.maximum(prev_barrier, -work)
                # Integrate survival for a barrier linear between the layer endpoints.
                layer_coherence = energy_safe**2 / ((energy_safe + prev_barrier) * (energy_safe + max_barrier))
                layer_length = jnp.where(active, layer_coherence * depth_j, zero)
                endpoint_coherence = energy_safe**2 / (energy_safe + max_barrier)**2
                # The inactive top-boundary launch is excluded from downward crossing sums.
                ensemble = active & (k != nzt - 1)
                length_at_target = jnp.where(ensemble, layer_length, zero)
                arrival_at_target = jnp.where(ensemble, endpoint_coherence, zero)
                if use_launch_groups or k.shape[0] != nzt:
                    i = jnp.arange(ngrdcol)
                    scatter_target = jnp.where(target >= 0, target, nzt)
                    crossed = state[7].at[scatter_target, i].add(length_at_target, mode="drop")
                    arrival = state[8].at[scatter_target, i].add(arrival_at_target, mode="drop")
                else:
                    # Values wrapping past the bottom are zero.
                    crossed = state[7] + jnp.roll(length_at_target, -offset, axis=0)
                    arrival = state[8] + jnp.roll(arrival_at_target, -offset, axis=0)
                # Include this layer, then neglect the remaining low-coherence tail.
                has_active_next_layer = (jnp.any(active & (layer_coherence > 0.01)
                                                    & (k - offset - 1 >= 0))
                                         if use_launch_groups else state[9])
                return (
                    jnp.where(active, thl_next, thl_parcel),
                    jnp.where(active, rt_next, rt_parcel),
                    jnp.where(active, oriented_buoyancy, prev_buoyancy),
                    jnp.where(active, work, prev_work),
                    jnp.where(active, max_barrier, prev_barrier),
                    alive & ~(active & (layer_coherence <= 0.01)), Lscale_tmp + layer_length,
                    crossed, arrival,
                    has_active_next_layer,
                ), None

            if use_launch_groups:
                return jax.lax.cond(state[9], advance, lambda _: (state, None), operand=None)
            return advance(None)

        if (not use_launch_groups and first_offset == 1
                and 0 < COHERENT_TAIL_LAUNCH_WIDTH < nzt):
            first, _ = downward_layer(initial, 1)
            return continue_launches(downward_launch_group, k, first, energy_safe, k - 2 >= 0)

        final = advance_offsets(
            downward_layer, initial, first_offset, nzt, lambda offset: k - offset >= 0,
        )
        return final[7:9], final[6]

    if use_launch_groups:
        grouped = jax.tree.map(pack_launches, (k, initial, energy_safe))
        (crossed_length_down, arrival_coherence_down), raw_lengths = jax.lax.scan(
            jax.checkpoint(downward_launch_group, prevent_cse=False),
            (crossed_length_down, arrival_coherence_down), grouped, unroll=VERTICAL_UNROLL)
        Lscale_down = raw_lengths.reshape(-1, ngrdcol)[:nzt]
    else:
        (crossed_length_down, arrival_coherence_down), Lscale_down = downward_launch_group(
            (crossed_length_down, arrival_coherence_down), (k, initial, energy_safe))

    # -------------------- Aggregation ---------------------

    # Apply the selected overwrite to paired bottom-up and top-down levels.
    if overwrite_mode == legacy_max_overwrite:
        maximum_endpoint = zt[:1] + jnp.maximum(zlmin, Lscale_up[:1])
        minimum_endpoint = zt[-1] - jnp.maximum(zlmin, Lscale_down[-1])

        def overwrite(state, step):
            """Extend directional endpoints at paired target levels; return carry and no output."""
            maximum_endpoint, minimum_endpoint, up, down = state
            up_k, down_k = step, nzt - 2 - step
            up_value = jnp.maximum(zlmin, up[up_k])
            down_value = jnp.maximum(zlmin, down[down_k])
            # Match the legacy active bounds at the surface and upper boundary.
            up_value = jnp.where((step > 0) & (step < nzt - 2),
                                jnp.maximum(up_value, maximum_endpoint - zt[up_k]), up_value)
            maximum_endpoint = jnp.where((step > 0) & (step < nzt - 2),
                                        jnp.maximum(maximum_endpoint, zt[up_k] + up_value), maximum_endpoint)
            down_value = jnp.where(step < nzt - 2,
                                  jnp.maximum(down_value, zt[down_k] - minimum_endpoint), down_value)
            minimum_endpoint = jnp.where(step < nzt - 2,
                                        jnp.minimum(minimum_endpoint, zt[down_k] - down_value), minimum_endpoint)
            return (maximum_endpoint, minimum_endpoint,
                    up.at[up_k].set(up_value), down.at[down_k].set(down_value)), None

        final, _ = jax.lax.scan(overwrite, (maximum_endpoint[0], minimum_endpoint, Lscale_up, Lscale_down),
                                jnp.arange(nzt - 1), unroll=VERTICAL_UNROLL)
        Lscale_up, Lscale_down = final[-2:]
    elif overwrite_mode == coherence_average_overwrite:
        if cpu_backend:
            # The source recurrence subtracts each crossed layer and adds the new
            # launch's raw reach. Keep its addition order rather than a tree cumsum.
            def aggregate(state, step):
                """Pool remaining reach at paired upward/downward targets.

                Return the next remaining-length sums and the two arrival-weighted,
                numerically floored lengths [m], preserving source recurrence order.
                """
                remaining_length_up, remaining_length_down = state
                up_k, down_k = step, nzt - 2 - step
                remaining_length_up = jnp.where(step > 0,
                    remaining_length_up - crossed_length_up[up_k] + Lscale_up[up_k], remaining_length_up)
                remaining_length_down = jnp.where(step > 0,
                    remaining_length_down - crossed_length_down[down_k] + Lscale_down[down_k], remaining_length_down)
                up = jnp.maximum(zlmin, remaining_length_up / arrival_coherence_up[up_k])
                down = jnp.maximum(zlmin, remaining_length_down / arrival_coherence_down[down_k])
                return (remaining_length_up, remaining_length_down), (up, down)

            _, (up, down) = jax.lax.scan(
                aggregate, (Lscale_up[0], Lscale_down[-2]),
                jnp.arange(nzt - 1), unroll=VERTICAL_UNROLL,
            )
            Lscale_up = Lscale_up.at[:-1].set(up)
            Lscale_down = Lscale_down.at[:-1].set(down[::-1])
        else:
            # The same recurrence is a prefix sum. Parallel device reductions
            # avoid a serial kernel chain; only floating-point sum order changes.
            up_increments = Lscale_up[:-1] - crossed_length_up[:-1]
            up_increments = up_increments.at[0].set(Lscale_up[0])
            down_increments = (Lscale_down[:-1] - crossed_length_down[:-1])[::-1]
            down_increments = down_increments.at[0].set(Lscale_down[-2])
            remaining_up = jnp.cumsum(up_increments, axis=0)
            remaining_down = jnp.cumsum(down_increments, axis=0)[::-1]
            Lscale_up = Lscale_up.at[:-1].set(jnp.maximum(zlmin, remaining_up / arrival_coherence_up[:-1]))
            Lscale_down = Lscale_down.at[:-1].set(jnp.maximum(zlmin, remaining_down / arrival_coherence_down[:-1]))
    elif overwrite_mode == no_overwrite:
        Lscale_up = jnp.maximum(zlmin, Lscale_up)
        Lscale_down = jnp.maximum(zlmin, Lscale_down)

    # Apply surface constraints and combine the two directional lengths.
    # The minimum length decays linearly over the lowest 500 m.
    if l_implemented:
        surface_floor = (surface_layer_depth - (zt[:-1] - gr.zm[gr.k_lb_zm])) * lmin * invs_sfclyr_depth
    else:
        surface_floor = (surface_layer_depth - zt[:-1]) * lmin * invs_sfclyr_depth
    # Apply the same surface floor before combining the directional lengths.
    Lscale_up = Lscale_up.at[:-1].set(jnp.maximum(surface_floor, Lscale_up[:-1]))
    Lscale_down = Lscale_down.at[:-1].set(jnp.maximum(surface_floor, Lscale_down[:-1]))
    # Weighted geometric mean between Lscale_up and Lscale_down.
    # Floors make the bases strictly positive, including weights zero and one.
    Lscale = Lscale_up[:-1]**Lscale_up_weight \
        * Lscale_down[:-1]**(one - Lscale_up_weight)
    # Enforce the configured upper bound on the combined mixing length.
    Lscale = jnp.minimum(Lscale, Lscale_max)
    # The highest active level also supplies the zero-gradient lid value.
    Lscale = jnp.concatenate((Lscale, Lscale[-1:]), axis=0)
    return err_info, Lscale[::step], Lscale_up[::step], Lscale_down[::step]


#===============================================================================

def sat_mixrat_liq_flatau(pressure, temperature):
    """Compute liquid saturation mixing ratio using only the Flatau polynomial.
    This compact specialization is colocated with the mixing-length closure.

    See saturation.py for more details.

    Note:
      It is usually frowned upon to make custom saturation equations like
      this because it can cause different parts of code to detect cloud
      transitions differently, leading to inconsistent calculations.
      We believe that there is no similar concern in this instance
      because this is used only to compute the behavior of "virtual" parcels
      in the above methods. Virtual in the sense that their lifetime is
      only inside the Lscale calculation, which is already somewhat
      arbitrary, and none of that internal information escapes.

    Inputs and output:
      pressure [Pa] and temperature [K] broadcast as arrays; saturation_rt [kg/kg]
      is returned. Evaluate the polynomial no lower than -85 deg C. If pressure
      minus saturation vapor pressure is less than 1 Pa, return ep (the ratio
      of dry-air to water-vapor gas constants) instead of dividing.

    References:
    Flatau et al. (1992), J. Appl. Meteor., 31, 1507--1513.
    saturation.py: shared saturation formulas and polynomial evaluations.

    Inactive division operands are guarded so that reverse-mode derivatives
    stay finite.

    Returns:
        saturation_rt

    Fortran declarations (sat_mixrat_liq_flatau in src/CLUBB_core/mixing_length.F90):

        !--------------------------- Input Variables ---------------------------
        real( kind = core_rknd ), intent(in) :: &
          pressure,     & ! Pressure [Pa]
          temperature    ! Temperature [K]

        !--------------------------- Output Variables --------------------------
        real( kind = core_rknd ) :: &
          saturation_rt   ! Saturation mixing ratio [kg/kg]
    """
    minimum_temperature = -85.0
    temperature_celsius = jnp.maximum(temperature - T_freeze_K, minimum_temperature)
    saturation_pressure = 100.0 * (
        6.11583699 + temperature_celsius * (
        0.444606896 + temperature_celsius * (
        0.143177157e-1 + temperature_celsius * (
        0.264224321e-3 + temperature_celsius * (
        0.299291081e-5 + temperature_celsius * (
        0.203154182e-7 + temperature_celsius * (
        0.702620698e-10 + temperature_celsius * (
        0.379534310e-13 - temperature_celsius * 0.321582393e-15))))))))
    denominator = pressure - saturation_pressure
    capped = denominator < 1.0
    saturation_rt = ep * saturation_pressure / jnp.where(capped, one, denominator)
    return jnp.where(capped, ep, saturation_rt)
