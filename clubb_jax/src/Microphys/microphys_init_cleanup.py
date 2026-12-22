"""Initialize and release the microphysics configuration for a JAX case.

Ported from src/Microphys/microphys_init_cleanup.F90. Microphysics and SILHS
settings remain module-owned, while the driver owns model arrays and output
files. JAX captures some settings when compiling a function, so successive
cases must invalidate compiled programs when those settings change.

Usage:
    - init_microphys(...): read scheme/SILHS settings, initialize hydrometeor
      metadata and correlations, and return dimensions, flags and arrays.
    - cleanup_microphys(): release module-owned sedimentation flags.
    - prepare_microphys_configuration(runtype, cfg): check captured settings
      immediately after reading a namelist, before initialization uses JIT.

Understanding:
    init_microphys accepts either a namelist path or the driver's parsed mapping.
    File-unit/report arguments retain their Fortran roles; the driver creates
    output files and this initializer appends its enabled configuration report.
    Identical parsed settings retain compiled programs and static metadata
    classes. The cache check excludes output_dir, fname_prefix and
    stats_output_filename; other setting changes conservatively clear caches.
    init_microphys repeats the check for callers initializing it directly.
"""

import sys
from pathlib import Path
from clubb_jax.src.CLUBB_core.error_code import clubb_at_least_debug_level
from dataclasses import fields, replace
import importlib
import json
import jax
import jax.numpy as jnp
import numpy as np
from clubb_jax.src.SILHS import parameters_silhs
from clubb_jax.src.Microphys import parameters_microphys as parameters
from clubb_jax.src.Microphys.KK_microphys import parameters_KK
from clubb_jax.src.Microphys.Morrison_microphys import module_mp_graupel
from clubb_jax.src.Microphys.p3_microphys_module import p3_microphys_init, p3_ice_tol
from clubb_jax.src.CLUBB_core.constants_clubb import ri_tol
from clubb_jax.src.CLUBB_core.file_functions import read_namelist
from clubb_jax.src.Input_fields.corr_varnce_input_reader import read_correlation_matrix
from clubb_jax.src.CLUBB_core.corr_varnce_module import (
    init_pdf_hydromet_arrays_api,
    setup_corr_varnce_array_api,
    hmp2_ip_on_hmm2_ip_slope_type,
    hmp2_ip_on_hmm2_ip_intrcpt_type,
)


# JAX adaptation: module-owned namelist constants are captured during tracing.
# Keep their previous initialization settings to invalidate caches on changes,
# while repeated complete runs with identical physics retain compiled programs.
_initialization_settings = None


# -----------------------------------------------------------------------------
def init_microphys(
    iunit, runtype, namelist_file, case_info_file,  # In
    corr_file_cloud, corr_file_below,  # In
    host_dx, host_dy,                               # In
    clubb_params,                                   # In
    l_diagnose_correlations,                        # In
    l_const_Nc_in_cloud,                            # InOut
    l_fix_w_chi_eta_correlations,                   # InOut
):
    """Set indices to the various hydrometeor species and define hydromet_dim for
    the purposes of allocating memory. Restore namelist defaults on every
    initialization so settings do not carry over from a previous case.

    Returns:
        (hydromet_dim, pdf_dim, hm_metadata, silhs_config_flags,
          vert_decorr_coef_out, corr_array_n_cloud, corr_array_n_below)

    Fortran declarations (init_microphys in src/Microphys/microphys_init_cleanup.F90):

        !------------------------ Input Variables ------------------------
        integer, intent(in) :: &
          iunit ! File unit

        character(len=*), intent(in) :: &
          runtype

        character(len=*), intent(in) :: &
          namelist_file ! File name

        character(len=*), intent(in) :: &
          case_info_file ! Name of simulation info file (plain text)

        character(len=*), intent(in) :: &
          corr_file_cloud, & ! Correlation matrix within cloud
          corr_file_below ! Correlation matrix below cloud

        real( kind = core_rknd ), intent(in) :: &
          host_dx, &
          host_dy

        real( kind = core_rknd ), dimension(nparams), intent(in) :: &
          clubb_params    ! Array of CLUBB's tunable parameters    [units vary]

        logical, intent(in) :: &
          l_diagnose_correlations ! Diagnose correlations instead of using fixed ones

        !------------------------ Input/Output Variables ------------------------
        logical, intent(inout) :: &
          l_const_Nc_in_cloud,          & ! Use a constant cloud droplet conc. within cloud (K&K)
          l_fix_w_chi_eta_correlations    ! Use a fixed correlation for s and t Mellor(chi/eta)

        !------------------------ Output Variables ------------------------
        integer, intent(out) :: &
          hydromet_dim ! Number of hydrometeor fields.

        integer, intent(out) :: &
          pdf_dim

        type (hm_metadata_type), intent(out) :: &
          hm_metadata

        type (silhs_config_flags_type), intent(out) :: &
          silhs_config_flags ! Flags for the SILHS sampling code

        real( kind = core_rknd ), intent(out) :: &
          vert_decorr_coef_out    ! Empirically defined de-correlation constant [-]

        real( kind = core_rknd ), dimension(:,:), allocatable, intent(out) :: &
          corr_array_n_cloud, &
          corr_array_n_below
    """
    # Set default values, then read in the namelist.
    # Reset module state between independently initialized cases.
    # Description:
    # Set indices to the various hydrometeor species and define hydromet_dim for
    # the purposes of allocating memory.
    # References:
    # None
    # -----------------------------------------------------------------------
    cfg = namelist_file if isinstance(namelist_file, dict) else read_namelist(str(namelist_file))
    cfg = {name.lower(): value for name, value in cfg.items()}
    prepare_microphys_configuration(runtype, cfg)
    # Restore scalar module defaults on every case, without replacing the
    # SILHS metadata classes that participate in JAX's compilation-cache keys.
    importlib.reload(parameters)
    importlib.reload(parameters_KK)
    parameters_silhs.eight_cluster_presc_probs = parameters_silhs.eight_cluster_presc_probs_type()

    # Reset the source module defaults for independently initialized JAX cases.
    module_mp_graupel.NNUCCD_REDUCE_COEF = 1.0
    module_mp_graupel.NNUCCC_REDUCE_COEF = 1.0

    # --------------------------------------------------------------------------
    # Parameters for NNUCCD & NNUCCC coefficients on clex9_oct14 case
    # --------------------------------------------------------------------------
    if runtype.strip() == "clex9_oct14":
        module_mp_graupel.NNUCCD_REDUCE_COEF = (
            0.01  # Reduce NNUCCD by factor of 100 for clex9_oct14
        )
        module_mp_graupel.NNUCCC_REDUCE_COEF = (
            0.01  # Reduce NNUCCC by factor of 100 for clex9_oct14
        )

    # Only module-owned entries of /microphysics_setting/ are writable.
    # Other namelists in the driver's merged mapping must not alter enum constants.
    for name in (
        "microphys_scheme",
        "l_cloud_sed",
        "sigma_g",
        "l_ice_microphys",
        "l_graupel",
        "l_hail",
        "l_var_covar_src",
        "l_upwind_diff_sed",
        "l_seifert_beheng",
        "l_predict_Nc",
        "specify_aerosol",
        "l_subgrid_w",
        "l_arctic_nucl",
        "l_cloud_edge_activation",
        "l_fix_pgam",
        "l_in_cloud_Nc_diff",
        "lh_microphys_type",
        "l_local_kk",
        "lh_num_samples",
        "lh_sequence_length",
        "lh_seed",
        "l_silhs_KK_convergence_adj_mean",
        "microphys_start_time",
        "Nc0_in_cloud",
        "p3_iparam",
        "p3_lookup_table_dir",
        "l_p3_turbcoal",
        "p3_diss_coef",
        "p3_dissp2_on_dissm2",
    ):
        if name.lower() in cfg:
            setattr(parameters, name, cfg[name.lower()])

    if parameters.l_p3_turbcoal and (
        parameters.microphys_scheme != "p3" or parameters.p3_iparam != 1
    ):
        raise SystemExit(
            "l_p3_turbcoal requires microphys_scheme = p3 and p3_iparam = 1 (Seifert-Beheng)."
        )

    if parameters.p3_diss_coef < 0.0 or parameters.p3_dissp2_on_dissm2 < 0.0:
        raise SystemExit("p3_diss_coef and p3_dissp2_on_dissm2 must be nonnegative.")

    parameters.lh_microphys_type = {"disabled": 3, "interactive": 1, "non-interactive": 2}.get(
        parameters.lh_microphys_type, parameters.lh_microphys_type
    )
    parameters_KK.C_evap = float(cfg.get("c_evap", parameters_KK.C_evap))
    parameters_KK.r_0 = float(cfg.get("r_0", parameters_KK.r_0))
    from clubb_jax.src.Microphys.KK_microphys import Parabolic

    Parabolic.l_high_accuracy_parab_cyl_fnc = bool(
        cfg.get("l_high_accuracy_parab_cyl_fnc", False)
    )
    if cfg.get("l_morr_xp2_mc", False):
        raise ValueError("l_morr_xp2_mc is not implemented in the JAX Morrison interface")
    # The source reads these flags only when setting up Morrison.
    for name in (
        "l_hail",
        "l_seifert_beheng",
        "l_arctic_nucl",
        "l_cloud_edge_activation",
        "l_fix_pgam",
    ):
        if parameters.microphys_scheme == "morrison" and cfg.get(name, False):
            raise ValueError(f"{name} is not implemented in the JAX Morrison configuration")
    if parameters.lh_microphys_type not in (1, 2, 3):
        raise ValueError("Unknown lh_microphys_type")

    # Validate sampled-microphysics configuration before allocation/timestepping.
    if parameters.lh_microphys_type != parameters.lh_microphys_disabled:
        if parameters.microphys_scheme not in ("khairoutdinov_kogan", "morrison", "p3"):
            raise ValueError("SILHS requires KK, Morrison or P3 microphysics")
        if (
            parameters.microphys_scheme == "khairoutdinov_kogan"
            and not parameters.l_local_kk
            and parameters.lh_microphys_type == parameters.lh_microphys_interactive
        ):
            raise ValueError("Interactive SILHS requires l_local_kk = true for KK microphysics")
        if parameters.lh_num_samples < 1 or parameters.lh_sequence_length < 1:
            raise ValueError("SILHS sample count and sequence length must be positive")
        # The P3/LH coupling currently requires prescribed cloud droplet number.
        # Its predicted-droplet-number budget has not been validated.
        # Ice samples retain the grid-mean rime fraction and density.
        if parameters.microphys_scheme == "p3" and parameters.l_predict_Nc:
            raise ValueError("LH sampling with p3 microphysics requires l_predict_Nc = .false.")

    # P3 assumes each grid box is fully cloudy or clear and uses no cloud
    # fraction. Only interactive SILHS samples meet that assumption; otherwise
    # the microphysics that feeds back runs on partly cloudy grid means.
    if (
        parameters.microphys_scheme == "p3"
        and parameters.lh_microphys_type != parameters.lh_microphys_interactive
    ):
        for line in (
            "==================================================================",
            "WARNING: P3 microphysics is running without interactive SILHS.",
            "P3 uses no cloud fraction: it treats each grid box as fully",
            "cloudy, but here it receives CLUBB's partly cloudy grid means.",
            "Rain formation and evaporation will likely be wrong. With the",
            "default Seifert and Beheng (2001) scheme, autoconversion is",
            "too small by about the cloud fraction (10x at 10% cloud).",
            'Use lh_microphys_type = "interactive" so that P3 runs on SILHS',
            "samples, which are fully cloudy or clear at each level.",
            "==================================================================",
        ):
            print(" " + line, file=sys.stderr)
    if (
        parameters.l_silhs_KK_convergence_adj_mean
        and parameters.microphys_scheme != "khairoutdinov_kogan"
    ):
        raise ValueError("l_silhs_KK_convergence_adj_mean requires KK microphysics")
    if parameters.microphys_scheme not in ("none", "khairoutdinov_kogan", "morrison", "p3"):
        raise ValueError(f"Unsupported microphys_scheme: {parameters.microphys_scheme}")

    # Initialize hydrometeor metadata and prescribed in-precipitation variances.
    # f90nml gives nested mappings; the fallback parser uses percent-separated keys.
    slope = {}
    intercept = {}
    for field in fields(hmp2_ip_on_hmm2_ip_slope_type):
        name = field.name
        group = cfg.get("hmp2_ip_on_hmm2_ip_slope", {})
        if name.lower() in group:
            slope[name] = group[name.lower()]
        if f"hmp2_ip_on_hmm2_ip_slope%{name.lower()}" in cfg:
            slope[name] = cfg[f"hmp2_ip_on_hmm2_ip_slope%{name.lower()}"]
        group = cfg.get("hmp2_ip_on_hmm2_ip_intrcpt", {})
        if name.lower() in group:
            intercept[name] = group[name.lower()]
        if f"hmp2_ip_on_hmm2_ip_intrcpt%{name.lower()}" in cfg:
            intercept[name] = cfg[f"hmp2_ip_on_hmm2_ip_intrcpt%{name.lower()}"]

    # Initialize source-owned SILHS configuration before the timestep path.
    silhs_config_flags = parameters_silhs.silhs_config_flags_type(
        **{
            f.name: cfg[f.name.lower()]
            for f in fields(parameters_silhs.silhs_config_flags_type)
            if f.name.lower() in cfg
        }
    )
    parameters_silhs.importance_prob_thresh = float(cfg.get("importance_prob_thresh", 1.0e-8))
    parameters_silhs.vert_decorr_coef = float(cfg.get("vert_decorr_coef", 0.03))

    # f90nml retains derived types as mappings; the fallback reader keeps '%'
    # names flat. Both represent the source namelist derived-type fields.
    prescribed_probs = cfg.get("eight_cluster_presc_probs", {})
    parameters_silhs.eight_cluster_presc_probs = parameters_silhs.eight_cluster_presc_probs_type(
        **{
            f.name: cfg.get(
                "eight_cluster_presc_probs%" + f.name,
                prescribed_probs.get(
                    f.name, getattr(parameters_silhs.eight_cluster_presc_probs, f.name)
                ),
            )
            for f in fields(parameters_silhs.eight_cluster_presc_probs_type)
        }
    )

    # Write the source microphysics namelist report to the screen and append
    # it to the standalone-owned setup file. Python streams replace file units
    # and write_text overloads; field order follows the Fortran call block.
    if clubb_at_least_debug_level(1):
        report = [
            "--------------------------------------------------",
            "&microphysics_setting",
            "--------------------------------------------------",
        ]
        for name in (
            "microphys_scheme", "l_cloud_sed", "sigma_g", "l_graupel",
            "l_hail", "l_seifert_beheng", "l_predict_Nc",
        ):
            report.append(f"{name} = {getattr(parameters, name)}")
        report.append(f"l_const_Nc_in_cloud = {l_const_Nc_in_cloud}")
        for name in (
            "specify_aerosol", "l_subgrid_w", "l_arctic_nucl",
            "l_cloud_edge_activation", "l_fix_pgam", "l_in_cloud_Nc_diff",
            "l_var_covar_src", "l_upwind_diff_sed",
        ):
            report.append(f"{name} = {getattr(parameters, name)}")
        lh_microphys_type = {
            parameters.lh_microphys_interactive: "interactive",
            parameters.lh_microphys_non_interactive: "non-interactive",
            parameters.lh_microphys_disabled: "disabled",
        }[parameters.lh_microphys_type]
        report.append(f"lh_microphys_type = {lh_microphys_type}")
        for name in ("lh_num_samples", "lh_sequence_length", "lh_seed"):
            report.append(f"{name} = {getattr(parameters, name)}")
        report.extend([
            f"l_fix_w_chi_eta_correlations = {l_fix_w_chi_eta_correlations}",
            f"l_silhs_KK_convergence_adj_mean = {parameters.l_silhs_KK_convergence_adj_mean}",
            f"importance_prob_thresh = {parameters_silhs.importance_prob_thresh}",
            f"host_dx = {host_dx}",
            f"host_dy = {host_dy}",
        ])
        for name, values in (
            ("hmp2_ip_on_hmm2_ip_slope", hmp2_ip_on_hmm2_ip_slope_type(**slope)),
            ("hmp2_ip_on_hmm2_ip_intrcpt", hmp2_ip_on_hmm2_ip_intrcpt_type(**intercept)),
        ):
            # Retain the source report's repeated Ni entry.
            for species in ("rr", "ri", "rs", "rg", "Nr", "Ni", "Ni", "Ng"):
                report.append(f"{name}%{species} = {getattr(values, species)}")
        report.extend([
            f"Ncnp2_on_Ncnm2 = {float(cfg.get('ncnp2_on_ncnm2', 1.0))}",
            f"C_evap = {parameters_KK.C_evap}",
            f"r_0 = {parameters_KK.r_0}",
            f"microphys_start_time = {parameters.microphys_start_time}",
            f"Nc0_in_cloud = {parameters.Nc0_in_cloud}",
        ])
        # Morrison's source aerosol namelist values have single precision.
        # Their active use retains the initialization support gates below.
        for name, default in (
            ("ccnconst", 120.0), ("ccnexpnt", 0.4),
            ("aer_rm1", 0.011e-6), ("aer_rm2", 0.06e-6),
            ("aer_n1", 125.0e6), ("aer_n2", 65.0e6),
            ("aer_sig1", 1.2), ("aer_sig2", 1.7), ("pgam_fixed", 5.0),
        ):
            report.append(f"{name} = {float(np.float32(cfg.get(name, default)))}")
        report.append(f"p3_iparam = {parameters.p3_iparam}")
        report.append(f"l_p3_turbcoal = {parameters.l_p3_turbcoal}")
        report.append(f"p3_diss_coef = {parameters.p3_diss_coef}")
        report.append(f"p3_dissp2_on_dissm2 = {parameters.p3_dissp2_on_dissm2}")
        report.append(f"p3_lookup_table_dir = {str(parameters.p3_lookup_table_dir).strip()}")
        from clubb_jax.src.CLUBB_core.precipitation_fraction import precip_frac_calc_type

        report.extend([
            f"precip_frac_calc_type = {precip_frac_calc_type}",
            "--------------------------------------------------",
            "&SILHS_setting",
            "--------------------------------------------------",
        ])
        for line in report:
            print(line)
        if case_info_file is not None:
            # The standalone creates the file; lifecycle initialization only
            # appends its configuration, as in the source status='old' open.
            with Path(case_info_file).open("r+") as report_file:
                report_file.seek(0, 2)
                for line in report:
                    print(line, file=report_file)
                parameters_silhs.print_silhs_config_flags_api(
                    report_file, silhs_config_flags,  # In
                )

    # Set indices to the various hydrometeor species and define hydromet_dim.
    iirr = iiNr = iiri = iiNi = iirs = iiNs = iirg = iiNg = -1
    # Only P3 predicts the rime fields
    iiqirim = iibirim = -1
    hydromet_dim = 0
    if parameters.microphys_scheme == "morrison":
        # GRAUPEL_INIT constructs a pure parameter mapping when the core is
        # traced, rather than mutating module arrays here. It reads the flags
        # set above; settings-based invalidation prevents stale case constants. Aerosol ccn/aer
        # namelist constants remain unavailable; the guard below rejects their
        # active use. TODO: map these constants when activation is implemented.
        if parameters.specify_aerosol not in (
            "morrison_no_aerosol",
            "morrison_power_law",
            "morrison_lognormal",
        ):
            raise ValueError("Unknown Morrison aerosol mode")
        if parameters.l_predict_Nc and parameters.specify_aerosol != "morrison_no_aerosol":
            raise ValueError(
                "Predicted Morrison Nc with aerosol activation is not implemented "
                "in the JAX configuration"
            )
        iirr, iiNr, hydromet_dim = 0, 1, 2
        if parameters.l_ice_microphys:
            iiri, iiNi, iirs, iiNs, hydromet_dim = 2, 3, 4, 5, 6
            if parameters.l_graupel:
                iirg, iiNg, hydromet_dim = 6, 7, 8
        if parameters.l_cloud_sed:
            raise ValueError("Morrison includes cloud sedimentation; l_cloud_sed must be false")
        parameters.l_hydromet_sed = (False,) * hydromet_dim
    elif parameters.microphys_scheme == "p3":
        if parameters.l_cloud_sed:
            print(
                "P3 microphysics sediments cloud water itself,"
                " therefore l_cloud_sed should be set to .false.",
                file=sys.stderr,
            )
            raise SystemExit("Fatal error.")

        # P3 has one free ice category instead of snow and graupel
        iirr, iiNr, hydromet_dim = 0, 1, 2
        if parameters.l_ice_microphys:
            iiri, iiNi, iiqirim, iibirim, hydromet_dim = 2, 3, 4, 5, 6

        # Sedimentation is handled within the P3 microphysics
        parameters.l_hydromet_sed = (False,) * hydromet_dim

        # The directory is relative to the Fortran standalone's run directory,
        # run_scripts, against which the case input files are also resolved.
        p3_lookup_table_dir = Path(str(parameters.p3_lookup_table_dir).strip())
        if not p3_lookup_table_dir.is_absolute():
            p3_lookup_table_dir = Path(__file__).resolve().parents[3] / "run_scripts" / p3_lookup_table_dir
        p3_microphys_init(parameters.p3_iparam, p3_lookup_table_dir.resolve(),
                          parameters.l_p3_turbcoal)
    elif parameters.microphys_scheme == "khairoutdinov_kogan":
        if parameters.l_predict_Nc:
            raise ValueError("Khairoutdinov-Kogan does not support l_predict_Nc")
        iirr, iiNr, hydromet_dim = 0, 1, 2
        parameters.l_hydromet_sed = (True, True)
    else:
        parameters.l_predict_Nc = False
        parameters.l_hydromet_sed = ()

    hm_metadata, pdf_dim = init_pdf_hydromet_arrays_api(
        host_dx, host_dy, hydromet_dim,                # In
        iirr, iiNr, iiri, iiNi,                        # In
        iirs, iiNs, iirg, iiNg,                        # In
        iiqirim, iibirim,                              # In
        float(cfg.get("ncnp2_on_ncnm2", 1.0)),         # In
        hmp2_ip_on_hmm2_ip_slope_type(**slope),        # In
        hmp2_ip_on_hmm2_ip_intrcpt_type(**intercept),  # In
    )

    # P3 nucleates ice in amounts far below ri_tol, which CLUBB would remove each
    # timestep, so the ice tolerances are scaled down to P3's smallest ice mass.
    if iiqirim >= 0:
        hydromet_tol = np.array(hm_metadata.hydromet_tol, copy=True)
        for index in (iiri, iiNi, iiqirim, iibirim):
            hydromet_tol[index] = hydromet_tol[index] * p3_ice_tol / ri_tol
        hm_metadata = replace(hm_metadata, hydromet_tol=hydromet_tol)

    if corr_file_cloud or corr_file_below:
        if not (corr_file_cloud and corr_file_below
                and Path(corr_file_cloud).is_file() and Path(corr_file_below).is_file()):
            raise FileNotFoundError(
                f"Cannot open configured correlation files: {corr_file_cloud} and {corr_file_below}"
            )
    if corr_file_cloud and corr_file_below:
        corr_array_n_cloud_in = read_correlation_matrix(
            iunit, corr_file_cloud,  # In
            pdf_dim, hm_metadata,         # In
            None,                         # InOut
        )
        corr_array_n_below_in = read_correlation_matrix(
            iunit, corr_file_below,  # In
            pdf_dim, hm_metadata,         # In
            None,                         # InOut
        )
        corr_array_n_cloud, corr_array_n_below = setup_corr_varnce_array_api(
            pdf_dim, hm_metadata,          # In
            l_fix_w_chi_eta_correlations,  # In
            corr_array_n_cloud_in,         # In
            corr_array_n_below_in,         # In
        )
    else:
        corr_array_n_cloud, corr_array_n_below = setup_corr_varnce_array_api(
            pdf_dim, hm_metadata, l_fix_w_chi_eta_correlations
        )

    # These approximate physical-space correlations are a guide: diagnosed
    # variances can change them during timestepping. The source prints them
    # only for fixed variance ratios (zeta_vrnce_rat = 0) and active microphysics.
    from clubb_jax.src.CLUBB_core.parameter_indices import iomicron, izeta_vrnce_rat

    if (
        clubb_at_least_debug_level(1)
        and parameters.microphys_scheme != "none"
        and abs(float(clubb_params[izeta_vrnce_rat, 0])) < np.finfo(float).eps
    ):
        from clubb_jax.src.CLUBB_core.index_mapping import pdf2hydromet_idx
        from clubb_jax.src.CLUBB_core.pdf_utilities import stdev_L2N
        from clubb_jax.src.CLUBB_core.setup_clubb_pdf_params import denorm_transform_corr
        from clubb_jax.src.CLUBB_core.matrix_operations import mirror_lower_triangular_matrix

        # The standalone source uses one column and one level for this report.
        sigma2_on_mu2_ip_cloud = jnp.zeros((pdf_dim, 1, 1))
        if not l_const_Nc_in_cloud:
            sigma2_on_mu2_ip_cloud = sigma2_on_mu2_ip_cloud.at[hm_metadata.iiPDF_Ncn, ...].set(
                hm_metadata.Ncnp2_on_Ncnm2
            )
        for ivar in range(hm_metadata.iiPDF_Ncn + 1, pdf_dim):
            sigma2_on_mu2_ip_cloud = sigma2_on_mu2_ip_cloud.at[ivar, ...].set(
                clubb_params[iomicron, 0]
                * hm_metadata.hmp2_ip_on_hmm2_ip[pdf2hydromet_idx(ivar, hm_metadata)]
            )
        sigma2_on_mu2_ip_below = sigma2_on_mu2_ip_cloud
        sigma_x_n_cloud = stdev_L2N(sigma2_on_mu2_ip_cloud)
        sigma_x_n_below = sigma_x_n_cloud
        corr_array_cloud, corr_array_below = denorm_transform_corr(
            sigma_x_n_cloud, sigma_x_n_below,                 # In
            sigma2_on_mu2_ip_cloud, sigma2_on_mu2_ip_below,  # In
            corr_array_n_cloud[:, :, None, None],             # In
            corr_array_n_below[:, :, None, None],             # In
            hm_metadata.iiPDF_chi, hm_metadata.iiPDF_eta,    # In
            hm_metadata.iiPDF_w, hm_metadata.iiPDF_Ncn,      # In
        )
        corr_array_cloud = mirror_lower_triangular_matrix(corr_array_cloud[:, :, 0, 0])
        corr_array_below = mirror_lower_triangular_matrix(corr_array_below[:, :, 0, 0])

        report = []
        for label, matrix in (("in cloud", corr_array_cloud), ("below cloud", corr_array_below)):
            report.append(f"Correlation array (approximate); {label}:")
            for row in np.asarray(matrix):
                report.append("".join(f"{value:7.3f}" for value in row))
        for line in report:
            print(line)
        if case_info_file is not None:
            with Path(case_info_file).open("r+") as report_file:
                report_file.seek(0, 2)
                for line in report:
                    print(line, file=report_file)

    if parameters.lh_microphys_type != parameters.lh_microphys_disabled:
        # These deterministic inputs do not replace independent importance/start-level draws.
        if silhs_config_flags.l_lh_deterministic_test and (
            silhs_config_flags.l_lh_importance_sampling or silhs_config_flags.l_random_k_lh_start
        ):
            raise ValueError(
                "Deterministic SILHS testing requires importance sampling and random starts disabled"
            )
        if silhs_config_flags.l_lh_importance_sampling and parameters.lh_sequence_length != 1:
            raise ValueError("SILHS importance sampling requires lh_sequence_length = 1")
        if silhs_config_flags.cluster_allocation_strategy not in (1, 2, 3):
            raise ValueError("Unsupported SILHS cluster allocation strategy")
        if silhs_config_flags.l_Lscale_vert_avg:
            raise ValueError("l_Lscale_vert_avg is deprecated in Fortran")
    vert_decorr_coef_out = parameters_silhs.vert_decorr_coef
    return (
        hydromet_dim,
        pdf_dim,
        hm_metadata,
        silhs_config_flags,
        vert_decorr_coef_out,
        corr_array_n_cloud,
        corr_array_n_below,
    )


# -----------------------------------------------------------------------------
def cleanup_microphys():
    """Release module-owned sedimentation flags; case arrays follow JAX lifetime.
    """
    # Description:
    # De-allocate arrays used by the microphysics
    # References:
    # None
    # -----------------------------------------------------------------------
    parameters.l_hydromet_sed = ()


# -----------------------------------------------------------------------------
def prepare_microphys_configuration(runtype, cfg):
    """Clear stale JAX programs when runtype or parsed case settings change.

    cfg is the flat, lowercase namelist mapping. Compare JSON-serializable
    settings excluding three output destinations; on change, clear JAX caches
    and reload SILHS metadata definitions. Return None. Identical settings keep
    compiled programs and metadata class identities for process reuse.

    This JAX-only check runs before the driver's initialization can use JIT;
    init_microphys also calls it for direct lifecycle users. It does not retain
    model arrays or replace the per-case reset of scalar microphysics defaults.
    """
    global _initialization_settings
    # Output destinations do not affect compiled physics. Compare the remaining
    # parsed settings conservatively, including runtype's case-specific constants.
    settings = json.dumps(
        [runtype, {name: value for name, value in cfg.items()
                   if name not in ("output_dir", "fname_prefix", "stats_output_filename")}],
        sort_keys=True,
    )
    if settings != _initialization_settings:
        jax.clear_caches()
        importlib.reload(parameters_silhs)
        _initialization_settings = settings
