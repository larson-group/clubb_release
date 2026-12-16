! $Id$
!===============================================================================
module microphys_init_cleanup

  ! Description:
  ! Initialize and cleanup code pertaining to microphysics schemes.

  ! References:
  !  H. Morrison, J. A. Curry, and V. I. Khvorostyanov, 2005: A new double-
  !  moment microphysics scheme for application in cloud and
  !  climate models. Part 1: Description. J. Atmos. Sci., 62, 1665-1677.

  !  Khairoutdinov, M. and Kogan, Y.: A new cloud physics parameterization in a
  !  large-eddy simulation model of marine stratocumulus, Mon. Wea. Rev., 128,
  !  229-243, 2000.
  !-------------------------------------------------------------------------

  implicit none

  public :: init_microphys,    &
            cleanup_microphys

  private ! Default Scope

  contains

  !=============================================================================
  subroutine init_microphys( iunit, runtype, namelist_file, case_info_file, &
                             corr_file_cloud, corr_file_below, &
                             host_dx, host_dy, &
                             clubb_params, &
                             l_diagnose_correlations, &
                             l_const_Nc_in_cloud, &
                             l_fix_w_chi_eta_correlations, &
                             hydromet_dim, pdf_dim, hm_metadata, &
                             silhs_config_flags, &
                             vert_decorr_coef_out, &
                             corr_array_n_cloud, corr_array_n_below )

    ! Description:
    ! Set indices to the various hydrometeor species and define hydromet_dim for
    ! the purposes of allocating memory. Restore namelist defaults on every
    ! initialization so settings do not carry over from a previous case.

    ! References:
    ! None
    !-----------------------------------------------------------------------

    use parameters_microphys, only: &
        l_in_cloud_Nc_diff,           & ! Use in cloud values of Nc for diffusion
        l_cloud_sed,                  & ! Cloud water sedimentation (K&K or no microphysics)
        l_ice_microphys,              & ! Compute ice (COAMPS / Morrison)
        l_graupel,                    & ! Compute graupel (Morrison)
        l_hail,                       & ! See module_mp_graupel for a description
        l_seifert_beheng,             & ! Use Seifert and Beheng (2001) warm drizzle (Morrison)
        l_predict_Nc,                 & ! Predict cloud droplet number conc
        specify_aerosol,              & ! Specify aerosol (Morrison)
        l_subgrid_w,                  & ! Use subgrid w  (Morrison)
        l_arctic_nucl,                & ! Use MPACE observations (Morrison)
        l_cloud_edge_activation,      & ! Activate on cloud edges (Morrison)
        l_fix_pgam,                   & ! Fix pgam (Morrison)
        lh_sequence_length,           & ! Number of timesteps before the SILHS seq. repeats
        lh_seed,                      & ! Integer seed for the Mersenne twister
        l_local_kk,                   & ! Use local formula for K&K
        l_upwind_diff_sed,            & ! Use the upwind differencing approx. for sedimentation
        l_var_covar_src,              & ! Flag for using variance and covariance src terms
        microphys_scheme,             & ! The microphysical scheme in use
        l_hydromet_sed,               & ! Flag to sediment a hydrometeor
        microphys_start_time,         & ! When to start the microphysics [s]
        sigma_g,                      & ! Parameter used in the cloud droplet sedimentation code
        Nc0_in_cloud,                 & ! Initial value for Nc (K&K, l_cloud_sed, Morrison)
        p3_iparam,                    & ! P3 warm-rain scheme
        l_p3_turbcoal,                & ! P3 turbulent coalescence
        p3_diss_coef,                 & ! Tuning factor on the P3 mean eddy dissipation rate
        p3_dissp2_on_dissm2,          & ! Eddy dissipation rate variance / squared mean for P3
        p3_lookup_table_dir,          & ! Directory holding the P3 ice lookup table
        p3_iparam_default,            & ! Default for p3_iparam
        p3_diss_coef_default,         & ! Default for p3_diss_coef
        p3_dissp2_on_dissm2_default,  & ! Default for p3_dissp2_on_dissm2
        p3_lookup_table_dir_default     ! Default for p3_lookup_table_dir

    use p3_microphys_module, only: &
        p3_microphys_init, & ! Procedure(s)
        p3_ice_tol           ! Constant(s)

    use parameters_silhs, only: &
        silhs_config_flags_type,             & ! Type(s)
        eight_cluster_presc_probs_type,      &
        eight_cluster_presc_probs,           & ! Sampling probabilities for prescribed mode (SILHS)
        importance_prob_thresh,              & ! Minimum PDF probability for importance sampling
        vert_decorr_coef                       ! Vertical overlap decorrelation coefficient (SILHS)

    use silhs_api_module, only: &
        set_default_silhs_config_flags_api,     & ! Procedure(s)
        initialize_silhs_config_flags_type_api, &
        print_silhs_config_flags_api

    use parameters_microphys, only: &
        lh_num_samples                  ! SILHS sample points

    use parameters_microphys, only: &
        lh_microphys_interactive,     & ! Feed the subcolumns into microphysics and allow feedback
        lh_microphys_non_interactive, & ! Feed the subcolumns into microphysics with no feedback
        lh_microphys_disabled           ! Disable latin hypercube entirely

    use parameters_microphys, only: &
        l_silhs_KK_convergence_adj_mean ! Clip source adjustment terms on mean instead of individual
                                        ! sample points to test convergence with KK analytic
    use parameters_microphys, only: &
        morrison_no_aerosol, &  ! Constants
        morrison_power_law,  &
        morrison_lognormal

    use parameters_KK, only: &
        C_evap,              &
        r_0

    use parameters_microphys, only: &
        lh_microphys_type_int => lh_microphys_type ! Determines how the LH samples are used

    ! Adding coefficient variable for clex9_oct14 case to reduce NNUCCD
    ! and NNUCCC
    use module_mp_graupel, only: &
        NNUCCD_REDUCE_COEF, &
        NNUCCC_REDUCE_COEF
    ! Change by Marc Pilon on 11/16/11

    use constants_clubb, only: &
        cm3_per_m3, &
        zero,           &
        eps,            &
        ri_tol

    ! The version of the Morrison 2005 microphysics that is in SAM.
    use module_mp_GRAUPEL, only: &
        Nc0, ccnconst, ccnexpnt, & ! Variables
        aer_rm1, aer_rm2, aer_n1, aer_n2, &
        aer_sig1, aer_sig2, pgam_fixed, &
        doicemicro, &         ! use ice species (snow/cloud ice/graupel)
        dograupel, &          ! use graupel
        dohail, &             ! make graupel species have properties of hail
        dosb_warm_rain, &     ! use Seifert & Beheng (2001) warm rain parameterization
        dopredictNc, &        ! prediction of cloud droplet number
        aerosol_mode, &       ! specify two modes of (sulfate) aerosol
        dosubgridw, &         ! input estimate of subgrid w to microphysics
        doarcticicenucl, &    ! use arctic parameter values for ice nucleation
        docloudedgeactivation,& ! activate cloud droplets throughout the cloud
        dofix_pgam            ! option to fix value of pgam (exponent in cloud water gamma distn)

    use module_mp_Graupel, only: &
        GRAUPEL_INIT ! Subroutine

    use constants_clubb, only: &
        fstdout, & ! Constant(s)
        fstderr

    use text_writer, only: &
        write_text   ! Used to write microphysics settings to setup.txt file

    use error_code, only: &
        clubb_at_least_debug_level_api   ! Procedure

    use clubb_precision, only:  & 
        core_rknd, &
        time_precision

    use mt95, only: &
        genrand_intg ! Kind of the SILHS random seed

    use precipitation_fraction, only: &
        precip_frac_calc_type  ! Variable(s)

    use corr_varnce_module, only: &
        hmp2_ip_on_hmm2_ip_slope_type,      & ! Types
        hmp2_ip_on_hmm2_ip_intrcpt_type,    &
        hm_metadata_type,                   &
        setup_corr_varnce_array_api           ! Procedure(s)

    use corr_varnce_input_reader, only: &
        read_correlation_matrix ! Procedure(s)

    use pdf_utilities, only: &
        stdev_L2N    ! Procedure(s)

    use setup_clubb_pdf_params, only: &
        denorm_transform_corr    ! Procedure(s)

    use parameter_indices, only: &
        nparams,         & ! Variable(s)
        iomicron,        &
        izeta_vrnce_rat

    use index_mapping, only: &
        pdf2hydromet_idx    ! Procedure(s)

    use matrix_operations, only: &
        mirror_lower_triangular_matrix    ! Procedure(s)

    use model_flags, only: &
        l_evaporate_cold_rcm, &
        l_morr_xp2_mc

    use clubb_api_module, only: &
        init_pdf_hydromet_arrays_api

    implicit none

    ! Constant Parameters
    logical, parameter :: &
      l_write_to_file = .true. ! If true, will write case information to a file.


    ! External
    intrinsic :: trim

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

    !------------------------ Local variables ------------------------
    character(len=30) :: lh_microphys_type

    type( hmp2_ip_on_hmm2_ip_slope_type ) :: &
        hmp2_ip_on_hmm2_ip_slope        ! [1/m]
      
    type( hmp2_ip_on_hmm2_ip_intrcpt_type ) :: &
        hmp2_ip_on_hmm2_ip_intrcpt      ! [-]

    real( kind = core_rknd ), dimension(:), allocatable :: &
      sigma_x_n_cloud, & ! Std. devs. (normal space): PDF vars (in cloud) [u.v.]
      sigma_x_n_below    ! Std. devs. (normal space): PDF vars (below cl) [u.v.]

    real( kind = core_rknd ), dimension(:), allocatable :: &
      sigma2_on_mu2_ip_cloud, & ! Ratio array sigma_x_cloud^2/mu_x_cloud^2   [-]
      sigma2_on_mu2_ip_below    ! Ratio array sigma_x_below^2/mu_x_below^2   [-]

    real( kind = core_rknd ), dimension(:,:), allocatable :: &
      corr_array_cloud, & ! Correlation array of PDF vars. (in cloud)        [-]
      corr_array_below    ! Correlation array of PDF vars. (below cloud)     [-]

    real( kind = core_rknd ), dimension(:,:), allocatable :: &
      corr_array_n_cloud_in, &
      corr_array_n_below_in

    integer :: ivar       ! Loop index

    integer :: &
      iirr, & ! Hydrometeor array index for rain water mixing ratio, rr
      iirs, & ! Hydrometeor array index for snow mixing ratio, rs
      iiri, & ! Hydrometeor array index for ice mixing ratio, ri
      iirg, & ! Hydrometeor array index for graupel mixing ratio, rg
      iiNr, & ! Hydrometeor array index for rain drop concentration, Nr
      iiNs, & ! Hydrometeor array index for snow concentration, Ns
      iiNi, & ! Hydrometeor array index for ice concentration, Ni
      iiNg, & ! Hydrometeor array index for graupel concentration, Ng
      iiqirim, & ! Hydrometeor array index for rime ice mixing ratio, qirim
      iibirim    ! Hydrometeor array index for rime ice volume, birim

    integer, parameter :: &
      one_lev = 1    ! Constant for calling a subroutine using 1 vertical level

    integer :: &
      cluster_allocation_strategy

    logical :: &
      l_lh_importance_sampling, &
      l_Lscale_vert_avg, &
      l_lh_straight_mc, &
      l_lh_clustered_sampling, &
      l_rcm_in_cloud_k_lh_start, &
      l_random_k_lh_start, &
      l_max_overlap_in_cloud, &
      l_lh_instant_var_covar_src, &
      l_lh_limit_weights, &
      l_lh_var_frac, &
      l_lh_normalize_weights, &
      l_lh_deterministic_test, &
      l_corr_file_1_exist, &
      l_corr_file_2_exist

    real( kind = core_rknd ) :: &
      Ncnp2_on_Ncnm2 ! Ratio of within-cloud droplet number variance to squared mean [-]

    namelist /microphysics_setting/ &
      microphys_scheme, l_cloud_sed, sigma_g, &
      l_ice_microphys, l_graupel, l_hail, l_var_covar_src, l_upwind_diff_sed, &
      l_seifert_beheng, l_predict_Nc, l_const_Nc_in_cloud, specify_aerosol, &
      l_subgrid_w, l_arctic_nucl, l_cloud_edge_activation, l_fix_pgam, &
      l_in_cloud_Nc_diff, lh_microphys_type, l_local_kk, lh_num_samples, &
      lh_sequence_length, lh_seed, l_fix_w_chi_eta_correlations, &
      l_silhs_KK_convergence_adj_mean, hmp2_ip_on_hmm2_ip_slope, &
      hmp2_ip_on_hmm2_ip_intrcpt, Ncnp2_on_Ncnm2, &
      C_evap, r_0, microphys_start_time, &
      Nc0_in_cloud, ccnconst, ccnexpnt, aer_rm1, aer_rm2, &
      aer_n1, aer_n2, aer_sig1, aer_sig2, pgam_fixed, &
      p3_iparam, p3_lookup_table_dir, l_p3_turbcoal, p3_diss_coef, p3_dissp2_on_dissm2

    namelist /silhs_params_nl/ &
      eight_cluster_presc_probs, vert_decorr_coef, importance_prob_thresh

    namelist /configurable_silhs_flags_nl/ &
      cluster_allocation_strategy, l_lh_importance_sampling, l_Lscale_vert_avg, &
      l_lh_straight_mc, l_lh_clustered_sampling, &
      l_rcm_in_cloud_k_lh_start, l_random_k_lh_start, &
      l_max_overlap_in_cloud, l_lh_instant_var_covar_src, l_lh_limit_weights, l_lh_var_frac, &
      l_lh_normalize_weights, l_lh_deterministic_test


    ! ---- Begin Code ----

    ! Restore declaration defaults before reading each case's namelists.
    ! Module variables and explicitly initialized locals retain their values
    ! between calls; omitted namelist entries must not inherit those values.

    microphys_scheme = "none"
    microphys_start_time = 0._time_precision
    Nc0_in_cloud = 1.0e8_core_rknd
    l_ice_microphys = .false.
    l_graupel = .false.
    l_hail = .false.
    l_seifert_beheng = .false.
    l_predict_Nc = .false.
    l_subgrid_w = .true.
    l_arctic_nucl = .false.
    l_fix_pgam = .false.
    l_in_cloud_Nc_diff = .true.
    l_var_covar_src = .false.
    l_cloud_edge_activation = .false.
    l_local_kk = .false.
    l_upwind_diff_sed = .false.
    l_silhs_KK_convergence_adj_mean = .false.
    specify_aerosol = "morrison_lognormal"
    lh_num_samples = 2
    lh_sequence_length = 1
    lh_seed = 5489_genrand_intg
    C_evap = 0.86_core_rknd
    r_0 = 25.0e-6_core_rknd
    Ncnp2_on_Ncnm2 = 1.0_core_rknd
    hmp2_ip_on_hmm2_ip_slope = hmp2_ip_on_hmm2_ip_slope_type()
    hmp2_ip_on_hmm2_ip_intrcpt = hmp2_ip_on_hmm2_ip_intrcpt_type()

    eight_cluster_presc_probs = eight_cluster_presc_probs_type()
    importance_prob_thresh = 1.0e-8_core_rknd
    vert_decorr_coef = 0.03_core_rknd

    ! Cloud water sedimentation from the RF02 case
    ! This has no effect on Morrison's cloud water sedimentation
    l_cloud_sed = .false.
    sigma_g = 1.5_core_rknd ! Parameter for cloud droplet sedimentation code (RF02 value)

    !--------------------------------------------------------------------------
    ! Parameters for NNUCCD & NNUCCC coefficients on clex9_oct14 case
    !--------------------------------------------------------------------------

    NNUCCD_REDUCE_COEF = 1.0
    NNUCCC_REDUCE_COEF = 1.0
    select case (trim( runtype ))
    case ( "clex9_oct14")
       NNUCCD_REDUCE_COEF = .01 ! Reduce NNUCCD by factor of 100 for clex9_oct14
       NNUCCC_REDUCE_COEF = .01 ! Reduce NNUCCC by factor of 100 for clex9_oct14
    end select
    ! end change by Marc Pilon 11/16/11

    ! Aerosol for RF02 from Mikhail Ovtchinnikov
    aer_rm1  = 0.011e-6 ! Mean geometric radius  [m]
    aer_rm2  = 0.06e-6

    aer_sig1 = 1.2   ! Std dev of aerosol size distribution  [-]
    aer_sig2 = 1.7

    aer_n1   = 125.e6  ! Aerosol contentration                 [#/m3]
    aer_n2   = 65.e6

    ! Other parameters, set as in SAM
    ccnconst = 120. ! Parameter for powerlaw CCN [#/cm3]
    ccnexpnt = 0.4

    pgam_fixed = 5.

    p3_iparam = p3_iparam_default
    l_p3_turbcoal = .false.
    p3_diss_coef = p3_diss_coef_default
    p3_dissp2_on_dissm2 = p3_dissp2_on_dissm2_default
    p3_lookup_table_dir = p3_lookup_table_dir_default

    lh_microphys_type = "disabled"

    ! The next three lines open the cases model.in file and replace values of
    ! the parameters if they exist in the file.
    open(unit=iunit, file=namelist_file, status='old', action='read')
    read(iunit, nml=microphysics_setting)
    close(unit=iunit)

    if ( l_p3_turbcoal .and. (microphys_scheme /= "p3" .or. p3_iparam /= 1) ) then
       error stop "l_p3_turbcoal requires microphys_scheme = p3 and p3_iparam = 1 (Seifert-Beheng)."
    end if

    if ( p3_diss_coef < 0._core_rknd .or. p3_dissp2_on_dissm2 < 0._core_rknd ) then
       error stop "p3_diss_coef and p3_dissp2_on_dissm2 must be nonnegative."
    end if

    call set_default_silhs_config_flags_api( cluster_allocation_strategy, & ! Out
                                             l_lh_importance_sampling, & ! Out
                                             l_Lscale_vert_avg, & ! Out
                                             l_lh_straight_mc, & ! Out
                                             l_lh_clustered_sampling, & ! Out
                                             l_rcm_in_cloud_k_lh_start, & ! Out
                                             l_random_k_lh_start, & ! Out
                                             l_max_overlap_in_cloud, & ! Out
                                             l_lh_instant_var_covar_src, & ! Out
                                             l_lh_limit_weights, & ! Out
                                             l_lh_var_frac, & ! Out
                                             l_lh_normalize_weights, & ! Out
                                             l_lh_deterministic_test ) ! Out

    ! Read in SILHS parameters, if SILHS is enabled
    if ( trim( lh_microphys_type ) /= "disabled" ) then
      open(unit=iunit, file=namelist_file, status='old', action='read')
      read(iunit, nml=silhs_params_nl)
      close(unit=iunit)

      open(unit=iunit, file=namelist_file, status='old', action='read')
      read(iunit, nml=configurable_silhs_flags_nl)
      close(unit=iunit)
    end if ! trim( lh_microphys_type ) /= "disabled"

    ! These deterministic inputs do not replace the independent importance/start-level draws.
    if ( trim( lh_microphys_type ) /= "disabled" .and. l_lh_deterministic_test ) then
      if ( l_lh_importance_sampling .or. l_random_k_lh_start ) then
        error stop "Deterministic SILHS testing requires importance sampling and random starts disabled"
      end if
    end if

    call initialize_silhs_config_flags_type_api( cluster_allocation_strategy, & ! In
                                                 l_lh_importance_sampling, & ! In
                                                 l_Lscale_vert_avg, & ! In
                                                 l_lh_straight_mc, & ! In
                                                 l_lh_clustered_sampling, & ! In
                                                 l_rcm_in_cloud_k_lh_start, & ! In
                                                 l_random_k_lh_start, & ! In
                                                 l_max_overlap_in_cloud, & ! In
                                                 l_lh_instant_var_covar_src, & ! In
                                                 l_lh_limit_weights, & ! In
                                                 l_lh_var_frac, & ! In
                                                 l_lh_normalize_weights, & ! In
                                                 l_lh_deterministic_test, & ! In
                                                 silhs_config_flags ) ! Out

    vert_decorr_coef_out = vert_decorr_coef

    ! Printing Microphysics inputs
    if ( clubb_at_least_debug_level_api( 1 ) ) then

       ! This will open the cases setup.txt file and append it to include the
       ! parameters in the microphysics_setting namelist. This file was created
       ! and written to from clubb_driver previously.
      if ( l_write_to_file ) open(unit=iunit, file=case_info_file, &
          status='old', action='write', position='append')

         ! Write to file all parameters from the namelist microphysics_seting.
       call write_text( "--------------------------------------------------", &
                        l_write_to_file, iunit )
       call write_text( "&microphysics_setting", l_write_to_file, iunit )
       call write_text( "--------------------------------------------------", &
                        l_write_to_file, iunit )

       call write_text ( "microphys_scheme = " //  microphys_scheme, l_write_to_file, &
                         iunit )
       call write_text ( "l_cloud_sed = ", l_cloud_sed, l_write_to_file, iunit )
       call write_text ( "sigma_g = ", sigma_g, l_write_to_file, iunit )
       call write_text ( "l_graupel = ", l_graupel, l_write_to_file, iunit )
       call write_text ( "l_hail = ", l_hail, l_write_to_file, iunit )
       call write_text ( "l_seifert_beheng = ", l_seifert_beheng, &
                         l_write_to_file, iunit )
       call write_text ( "l_predict_Nc = ", l_predict_Nc, l_write_to_file, iunit )
       call write_text ( "l_const_Nc_in_cloud = ", l_const_Nc_in_cloud, &
                         l_write_to_file, iunit )
       call write_text ( "specify_aerosol = "// specify_aerosol, &
                         l_write_to_file, iunit )
       call write_text ( "l_subgrid_w = ", l_subgrid_w, l_write_to_file, iunit )
       call write_text ( "l_arctic_nucl = ", l_arctic_nucl, l_write_to_file, &
                          iunit )
       call write_text ( "l_cloud_edge_activation = ", &
                         l_cloud_edge_activation, l_write_to_file, iunit )
       call write_text ( "l_fix_pgam = ", l_fix_pgam, l_write_to_file, iunit )
       call write_text ( "l_in_cloud_Nc_diff = ", l_in_cloud_Nc_diff, &
                         l_write_to_file, iunit )
       call write_text ( "l_var_covar_src = ", l_var_covar_src, &
                         l_write_to_file, iunit )
       call write_text ( "l_upwind_diff_sed = ", l_upwind_diff_sed, &
                         l_write_to_file, iunit )
       call write_text ( "lh_microphys_type = " // &
                         trim( lh_microphys_type ), l_write_to_file, iunit )
       call write_text ( "lh_num_samples = ", lh_num_samples, &
                         l_write_to_file, iunit )
       call write_text ( "lh_sequence_length = ", lh_sequence_length, &
                         l_write_to_file, iunit )
       call write_text ( "lh_seed = ", lh_seed, l_write_to_file, iunit )
       call write_text ( "l_fix_w_chi_eta_correlations = ", &
                         l_fix_w_chi_eta_correlations, l_write_to_file, iunit )
       call write_text ( "l_silhs_KK_convergence_adj_mean = ", &
                         l_silhs_KK_convergence_adj_mean, &
                         l_write_to_file, iunit )
       call write_text ( "importance_prob_thresh = ", importance_prob_thresh, l_write_to_file, &
                         iunit )
       call write_text ( "host_dx = ", host_dx, &
                         l_write_to_file, iunit )
       call write_text ( "host_dy = ", host_dy, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_slope%rr = ", &
                         hmp2_ip_on_hmm2_ip_slope%rr, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_slope%ri = ", &
                         hmp2_ip_on_hmm2_ip_slope%ri, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_slope%rs = ", &
                         hmp2_ip_on_hmm2_ip_slope%rs, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_slope%rg = ", &
                         hmp2_ip_on_hmm2_ip_slope%rg, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_slope%Nr = ", &
                         hmp2_ip_on_hmm2_ip_slope%Nr, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_slope%Ni = ", &
                         hmp2_ip_on_hmm2_ip_slope%Ni, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_slope%Ni = ", &
                         hmp2_ip_on_hmm2_ip_slope%Ni, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_slope%Ng = ", &
                         hmp2_ip_on_hmm2_ip_slope%Ng, &
                         l_write_to_file, iunit )
      call write_text ( "hmp2_ip_on_hmm2_ip_intrcpt%rr = ", &
                         hmp2_ip_on_hmm2_ip_intrcpt%rr, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_intrcpt%ri = ", &
                         hmp2_ip_on_hmm2_ip_intrcpt%ri, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_intrcpt%rs = ", &
                         hmp2_ip_on_hmm2_ip_intrcpt%rs, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_intrcpt%rg = ", &
                         hmp2_ip_on_hmm2_ip_intrcpt%rg, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_intrcpt%Nr = ", &
                         hmp2_ip_on_hmm2_ip_intrcpt%Nr, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_intrcpt%Ni = ", &
                         hmp2_ip_on_hmm2_ip_intrcpt%Ni, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_intrcpt%Ni = ", &
                         hmp2_ip_on_hmm2_ip_intrcpt%Ni, &
                         l_write_to_file, iunit )
       call write_text ( "hmp2_ip_on_hmm2_ip_intrcpt%Ng = ", &
                         hmp2_ip_on_hmm2_ip_intrcpt%Ng, &
                         l_write_to_file, iunit )
       call write_text ( "Ncnp2_on_Ncnm2 = ", Ncnp2_on_Ncnm2, &
                         l_write_to_file, iunit )
       call write_text ( "C_evap = ", C_evap, l_write_to_file, iunit )
       call write_text ( "r_0 = ", r_0, l_write_to_file, iunit )
       call write_text ( "microphys_start_time = ", &
                         real( microphys_start_time, kind = core_rknd ), &
                         l_write_to_file, iunit )
       call write_text ( "Nc0_in_cloud = ", Nc0_in_cloud, &
                         l_write_to_file, iunit )
       call write_text ( "ccnconst = ", real(ccnconst, kind = core_rknd), &
                         l_write_to_file, iunit )
       call write_text ( "ccnexpnt = ", real(ccnexpnt, kind = core_rknd), &
                         l_write_to_file, iunit )
       call write_text ( "aer_rm1 = ", real(aer_rm1, kind = core_rknd), &
                         l_write_to_file, iunit )
       call write_text ( "aer_rm2 = ", real(aer_rm2, kind = core_rknd), &
                         l_write_to_file, iunit )
       call write_text ( "aer_n1 = ", real(aer_n1, kind = core_rknd), &
                         l_write_to_file, iunit )
       call write_text ( "aer_n2 = ", real(aer_n2, kind = core_rknd), &
                         l_write_to_file, iunit )
       call write_text ( "aer_sig1 = ", real(aer_sig1, kind = core_rknd), &
                         l_write_to_file, iunit )
       call write_text ( "aer_sig2 = ", real(aer_sig2, kind = core_rknd), &
                         l_write_to_file, iunit )
       call write_text ( "pgam_fixed = ", real(pgam_fixed, kind = core_rknd), &
                         l_write_to_file, iunit )
       call write_text ( "p3_iparam = ", p3_iparam, l_write_to_file, iunit )
       call write_text ( "l_p3_turbcoal = ", l_p3_turbcoal, l_write_to_file, iunit )
       call write_text ( "p3_diss_coef = ", p3_diss_coef, l_write_to_file, iunit )
       call write_text ( "p3_dissp2_on_dissm2 = ", p3_dissp2_on_dissm2, l_write_to_file, iunit )
       call write_text ( "p3_lookup_table_dir = " // trim( p3_lookup_table_dir ), &
                         l_write_to_file, iunit )
       call write_text ( "precip_frac_calc_type = ", precip_frac_calc_type, &
                         l_write_to_file, iunit )

         ! Write to file all SILHS configurable flags from the namelist configurable_silhs_flags_nl
       call write_text( "--------------------------------------------------", &
                        l_write_to_file, iunit )
       call write_text( "&SILHS_setting", l_write_to_file, iunit )
       call write_text( "--------------------------------------------------", &
                        l_write_to_file, iunit )

       call print_silhs_config_flags_api( iunit, silhs_config_flags ) ! Intent(in)

       if ( l_write_to_file ) close(unit=iunit)

    endif ! clubb_at_least_debug_level_api( 1 )

    ! The location of the fields in the hydromet array are arbitrary,
    ! and don't need to be set consistently among schemes so long as
    ! the 'i' indices point to the correct parts of the array.

    ! Only P3 predicts the rime fields
    iiqirim = -1
    iibirim = -1

    select case ( trim( microphys_scheme ) )

    case ( "morrison" )

       iirr = 1
       iiNr = 2

       if ( l_ice_microphys ) then

          iiri = 3
          iiNi = 4
          iirs = 5
          iiNs = 6

          doicemicro = .true.

          if ( l_graupel ) then

             iirg = 7
             iiNg = 8

             hydromet_dim = 8

             dograupel = .true.

          else ! l_graupel disabled

             iirg = -1
             iiNg = -1

             hydromet_dim = 6

             dograupel = .false.

          endif ! l_graupel

       else ! l_ice_microphys disabled

          iirs = -1
          iiri = -1
          iiNs = -1
          iiNi = -1
          iirg = -1
          iiNg = -1

          hydromet_dim = 2

          doicemicro = .false.
          dograupel = .false.

       endif ! l_ice_microphys

       ! Set Nc0 in the Morrison code (module_MP_graupel) based on Nc0_in_cloud
       Nc0 = real( Nc0_in_cloud / cm3_per_m3 ) ! Units on Nc0 are per cm^3

       ! Set flags from the Morrison scheme as in GRAUPEL_INIT
       if ( l_predict_Nc ) then
          dopredictNc = .true.
       else
          dopredictNc = .false.
       endif

       ! Set the mode of aerosol to be used
       select case ( trim( specify_aerosol ) )
       case ( "morrison_no_aerosol" )
          aerosol_mode = morrison_no_aerosol

       case ( "morrison_power_law" )
          aerosol_mode = morrison_power_law

       case ( "morrison_lognormal" )
          aerosol_mode = morrison_lognormal

       case default
          error stop "Unknown Morrison aerosol mode."

       end select

       if ( l_cloud_edge_activation ) then
          docloudedgeactivation = .true.
       else
          docloudedgeactivation = .false.
       endif

       if ( l_arctic_nucl ) then
          doarcticicenucl = .true.
       else
          doarcticicenucl = .false.
       endif

       if ( l_hail ) then
          dohail = .true.
       else
          dohail = .false.
       endif

       if ( l_seifert_beheng ) then
          dosb_warm_rain = .true.
       else
          dosb_warm_rain = .false.
       endif

       if ( l_fix_pgam ) then
          dofix_pgam = .true.
       else
          dofix_pgam = .false.
       endif

       if ( l_subgrid_w ) then
          dosubgridw = .true.
       else
          dosubgridw = .false.
       endif

       if ( l_cloud_sed ) then
          write(fstderr,*) "Morrison microphysics has seperate code for" &
                           //" cloud water sedimentation, therefore " &
                           //"l_cloud_sed should be set to .false."
          error stop "Fatal error."
       endif

       if ( .not. l_fix_w_chi_eta_correlations .and. l_ice_microphys &
            .and. trim( lh_microphys_type ) /= "disabled" ) then
          write(fstderr,*) "The flag l_fix_w_chi_eta_correlations must be" &
                           // " true in order to enable latin hypercube" &
                           // " sampling and ice microphysics."
          write(fstderr,*) "The flag l_ice_microphys must be set" &
                           // " to false to use this option."
          error stop "Fatal error."
       endif

       allocate( l_hydromet_sed(hydromet_dim) )

       ! Sedimentation is handled within the Morrison microphysics
       l_hydromet_sed(:) = .false.

       call GRAUPEL_INIT()

    case ( "p3" )

       if ( l_cloud_sed ) then
          write(fstderr,*) "P3 microphysics sediments cloud water itself," &
                           //" therefore l_cloud_sed should be set to .false."
          error stop "Fatal error."
       endif

       ! P3 has one free ice category instead of snow and graupel
       iirr = 1
       iirs = -1
       iirg = -1

       iiNr = 2
       iiNs = -1
       iiNg = -1

       if ( l_ice_microphys ) then

          iiri    = 3
          iiNi    = 4
          iiqirim = 5
          iibirim = 6

          hydromet_dim = 6

       else

          iiri = -1
          iiNi = -1

          hydromet_dim = 2

       endif

       allocate( l_hydromet_sed(hydromet_dim) )

       ! Sedimentation is handled within the P3 microphysics
       l_hydromet_sed(:) = .false.

       call p3_microphys_init( p3_iparam, p3_lookup_table_dir, l_p3_turbcoal )

    case ( "coamps" )

       if ( .not. l_predict_Nc ) then
          write(fstderr,*) "COAMPS microphysics" &
                           // " does not support l_predict_Nc = F"
          error stop "Fatal Error"
       endif

       iirr = 1
       iirs = 2
       iiri = 3
       iirg = 4

       iiNr = 5
       ! Nsm is computed diagnostically in the subroutine coamps_microphys_driver
       iiNs = -1
       iiNi = 6
       iiNg = -1

       hydromet_dim = 6

       allocate( l_hydromet_sed(hydromet_dim) )

       l_hydromet_sed(iiNr) = .true.
       l_hydromet_sed(iiNi) = .false.

       l_hydromet_sed(iirr) = .true.
       l_hydromet_sed(iirs) = .true.
       l_hydromet_sed(iiri) = .true.
       l_hydromet_sed(iirg) = .true.

    case ( "khairoutdinov_kogan" )

       if ( l_predict_Nc ) then
          write(fstderr,*) "Khairoutdinov-Kogan microphysics" &
                           // " does not support l_predict_Nc = T"
          error stop "Fatal Error"
       endif

       iirr = 1
       iirs = -1
       iiri = -1
       iirg = -1

       iiNr = 2
       iiNs = -1
       iiNi = -1
       iiNg = -1

       hydromet_dim = 2

       allocate( l_hydromet_sed(hydromet_dim) )

       l_hydromet_sed(iirr) = .true.
       l_hydromet_sed(iiNr) = .true.

    case ( "simplified_ice", "none" )

       iirr = -1
       iirs = -1
       iiri = -1
       iirg = -1

       iiNr = -1
       iiNs = -1
       iiNi = -1
       iiNg = -1

       hydromet_dim = 0

       l_predict_Nc = .false.

    case default

       write(fstderr,*) "Unknown microphys_scheme: "// trim( microphys_scheme )
       error stop

    end select

    ! Set up pdf indices, hydromet indicies, hydromet arrays, and hydromet variance ratios
    call init_pdf_hydromet_arrays_api( host_dx, host_dy, hydromet_dim,  & ! intent(in)
                                       iirr, iiNr, iiri, iiNi,          & ! intent(in)
                                       iirs, iiNs, iirg, iiNg,          & ! intent(in)
                                       iiqirim, iibirim,                & ! intent(in)
                                       Ncnp2_on_Ncnm2,                  & ! intent(in)
                                       hm_metadata, pdf_dim,         & ! intent(out)
                                       hmp2_ip_on_hmm2_ip_slope,        & ! optional(in)
                                       hmp2_ip_on_hmm2_ip_intrcpt       ) ! optional(in)

    ! P3 nucleates ice in amounts far below ri_tol, which CLUBB would remove each
    ! timestep, so the ice tolerances are scaled down to P3's smallest ice mass.
    if ( iiqirim > 0 ) then
       hm_metadata%hydromet_tol(iiri)    = hm_metadata%hydromet_tol(iiri) * p3_ice_tol / ri_tol
       hm_metadata%hydromet_tol(iiNi)    = hm_metadata%hydromet_tol(iiNi) * p3_ice_tol / ri_tol
       hm_metadata%hydromet_tol(iiqirim) = hm_metadata%hydromet_tol(iiqirim) * p3_ice_tol / ri_tol
       hm_metadata%hydromet_tol(iibirim) = hm_metadata%hydromet_tol(iibirim) * p3_ice_tol / ri_tol
    endif

    select case ( trim( lh_microphys_type ) )
    case ( "interactive" )
       lh_microphys_type_int = lh_microphys_interactive

    case ( "non-interactive" )
       lh_microphys_type_int = lh_microphys_non_interactive

    case ( "disabled" )
       lh_microphys_type_int = lh_microphys_disabled

    case default
       error stop "Error determining lh_microphys_type"

    end select

    ! Make sure the user didn't select LH sampling using
    ! coamps or simplified_ice microphysics
    if ( ( .not. ( lh_microphys_type_int == lh_microphys_disabled ) ) &
           .and. ( trim( microphys_scheme ) == "coamps" .or. &
                   trim( microphys_scheme ) == "simplified_ice" ) ) then
       error stop "LH sampling can not be enabled when using coamps" &
            // " or simplified_ice microphysics types"
    endif

    ! The P3/LH coupling currently requires prescribed cloud droplet number.
    ! Its predicted-droplet-number budget has not been validated.
    ! Ice samples retain the grid-mean rime fraction and density.
    if ( ( .not. ( lh_microphys_type_int == lh_microphys_disabled ) ) &
           .and. trim( microphys_scheme ) == "p3" &
           .and. l_predict_Nc ) then
       error stop "LH sampling with p3 microphysics requires" &
            // " l_predict_Nc = .false."
    endif

    ! P3 assumes each grid box is fully cloudy or clear and uses no cloud
    ! fraction. Only interactive SILHS samples meet that assumption; otherwise
    ! the microphysics that feeds back runs on partly cloudy grid means.
    if ( trim( microphys_scheme ) == "p3" .and. &
         lh_microphys_type_int /= lh_microphys_interactive ) then
       write(fstderr,*) "=================================================================="
       write(fstderr,*) "WARNING: P3 microphysics is running without interactive SILHS."
       write(fstderr,*) "P3 uses no cloud fraction: it treats each grid box as fully"
       write(fstderr,*) "cloudy, but here it receives CLUBB's partly cloudy grid means."
       write(fstderr,*) "Rain formation and evaporation will likely be wrong. With the"
       write(fstderr,*) "default Seifert and Beheng (2001) scheme, autoconversion is"
       write(fstderr,*) "too small by about the cloud fraction (10x at 10% cloud)."
       write(fstderr,*) "Use lh_microphys_type = ""interactive"" so that P3 runs on SILHS"
       write(fstderr,*) "samples, which are fully cloudy or clear at each level."
       write(fstderr,*) "=================================================================="
    end if

    ! Make sure user hasn't selected l_silhs_KK_convergence_adj_mean when using
    ! a microphysics scheme other than khairoutdinov_kogan (KK)
    if ( l_silhs_KK_convergence_adj_mean .and. &
          trim( microphys_scheme ) /= "khairoutdinov_kogan" ) then
       error stop "l_silhs_KK_convergence_adj_mean requires khairoutdinov_kogan microphysics"
    endif

    !The algorithm for diagnosing the correlations only works with the KK
    !microphysics by now. 
    !<Changes by janhft 02/19/13>
    if ( l_diagnose_correlations &
         .and. ( ( trim( microphys_scheme ) /= "khairoutdinov_kogan" ) &
         .and. ( lh_microphys_type_int == lh_microphys_disabled ) ) ) then
       write(fstderr,*) "Error: The diagnose_corr algorithm only works " &
                        // "for KK microphysics by now."
       error stop
    endif

    if ( ( .not. l_local_kk) .and. &
         ( trim( microphys_scheme ) == "khairoutdinov_kogan" ) .and. &
         ( lh_microphys_type_int == lh_microphys_interactive ) ) then
       write(fstderr,*) "Error:  KK upscaled microphysics " &
                        // "(l_local_kk = .false.) and interactive Latin " &
                        // "Hypercube (lh_microphys_type = interactive) " &
                        // "are incompatible."
       error stop
    endif

    if ( l_morr_xp2_mc .and. &
         ( lh_microphys_type_int /= lh_microphys_disabled ) ) then
       write(fstderr,*) "Error:  The code to include the effects of rain " &
                        // "evaporation on rtp2 and thlp2 in Morrison " &
                        // "microphysics (l_morr_xp2_mc = .true.) and " &
                        // "Latin Hypercube are incompatible."
       error stop
    endif

    if ( l_morr_xp2_mc .and. l_var_covar_src ) then
       write(fstderr,*) "Error: The code l_morr_xp2_mc and " &
                        // "l_var_covar_src are incompatible, since " &
                        // "they both are used to determine the effect " &
                        // "of microphysics on variances."
       error stop
    endif

    if ( l_morr_xp2_mc .and. l_evaporate_cold_rcm ) then
       write(fstderr,*) "Error: l_morr_xp2_mc and l_evaporate_cold_rcm " &
                        //  "are currently incompatible."
       error stop
    endif

    ! Allocate and set the arrays containing the correlations.
    allocate(corr_array_n_cloud(pdf_dim,pdf_dim))
    allocate(corr_array_n_below(pdf_dim,pdf_dim))


    inquire( file = corr_file_cloud, exist = l_corr_file_1_exist )
    inquire( file = corr_file_below, exist = l_corr_file_2_exist )

    if ( len_trim(corr_file_cloud) > 0 .or. len_trim(corr_file_below) > 0 ) then
      if ( .not. (l_corr_file_1_exist .and. l_corr_file_2_exist) ) then
        write(fstderr,*) 'Cannot open configured correlation files: ', &
                         trim(corr_file_cloud), ' and ', trim(corr_file_below)
        error stop 'Missing configured correlation input'
      end if
    end if

    if ( l_corr_file_1_exist .and. l_corr_file_2_exist ) then

      allocate( corr_array_n_cloud_in(pdf_dim,pdf_dim) )
      allocate( corr_array_n_below_in(pdf_dim,pdf_dim) )

      call read_correlation_matrix( iunit, trim( corr_file_cloud ), & ! In
                                    pdf_dim, hm_metadata,                & ! In
                                    corr_array_n_cloud_in )                ! Out

      call read_correlation_matrix( iunit, trim( corr_file_below ), & ! In
                                    pdf_dim, hm_metadata,                & ! In
                                    corr_array_n_below_in )                ! Out

      call setup_corr_varnce_array_api( pdf_dim, hm_metadata,                  & ! In
                                        l_fix_w_chi_eta_correlations,           & ! In
                                        corr_array_n_cloud, corr_array_n_below, & ! Out
                                        corr_array_n_cloud_in,                  & ! Optional In
                                        corr_array_n_below_in )                  ! Optional In

      deallocate( corr_array_n_cloud_in, corr_array_n_below_in )

    else

      call setup_corr_varnce_array_api( pdf_dim, hm_metadata,                  & ! In
                                        l_fix_w_chi_eta_correlations,           & ! In
                                        corr_array_n_cloud, corr_array_n_below ) ! Out

    end if

    ! Print the in-cloud and below-cloud actual (real-space) correlation arrays.
    ! This should only be done when zeta_vrnce_rat = 0.  Even when this is true,
    ! it is still possible to have a correlation that is other than these
    ! values.  The code that sets component in-precip means and variances of
    ! hydrometeors has an emergency situation (where one component mean is
    ! being pushed negative) that requires a different hm_sigma2_on_mu than
    ! hmp2_ip_on_hmm2_ip * omicron.  These printed arrays should be used as a
    ! GUIDE.  I still recommend using the GrADS or netCDF output file.
    if ( clubb_at_least_debug_level_api( 1 ) &
         .and. abs(clubb_params(izeta_vrnce_rat)) < eps &
         .and. trim( microphys_scheme ) /= "none" ) then

       ! Allocate variables.
       allocate( sigma2_on_mu2_ip_cloud(pdf_dim) )
       allocate( sigma2_on_mu2_ip_below(pdf_dim) )
       allocate( sigma_x_n_cloud(pdf_dim) )
       allocate( sigma_x_n_below(pdf_dim) )
       allocate( corr_array_cloud(pdf_dim,pdf_dim) )
       allocate( corr_array_below(pdf_dim,pdf_dim) )

       ! Initialize variables.
       sigma2_on_mu2_ip_cloud(pdf_dim) = zero
       sigma2_on_mu2_ip_below(pdf_dim) = zero
       sigma_x_n_cloud = zero
       sigma_x_n_below = zero
       corr_array_cloud = zero
       corr_array_below = zero

       ! Ncn:  sigma_Ncn_i^2/mu_Ncn_i^2
       if ( .not. l_const_Nc_in_cloud ) then
          sigma2_on_mu2_ip_cloud(hm_metadata%iiPDF_Ncn) = hm_metadata%Ncnp2_on_Ncnm2
          sigma2_on_mu2_ip_below(hm_metadata%iiPDF_Ncn) = hm_metadata%Ncnp2_on_Ncnm2
       else
          sigma2_on_mu2_ip_cloud(hm_metadata%iiPDF_Ncn) = zero
          sigma2_on_mu2_ip_below(hm_metadata%iiPDF_Ncn) = zero
       endif
       ! Ncn:  sigma_Ncn_i_n
       sigma_x_n_cloud(hm_metadata%iiPDF_Ncn) &
       = stdev_L2N( sigma2_on_mu2_ip_cloud(hm_metadata%iiPDF_Ncn) )
       sigma_x_n_below(hm_metadata%iiPDF_Ncn) = sigma_x_n_cloud(hm_metadata%iiPDF_Ncn)

       ! Loop over all hydrometeors.
       do ivar = hm_metadata%iiPDF_Ncn+1, pdf_dim, 1
          ! Hydrometeor sigma_hm_i^2/mu_hm_i^2
          sigma2_on_mu2_ip_cloud(ivar) &
          = clubb_params(iomicron) &
            * hm_metadata%hmp2_ip_on_hmm2_ip(pdf2hydromet_idx(ivar,hm_metadata))
          sigma2_on_mu2_ip_below(ivar) = sigma2_on_mu2_ip_cloud(ivar)
          ! Hydrometeor sigma_hm_i_n
          sigma_x_n_cloud(ivar) = stdev_L2N( sigma2_on_mu2_ip_cloud(ivar) )
          sigma_x_n_below(ivar) = sigma_x_n_cloud(ivar)
       enddo ! i = 1, hydromet_dim, 1

       ! Calculate the correlations given the normal space correlations.
       call denorm_transform_corr( 1, one_lev, pdf_dim, hm_metadata, &
                                   sigma_x_n_cloud, sigma_x_n_below, &
                                   sigma2_on_mu2_ip_cloud, &
                                   sigma2_on_mu2_ip_below, &
                                   corr_array_n_cloud, &
                                   corr_array_n_below, &
                                   corr_array_cloud, corr_array_below )

       call mirror_lower_triangular_matrix( pdf_dim, corr_array_cloud(:,:) )
       call mirror_lower_triangular_matrix( pdf_dim, corr_array_below(:,:) )

       ! Print the correlation arrays to the screen.
       write(fstdout,'(1x,A)') "Correlation array (approximate); in cloud:"
       do ivar = 1, pdf_dim, 1
          write(fstdout,'(12F7.3)') corr_array_cloud(ivar,:)
       enddo ! ivar = 1, pdf_dim, 1

       write(fstdout,'(1x,A)') "Correlation array (approximate); below cloud:"
       do ivar = 1, pdf_dim, 1
          write(fstdout,'(12F7.3)') corr_array_below(ivar,:)
       enddo ! ivar = 1, pdf_dim, 1

       ! This will open the cases setup.txt file and append it to include the
       ! parameters in the microphysics_setting namelist. This file was created
       ! and written to from clubb_driver previously.
       if ( l_write_to_file ) then

          open( unit=iunit, file=case_info_file, status='old', action='write', &
                position='append' )

          write(iunit,'(1x,A)') "Correlation array (approximate); in cloud:"
          do ivar = 1, pdf_dim, 1
             write(iunit,'(12F7.3)') corr_array_cloud(ivar,:)
          enddo ! ivar = 1, pdf_dim, 1

          write(iunit,'(1x,A)') "Correlation array (approximate); below cloud:"
          do ivar = 1, pdf_dim, 1
             write(iunit,'(12F7.3)') corr_array_below(ivar,:)
          enddo ! ivar = 1, pdf_dim, 1

          close( unit=iunit )

       endif ! l_write_to_file

       ! Deallocate variables.
       deallocate( sigma2_on_mu2_ip_cloud )
       deallocate( sigma2_on_mu2_ip_below )
       deallocate( sigma_x_n_cloud )
       deallocate( sigma_x_n_below )
       deallocate( corr_array_cloud )
       deallocate( corr_array_below )

    endif ! clubb_at_least_debug_level_api( 1 )
          ! and zeta_vrnce_rat = 0
          ! and microphys_scheme /= "none"


    return

  end subroutine init_microphys

  !=============================================================================
  subroutine cleanup_microphys( )

    ! Description:
    ! De-allocate arrays used by the microphysics

    ! References:
    ! None
    !-----------------------------------------------------------------------

    use parameters_microphys, only: &
        l_hydromet_sed

    implicit none

    intrinsic :: allocated

    ! ---- Begin Code ----

    if ( allocated( l_hydromet_sed ) ) then
       deallocate( l_hydromet_sed )
    endif

    return

  end subroutine cleanup_microphys

  !=============================================================================

end module microphys_init_cleanup
