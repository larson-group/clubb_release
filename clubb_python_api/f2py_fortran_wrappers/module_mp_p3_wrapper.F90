! module_mp_p3_wrapper.F90 — wrappers for module module_mp_p3 (src/Microphys/P3_microphys)
!
! P3 uses default REAL (single precision). Optional arguments of p3_main are
! passed through allocatable locals: an unallocated actual argument is absent
! (Fortran 2008), so the logical switches select which ones p3_main receives.

subroutine f2py_p3_set_options(iparam_host_in, log_turbcoal_in, iso16_kern_in, &
    log_so16_scc_in, so16_epsfac_in)

  use module_mp_p3, only: iparam_host, log_turbcoal, iso16_kern, log_so16_scc, so16_epsfac

  implicit none

  integer, intent(in) :: iparam_host_in, iso16_kern_in
  logical, intent(in) :: log_turbcoal_in, log_so16_scc_in
  real, intent(in) :: so16_epsfac_in

  iparam_host = iparam_host_in
  log_turbcoal = log_turbcoal_in
  iso16_kern = iso16_kern_in
  log_so16_scc = log_so16_scc_in
  so16_epsfac = so16_epsfac_in

end subroutine f2py_p3_set_options


subroutine f2py_p3_init(lookup_file_dir, ncat, trplmomi, model, stat)

  use module_mp_p3, only: p3_init

  implicit none

  character(len=*), intent(in) :: lookup_file_dir, model
  integer, intent(in) :: ncat
  logical, intent(in) :: trplmomi
  integer, intent(out) :: stat

  call p3_init(lookup_file_dir, ncat, trplmomi, model=model, stat=stat, abort_on_err=.false., &
               dowr=.false.)

end subroutine f2py_p3_init


subroutine f2py_p3_main(ni, nk, ncat, n_diag_2d, n_diag_3d, qc, nc, qr, nr, th_old, th, &
    qv_old, qv, dt, qitot, qirim, nitot, birim, ssat, uzpl, pres, dzq, it, log_predictnc, &
    typediags_on, model, clbfact_dep, clbfact_sub, debug_on, scpf_on, scpf_pfrac, &
    scpf_resfact, l_types, l_zitot, l_vis, l_hail, l_diss, zitot, diss, prt_liq, prt_sol, &
    diag_ze, diag_effc, diag_effi, diag_vmi, diag_di, diag_rhoi, diag_2d, diag_3d, scf_out, &
    prt_types, qi_type, diag_vis, diag_hail)

  use module_mp_p3, only: p3_main, n_qiType

  implicit none

  integer, intent(in) :: ni, nk, ncat, n_diag_2d, n_diag_3d, it
  real, dimension(ni, nk), intent(inout) :: qc, nc, qr, nr, th_old, th, qv_old, qv, ssat
  real, dimension(ni, nk, ncat), intent(inout) :: qitot, qirim, nitot, birim, zitot
  real, dimension(ni, nk), intent(in) :: uzpl, pres, dzq, diss
  real, intent(in) :: dt, clbfact_dep, clbfact_sub, scpf_pfrac, scpf_resfact
  logical, intent(in) :: log_predictnc, typediags_on, debug_on, scpf_on
  ! Switches for the optional arguments: precipitation types and qi_type, zitot
  ! (3-moment ice), visibilities, the hail/PSD diagnostics, and diss
  logical, intent(in) :: l_types, l_zitot, l_vis, l_hail, l_diss
  character(len=*), intent(in) :: model
  real, dimension(ni), intent(out) :: prt_liq, prt_sol
  real, dimension(ni, nk), intent(out) :: diag_ze, diag_effc, scf_out
  real, dimension(ni, nk, ncat), intent(out) :: diag_effi, diag_vmi, diag_di, diag_rhoi
  real, dimension(ni, n_diag_2d), intent(out) :: diag_2d
  real, dimension(ni, nk, n_diag_3d), intent(out) :: diag_3d
  ! prt_drzl, prt_rain, prt_crys, prt_snow, prt_grpl, prt_pell, prt_hail, prt_sndp
  real, dimension(ni, 8), intent(out) :: prt_types
  real, dimension(ni, nk, 6), intent(out) :: qi_type
  ! diag_vis, diag_vis1, diag_vis2, diag_vis3
  real, dimension(ni, nk, 4), intent(out) :: diag_vis
  ! diag_dhmax, diag_lami, diag_mui
  real, dimension(ni, nk, ncat, 3), intent(out) :: diag_hail

  real, dimension(:), allocatable :: drzl, rain, crys, snow, grpl, pell, hail, sndp
  real, dimension(:,:,:), allocatable :: qitype, zi, dhmax, lami, mui
  real, dimension(:,:), allocatable :: vis, vis1, vis2, vis3, dissip

  if (l_types) then
    allocate(drzl(ni), rain(ni), crys(ni), snow(ni), grpl(ni), pell(ni), hail(ni), sndp(ni))
    allocate(qitype(ni, nk, n_qiType))
  end if
  if (l_zitot) then
    allocate(zi(ni, nk, ncat))
    zi = zitot
  end if
  if (l_vis) allocate(vis(ni, nk), vis1(ni, nk), vis2(ni, nk), vis3(ni, nk))
  if (l_hail) allocate(dhmax(ni, nk, ncat), lami(ni, nk, ncat), mui(ni, nk, ncat))
  if (l_diss) then
    allocate(dissip(ni, nk))
    dissip = diss
  end if

  call p3_main(qc, nc, qr, nr, th_old, th, qv_old, qv, dt, qitot, qirim, nitot, birim, ssat, &
               uzpl, pres, dzq, it, prt_liq, prt_sol, 1, ni, 1, nk, ncat, diag_ze, diag_effc, &
               diag_effi, diag_vmi, diag_di, diag_rhoi, n_diag_2d, diag_2d, n_diag_3d, &
               diag_3d, log_predictnc, typediags_on, model, clbfact_dep, clbfact_sub, &
               debug_on, scpf_on, scpf_pfrac, scpf_resfact, scf_out, prt_drzl=drzl, &
               prt_rain=rain, prt_crys=crys, prt_snow=snow, prt_grpl=grpl, prt_pell=pell, &
               prt_hail=hail, prt_sndp=sndp, qi_type=qitype, zitot=zi, diag_vis=vis, &
               diag_vis1=vis1, diag_vis2=vis2, diag_vis3=vis3, diag_dhmax=dhmax, &
               diag_lami=lami, diag_mui=mui, diss=dissip)

  prt_types = 0.
  qi_type = 0.
  diag_vis = 0.
  diag_hail = 0.
  if (l_types) then
    prt_types(:,1) = drzl
    prt_types(:,2) = rain
    prt_types(:,3) = crys
    prt_types(:,4) = snow
    prt_types(:,5) = grpl
    prt_types(:,6) = pell
    prt_types(:,7) = hail
    prt_types(:,8) = sndp
    qi_type = qitype
  end if
  if (l_zitot) zitot = zi
  if (l_vis) then
    diag_vis(:,:,1) = vis
    diag_vis(:,:,2) = vis1
    diag_vis(:,:,3) = vis2
    diag_vis(:,:,4) = vis3
  end if
  if (l_hail) then
    diag_hail(:,:,:,1) = dhmax
    diag_hail(:,:,:,2) = lami
    diag_hail(:,:,:,3) = mui
  end if

end subroutine f2py_p3_main
