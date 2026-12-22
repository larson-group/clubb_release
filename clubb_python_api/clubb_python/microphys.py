"""User-facing wrappers for microphysics routines (src/Microphys)."""

from numpy import asfortranarray as f_arr

import clubb_f2py

from clubb_python.derived_types.grid_class import Grid
from clubb_python.derived_types.grid_class_converter import set_fortran_grid


def cloud_drop_sed(nzm: int, nzt: int, ngrdcol: int, gr: Grid, rcm, Ncm, rho_zm, rho, exner,
                   sigma_g: float, rcm_mc, thlm_mc):
    """Add cloud droplet sedimentation to the rcm and thlm microphysics tendencies."""
    set_fortran_grid(gr)
    return clubb_f2py.f2py_cloud_drop_sed(
        f_arr(rcm), f_arr(Ncm), f_arr(rho_zm), f_arr(rho), f_arr(exner), float(sigma_g),
        f_arr(rcm_mc), f_arr(thlm_mc), nzm=int(nzm), nzt=int(nzt), ngrdcol=int(ngrdcol))


def p3_set_options(iparam_host: int, log_turbcoal: bool, iso16_kern: int, log_so16_scc: bool,
                   so16_epsfac: float):
    """Set P3's warm-rain module options (module_mp_p3), read by p3_init and p3_main."""
    clubb_f2py.f2py_p3_set_options(int(iparam_host), bool(log_turbcoal), int(iso16_kern),
                                   bool(log_so16_scc), float(so16_epsfac))


def p3_init(lookup_file_dir: str, nCat: int, trplMomI: bool, model: str):
    """Initialize P3 and return its status. As in Fortran, only the first call in a
    process initializes."""
    return clubb_f2py.f2py_p3_init(str(lookup_file_dir), int(nCat), bool(trplMomI), str(model))


def p3_main(qc, nc, qr, nr, th_old, th, qv_old, qv, dt, qitot, qirim, nitot, birim, ssat, uzpl,
            pres, dzq, it, n_diag_2d, n_diag_3d, log_predictNc, typeDiags_ON, model,
            clbfact_dep, clbfact_sub, debug_on, scpf_on, scpf_pfrac, scpf_resfact,
            l_types=False, zitot=None, l_vis=False, l_hail=False, diss=None):
    """Run P3's p3_main on (ni, nk) columns with (ni, nk, nCat) ice fields.

    The optional arguments of p3_main are passed when requested: l_types for the
    precipitation types and qi_type, zitot for 3-moment ice, l_vis for the
    visibilities, l_hail for diag_dhmax, diag_lami and diag_mui, and diss.
    Returns a dict of the updated inout arrays and the outputs under their
    Fortran names.
    """
    f32 = lambda a: f_arr(a, dtype="float32")
    l_zitot = zitot is not None
    l_diss = diss is not None
    zitot = f32(zitot) if l_zitot else f_arr(0.0 * f32(qitot))
    diss = f32(diss) if l_diss else f_arr(0.0 * f32(qc))
    values = clubb_f2py.f2py_p3_main(
        int(n_diag_2d), int(n_diag_3d), *(f32(a) for a in (qc, nc, qr, nr, th_old, th, qv_old,
                                                            qv)),
        float(dt), *(f32(a) for a in (qitot, qirim, nitot, birim, ssat, uzpl, pres, dzq)),
        int(it), bool(log_predictNc), bool(typeDiags_ON), str(model), float(clbfact_dep),
        float(clbfact_sub), bool(debug_on), bool(scpf_on), float(scpf_pfrac),
        float(scpf_resfact), bool(l_types), l_zitot, bool(l_vis), bool(l_hail), l_diss, zitot,
        diss)
    names = ("qc", "nc", "qr", "nr", "th_old", "th", "qv_old", "qv", "qitot", "qirim", "nitot",
             "birim", "ssat", "zitot", "prt_liq", "prt_sol", "diag_ze", "diag_effc", "diag_effi",
             "diag_vmi", "diag_di", "diag_rhoi", "diag_2d", "diag_3d", "SCF_out", "prt_types",
             "qi_type", "diag_vis", "diag_hail")
    return dict(zip(names, values))
