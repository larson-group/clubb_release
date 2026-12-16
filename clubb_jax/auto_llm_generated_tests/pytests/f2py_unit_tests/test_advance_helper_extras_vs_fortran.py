"""Check JAX advance_helper_module ports (smoothing, Richardson/stability, averaging,
radiative-variance and splat helpers) against Fortran."""

from clubb_jax.auto_llm_generated_tests.pytests.f2py_unit_test_helpers import call_jax_from_fortran_arrays
from input.scripts.create_case_namelist import create_case_namelist_file

import os

import jax.numpy as jnp
import numpy as np
import pytest

import clubb_python.CLUBB_core.advance_helper as fortran

from utilities.output_paths import REPO_ROOT as _REPO_ROOT

from clubb_jax.auto_llm_generated_tests.pytests.f2py_unit_test_helpers import max_abs_diff, max_rel_diff, setup_matching_grids
from clubb_jax.src.CLUBB_core.advance_helper_module import (
    smooth_min as _smooth_min,
    smooth_max as _smooth_max,
    calc_xpwp as _calc_xpwp,
    calc_stability_correction as _calc_stability_correction,
    calc_Ri_zm as _calc_Ri_zm,
    vertical_avg as _vertical_avg,
    vertical_integral as _vertical_integral,
    calc_brunt_vaisala_freq_sqd as _calc_brunt_vaisala_freq_sqd,
    calculate_thlp2_rad as _calculate_thlp2_rad,
    Lscale_width_vert_avg as _Lscale_width_vert_avg,
    wp23_term_splat_lhs as _wp23_term_splat_lhs,
    compute_Cx_fnc_Richardson as _compute_Cx_fnc_Richardson,
)
from clubb_jax.src.CLUBB_core.grid_class import setup_grid
from clubb_jax.src.CLUBB_core.parameter_indices import ilambda0_stability_coef
from clubb_jax.src.CLUBB_core.parameters_tunable import init_clubb_params

_ROOT = str(_REPO_ROOT)
_TUNABLE_PARAMS = str(create_case_namelist_file("bomex"))
_NG, _DZ, _ZTOP = 2, 40.0, 1200.0


def _smooth_dims(a, b):
    shape_a = getattr(a, "shape", ())
    shape_b = getattr(b, "shape", ())
    shape = shape_a if len(shape_a) > 0 else shape_b
    if len(shape) >= 2:
        return shape[1], shape[0]
    return shape[0] if len(shape) == 1 else 1, 1


def smooth_min(a, b, coef):
    nz, ngrdcol = _smooth_dims(a, b)
    return call_jax_from_fortran_arrays(_smooth_min, nz, ngrdcol, a, b, coef)


def smooth_max(a, b, coef):
    nz, ngrdcol = _smooth_dims(a, b)
    return call_jax_from_fortran_arrays(_smooth_max, nz, ngrdcol, a, b, coef)


def calc_xpwp(Km_zm, xm, invrs_dzm):
    Km_zm = jnp.asarray(Km_zm, dtype=jnp.float64)
    xm = jnp.asarray(xm, dtype=jnp.float64)
    invrs_dzm = jnp.asarray(invrs_dzm, dtype=jnp.float64)
    nzm = Km_zm.shape[-1]
    ngrdcol = 1 if Km_zm.ndim == 1 else Km_zm.shape[0]
    # Supply the existing kernel's grid field; the test adapter does no flux arithmetic.
    gr = setup_grid(ngrdcol, 1.0, 0.0, float(nzm - 1))
    gr = gr._replace(invrs_dzm=jnp.broadcast_to(invrs_dzm, (ngrdcol, nzm)).T)
    return call_jax_from_fortran_arrays(_calc_xpwp, nzm, xm.shape[-1], ngrdcol, gr, Km_zm, xm)


def calc_stability_correction(brunt_vaisala_freq_sqd, Lscale_zm, em, clubb_params):
    ngrdcol, nzm = np.asarray(brunt_vaisala_freq_sqd).shape
    return call_jax_from_fortran_arrays(_calc_stability_correction,
        nzm,
        ngrdcol,
        brunt_vaisala_freq_sqd,
        Lscale_zm,
        em,
        clubb_params[:, ilambda0_stability_coef],
    )


def calc_Ri_zm(bv_freq_sqd, shear, lim_bv, lim_shear):
    ngrdcol, nzm = np.asarray(bv_freq_sqd).shape
    return call_jax_from_fortran_arrays(_calc_Ri_zm, nzm, ngrdcol, bv_freq_sqd, shear, lim_bv, lim_shear)


def vertical_avg(rho_ds, field, dz):
    return call_jax_from_fortran_arrays(_vertical_avg, 1, len(rho_ds), jnp.asarray(rho_ds)[None, :], jnp.asarray(field)[None, :], jnp.asarray(dz)[None, :])[0]


def vertical_integral(rho_ds, field, dz):
    return call_jax_from_fortran_arrays(_vertical_integral, 1, len(rho_ds), jnp.asarray(rho_ds)[None, :], jnp.asarray(field)[None, :], jnp.asarray(dz)[None, :])[0]


def calc_brunt_vaisala_freq_sqd(
    thlm,
    exner,
    rtm,
    rcm,
    p_in_Pa,
    thvm,
    ice_supersat_frac,
    bv_efold,
    T0,
    l_use_thvm_in_bv_freq,
    l_brunt_vaisala_freq_moist,
    l_modify_limiters_for_cnvg_test,
    gr,
):
    from clubb_jax.src.CLUBB_core.saturation import SATURATION_FLATAU
    return call_jax_from_fortran_arrays(_calc_brunt_vaisala_freq_sqd,
        gr.nzm,
        gr.nzt,
        gr.ngrdcol,
        gr,
        thlm,
        exner,
        rtm,
        rcm,
        p_in_Pa,
        thvm,
        ice_supersat_frac,
        SATURATION_FLATAU,
        l_brunt_vaisala_freq_moist,
        l_use_thvm_in_bv_freq,
        l_modify_limiters_for_cnvg_test,
        bv_efold,
        T0,
    )


def calculate_thlp2_rad(rcm, thlprcp, radht, clubb_params, gr):
    return call_jax_from_fortran_arrays(_calculate_thlp2_rad,
        gr.ngrdcol,
        gr.nzm,
        gr.nzt,
        gr,
        rcm,
        thlprcp,
        radht,
        clubb_params,
        jnp.zeros((gr.ngrdcol, gr.nzm), dtype=jnp.float64),
    )


def wp23_term_splat_lhs(
    brunt_vaisala_freq_sqd_mixed,
    Lscale_zm,
    rho_ds_zm,
    C_wp2_splat,
    below_grnd_val,
    gr,
):
    del below_grnd_val
    return call_jax_from_fortran_arrays(_wp23_term_splat_lhs,
        gr.nzm,
        gr.nzt,
        gr.ngrdcol,
        gr,
        C_wp2_splat,
        brunt_vaisala_freq_sqd_mixed,
        Lscale_zm,
        rho_ds_zm,
    )


def compute_Cx_fnc_Richardson(
    brunt_vaisala_freq_sqd,
    brunt_vaisala_freq_sqd_mixed,
    ddzt_umvm_sqd,
    clubb_params,
    l_use_shear_Richardson,
    l_modify_limiters_for_cnvg_test,
    gr,
):
    return call_jax_from_fortran_arrays(_compute_Cx_fnc_Richardson,
        gr.nzm,
        gr.nzt,
        gr.ngrdcol,
        gr,
        jnp.zeros((gr.ngrdcol, gr.nzm), dtype=jnp.float64),
        ddzt_umvm_sqd,
        jnp.ones((gr.ngrdcol, gr.nzm), dtype=jnp.float64),
        brunt_vaisala_freq_sqd,
        brunt_vaisala_freq_sqd_mixed,
        clubb_params,
        l_use_shear_Richardson,
        l_modify_limiters_for_cnvg_test,
    )


def test_smooth_min_f2py():
    import clubb_f2py
    rng = np.random.default_rng(2)
    a = rng.standard_normal((_NG, 6))
    b = 0.37
    coef = 1e-2
    ref = np.asarray(clubb_f2py.f2py_smooth_min_array_scalar(a, b, coef))
    got = np.asarray(smooth_min(a, b, coef))
    d = max_abs_diff("advance_helper_extras", got, ref)
    # The single elementwise JAX smooth_min also covers the Fortran scalar+array generic-interface branch.
    d_sa = max_abs_diff("advance_helper_extras", np.asarray(smooth_min(b, a, coef)), np.asarray(clubb_f2py.f2py_smooth_min_scalar_array(b, a, coef)))
    assert d < 1e-13 and d_sa < 1e-13, f"smooth_min f2py mismatch (array_scalar {d:.2e}, scalar_array {d_sa:.2e})"


def test_smooth_max_f2py():
    """smooth_max (advance_helper_module.F90) — the complement of smooth_min: 0.5*((a+b)+sqrt((a-b)^2+coef^2)),
    a differentiable approximation of max used by clip_explicit / mixing_length. The single elementwise JAX
    smooth_max covers BOTH Fortran generic-interface branches (input_var1 array + scalar, and scalar + array),
    so validate against both f2py oracles."""
    import clubb_f2py
    rng = np.random.default_rng(7)
    worst_as = worst_sa = 0.0
    for _ in range(20):
        a = rng.standard_normal((_NG, 6))
        b = float(rng.uniform(-2.0, 2.0)); coef = float(rng.uniform(1e-3, 1.0))
        # array + scalar
        worst_as = max(worst_as, float(max_abs_diff("advance_helper_extras", np.asarray(smooth_max(jnp.asarray(a), b, coef)), np.asarray(clubb_f2py.f2py_smooth_max_array_scalar(a, b, coef)))))
        # scalar + array (smooth_max is symmetric, but the Fortran has a distinct generic-interface routine)
        worst_sa = max(worst_sa, float(max_abs_diff("advance_helper_extras", np.asarray(smooth_max(b, jnp.asarray(a), coef)), np.asarray(clubb_f2py.f2py_smooth_max_scalar_array(b, a, coef)))))
        assert np.all(np.asarray(smooth_max(jnp.asarray(a), b, coef)) >= np.maximum(a, b) - 1e-9), \
            "smooth_max must be >= max"
    assert worst_as < 1e-13, f"smooth_max_array_scalar f2py mismatch {worst_as:.2e}"
    assert worst_sa < 1e-13, f"smooth_max_scalar_array f2py mismatch {worst_sa:.2e}"


def test_compute_Cx_fnc_Richardson_f2py():
    """compute_Cx_fnc_Richardson (advance_helper_module.F90) — the Cx(Richardson-number) closure coefficient (C7/C11
    stability dependence). The f2py signature carries `Lscale_zm`/`rho_ds_zm` for an optional vertical average, but the
    Fortran hardcodes `l_Cx_fnc_Richardson_vert_avg = .false.` → those args are DEAD; the JAX (which omits them) bit-
    matches with dummy values. Validate the PRODUCTION path `l_modify_limiters_for_cnvg_test=False` for both
    `l_use_shear_Richardson` values. NB: the convergence-test branch (`l_modify_limiters_for_cnvg_test=True`, a non-
    production debug flag) **segfaults the f2py oracle** (a Fortran-side issue in that branch), so it stays case-level
    only — same oracle-crash class as precip_fraction/update_xp2_mc."""
    jgr, fgr = setup_matching_grids(_NG, _DZ, _DZ * 14)
    nzm, ng = jgr.zm.shape; nzt = nzm - 1
    cp = np.asarray(call_jax_from_fortran_arrays(init_clubb_params, ng, filename=_TUNABLE_PARAMS))
    rng = np.random.default_rng(0)
    worst = 0.0
    for shear in (False, True):
        for _ in range(10):
            bvf = rng.uniform(-1e-3, 1e-3, (ng, nzm)); bvfm = rng.uniform(-1e-3, 1e-3, (ng, nzm))
            ddz = rng.uniform(0.0, 1e-3, (ng, nzm))
            lscale = rng.uniform(10.0, 500.0, (ng, nzm)); rho = rng.uniform(0.5, 1.2, (ng, nzm))  # dead args
            j = np.asarray(compute_Cx_fnc_Richardson(jnp.asarray(bvf), jnp.asarray(bvfm), jnp.asarray(ddz),
                                                     jnp.asarray(cp), l_use_shear_Richardson=shear,
                                                     l_modify_limiters_for_cnvg_test=False, gr=jgr))
            f = np.asarray(fortran.compute_cx_fnc_richardson(nzm, nzt, ng, fgr, lscale, ddz, rho, bvf, bvfm, cp,
                                                             shear, False))
            worst = max(worst, float(max_abs_diff("advance_helper_extras", j, f)))
    assert worst < 1e-12, f"compute_Cx_fnc_Richardson f2py mismatch {worst:.2e}"


def test_calc_xpwp_f2py():
    jgr, fgr = setup_matching_grids(_NG, _DZ, _ZTOP)
    nzm, ng = jgr.zm.shape
    nzt = nzm - 1
    rng = np.random.default_rng(7)
    Km_zm = np.abs(rng.standard_normal((ng, nzm))) + 0.1
    xm = rng.standard_normal((ng, nzt))
    ref = np.asarray(fortran.calc_xpwp(nzm, nzt, ng, fgr, Km_zm.copy(), xm.copy()))
    got = np.asarray(calc_xpwp(Km_zm, xm, np.asarray(jgr.invrs_dzm.T)))
    # Compare the interior levels the Fortran sets (k=1..nzm-2, 0-based).
    d = max_abs_diff("advance_helper_extras", got[:, 1:nzm - 1], ref[:, 1:nzm - 1])
    assert d < 1e-11, f"calc_xpwp f2py mismatch {d:.2e}"


def test_stability_and_Ri_f2py():
    """calc_stability_correction (1 + min(lambda0·N²·Lscale²/em, 3)) and calc_Ri_zm (max(N²,lim)/max(shear,lim)) —
    pure advance_helper routines with no dedicated f2py test. Bit-shadow vs the Fortran oracle."""
    import clubb_f2py
    rng = np.random.default_rng(6)
    npar = max(ilambda0_stability_coef + 1, 80)
    sworst = rworst = 0.0
    for _ in range(40):
        ng, nzm = 2, 10
        bv = rng.uniform(-1e-3, 1e-2, (ng, nzm)); ls = rng.uniform(10.0, 500.0, (ng, nzm))
        em = rng.uniform(1e-3, 1.0, (ng, nzm)); lam0 = rng.uniform(0.5, 3.0, (ng,))
        cp = np.zeros((ng, npar)); cp[:, ilambda0_stability_coef] = lam0
        sj = np.asarray(calc_stability_correction(jnp.asarray(bv), jnp.asarray(ls), jnp.asarray(em), jnp.asarray(cp)))
        sf = np.asarray(clubb_f2py.f2py_calc_stability_correction(bv, ls, em, lam0))
        sworst = max(sworst, float(max_abs_diff("advance_helper_extras", sj, sf)))
        shear = rng.uniform(0.0, 1e-2, (ng, nzm))
        rj = np.asarray(calc_Ri_zm(jnp.asarray(bv), jnp.asarray(shear), 1e-4, 1e-6))
        rf = np.asarray(clubb_f2py.f2py_calc_ri_zm(bv, shear, 1e-4, 1e-6))
        rworst = max(rworst, float(max_abs_diff("advance_helper_extras", rj, rf)))
    assert sworst < 1e-12, f"calc_stability_correction f2py mismatch {sworst:.2e}"
    assert rworst < 1e-12, f"calc_Ri_zm f2py mismatch {rworst:.2e}"


def test_vertical_avg_integral_f2py():
    """Density-weighted vertical_avg = sum(field·rho·dz)/sum(rho·dz) and vertical_integral = sum(field·rho·dz)
    (advance_helper_module.F90) vs the Fortran oracle — pure column reductions, previously untested."""
    from clubb_python import clubb_api
    rng = np.random.default_rng(8)
    aworst = iworst = 0.0
    for _ in range(40):
        nz = 12
        rho = rng.uniform(0.3, 1.2, nz); fld = rng.uniform(-5.0, 5.0, nz); dz = rng.uniform(20.0, 80.0, nz)
        aworst = max(aworst, max_abs_diff("vertical_avg", float(vertical_avg(rho, fld, dz)),
                                           clubb_api.vertical_avg(1, nz, rho[None, :], fld[None, :], dz[None, :]).item()))
        vi_j = float(vertical_integral(rho, fld, dz)); vi_f = clubb_api.vertical_integral(1, nz, rho[None, :], fld[None, :], dz[None, :]).item()
        iworst = max(iworst, max_rel_diff("vertical_integral", vi_j, vi_f, 1.0))
    assert aworst < 1e-12, f"vertical_avg f2py mismatch {aworst:.2e}"
    assert iworst < 1e-12, f"vertical_integral f2py rel mismatch {iworst:.2e}"


def test_brunt_vaisala_f2py():
    """calc_brunt_vaisala_freq_sqd (N² = (g/thv)·d(thv)/dz, dry/moist + thvm/thlm branches; returns sqd/_mixed/_smth)
    vs the Fortran oracle across all 4 l_use_thvm × l_moist flag combinations, on a stretched grid (the f2py uses a
    module-global grid set to the JAX grid heights)."""
    from clubb_jax.src.CLUBB_core.saturation import SATURATION_FLATAU
    jgr, fgr = setup_matching_grids(_NG, _DZ, _ZTOP)
    nzm, ng = jgr.zm.shape; nzt = nzm - 1
    rng = np.random.default_rng(5)
    thlm = rng.uniform(290.0, 320.0, (ng, nzt)); exner = rng.uniform(0.8, 1.0, (ng, nzt))
    rtm = rng.uniform(1e-3, 1.5e-2, (ng, nzt)); rcm = rng.uniform(0.0, 5e-4, (ng, nzt))
    p = rng.uniform(7e4, 1e5, (ng, nzt)); thvm = thlm * (1.0 + 0.6 * rtm)
    isf = rng.uniform(0.0, 0.3, (ng, nzt)); bv_efold = np.full(ng, 5.0); T0 = 300.0
    worst = 0.0
    for lthvm in (False, True):
        for lmoist in (False, True):
            jr = calc_brunt_vaisala_freq_sqd(jnp.asarray(thlm), jnp.asarray(exner), jnp.asarray(rtm), jnp.asarray(rcm),
                jnp.asarray(p), jnp.asarray(thvm), jnp.asarray(isf), jnp.asarray(bv_efold), T0, lthvm, lmoist, False, jgr)
            fr = fortran.calc_brunt_vaisala_freq_sqd(nzm, nzt, ng, fgr, thlm, exner, rtm, rcm, p, thvm, isf,
                SATURATION_FLATAU, lmoist, lthvm, False, bv_efold, T0)
            worst = max(worst, max(float(max_abs_diff("advance_helper_extras", np.asarray(jr[i]), np.asarray(fr[i]))) for i in range(3)))
    assert worst < 1e-12, f"calc_brunt_vaisala_freq_sqd f2py mismatch {worst:.2e}"


def test_calculate_thlp2_rad_f2py():
    """calculate_thlp2_rad (advance_helper_module.F90 — radiative-cooling contribution to the thlp2 forcing, gated
    by l_calc_thlp2_rad which most cases leave off → otherwise unexercised). The JAX returns the increment; the f2py
    adds it to an input thlp2_forcing, so passing zeros recovers the increment."""
    jgr, fgr = setup_matching_grids(_NG, _DZ, _ZTOP)
    nzm, ng = jgr.zm.shape; nzt = nzm - 1
    cp = np.asarray(call_jax_from_fortran_arrays(init_clubb_params, ng, filename=_TUNABLE_PARAMS))
    rng = np.random.default_rng(3)
    worst = 0.0
    for _ in range(20):
        rcm = rng.uniform(0.0, 1e-3, (ng, nzt)); rcm[rcm < 3e-4] = 0.0   # mix of cloudy / clear levels
        thlprcp = rng.uniform(-1e-2, 1e-2, (ng, nzm)); radht = rng.uniform(-1e-4, 1e-4, (ng, nzt))
        jr = np.asarray(calculate_thlp2_rad(jnp.asarray(rcm), jnp.asarray(thlprcp), jnp.asarray(radht),
                                            jnp.asarray(cp), jgr))
        fr = np.asarray(fortran.calculate_thlp2_rad(ng, nzm, nzt, fgr, rcm, thlprcp, radht, cp,
                                                    np.zeros((ng, nzm))))
        worst = max(worst, float(max_abs_diff("advance_helper_extras", jr, fr)))
    assert worst < 1e-12, f"calculate_thlp2_rad f2py mismatch {worst:.2e}"


@pytest.mark.parametrize("smth_type, dz", [(2, _DZ), (2, 10.0), (2, 5.0), (1, _DZ)])
def test_Lscale_width_vert_avg_f2py(smth_type, dz):
    """Compare density-weighted averages with Fortran for fixed and variable widths.

    At 10 m spacing the sixth neighbor lies exactly at the 60 m boundary.
    At 5 m spacing levels beyond that neighbor also contribute.
    """
    jgr, fgr = setup_matching_grids(_NG, dz, _ZTOP)
    nzm, ng = jgr.zm.shape
    rng = np.random.default_rng(2)
    worst = 0.0
    for _ in range(15):
        vp = rng.uniform(-1.0, 1.0, (ng, nzm))
        rho = rng.uniform(0.5, 1.2, (ng, nzm))
        ls = rng.uniform(10.0, 900.0, (ng, nzm))
        jl = np.asarray(call_jax_from_fortran_arrays(
            _Lscale_width_vert_avg, nzm, ng, jgr, smth_type, vp, ls, rho, 0.0,
        ))
        fl = np.asarray(fortran.lscale_width_vert_avg(nzm, ng, fgr, smth_type, vp, ls, rho, 0.0))
        assert jl.shape == fl.shape == (ng, nzm)
        worst = max(worst, float(max_abs_diff("advance_helper_extras", jl, fl)))
    assert worst < 1e-12, f"Lscale_width_vert_avg f2py mismatch {worst:.2e}"


def test_wp23_term_splat_lhs_f2py():
    """wp23_term_splat_lhs (advance_helper_module.F90) — the LHS coefficients of the wp2/wp3 splatting terms (the
    vertically-averaged, clipped, smoothed Brunt-Vaisala frequency × C_wp2_splat). The Fortran hardcodes the
    below-ground value 0.01 for the vertical average, so the JAX is called with below_grnd_val=0.01. vs the f2py
    oracle."""
    jgr, fgr = setup_matching_grids(_NG, _DZ, _ZTOP)
    nzm, ng = jgr.zm.shape; nzt = nzm - 1
    rng = np.random.default_rng(2)
    worst = 0.0
    for _ in range(15):
        bv = rng.uniform(-1e-3, 1e-2, (ng, nzm)); ls = rng.uniform(10.0, 500.0, (ng, nzm))
        rho = rng.uniform(0.5, 1.2, (ng, nzm)); cspl = np.full(ng, 2.0)
        js = wp23_term_splat_lhs(jnp.asarray(bv), jnp.asarray(ls), jnp.asarray(rho), jnp.asarray(cspl), 0.01, jgr)
        fs = fortran.wp23_term_splat_lhs(nzm, nzt, ng, fgr, cspl, bv, ls, rho)
        worst = max(worst, max(float(max_abs_diff("advance_helper_extras", np.asarray(js[k]), np.asarray(fs[k]))) for k in range(2)))
    assert worst < 1e-12, f"wp23_term_splat_lhs f2py mismatch {worst:.2e}"
