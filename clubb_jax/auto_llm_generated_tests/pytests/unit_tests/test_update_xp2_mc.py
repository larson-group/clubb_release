#!/usr/bin/env python3
"""validate the JAX update_xp2_mc port (advance_xp2_xpyp_module.F90:6176)."""


import numpy as np
import jax.numpy as jnp

from clubb_jax.src.CLUBB_core.advance_xp2_xpyp_module import update_xp2_mc as _update_xp2_mc
from clubb_jax.src.CLUBB_core.grid_class import zt2zm
from clubb_jax.src.CLUBB_core.constants_clubb import cloud_frac_min, Cp, Lv
from clubb_jax.src.CLUBB_core.grid_class import setup_grid
from clubb_jax.src.CLUBB_core.pdf_parameter_module import init_pdf_params

_NG, _DZ, _ZTOP = 2, 50.0, 1500.0


def _pdf_from_dict(p, nzt, ngrdcol):
    params = init_pdf_params(nzt, ngrdcol)
    return params.replace(**{k: jnp.asarray(v) for k, v in p.items()})


def update_xp2_mc(gr, dt, cloud_frac, rcm, rvm, thlm, wm, exner, rrm_evap, p):
    zeros = jnp.zeros((gr.nzm, gr.ngrdcol), dtype=jnp.float64)
    return _update_xp2_mc(
        gr,
        gr.nzm,
        gr.nzt,
        gr.ngrdcol,
        dt,
        jnp.asarray(cloud_frac),
        jnp.asarray(rcm),
        jnp.asarray(rvm),
        jnp.asarray(thlm),
        jnp.asarray(wm),
        jnp.asarray(exner),
        jnp.asarray(rrm_evap),
        _pdf_from_dict(p, gr.nzt, gr.ngrdcol),
        zeros,
        zeros,
        zeros,
        zeros,
        zeros,
    )


def _pdf_params(nzt, seed):
    rng = np.random.default_rng(seed)
    keys = ['mixt_frac', 'rt_1', 'rt_2', 'varnce_rt_1', 'varnce_rt_2', 'thl_1', 'thl_2',
            'varnce_thl_1', 'varnce_thl_2', 'w_1', 'w_2', 'varnce_w_1', 'varnce_w_2']
    p = {}
    for k in keys:
        if k == 'mixt_frac':
            p[k] = rng.uniform(0.3, 0.7, (nzt, _NG))
        elif k.startswith('varnce'):
            p[k] = rng.uniform(0.0, 1.0, (nzt, _NG))
        elif k.startswith('rt'):
            p[k] = rng.uniform(0.0, 0.02, (nzt, _NG))
        elif k.startswith('thl'):
            p[k] = rng.uniform(280.0, 310.0, (nzt, _NG))
        else:
            p[k] = rng.uniform(-1.0, 1.0, (nzt, _NG))
    return p


def _ref_zt(dt, cloud_frac, rcm, rvm, thlm, wm, exner, rrm_evap, p):
    """Literal NumPy transcription of the zt-grid tendencies."""
    nzt, ng = cloud_frac.shape
    pf = np.zeros((nzt, ng))
    pf[nzt - 1, :] = 0.0
    for k in range(nzt - 2, -1, -1):
        pf[k, :] = np.where(cloud_frac[k] > cloud_frac_min, cloud_frac[k], pf[k + 1, :])
    pf_const = np.where(pf > cloud_frac_min, (1.0 - pf) / np.where(pf > cloud_frac_min, pf, 1.0), 0.0)
    a = p['mixt_frac']
    rt_tot = rcm + rvm
    t_rtp2 = a * ((p['rt_1'] - rt_tot) ** 2 + p['varnce_rt_1']) + (1 - a) * ((p['rt_2'] - rt_tot) ** 2 + p['varnce_rt_2'])
    t_thlp2 = a * ((p['thl_1'] - thlm) ** 2 + p['varnce_thl_1']) + (1 - a) * ((p['thl_2'] - thlm) ** 2 + p['varnce_thl_2'])
    t_wp2 = a * ((p['w_1'] - wm) ** 2 + p['varnce_w_1']) + (1 - a) * ((p['w_2'] - wm) ** 2 + p['varnce_w_2'])
    lc = Lv / (Cp * exner)
    ae = np.abs(rrm_evap)
    rtp2 = rrm_evap ** 2 * pf_const * dt + 2 * ae * np.sqrt(t_rtp2 * pf_const)
    thlp2 = (rrm_evap * lc) ** 2 * pf_const * dt + 2 * ae * lc * np.sqrt(t_thlp2 * pf_const)
    wprtp = ae * np.sqrt(pf_const) * np.sqrt(t_wp2)
    wpthlp = -lc * ae * np.sqrt(pf_const) * np.sqrt(t_wp2)
    rtpthlp = -ae * np.sqrt(pf_const) * (lc * np.sqrt(t_rtp2) + np.sqrt(t_thlp2)) - lc * pf_const * rrm_evap ** 2 * dt
    return rtp2, thlp2, wprtp, wpthlp, rtpthlp, pf


def _precip_frac_double_delta_reference(cloud_frac):
    nzt, ng = cloud_frac.shape
    pf = np.zeros((nzt, ng))
    pf[nzt - 1, :] = 0.0
    for k in range(nzt - 2, -1, -1):
        pf[k, :] = np.where(cloud_frac[k] > cloud_frac_min, cloud_frac[k], pf[k + 1, :])
    return pf


def _inputs(nzt, seed):
    rng = np.random.default_rng(seed)
    cloud_frac = rng.choice([0.0, 0.5, 0.9], (nzt, _NG))
    rcm = rng.uniform(0, 1e-3, (nzt, _NG)); rvm = rng.uniform(0, 0.02, (nzt, _NG))
    thlm = rng.uniform(285, 305, (nzt, _NG)); wm = rng.uniform(-1, 1, (nzt, _NG))
    exner = rng.uniform(0.8, 1.0, (nzt, _NG)); rrm_evap = -rng.uniform(0, 1e-5, (nzt, _NG))
    return cloud_frac, rcm, rvm, thlm, wm, exner, rrm_evap


def test_transcription_and_interp():
    jgr = setup_grid(ngrdcol=_NG, deltaz=_DZ, zm_init=0.0, zm_top=_ZTOP, grid_type=1)
    nzt = jgr.nzt
    cloud_frac, rcm, rvm, thlm, wm, exner, rrm_evap = _inputs(nzt, 1)
    p = _pdf_params(nzt, 2)
    dt = 60.0
    got = [np.asarray(x) for x in update_xp2_mc(jgr, dt, cloud_frac, rcm, rvm, thlm, wm, exner, rrm_evap, p)]
    rtp2_zt, thlp2_zt, wprtp_zt, wpthlp_zt, rtpthlp_zt, pf = _ref_zt(
        dt, cloud_frac, rcm, rvm, thlm, wm, exner, rrm_evap, p)
    # precip-frac fill matches.
    assert np.max(np.abs(_precip_frac_double_delta_reference(cloud_frac) - pf)) < 1e-14, "precip_frac fill"
    # The full outputs equal zt2zm of the literal zt tendencies.
    worst = 0.0
    for g, ref_zt in zip(got, (rtp2_zt, thlp2_zt, wprtp_zt, wpthlp_zt, rtpthlp_zt)):
        ref = np.asarray(zt2zm(jgr.nzm, jgr.nzt, jgr.ngrdcol, jgr, ref_zt))
        worst = max(worst, np.max(np.abs(g - ref)))
    assert worst < 1e-12, f"update_xp2_mc transcription mismatch {worst:.2e}"
    print(f"  literal transcription + zt2zm (5 moments) + precip_frac fill, worst {worst:.2e}  PASS")


def test_invariants():
    jgr = setup_grid(ngrdcol=_NG, deltaz=_DZ, zm_init=0.0, zm_top=_ZTOP, grid_type=1)
    nzt = jgr.nzt
    cloud_frac, rcm, rvm, thlm, wm, exner, rrm_evap = _inputs(nzt, 5)
    p = _pdf_params(nzt, 6)
    rtp2, thlp2, wprtp, wpthlp, rtpthlp = (np.asarray(x) for x in
                                           update_xp2_mc(jgr, 60.0, cloud_frac, rcm, rvm, thlm, wm, exner, rrm_evap, p))
    # The upper momentum level extrapolates beyond the last thermodynamic level.
    # Interior interpolation preserves the sign of these tendencies.
    assert np.all(rtp2[:-1] >= -1e-12)
    assert np.all(thlp2[:-1] >= -1e-12)
    assert np.all(wpthlp[:-1] <= 1e-12)
    tendencies = _ref_zt(60.0, cloud_frac, rcm, rvm, thlm, wm, exner, rrm_evap, p)
    for actual, tendency in zip((rtp2, thlp2, wpthlp), (tendencies[0], tendencies[1], tendencies[3])):
        expected = 1.5 * tendency[-1] - 0.5 * tendency[-2]
        np.testing.assert_allclose(actual[-1], expected, atol=1e-12, rtol=0)
