"""Focused checks of module_mp_p3.py parts that the Fortran comparison cannot isolate.

- The multi-category and 3-moment lookup interpolations read the right table
  axis for each index (on tables linear in each axis, the interpolation is
  exact).
- icecat_destination returns the source's four cases.
- compute_mu_3moment flags the source's stop as NaN; G_of_mu and maxHailSize
  follow their definitions.
- compute_SCPF from the top down (kdir = -1) equals the bottom-up result on the
  reversed column.
- p3_main for 'GEM' level order equals the 'WRF' result on reversed levels, and
  returns an error status for GEM without typeDiags_ON, as the source does.
- mp_p3_wrapper_wrf equals p3_main on each j slab, and mp_p3_wrapper_gem runs
  its substeps and diagnostics.

The p3_main and wrapper checks need the 2-moment lookup table (skipped with the
missing path named otherwise); the others set the module constants they use.
"""

import os
from pathlib import Path

import numpy as np
import pytest
import jax.numpy as jnp

from clubb_jax.auto_llm_generated_tests.pytests.p3_reference import make_p3_inputs
from clubb_jax.src.Microphys.P3_microphys import module_mp_p3 as p3

_TABLE_1_2MOM = "p3_lookupTable_1.dat-2momI_v5.1.6_oldDimax"


def _linear_table(shape, coefficients):
    """Table whose entry at 1-based indices n is sum(c_d * n_d)."""
    grids = np.meshgrid(*[np.arange(1, size + 1) for size in shape], indexing="ij")
    return sum(c * g for c, g in zip(coefficients, grids)).astype(np.float32)


def test_colli_interpolation_reads_each_axis(monkeypatch):
    shape = (p3.iisize, p3.rimsize, p3.densize, p3.iisize, p3.rimsize, p3.densize)
    coefficients = (1.0, 10.0, 100.0, 1000.0, 1.0e4, 1.0e5)
    table = _linear_table(shape, coefficients)
    monkeypatch.setattr(p3, "itabcolli1", table)
    monkeypatch.setattr(p3, "itabcolli2", 2.0 * table)
    # (dumic, dumiic, dumjjc, dumi, dumii, dumjj) and their positions
    idx = (7, 2, 3, 11, 1, 2)
    pos = (7.25, 2.5, 3.75, 11.5, 1.125, 2.875)
    expected = sum(c * w for c, w in zip(coefficients, pos))
    for index, factor in ((1, 1.0), (2, 2.0)):
        # arguments (dumjjc, dumiic, dumic, dumjj, dumii, dumi, index, dum1c, dum4c, dum5c,
        # dum1, dum4, dum5)
        proc = p3.access_lookup_table_colli(
            *(jnp.int32(idx[d]) for d in (2, 1, 0, 5, 4, 3)), index,
            *(jnp.float32(w) for w in pos))
        np.testing.assert_allclose(float(proc), factor * expected, rtol=1.0e-6)


def test_3mom_interpolation_reads_each_axis(monkeypatch):
    coefficients = (1.0, 10.0, 100.0, 1000.0)
    shape = (p3.zsize, p3.densize, p3.rimsize, p3.isize)
    table = np.stack([_linear_table(shape, coefficients) * (n + 1)
                      for n in range(p3.tabsize_3mom)], axis=-1)
    monkeypatch.setattr(p3, "itab_3mom", table)
    coll_shape = (p3.zsize, p3.densize, p3.rimsize, p3.isize, p3.rcollsize)
    coll_coefficients = coefficients + (1.0e4,)
    coll = np.stack([_linear_table(coll_shape, coll_coefficients) * (n + 1)
                     for n in range(p3.colltabsize)], axis=-1)
    monkeypatch.setattr(p3, "itabcoll_3mom", coll)

    dumzz, dumjj, dumii, dumi, dumj = 40, 3, 2, 17, 9
    dum6, dum5, dum4, dum1, dum3 = 40.5, 3.25, 2.75, 17.125, 9.625
    proc = p3.access_lookup_table_3mom(dumzz, dumjj, dumii, dumi, 12, jnp.float32(dum1),
                                       jnp.float32(dum4), jnp.float32(dum5), jnp.float32(dum6))
    expected = 12.0 * (dum6 + 10.0 * dum5 + 100.0 * dum4 + 1000.0 * dum1)
    np.testing.assert_allclose(float(proc), expected, rtol=1.0e-6)

    proc = p3.access_lookup_table_coll_3mom(dumzz, dumjj, dumii, dumj, dumi, 2,
                                            jnp.float32(dum1), jnp.float32(dum3),
                                            jnp.float32(dum4), jnp.float32(dum5),
                                            jnp.float32(dum6))
    expected = 2.0 * (dum6 + 10.0 * dum5 + 100.0 * dum4 + 1000.0 * dum1 + 1.0e4 * dum3)
    np.testing.assert_allclose(float(proc), expected, rtol=1.0e-6)


def test_icecat_destination_cases():
    f = np.float32
    deltaD = f(500.0e-6)
    D_nuc = jnp.full((4,), 10.0e-6, jnp.float32)
    # levels: all empty; all full; partly full and close; partly full and far
    Qi = [jnp.array([0.0, 1.0e-4, 1.0e-4, 0.0], jnp.float32),
          jnp.array([0.0, 1.0e-4, 0.0, 1.0e-4], jnp.float32)]
    Di = [jnp.array([0.0, 800.0e-6, 300.0e-6, 0.0], jnp.float32),
          jnp.array([0.0, 100.0e-6, 0.0, 900.0e-6], jnp.float32)]
    dest = np.asarray(p3.icecat_destination(Qi, Di, D_nuc, deltaD))
    # case 1 -> category 1; case 2 -> smallest diff (2); case 3a -> closest full (1);
    # case 3b -> first empty (1)
    np.testing.assert_array_equal(dest, [0, 1, 0, 0])


def test_compute_mu_3moment_and_G_of_mu():
    assert float(p3.G_of_mu(jnp.float32(0.0))) == pytest.approx(20.0)
    mom0 = jnp.float32(1.0e5)
    mom3 = jnp.float32(1.0e-6)
    for mu in (1.0, 4.0, 8.0):
        mom6 = p3.G_of_mu(jnp.float32(mu)) * mom3 ** 2 / mom0
        assert float(p3.compute_mu_3moment(mom0, mom3, mom6, p3.mu_i_max)) == pytest.approx(mu, abs=0.3)
    # G >= 20 gives mu = 0, G < 1.23 gives mu_max, and mom3 <= 1e-20 (a stop in the source) NaN
    assert float(p3.compute_mu_3moment(mom0, mom3, 30.0 * mom3 ** 2 / mom0, p3.mu_i_max)) == 0.0
    assert float(p3.compute_mu_3moment(mom0, mom3, 1.1 * mom3 ** 2 / mom0, p3.mu_i_max)) == 20.0
    assert np.isnan(float(p3.compute_mu_3moment(mom0, jnp.float32(1.0e-21), mom3, p3.mu_i_max)))


def test_maxHailSize():
    rho = jnp.full((2,), 1.0, jnp.float32)
    qit = jnp.full((2,), 5.0e-3, jnp.float32)
    qim = jnp.array([1.0e-3, 4.5e-3], jnp.float32)  # rime fractions 0.2 and 0.9
    nit = jnp.full((2,), 1.0e3, jnp.float32)
    size = np.asarray(p3.maxHailSize(rho, qit, qim, nit, rho, jnp.float32(500.0),
                                     jnp.float32(0.0)))
    assert size[0] == 0.0
    assert 0.0 < size[1] <= 0.2 and size[1] / 1.0e-3 == pytest.approx(round(size[1] / 1.0e-3))


def test_compute_scpf_top_down_equals_reversed(monkeypatch):
    monkeypatch.setattr(p3, "qsmall", np.float32(1.0e-14), raising=False)
    rng = np.random.default_rng(3)
    nk = 12
    pres = np.linspace(100000.0, 30000.0, nk).astype(np.float32)
    qsi = rng.uniform(5.0e-3, 1.0e-2, nk).astype(np.float32)
    qv = (qsi * rng.uniform(0.8, 1.05, nk)).astype(np.float32)
    qcond = np.where(rng.uniform(size=nk) < 0.5, 1.0e-4, 0.0).astype(np.float32)
    qprec = np.where(rng.uniform(size=nk) < 0.5, 1.0e-5, 0.0).astype(np.float32)
    for quick in (False, True):
        up = p3.compute_SCPF(*(jnp.asarray(a) for a in (qcond, qprec, qv, qsi, pres)),
                             nk - 1, 0, 1, True, 0.5, 1.0, quick)
        down = p3.compute_SCPF(*(jnp.asarray(a[::-1]) for a in (qcond, qprec, qv, qsi, pres)),
                               0, nk - 1, -1, True, 0.5, 1.0, quick)
        for a, b in zip(up, down):
            np.testing.assert_array_equal(np.asarray(a), np.asarray(b)[::-1])
        assert np.asarray(up[0])[-1] == 0.0  # the top level keeps its initial zero
    off = p3.compute_SCPF(*(jnp.asarray(a) for a in (qcond, qprec, qv, qsi, pres)),
                          nk - 1, 0, 1, False, 0.5, 1.0, False)
    np.testing.assert_array_equal(np.asarray(off[0]), 1.0)


@pytest.fixture
def p3_2mom(monkeypatch):
    search = [Path(path) for path in os.environ.get("CLUBB_P3_TABLE_DIRS", "").split(":") if path]
    search.append(Path("/home/pub/p3_microphys_input_table"))
    table_dirs = [path for path in search if (path / _TABLE_1_2MOM).is_file()]
    if not table_dirs:
        pytest.skip(f"P3 lookup table {_TABLE_1_2MOM} not found in {[str(p) for p in search]}")
    monkeypatch.setattr(p3, "iparam_host", 3)
    monkeypatch.setattr(p3, "log_turbcoal", False)
    monkeypatch.setattr(p3, "is_init", False)
    assert p3.p3_init(str(table_dirs[0]), 1, False) == 0


def test_p3_main_gem_equals_wrf_reversed(p3_2mom):
    wrf_args, _ = make_p3_inputs(1, nk=10, ncol=3, typeDiags_ON=True)
    gem_args, _ = make_p3_inputs(1, nk=10, ncol=3, model="GEM", typeDiags_ON=True)
    types = dict(prt_drzl=True, prt_rain=True, prt_crys=True, prt_snow=True, prt_grpl=True,
                 prt_pell=True, prt_hail=True, prt_sndp=True, qi_type=True, diag_vis=True,
                 diag_vis1=True, diag_vis2=True, diag_vis3=True)
    wrf = p3.p3_main(*wrf_args, **types)
    gem = p3.p3_main(*gem_args, **types)
    for name, value in wrf.items():
        if name in ("th_old", "qv_old"):  # only WRF saves the final state as the old one
            continue
        value = np.asarray(value)
        other = np.asarray(gem[name])
        if value.ndim >= 2:
            other = other[..., ::-1, :]
        np.testing.assert_array_equal(value, other, err_msg=name)

    no_types = list(gem_args)
    no_types[26] = False  # typeDiags_ON
    assert int(p3.p3_main(*no_types)["global_status"]) == p3.STATUS_ERROR


def test_wrapper_wrf_equals_p3_main(p3_2mom):
    nk, ni, nj = 8, 3, 2
    slabs = [make_p3_inputs(1, nk=nk, ncol=ni, seed=seed)[0] for seed in range(nj)]

    def field(position, category=False):
        stacked = np.stack([np.asarray(s[position]) for s in slabs], axis=-1)
        return jnp.asarray(stacked[0] if category else stacked)

    zeros2 = jnp.zeros((ni, nj), jnp.float32)
    out = p3.mp_p3_wrapper_wrf(
        field(5), field(7), field(0), field(2), field(3), field(4), field(6), field(15),
        field(15), field(16), field(14), 60.0, 5, zeros2, zeros2, zeros2, zeros2, zeros2, 1,
        1, ni, 1, nj, 1, nk, 1, ni, 1, nj, 1, nk, 1, ni, 1, nj, 1, nk,
        *(jnp.zeros((nk, ni, nj), jnp.float32) for _ in range(6)),
        field(9, True), field(11, True), field(10, True), field(12, True), nc_3d=field(1),
        p3diag_3d=True)
    for j, args in enumerate(slabs):
        direct = p3.p3_main(*args)
        for name, key in (("qc_3d", "qc"), ("qr_3d", "qr"), ("th_3d", "th"), ("qv_3d", "qv"),
                          ("nc_3d", "nc"), ("diag_zdbz_3d", "diag_ze")):
            np.testing.assert_array_equal(np.asarray(out[name])[..., j],
                                          np.asarray(direct[key]), err_msg=name)
        np.testing.assert_array_equal(np.asarray(out["qi1_3d"])[..., j],
                                      np.asarray(direct["qitot"])[0])
        np.testing.assert_allclose(
            np.asarray(out["rainncv"])[:, j],
            (np.asarray(direct["prt_liq"]) + np.asarray(direct["prt_sol"])) * 1000.0 * 60.0,
            rtol=1.0e-6)
    assert int(out["global_status"]) == p3.STATUS_OK


def test_wrapper_gem_substeps(p3_2mom):
    nk, ni = 8, 3
    args, _ = make_p3_inputs(1, nk=nk, ncol=ni, model="GEM")
    qc, nc, qr, nr, th_old, th, qv_old, qv = args[:8]
    qitot, qirim, nitot, birim, ssat, uzpl, pres, dzq = args[9:17]
    psfc = np.asarray(pres)[-1]
    sigma = np.asarray(pres) / psfc
    exner = (np.asarray(pres) * 1.0e-5) ** 0.286
    temp = np.asarray(th) * exner
    gz = np.cumsum(np.asarray(dzq)[::-1], axis=0)[::-1]
    end_status, out = p3.mp_p3_wrapper_gem(
        jnp.asarray(qv_old), jnp.asarray(qv), jnp.asarray(np.asarray(th_old) * exner),
        jnp.asarray(temp), 120.0, 60.0, jnp.asarray(uzpl), jnp.asarray(psfc), jnp.asarray(gz),
        jnp.asarray(sigma), 3, 1, ni, nk, jnp.asarray(qc), jnp.asarray(nc), jnp.asarray(qr),
        jnp.asarray(nr), 1, 1, 4, 1.0, 1.0, False, False, 0.0, 0.0,
        jnp.asarray(qitot[0]), jnp.asarray(qirim[0]), jnp.asarray(nitot[0]),
        jnp.asarray(birim[0]))
    assert end_status == p3.STATUS_OK
    for name in ("temp", "qc", "qr", "qitot_1", "prt_liq", "prt_sol", "diag_slw", "diag_vis"):
        assert np.all(np.isfinite(np.asarray(out[name]))), name
    np.testing.assert_array_equal(np.asarray(out["diag_Zec"]),
                                  np.max(np.asarray(out["diag_Zet"]), axis=0))
