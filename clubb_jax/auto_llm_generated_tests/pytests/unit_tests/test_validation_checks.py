#!/usr/bin/env python3
"""validate the ported CLUBB check routines."""


import numpy as np
import pytest

from clubb_jax.src.CLUBB_core.corr_varnce_module import assert_corr_symmetric
from clubb_jax.src.CLUBB_core.numerical_check import (
    sfc_varnce_check, length_check, pdf_closure_check, rad_check, invalid_model_arrays,
)
from clubb_jax.src.CLUBB_core.pdf_parameter_module import init_pdf_params


def test_assert_corr_symmetric_behavior():
    n = 5
    rng = np.random.default_rng(2)
    lower = rng.uniform(-0.5, 0.5, (n, n))
    sym = (np.tril(lower, -1)).T + (np.tril(lower, -1)).T.T + np.eye(n)   # symmetric, unit diagonal
    assert assert_corr_symmetric(sym) is True, "valid symmetric unit-diagonal matrix rejected"
    # Asymmetric (perturb one off-diagonal beyond tol)
    asym = sym.copy(); asym[1, 0] += 1e-3
    assert assert_corr_symmetric(asym) is False, "asymmetric matrix accepted"
    # Within tolerance (perturb below tol) → still accepted
    near = sym.copy(); near[1, 0] += 5e-7; near[0, 1] += 0.0
    assert assert_corr_symmetric(near) is True, "within-tol asymmetry wrongly rejected"
    # Non-unit diagonal
    nd = sym.copy(); nd[2, 2] = 0.9
    assert assert_corr_symmetric(nd) is False, "non-unit-diagonal matrix accepted"
    print("  assert_corr_symmetric: symmetric+unit-diag PASS / asym + non-unit-diag FAIL  PASS")


def test_sfc_varnce_check_behavior():
    ng = 1
    ok = dict(wp2_sfc=0.3, up2_sfc=0.2, vp2_sfc=0.2, thlp2_sfc=0.5, rtp2_sfc=1e-6, rtpthlp_sfc=1e-4)
    assert sfc_varnce_check(0, **ok) is True, "all-finite surface variances rejected"
    bad = dict(ok); bad['thlp2_sfc'] = np.nan
    assert sfc_varnce_check(0, **bad) is False, "NaN thlp2_sfc accepted"
    inf = dict(ok); inf['wp2_sfc'] = np.inf
    assert sfc_varnce_check(0, **inf) is False, "Inf wp2_sfc accepted"
    # scalar fields finite but a NaN passive scalar with sclr_dim>0
    assert sfc_varnce_check(1, sclrp2_sfc=np.array([np.nan]), sclrprtp_sfc=np.array([0.0]),
                            sclrpthlp_sfc=np.array([0.0]), **ok) is False, "NaN scalar variance accepted"
    print("  sfc_varnce_check: all-finite PASS / NaN+Inf FAIL (incl. passive scalars)  PASS")


def test_length_check_behavior():
    g = np.ones(8)
    assert length_check(g, g, g) is True, "all-finite mixing lengths rejected"
    assert length_check(g, np.array([np.nan] + [1.0] * 7), g) is False, "NaN Lscale_up accepted"
    assert length_check(g, g, np.array([np.inf] + [1.0] * 7)) is False, "Inf Lscale_down accepted"
    print("  length_check: all-finite PASS / NaN+Inf FAIL  PASS")


def test_pdf_closure_check_behavior():
    """Check complete column fields, including later-column passive scalars."""
    ngrdcol, nz = 4, 10
    pp = init_pdf_params(nz, ngrdcol)
    shape = (nz, ngrdcol)
    closure = dict(wp4=np.zeros(shape), wp2rtp=np.zeros(shape), rcm=np.zeros(shape), crt_1=np.ones(shape))
    assert pdf_closure_check(closure, pp, sclr_dim=0) is True, "all-finite pdf_closure outputs rejected"
    bad = dict(closure)
    bad['rcm'] = np.zeros(shape)
    bad['rcm'][-1, -1] = np.nan
    assert pdf_closure_check(bad, pp, sclr_dim=0) is False, "NaN closure output accepted"
    # A nonfinite PDF parameter in a later column must also fail.
    w_1 = np.asarray(pp.w_1).copy()
    assert w_1.shape == shape
    w_1[-1, -1] = np.nan
    pp_bad = pp._replace(w_1=w_1)
    assert pdf_closure_check(closure, pp_bad, sclr_dim=0) is False, "NaN pdf_params%w_1 accepted"
    # Check a later-column passive-scalar field with sclr_dim>0.
    scalar_field = np.zeros(shape)
    scalar_field[..., -1, -1] = np.nan
    assert pdf_closure_check(closure, pp, sclr_dim=1,
                             sclr_fields=dict(sclrpthvp=scalar_field)) is False, "NaN scalar accepted"
    print("  pdf_closure_check: all-finite PASS / NaN closure+pdf_params+scalar FAIL  PASS")


@pytest.mark.parametrize("field", ["w_1", "varnce_rt_2", "ice_supersat_frac_2"])
@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf], ids=["nan", "positive_inf", "negative_inf"])
def test_pdf_closure_check_rejects_nonfinite_later_column(field, bad):
    """Reject invalid PDF means, variances and fractions beyond column one."""
    shape = (6, 4)
    pp = init_pdf_params(*shape)
    values = np.asarray(getattr(pp, field)).copy()
    assert values.shape == shape
    values[..., 2, -1] = bad
    pp_bad = pp._replace(**{field: values})
    closure = dict(rcm=np.zeros(shape))

    assert pdf_closure_check(closure, pp_bad, sclr_dim=0) is False


def test_rad_check_behavior():
    n = 6
    ok = dict(thlm=300 * np.ones(n), rcm=np.zeros(n), rtm=1e-3 * np.ones(n), rim=np.zeros(n),
              cloud_frac=0.5 * np.ones(n), p_in_Pa=1e5 * np.ones(n), exner=np.ones(n), rho_zm=np.ones(n))
    assert rad_check(**ok) is True, "all-nonnegative radiation inputs rejected"
    neg = dict(ok); neg['rim'] = np.array([-1e-6] + [0.0] * (n - 1))
    assert rad_check(**neg) is False, "negative rim accepted"
    # rvm = rtm - rcm < 0 must also fail (rcm > rtm)
    rvm_neg = dict(ok); rvm_neg['rcm'] = 2e-3 * np.ones(n)
    assert rad_check(**rvm_neg) is False, "negative rvm (rcm>rtm) accepted"
    print("  rad_check: all-nonnegative PASS / negative input+rvm FAIL  PASS")


def test_invalid_model_arrays_behavior():
    n = 8
    ok = {k: np.ones(n) for k in ('um', 'vm', 'rtm', 'wprtp', 'thlm', 'wpthlp', 'rtp2', 'thlp2',
                                  'rtpthlp', 'wp2', 'wp3', 'wp2thvp', 'wp2up', 'rtpthvp', 'thlpthvp')}
    # NOTE inverse polarity: returns True if INVALID (matching the Fortran name + driver `if invalid(...)`).
    assert invalid_model_arrays(**ok) is False, "all-finite arrays flagged invalid"
    bad = dict(ok); bad['wp3'] = np.array([np.inf] + [1.0] * (n - 1))
    assert invalid_model_arrays(**bad) is True, "Inf in wp3 not flagged"
    hm = np.ones((2, n)); hm[1, 2] = np.nan
    assert invalid_model_arrays(**ok, hydromet=hm, hydromet_list=['rrm', 'Nrm']) is True, "NaN hydromet not flagged"
    assert invalid_model_arrays(**ok, sclrm=np.ones((1, n)), edsclrm=np.ones((1, n))) is False
    print("  invalid_model_arrays: clean->False / Inf wp3 + NaN hydromet->True (inverse polarity)  PASS")
