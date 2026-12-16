#!/usr/bin/env python3
"""validate the JAX calc_corr_norm_and_cholesky_factor orchestration."""

from clubb_jax.auto_llm_generated_tests.pytests.array_inputs import call_jax


import numpy as np

from clubb_jax.src.CLUBB_core.setup_clubb_pdf_params import calc_corr_norm_and_cholesky_factor
from clubb_jax.src.CLUBB_core.constants_clubb import rc_tol

CHI, ETA, W, NCN = 0, 1, 2, 3
PDF_DIM = 6
HM = [4, 5]
NG, NZT = 3, 4


def _pd_corr(seed):
    """A symmetric positive-definite correlation matrix (unit diagonal)."""
    rng = np.random.default_rng(seed)
    B = rng.standard_normal((PDF_DIM, PDF_DIM))
    cov = (B.T @ B) + PDF_DIM * np.eye(PDF_DIM)
    d = np.sqrt(np.diag(cov))
    return cov / np.outer(d, d)


def _ref_adjust(cc, cb, iiPDF_type, l_adg):
    """Literal NumPy reproduction of the in-place matrix adjustments."""
    cc = cc.copy(); cb = cb.copy()
    if l_adg and iiPDF_type in (1, 2, 7):
        for (r, c) in ((W, CHI), (W, ETA)):
            cc[c, r] = 0.0; cb[c, r] = 0.0
    cb[CHI, NCN] = cc[CHI, NCN]
    cb[ETA, NCN] = cc[ETA, NCN]
    for j in HM:
        cc[ETA, j] = cc[CHI, ETA] * cc[CHI, j]
        cb[ETA, j] = cb[CHI, ETA] * cb[CHI, j]
    def _symm(M):
        upper = np.triu(M)
        return upper + upper.T - np.diag(np.diag(M))
    return _symm(cc), _symm(cb)


def _inputs(seed):
    rng = np.random.default_rng(seed)
    cc = _pd_corr(seed); cb = _pd_corr(seed + 100)
    rc_1 = rng.choice([0.0, 2e-3], (NZT, NG))
    rc_2 = rng.choice([0.0, 2e-3], (NZT, NG))
    return cc, cb, rc_1, rc_2


def test_reconstruction_and_structure():
    cc, cb, rc_1, rc_2 = _inputs(1)
    corr_1, corr_2, chol_1, chol_2 = call_jax(calc_corr_norm_and_cholesky_factor,
        cc, cb, rc_1, rc_2, 6, CHI, ETA, W, NCN, True)
    for corr, chol in ((np.asarray(corr_1), np.asarray(chol_1)), (np.asarray(corr_2), np.asarray(chol_2))):
        assert np.max(np.abs(corr - np.swapaxes(corr, 0, 1))) < 1e-14, "corr not symmetric"
        d = corr[np.arange(PDF_DIM), np.arange(PDF_DIM), :, :]
        assert np.max(np.abs(d - 1.0)) < 1e-14, "corr diag != 1"
        iu = np.triu_indices(PDF_DIM, 1)
        assert np.max(np.abs(chol[iu[1], iu[0], :, :])) < 1e-14, "Cholesky not upper-triangular"
        recon = np.einsum('baki,bcki->caki', chol, chol)   # L Lᵀ
        assert np.max(np.abs(recon - corr)) < 1e-10, "L Lᵀ != assigned corr"
    print("  reconstruction L Lᵀ = corr + symmetric/unit-diag/upper-tri structure  PASS")


def test_adjustments_and_selection():
    cc, cb, rc_1, rc_2 = _inputs(2)
    iiPDF_type, l_adg = 1, True   # ADG1 -> w-chi/w-eta zeroed
    corr_1, corr_2, _, _ = call_jax(calc_corr_norm_and_cholesky_factor,
        cc, cb, rc_1, rc_2, iiPDF_type, CHI, ETA, W, NCN, l_adg)
    cc_s, cb_s = _ref_adjust(cc, cb, iiPDF_type, l_adg)
    # Selection: rc>rc_tol -> cloud, else below.
    sel1 = (rc_1 > rc_tol)[None, None, :, :]
    ref_1 = np.where(sel1, cc_s[:, :, None, None], cb_s[:, :, None, None])
    sel2 = (rc_2 > rc_tol)[None, None, :, :]
    ref_2 = np.where(sel2, cc_s[:, :, None, None], cb_s[:, :, None, None])
    assert np.max(np.abs(np.asarray(corr_1) - ref_1)) < 1e-14, "corr_1 selection/adjust mismatch"
    assert np.max(np.abs(np.asarray(corr_2) - ref_2)) < 1e-14, "corr_2 selection/adjust mismatch"
    # ADG zeroing actually applied.
    assert np.all(np.asarray(corr_1)[CHI, W, :, :] == 0.0) and np.all(np.asarray(corr_1)[ETA, W, :, :] == 0.0)
    print("  matrix adjustments (ADG/Ncn/eta-hm) + rc-selection vs literal NumPy  PASS")
