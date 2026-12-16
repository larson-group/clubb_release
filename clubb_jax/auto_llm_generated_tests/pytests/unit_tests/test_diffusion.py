"""Tests for JAX diffusion LHS operators vs. Fortran oracle expectations.

Verifies diffusion_zt_lhs and diffusion_zm_lhs against:
  1. Output shape
  2. Boundary conditions (super_top=0, sub_bot=0)
  3. Conservation: weighted column sums = 0 (zero-flux BC property)
  4. Exact numerical values for uniform grid with constant coefficients
  5. Main-diagonal = -(super + sub) conservation identity at every level

Run:
    Run from the repo root: bash human_reviewed_tests/run_pytests.sh -jax -k test_diffusion
"""
from __future__ import annotations
import pytest


import numpy as np


try:
    import jax
    import jax.numpy as jnp
    HAS_JAX = True
except ImportError:
    HAS_JAX = False
    print("JAX not available; skipping tests.")

from clubb_jax.src.CLUBB_core.diffusion import (
    diffusion_zt_lhs, diffusion_zm_lhs,
)
from clubb_jax.src.CLUBB_core.grid_class import setup_grid
# term_dp1_lhs / xp2_xpyp_lhs live in their Fortran home advance_xp2_xpyp_module.py
# (advance_xp2_xpyp_module.F90), not diffusion.F90 — mirror-refactor iter 228 removed the
# dead duplicates from diffusion.py.
from clubb_jax.src.CLUBB_core.advance_xp2_xpyp_module import (
    term_dp1_lhs as _term_dp1_lhs,
    xp2_xpyp_lhs as _xp2_xpyp_lhs,
)


# ──────────────────────────────────────────────────────────────────────────────
# Grid helper (reused from test_grid_ops pattern)
# ──────────────────────────────────────────────────────────────────────────────

def make_even_grid(nzm=5, deltaz=100.0, zm_init=50.0, ngrdcol=1):
    """Evenly spaced ascending grid matching Fortran ascending convention."""
    return setup_grid(
        ngrdcol=ngrdcol,
        deltaz=deltaz,
        zm_init=zm_init,
        zm_top=zm_init + (nzm - 1) * deltaz,
        grid_type=1,
    )


def _to_jax(gr):
    return gr


def term_dp1_lhs(Cn, invrs_tau):
    """Test helper for current explicit term_dp1_lhs."""
    nzm, ngrdcol = Cn.shape
    gr = make_even_grid(nzm=nzm, ngrdcol=ngrdcol)
    return _term_dp1_lhs(nzm, ngrdcol, gr, Cn, invrs_tau)


def xp2_xpyp_lhs(ta, ma, diff, dp1, dt=60.0, gamma=1.5):
    """Test helper for current explicit xp2_xpyp_lhs."""
    if gamma != 1.5:
        raise ValueError("current source uses gamma_over_implicit_ts=1.5")
    nzm, ngrdcol = dp1.shape
    gr = make_even_grid(nzm=nzm, ngrdcol=ngrdcol)
    return _xp2_xpyp_lhs(nzm, ngrdcol, dt, gr, ta, ma, diff, dp1)


def call_diffusion_zt_lhs(K_zm, nu, invrs_rho_ds_zt, rho_ds_zm, gr):
    K_zt = jnp.zeros((gr.nzt, gr.ngrdcol), dtype=jnp.float64)
    return diffusion_zt_lhs(
        gr.nzm, gr.nzt, gr.ngrdcol, gr, K_zm, K_zt, nu, invrs_rho_ds_zt, rho_ds_zm
    )


def call_diffusion_zm_lhs(K_zt, nu, invrs_rho_ds_zm, rho_ds_zt, gr):
    K_zm = jnp.zeros((gr.nzm, gr.ngrdcol), dtype=jnp.float64)
    return diffusion_zm_lhs(
        gr.nzm, gr.nzt, gr.ngrdcol, gr, K_zt, K_zm, nu, invrs_rho_ds_zm, rho_ds_zt
    )


# ──────────────────────────────────────────────────────────────────────────────
# diffusion_zt_lhs tests
# ──────────────────────────────────────────────────────────────────────────────


def test_diffusion_zt_lhs_conservation():
    """Zero-flux BCs: weighted column sums of LHS = 0.

    Column sum for column j:
      dzt[j-1]*super[j-1] + dzt[j]*main[j] + dzt[j+1]*sub[j+1] = 0
    (using Python 0-based indexing; boundary terms absorb missing neighbors)
    """
    if not HAS_JAX:
        pytest.skip("  SKIP (JAX not available)")
    nzm, nzt, ngrdcol = 7, 6, 3
    gr = make_even_grid(nzm=nzm, ngrdcol=ngrdcol)
    gr_j = _to_jax(gr)
    K_zm = 3.0 * jnp.ones((nzm, ngrdcol))
    nu = 0.5 * jnp.ones(ngrdcol)
    invrs_rho_ds_zt = 0.8 * jnp.ones((nzt, ngrdcol))
    rho_ds_zm = 1.25 * jnp.ones((nzm, ngrdcol))
    lhs = np.asarray(call_diffusion_zt_lhs(K_zm, nu, invrs_rho_ds_zt, rho_ds_zm, gr_j))
    super_d, main_d, sub_d = lhs[..., 0], lhs[..., 1], lhs[..., 2]    # (ngrdcol, nzt)
    dzt = np.asarray(1.0 / gr.invrs_dzt)                 # (ngrdcol, nzt)

    # Weighted column sum: col_sum[j] = sum_k{ dzt[k] * lhs_kj }
    col_sum = dzt * main_d
    col_sum[1:, :] += dzt[:-1, :] * super_d[..., :-1, :]   # super at k → col k+1
    col_sum[:-1, :] += dzt[1:, :] * sub_d[..., 1:, :]      # sub at k → col k-1

    max_err = np.max(np.abs(col_sum))
    print(f"  max column sum = {max_err:.3e}  PASS" if max_err < 1e-12
          else f"  FAIL max_err={max_err}")
    assert max_err < 1e-12, f"Conservation violated: max col sum = {max_err}"


def test_diffusion_zt_lhs_values():
    """Exact numerical values for nzm=5, uniform grid, K=10, nu=0, rho=1.

    With deltaz=100m: invrs_dzt=invrs_dzm=0.01, K_zm_nu=10.
    C = 0.01 * 1 * 10 * 1 * 0.01 = 0.001
    Expected lhs (nzt=4):
      super = [-C, -C, -C,  0]
      main  = [+C, 2C, 2C, +C]
      sub   = [ 0, -C, -C, -C]
    """
    if not HAS_JAX:
        pytest.skip("  SKIP (JAX not available)")
    nzm, nzt, ngrdcol = 5, 4, 1
    gr = _to_jax(make_even_grid(nzm=nzm, deltaz=100.0, ngrdcol=ngrdcol))
    K_zm = 10.0 * jnp.ones((nzm, ngrdcol))
    nu = jnp.zeros(ngrdcol)
    invrs_rho_ds_zt = jnp.ones((nzt, ngrdcol))
    rho_ds_zm = jnp.ones((nzm, ngrdcol))
    lhs = np.asarray(call_diffusion_zt_lhs(K_zm, nu, invrs_rho_ds_zt, rho_ds_zm, gr))
    assert lhs.shape == (nzt, ngrdcol, 3)
    C = 0.001
    expected_super = np.array([-C, -C, -C,  0.0])
    expected_main  = np.array([ C, 2*C, 2*C, C])
    expected_sub   = np.array([ 0.0, -C, -C, -C])
    err = max(
        np.max(np.abs(lhs[..., 0, 0] - expected_super)),
        np.max(np.abs(lhs[..., 0, 1] - expected_main)),
        np.max(np.abs(lhs[..., 0, 2] - expected_sub)),
    )
    print(f"  super={lhs[..., 0, 0]}, main={lhs[..., 0, 1]}, sub={lhs[..., 0, 2]}")
    print(f"  max_err = {err:.3e}  PASS" if err < 1e-15 else f"  FAIL err={err}")
    assert err < 1e-15


# ──────────────────────────────────────────────────────────────────────────────
# diffusion_zm_lhs tests
# ──────────────────────────────────────────────────────────────────────────────


def test_diffusion_zm_lhs_conservation():
    """Zero-flux BCs: weighted column sums = 0 for interior+upper levels.

    The lower boundary (k=0) is intentionally excluded because it is not
    fed into the solver (per Fortran comment).

    Column sum for column j (j=1..nzm-1):
      dzm[j-1]*super[j-1] + dzm[j]*main[j] + dzm[j+1]*sub[j+1] = 0
    """
    if not HAS_JAX:
        pytest.skip("  SKIP (JAX not available)")
    nzm, nzt, ngrdcol = 7, 6, 3
    gr = make_even_grid(nzm=nzm, ngrdcol=ngrdcol)
    gr_j = _to_jax(gr)
    K_zt = 2.5 * jnp.ones((nzt, ngrdcol))
    nu = 0.3 * jnp.ones(ngrdcol)
    invrs_rho_ds_zm = (1.0 / 1.2) * jnp.ones((nzm, ngrdcol))
    rho_ds_zt = 1.2 * jnp.ones((nzt, ngrdcol))
    lhs = np.asarray(call_diffusion_zm_lhs(K_zt, nu, invrs_rho_ds_zm, rho_ds_zt, gr_j))
    super_d, main_d, sub_d = lhs[..., 0], lhs[..., 1], lhs[..., 2]   # (ngrdcol, nzm)
    dzm = np.asarray(1.0 / gr.invrs_dzm)                # (ngrdcol, nzm)

    # Check conservation for columns j=1..nzm-1 (lower boundary excluded)
    col_sum = dzm * main_d
    col_sum[1:, :] += dzm[:-1, :] * super_d[..., :-1, :]
    col_sum[:-1, :] += dzm[1:, :] * sub_d[..., 1:, :]

    # Only check j=1..nzm-1 (exclude j=0 which uses unused lower boundary row)
    max_err = np.max(np.abs(col_sum[1:, :]))
    print(f"  max column sum (j>=1) = {max_err:.3e}  PASS" if max_err < 1e-12
          else f"  FAIL max_err={max_err}")
    assert max_err < 1e-12, f"Conservation violated: max col sum = {max_err}"


def test_diffusion_zm_lhs_values():
    """Exact numerical values for nzm=5, uniform grid, K_zt=1, nu=0, rho=1.

    With deltaz=100m: invrs_dzm=invrs_dzt=0.01, K_zt_nu=1.
    C = 0.01 * 1 * 1 * 1 * 0.01 = 0.0001
    Expected lhs (nzm=5):
      super = [-C, -C, -C, -C,  0]
      main  = [+C, 2C, 2C, 2C, +C]
      sub   = [ 0, -C, -C, -C, -C]
    """
    if not HAS_JAX:
        pytest.skip("  SKIP (JAX not available)")
    nzm, nzt, ngrdcol = 5, 4, 1
    gr = _to_jax(make_even_grid(nzm=nzm, deltaz=100.0, ngrdcol=ngrdcol))
    K_zt = 1.0 * jnp.ones((nzt, ngrdcol))
    nu = jnp.zeros(ngrdcol)
    invrs_rho_ds_zm = jnp.ones((nzm, ngrdcol))
    rho_ds_zt = jnp.ones((nzt, ngrdcol))
    lhs = np.asarray(call_diffusion_zm_lhs(K_zt, nu, invrs_rho_ds_zm, rho_ds_zt, gr))
    assert lhs.shape == (nzm, ngrdcol, 3)
    C = 0.0001
    expected_super = np.array([-C, -C, -C, -C,  0.0])
    expected_main  = np.array([ C, 2*C, 2*C, 2*C, C])
    expected_sub   = np.array([ 0.0, -C, -C, -C, -C])
    err = max(
        np.max(np.abs(lhs[..., 0, 0] - expected_super)),
        np.max(np.abs(lhs[..., 0, 1] - expected_main)),
        np.max(np.abs(lhs[..., 0, 2] - expected_sub)),
    )
    print(f"  super={lhs[..., 0, 0]}")
    print(f"  main ={lhs[..., 0, 1]}")
    print(f"  sub  ={lhs[..., 0, 2]}")
    print(f"  max_err = {err:.3e}  PASS" if err < 1e-15 else f"  FAIL err={err}")
    assert err < 1e-15


# ──────────────────────────────────────────────────────────────────────────────
# term_dp1_lhs tests (Iter 7)
# ──────────────────────────────────────────────────────────────────────────────


def test_term_dp1_lhs_interior_values():
    """Interior values equal Cn * invrs_tau_zm, bit-exact."""
    if not HAS_JAX:
        pytest.skip("  SKIP (JAX not available)")
    nzm, ngrdcol = 5, 1
    Cn = (jnp.array([[0.5, 0.7, 0.9, 1.1, 1.3]])).T
    invrs_tau = (jnp.array([[0.1, 0.2, 0.3, 0.4, 0.5]])).T
    lhs = np.asarray(term_dp1_lhs(Cn, invrs_tau))
    assert lhs.shape == (nzm, ngrdcol)
    # Boundaries must be zero
    assert lhs[0, 0] == 0.0 and lhs[-1, 0] == 0.0
    # Interior: lhs[k] = Cn[k] * invrs_tau[k] for k=1..nzm-2
    expected_interior = np.asarray(Cn)[1:-1, 0] * np.asarray(invrs_tau)[1:-1, 0]
    err = np.max(np.abs(lhs[1:-1, 0] - expected_interior))
    print(f"  interior={lhs[1:-1, 0]}, expected={expected_interior}")
    print(f"  max_err = {err:.3e}  PASS" if err == 0.0 else f"  FAIL err={err}")
    assert err == 0.0, f"Interior mismatch: {err}"


def test_term_dp1_lhs_multi_col():
    """Correct for ngrdcol=3 with spatially-varying Cn and invrs_tau."""
    if not HAS_JAX:
        pytest.skip("  SKIP (JAX not available)")
    nzm, ngrdcol = 8, 3
    rng = np.random.default_rng(99)
    Cn_np = rng.uniform(0.1, 3.0, (nzm, ngrdcol))
    tau_np = rng.uniform(0.01, 2.0, (nzm, ngrdcol))
    lhs = np.asarray(term_dp1_lhs(jnp.array(Cn_np), jnp.array(tau_np)))
    ref = Cn_np * tau_np
    ref[0, :] = 0.0;  ref[-1, :] = 0.0
    err = np.max(np.abs(lhs - ref))
    print(f"  max_err = {err:.3e}  PASS" if err == 0.0 else f"  FAIL err={err}")
    assert err == 0.0


# ──────────────────────────────────────────────────────────────────────────────
# xp2_xpyp_lhs tests (Iter 8)
# ──────────────────────────────────────────────────────────────────────────────

def _make_random_3band(ngrdcol, nzm, seed):
    """Random (3, ngrdcol, nzm) tridiagonal with zero boundaries."""
    rng = np.random.default_rng(seed)
    arr = rng.uniform(-1.0, 1.0, (nzm, ngrdcol, 3))
    arr[0, :, :] = 0.0;  arr[-1, :, :] = 0.0
    return arr


def test_xp2_xpyp_lhs_boundary_conditions():
    """Boundaries k=0 and k=nzm-1 are [0, 1, 0] for all columns."""
    if not HAS_JAX:
        pytest.skip("  SKIP (JAX not available)")
    nzm, ngrdcol = 6, 2
    rng = np.random.default_rng(7)
    ta = jnp.array(rng.uniform(-1.0, 1.0, (nzm, ngrdcol, 3)))
    ma = jnp.array(rng.uniform(-1.0, 1.0, (nzm, ngrdcol, 3)))
    diff = jnp.array(rng.uniform(-1.0, 1.0, (nzm, ngrdcol, 3)))
    dp1 = jnp.array(rng.uniform(0.0, 1.0, (nzm, ngrdcol)))
    lhs = np.asarray(xp2_xpyp_lhs(ta, ma, diff, dp1, dt=30.0))
    for bnd in [0, -1]:
        assert np.all(lhs[bnd, :, 0] == 0.0), f"super at bnd={bnd}: {lhs[bnd, :, 0]}"
        assert np.all(lhs[bnd, :, 1] == 1.0), f"main at bnd={bnd}: {lhs[bnd, :, 1]}"
        assert np.all(lhs[bnd, :, 2] == 0.0), f"sub at bnd={bnd}: {lhs[bnd, :, 2]}"
    print(f"  lower=[{lhs[0, 0, 0]},{lhs[0, 0, 1]},{lhs[0, 0, 2]}]  upper=[{lhs[-1, 0, 0]},{lhs[-1, 0, 1]},{lhs[-1, 0, 2]}]  PASS")


def test_xp2_xpyp_lhs_interior_formula():
    """Interior matches numpy reference assembly exactly."""
    if not HAS_JAX:
        pytest.skip("  SKIP (JAX not available)")
    nzm, ngrdcol = 8, 2
    gamma = 1.5
    dt = 60.0
    rng = np.random.default_rng(55)
    ta_np   = _make_random_3band(ngrdcol, nzm, 11)
    ma_np   = _make_random_3band(ngrdcol, nzm, 12)
    diff_np = _make_random_3band(ngrdcol, nzm, 13)
    dp1_np  = np.abs(rng.uniform(0.0, 0.5, (nzm, ngrdcol)))
    dp1_np[0, :] = 0.0;  dp1_np[-1, :] = 0.0

    lhs_jax = np.asarray(xp2_xpyp_lhs(
        jnp.array(ta_np), jnp.array(ma_np), jnp.array(diff_np),
        jnp.array(dp1_np), dt=dt, gamma=gamma,
    ))

    assert lhs_jax.shape == (nzm, ngrdcol, 3)
    # numpy reference for interior k=1..nzm-2
    super_ref = diff_np[1:-1, :, 0] + ma_np[1:-1, :, 0] + ta_np[1:-1, :, 0] * gamma
    main_ref  = (diff_np[1:-1, :, 1] + ma_np[1:-1, :, 1] + ta_np[1:-1, :, 1] * gamma
                 + dp1_np[1:-1, :] + 1.0/dt)
    sub_ref   = diff_np[1:-1, :, 2] + ma_np[1:-1, :, 2] + ta_np[1:-1, :, 2] * gamma

    err = max(
        np.max(np.abs(lhs_jax[1:-1, :, 0] - super_ref)),
        np.max(np.abs(lhs_jax[1:-1, :, 1] - main_ref)),
        np.max(np.abs(lhs_jax[1:-1, :, 2] - sub_ref)),
    )
    print(f"  interior max_err = {err:.3e}  PASS" if err < 1e-14 else f"  FAIL err={err}")
    assert err < 1e-14


# ──────────────────────────────────────────────────────────────────────────────
# ──────────────────────────────────────────────────────────────────────────────


# ──────────────────────────────────────────────────────────────────────────────
# Main runner
# ──────────────────────────────────────────────────────────────────────────────
