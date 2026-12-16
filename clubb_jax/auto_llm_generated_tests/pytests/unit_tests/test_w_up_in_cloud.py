#!/usr/bin/env python3
"""validate the JAX calc_w_up_in_cloud port."""

from clubb_jax.auto_llm_generated_tests.pytests.array_inputs import call_jax


import numpy as np

from clubb_jax.src.CLUBB_core.pdf_closure_module import calc_w_up_in_cloud

NG, NZ = 2, 8


def _fields(seed):
    rng = np.random.default_rng(seed)
    a = rng.uniform(0.2, 0.8, (NZ, NG))
    cf1 = rng.uniform(0.0, 1.0, (NZ, NG)); cf2 = rng.uniform(0.0, 1.0, (NZ, NG))
    w1 = rng.uniform(-3, 3, (NZ, NG)); w2 = rng.uniform(-3, 3, (NZ, NG))
    v1 = rng.uniform(0.01, 1.0, (NZ, NG)); v2 = rng.uniform(0.01, 1.0, (NZ, NG))
    return a, cf1, cf2, w1, w2, v1, v2


def test_invariants():
    a, cf1, cf2, w1, w2, v1, v2 = _fields(5)
    w_up, w_down, uf, df = (np.asarray(x) for x in call_jax(calc_w_up_in_cloud, a, cf1, cf2, w1, w2, v1, v2))
    assert np.all(uf >= -1e-12) and np.all(uf <= 1.0 + 1e-12), "updraft frac out of [0,1]"
    assert np.all(df >= -1e-12) and np.all(df <= 1.0 + 1e-12), "downdraft frac out of [0,1]"
    assert np.all(w_up >= -1e-9), "mean cloudy updraft should be >= 0"
    assert np.all(w_down <= 1e-9), "mean cloudy downdraft should be <= 0"
    # All-updraft shortcut: a strongly positive w with tiny variance -> updraft_frac ~ 1, w_up ~ w.
    a1 = np.ones((1, 1)); cf = np.ones((1, 1))
    w_up1, _, uf1, _ = (np.asarray(x) for x in
                        call_jax(calc_w_up_in_cloud, a1, cf, cf, 5.0 * np.ones((1, 1)), np.zeros((1, 1)),
                                           1e-4 * np.ones((1, 1)), 1e-4 * np.ones((1, 1))))
    assert abs(uf1[..., 0, 0] - 1.0) < 1e-6 and abs(w_up1[..., 0, 0] - 5.0) < 1e-3, "all-updraft shortcut wrong"
    print("  invariants: fractions in [0,1], w_up>=0>=w_down, all-updraft shortcut  PASS")
