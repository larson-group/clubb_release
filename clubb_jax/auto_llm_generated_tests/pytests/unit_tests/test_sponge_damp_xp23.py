#!/usr/bin/env python3
"""validate the JAX sponge_layer_damping.py ports (sponge_damp_xm/xp2/xp3)."""

from clubb_jax.auto_llm_generated_tests.pytests.array_inputs import call_jax


import numpy as np
import jax.numpy as jnp
from clubb_jax.src.CLUBB_core.grid_class import setup_grid

from clubb_jax.src.CLUBB_core.sponge_layer_damping import sponge_damp_xp2, sponge_damp_xp3, sponge_damp_profile

_NG, _DZ, _ZTOP = 2, 40.0, 1200.0
_TAU, _DEPTH, _DT, _XTOLSQ = 100.0, 300.0, 60.0, 1.0e-12


def test_below_sponge_noop():
    nzm = 12
    zm = np.tile(np.linspace(0, 1200, nzm)[:, None], (1, 1))
    zt = 0.5 * (zm[:-1, :] + zm[1:, :])
    xp2 = np.ones((nzm, 1)) * 0.5; xp3 = np.ones((nzm - 1, 1)) * 0.3
    gr = setup_grid(1, 0.0, 0.0, 1200.0, grid_type=3, momentum_heights=zm)
    profile2 = sponge_damp_profile(jnp.full((nzm, 1), _TAU), jnp.full(1, _DEPTH))
    profile3 = sponge_damp_profile(jnp.full((nzm - 1, 1), _TAU), jnp.full(1, _DEPTH))
    g2 = np.asarray(call_jax(sponge_damp_xp2, 1, nzm, gr, _DT, zm, xp2, _XTOLSQ, profile2))
    g3 = np.asarray(call_jax(sponge_damp_xp3, 1, nzm, nzm - 1, gr, _DT, zt, zm, xp3, profile3))
    far = (zm[-1, 0] - zm[..., 0]) >= _DEPTH
    assert np.allclose(g2[..., far, 0], xp2[far, 0]), "xp2 modified below sponge"
    fart = (zm[-1, 0] - zt[..., 0]) >= _DEPTH
    assert np.allclose(g3[..., fart, 0], xp3[fart, 0]), "xp3 modified below sponge"
    print("  below-sponge no-op for both  PASS")
