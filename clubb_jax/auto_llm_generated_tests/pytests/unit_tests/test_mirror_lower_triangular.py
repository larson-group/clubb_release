#!/usr/bin/env python3
"""validate the JAX mirror_lower_triangular_matrix port (matrix_operations.F90)."""


import numpy as np
import jax
import jax.numpy as jnp

from clubb_jax.src.CLUBB_core.matrix_operations import mirror_lower_triangular_matrix


def test_invariants():
    rng = np.random.default_rng(1)
    m = rng.uniform(-3, 3, (5, 5))
    g = np.asarray(mirror_lower_triangular_matrix(m))
    assert np.allclose(g, g.T), "result not symmetric"
    iu = np.triu_indices(5)
    assert np.allclose(g[iu], m[iu]), "upper triangle / diagonal changed"
    # Changing only entries below the diagonal must leave the symmetric result unchanged.
    m2 = m.copy(); m2[np.tril_indices(5, -1)] = 999.0
    g2 = np.asarray(mirror_lower_triangular_matrix(m2))
    assert np.allclose(g, g2), "result depends on the input's lower triangle (it must not)"
    print("  symmetry + upper-triangle preservation + lower-triangle independence  PASS")


def test_differentiable():
    m = jnp.asarray(np.random.default_rng(2).uniform(-1, 1, (4, 4)))
    grad = np.asarray(jax.grad(lambda x: jnp.sum(mirror_lower_triangular_matrix(x) ** 2))(m))
    assert np.isfinite(grad).all(), "non-finite grad"
    # Each mirrored off-diagonal entry appears twice in the loss.
    expected = 4.0 * np.triu(np.asarray(m), 1) + 2.0 * np.diag(np.diag(m))
    np.testing.assert_allclose(grad, expected, rtol=1e-14, atol=1e-15)
    print("  mirror gradient matches the analytic upper-triangle multiplicities  PASS")
