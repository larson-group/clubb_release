"""Check the native Cholesky port, including JIT, batching, retries and gradients."""
import jax
import jax.numpy as jnp
import numpy as np
import pytest

from clubb_jax.src.CLUBB_core.matrix_operations import Cholesky_factor, cholesky_lower


@pytest.mark.parametrize("dimension", [1, 4, 8, 10])
def test_native_cholesky_matches_numpy_under_jit_and_batching(dimension):
    rng = np.random.default_rng(dimension)
    matrices = rng.normal(size=(dimension, dimension, 3, 2))
    matrices = np.einsum("kabc,kdbc->adbc", matrices, matrices)
    matrices += dimension * np.eye(dimension)[:, :, None, None]
    single_factor = lambda matrix: cholesky_lower(dimension, matrix)[0]
    level_factors = jax.vmap(single_factor, in_axes=-1, out_axes=-1)
    factorize = jax.jit(jax.vmap(level_factors, in_axes=-1, out_axes=-1))
    stored = np.asarray(factorize(jnp.asarray(matrices, dtype=jnp.float64)))
    # NumPy's batched linear algebra accepts its matrix dimensions last.
    reference = np.linalg.cholesky(matrices.T).T
    upper = np.triu(np.ones((dimension, dimension), dtype=bool))[:, :, None, None]
    factors = np.where(upper, stored, 0.0)
    np.testing.assert_array_equal(np.where(upper, 0.0, stored), np.where(upper, 0.0, matrices))
    np.testing.assert_allclose(factors, reference, atol=1e-13, rtol=1e-13)
    np.testing.assert_allclose(np.einsum("kabc,kdbc->adbc", factors, factors), matrices, atol=1e-13, rtol=1e-13)
    assert factors.dtype == jnp.float64


def test_native_cholesky_preserves_failure_and_diagonal_retry():
    matrix = jnp.array([[1.0, 1.05], [1.05, 1.0]], dtype=jnp.float64)
    assert int(cholesky_lower(2, matrix)[1]) == 2
    scaling, factor, scaled = jax.jit(Cholesky_factor)(matrix)
    upper = jnp.triu(factor)
    np.testing.assert_allclose(upper.T @ upper, matrix + jnp.eye(2) * 0.1,
                               atol=1e-13, rtol=1e-13)
    np.testing.assert_array_equal(scaling, jnp.ones(2))
    assert not bool(scaled)


def test_native_cholesky_remains_differentiable():
    """The compiled factor derivative agrees with a centered finite difference."""
    matrix = jnp.array([[2.0, 0.3], [0.3, 1.0]], dtype=jnp.float64)
    objective = lambda values: jnp.sum(jnp.triu(Cholesky_factor(values)[1]))
    gradient = jax.jit(jax.grad(objective))(matrix)
    direction = jnp.array([[0.2, -0.3], [0.0, 0.4]])
    step = 1e-5
    difference = (objective(matrix + step * direction) - objective(matrix - step * direction)) / (2 * step)
    np.testing.assert_allclose(jnp.sum(gradient * direction), difference, atol=1e-9, rtol=1e-9)


@pytest.mark.parametrize("diagonal", [0.0, -1.0])
def test_native_cholesky_rejects_nonpositive_singleton(diagonal):
    factor, info = jax.jit(lambda a: cholesky_lower(1, a))(jnp.array([[diagonal]], dtype=jnp.float64))
    assert int(info) == 1
    assert float(factor[0, 0]) == diagonal


@pytest.mark.parametrize("bad_pivot", [1, 2, 3])
def test_failed_pivot_leaves_later_columns_untouched(bad_pivot):
    """Return the first failed pivot and preserve the unfinished matrix region."""
    matrix = np.diag([4.0, 9.0, 16.0])
    matrix[bad_pivot-1, bad_pivot-1] = -1.0
    factor, info = jax.jit(lambda a: cholesky_lower(3, a))(jnp.asarray(matrix))
    assert int(info) == bad_pivot
    np.testing.assert_array_equal(factor[bad_pivot-1:, bad_pivot-1:], matrix[bad_pivot-1:, bad_pivot-1:])


def test_unused_triangle_is_never_read_or_scaled():
    """An untouched NaN below the diagonal leaves the native upper factor finite."""
    matrix = jnp.array([[1e-4, 0.002], [jnp.nan, 4.0]])
    scaling, factor, scaled = jax.jit(Cholesky_factor)(matrix)
    assert bool(scaled)
    assert np.isnan(factor[1, 0])
    upper = np.triu(factor)
    expected = np.array([[1.0, 0.1], [0.1, 1.0]])
    np.testing.assert_allclose(upper.T @ upper, expected, atol=1e-14)
    np.testing.assert_allclose(scaling, [100.0, 0.5])


def test_retry_exhaustion_matches_ten_attempt_source_contract(capfd):
    """After ten failures Fortran returns the base plus the tenth diagonal shift."""
    matrix = jnp.array([[1.0, 4.0], [4.0, 1.0]])
    _, result, _ = jax.jit(Cholesky_factor)(matrix)
    result.block_until_ready()
    np.testing.assert_array_equal(result, np.array([[2.0, 4.0], [4.0, 2.0]]))
    assert "iteration = 10 itermax = 10" in capfd.readouterr().err



def test_mixed_batch_retries_leave_healthy_factors_unchanged():
    """A failed batch member retries without disturbing a completed member."""
    matrices = jnp.stack((jnp.array([[2.0, 0.3], [71.0, 1.0]]),
                          jnp.array([[1.0, 1.05], [19.0, 1.0]])), axis=-1)
    _, factors, scaled = jax.jit(jax.vmap(Cholesky_factor, in_axes=-1, out_axes=-1))(matrices)
    assert factors.shape == (2, 2, 2)
    assert not np.any(scaled)
    for i, shift in enumerate([0.0, 0.1]):
        upper = np.triu(factors[:, :, i])
        original = np.triu(matrices[:, :, i]) + np.triu(matrices[:, :, i], 1).T
        np.testing.assert_allclose(upper.T @ upper, original + shift * np.eye(2), atol=1e-14)
        assert factors[1, 0, i] == matrices[1, 0, i]
