"""Compare bounded fills on long columns with Fortran fill_holes_vertical."""

import clubb_f2py
import jax.numpy as jnp
import numpy as np
import pytest

from clubb_jax.src.CLUBB_core.fill_holes import fill_holes_vertical
from clubb_jax.src.CLUBB_core.model_flags import (
    global_fill, parallel_fill, sliding_window, smart_window, smart_window_smooth, widening_windows,
)


@pytest.mark.parametrize("direction", [1, -1])
@pytest.mark.parametrize("method, case", [
    (global_fill, "clear"),
    (widening_windows, "clear"),
    (smart_window, "clear"),
    (smart_window_smooth, "clear"),
    (parallel_fill, "clear"),
    (sliding_window, "clear"),
    (sliding_window, "local"),
    (sliding_window, "propagate"),
    (sliding_window, "separated"),
])
def test_fill_range_long_columns(method, case, direction):
    """Check fixed boundaries, untouched columns and holes needing later donors."""
    nz, ncol = 96, 3
    threshold = 0.01
    field = np.full((ncol, nz), 0.5)
    field[:, [0, -1]] = -1.0
    if case != "clear":
        field[0, 20] = -0.1
    if case == "local":
        field[1, 28] = -0.25
    elif case == "propagate":
        # A sweep starting at level 16 reaches level 59 in 40 windows.
        # This hole needs additional donors beyond level 59.
        field[1, 59] = -3.0
    elif case == "separated":
        field[1, 84] = -0.5

    field = field[:, ::direction].copy()
    lower, upper = (1, nz - 2) if direction == 1 else (nz - 2, 1)
    dz = np.full_like(field, 40.0 * direction)
    rho = np.ones_like(field)
    expected = clubb_f2py.f2py_fill_holes_vertical(
        threshold, lower + 1, upper + 1, dz.copy(), rho.copy(), direction, method, field.copy(),
    )
    actual = np.asarray(fill_holes_vertical(
        nz, ncol, threshold, lower, upper, jnp.asarray(dz.T), jnp.asarray(rho.T),
        direction, method, jnp.asarray(field.T),
    )).T
    assert actual.shape == expected.shape == field.shape
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12)
    np.testing.assert_array_equal(actual[:, [0, -1]], field[:, [0, -1]])
    np.testing.assert_array_equal(actual[2], field[2])
    if case == "clear":
        np.testing.assert_array_equal(actual, field)
    if case == "propagate":
        assert actual[1, ::direction][60] < 0.5
