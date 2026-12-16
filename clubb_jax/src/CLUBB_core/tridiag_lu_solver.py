"""JAX implementation of ``tridiag_lu_solver.F90``.

Description:
  These routines solve lhs*soln=rhs using LU decomp.

  LHS is stored in band diagonal form.
    lhs = | lhs(0,1)  lhs(-1,1)      0          0          0          0      0
          | lhs(1,2)  lhs( 0,2)  lhs(-1,2)      0          0          0      0
          |     0     lhs( 1,3)  lhs( 0,3)  lhs(-1,3)      0          0      0
          |     0         0      lhs( 1,4)  lhs( 0,4)  lhs(-1,4)      0      0
          |     0         0          0      lhs( 1,5)  lhs( 0,5)  lhs(-1,5)  0 ...
          |    ...

   U is stored in band diagonal form
    U = |   1    upper(1)  0       0       0       0       0
        |   0      1     upper(2)  0       0       0       0
        |   0      0       1     upper(3)  0       0       0
        |   0      0       0       1     upper(4)  0       0
        |   0      0       0       0       1     upper(5)  0  ...
        |  ...

  L is also stored in band diagonal form, but the lowest most band is equivalent to the
  lowermost band of LHS, thus we don't need to store it
    L = | l_diag(1)       0           0            0          0        0
        |  lower(2)      l_diag(2)    0            0          0        0
        |    0           lower(3)   l_diag(3)      0          0        0
        |    0            0         lower(4)    l_diag(4)     0        0
        |    0            0           0         lower(5)    l_diag(5)   0   ...
        |  ...

  To perform the LU decomposition, we go element by element.
  First we start by noting that we want lhs=LU, so the first step of calculating
  L*U, by multiplying the first row of L by the columns of U, gives us

    l_diag(1)*1        = lhs( 0,1)  =>  l_diag(1)   = lhs( 0,1)
    l_diag(1)*upper(1) = lhs(-1,1)  =>  upper(1)    = lhs(-1,1) / l_diag(1)

  Now that we're passed the k=1 step, each following step uses all the bands,
  allowing us to write the general step

    lower(k)*1 = lhs(1,k)                         =>  lower(k)    = lhs( 1,k)
    lower(k)*upper(k-1)+l_diag(k)*1  = lhs( 0,k)  =>  l_diag(k) = lhs( 0,k)
                                                                  - lower(k)*upper(k-1)
    l_diag(k)*upper(k)               = lhs(-1,k)  =>  upper(k)  = lhs(-1,k) / l_diag(k)

  This general step is done for k from 2 to ndim-1 (do k = 2, ndim-), and the last
  step is tweaked similarly to the first one, where we disclude the upper band
  since it becomes no longer relevant. Note from this general step that the lower band
  is always equivalent to first subdiagonal band of lhs, thus we do not need to
  calculate or store lower. Also note that we only ever need l_diag so that we can divide
  by it, so instead we compute lower_diag_invrs to reduce divide operations.

  After L and U are computed, normally we do forward substitution using L,
  then backward substitution using U to find the solution. This is replicated
  for every right hand side we want to solve for.

References:
  none

Porting deviations:
The Fortran generic interface is implemented as a Python rank-dispatch wrapper.
The explicit Fortran loops are represented by ``jax.lax.scan`` sweeps.  Fortran
mutates ``soln`` output arrays; the JAX routines return the solution arrays.
The band dimension uses Python indices ``0, 1, 2`` for Fortran bands
``-1, 0, 1``.
"""

from __future__ import annotations

from functools import partial

import jax
import jax.numpy as jnp

from clubb_jax.src import VERTICAL_UNROLL


@partial(jax.jit, static_argnames=("ndim", "ngrdcol"))
def tridiag_lu_solve_single_rhs_multiple_lhs(ndim: int, ngrdcol: int, lhs, rhs):
    """Solve one right-hand side per column.

    JAX stores the matrix as (level, column, band) and the right-hand side and
    solution as (level, column).

    Fortran declarations (tridiag_lu_solve_single_rhs_multiple_lhs in src/CLUBB_core/tridiag_lu_solver.F90):

        ! ----------------------- Input Variables -----------------------
        integer, intent(in) :: &
          ndim,   & ! Matrix size
          ngrdcol   ! Number of grid columns

        real( kind = core_rknd ), intent(in), dimension(ngrdcol,ndim) ::  &
          rhs       !

        ! ----------------------- Input/Output Variables -----------------------
        real( kind = core_rknd ), intent(inout), dimension(-1:1,ngrdcol,ndim) :: &
          lhs   ! Matrices to solve, stored using band diagonal vectors
                ! -2 is the uppermost band, 2 is the lower most band, 0 is diagonal

        ! ----------------------- Output Variables -----------------------
        real( kind = core_rknd ), intent(out), dimension(ngrdcol,ndim) ::  &
          soln     ! Solution vector
    """
    del ndim, ngrdcol

    # Matrices to solve, stored using band diagonal vectors
    # -2 is the uppermost band, 2 is the lower most band, 0 is diagonal
    upper_band = lhs[:, :, 0]
    diag_band = lhs[:, :, 1]
    lower_band = lhs[:, :, 2]

    # ----------------------- Begin Code -----------------------

    # Inverse of the diagonal of L
    lower_diag_invrs_0 = 1.0 / diag_band[0]

    # First U band
    upper_0 = lower_diag_invrs_0 * upper_band[0]

    soln_0 = lower_diag_invrs_0 * rhs[0]

    # Forward substitution can use each L diagonal as soon as it is factored.
    # Save the U band and the partial solution for the backward sweep.
    def lu_and_forward(carry, x):
        """Factor row k and substitute its right-hand side using row k-1."""
        upper_prev, soln_prev = carry
        diag_k, lower_k, upper_k_lhs, rhs_k = x
        lower_diag_invrs_k = 1.0 / (diag_k - lower_k * upper_prev)
        upper_k = lower_diag_invrs_k * upper_k_lhs
        soln_k = lower_diag_invrs_k * (rhs_k - lower_k * soln_prev)
        return (upper_k, soln_k), (upper_k, soln_k)

    (upper_prev, soln_prev), (upper_mid, soln_mid) = jax.lax.scan(
        lu_and_forward,
        (upper_0, soln_0),
        (diag_band[1:-1], lower_band[1:-1], upper_band[1:-1], rhs[1:-1]),
        unroll=VERTICAL_UNROLL,
    )

    # The last row has no upper band.
    lower_diag_invrs_last = 1.0 / (diag_band[-1] - lower_band[-1] * upper_prev)
    soln_last = lower_diag_invrs_last * (rhs[-1] - lower_band[-1] * soln_prev)
    upper = jnp.concatenate([upper_0[None], upper_mid], axis=0)
    soln = jnp.concatenate([soln_0[None], soln_mid], axis=0)

    def backward_substitution(soln_next, x):
        soln_k_old, upper_k = x
        soln_k = soln_k_old - upper_k * soln_next
        return soln_k, soln_k

    _, soln = jax.lax.scan(
        backward_substitution,
        soln_last,
        (soln, upper),
        reverse=True,
        unroll=VERTICAL_UNROLL,
    )
    return jnp.concatenate([soln, soln_last[None]], axis=0)


@partial(jax.jit, static_argnames=("ndim", "nrhs", "ngrdcol"))
def tridiag_lu_solve_multiple_rhs_lhs(
    ndim: int, nrhs: int, ngrdcol: int, lhs, rhs
):
    """Solve multiple right-hand sides per column.

    JAX stores the matrix as (level, column, band) and the right-hand sides and
    solutions as (right-hand side, level, column).

    Returns:
        soln

    Fortran declarations (tridiag_lu_solve_multiple_rhs_lhs in src/CLUBB_core/tridiag_lu_solver.F90):

        ! ----------------------- Input Variables -----------------------
        integer, intent(in) :: &
          ndim,   & ! Matrix size
          nrhs,   & ! Number of right hand sides
          ngrdcol   ! Number of grid columns

        real( kind = core_rknd ), intent(in), dimension(ngrdcol,ndim,nrhs) ::  &
          rhs       !

        ! ----------------------- Input/Output Variables -----------------------
        real( kind = core_rknd ), intent(inout), dimension(-1:1,ngrdcol,ndim) :: &
          lhs   ! Matrices to solve, stored using band diagonal vectors
                ! -2 is the uppermost band, 2 is the lower most band, 0 is diagonal

        ! ----------------------- Output Variables -----------------------
        real( kind = core_rknd ), intent(out), dimension(ngrdcol,ndim,nrhs) ::  &
          soln     ! Solution vector
    """
    del ndim, nrhs, ngrdcol

    # Matrices to solve, stored using band diagonal vectors
    # -2 is the uppermost band, 2 is the lower most band, 0 is diagonal
    upper_band = lhs[:, :, 0]
    diag_band = lhs[:, :, 1]
    lower_band = lhs[:, :, 2]
    rhs_by_level = jnp.swapaxes(rhs, 0, 1)

    # ----------------------- Begin Code -----------------------

    # Inverse of the diagonal of L
    lower_diag_invrs_0 = 1.0 / diag_band[0]

    # First U band
    upper_0 = lower_diag_invrs_0 * upper_band[0]

    soln_0 = lower_diag_invrs_0 * rhs_by_level[0]

    # Forward substitution can use each L diagonal as soon as it is factored.
    # Save the U band and the partial solution for the backward sweep.
    def lu_and_forward(carry, x):
        """Factor row k and substitute its right-hand side using row k-1."""
        upper_prev, soln_prev = carry
        diag_k, lower_k, upper_k_lhs, rhs_k = x
        lower_diag_invrs_k = 1.0 / (diag_k - lower_k * upper_prev)
        upper_k = lower_diag_invrs_k * upper_k_lhs
        soln_k = lower_diag_invrs_k * (rhs_k - lower_k * soln_prev)
        return (upper_k, soln_k), (upper_k, soln_k)

    (upper_prev, soln_prev), (upper_mid, soln_mid) = jax.lax.scan(
        lu_and_forward,
        (upper_0, soln_0),
        (diag_band[1:-1], lower_band[1:-1], upper_band[1:-1], rhs_by_level[1:-1]),
        unroll=VERTICAL_UNROLL,
    )

    # The last row has no upper band.
    lower_diag_invrs_last = 1.0 / (diag_band[-1] - lower_band[-1] * upper_prev)
    soln_last = lower_diag_invrs_last * (rhs_by_level[-1] - lower_band[-1] * soln_prev)
    upper = jnp.concatenate([upper_0[None], upper_mid], axis=0)
    soln = jnp.concatenate([soln_0[None], soln_mid], axis=0)

    def backward_substitution(soln_next, x):
        soln_k_old, upper_k = x
        soln_k = soln_k_old - upper_k * soln_next
        return soln_k, soln_k

    _, soln = jax.lax.scan(
        backward_substitution,
        soln_last,
        (soln, upper),
        reverse=True,
        unroll=VERTICAL_UNROLL,
    )
    soln = jnp.swapaxes(
        jnp.concatenate([soln, soln_last[None]], axis=0),
        0, 1,
    )
    return soln


def tridiag_lu_solve(ndim: int, ngrdcol: int, lhs, rhs):
    """Solve a banded system per column for a rank-two or rank-three RHS.

    The matrix has axes (level, column, band). The solution uses the same
    axes as the RHS, with an optional leading right-hand-side dimension.

    Fortran declarations (tridiag_lu_solve_single_rhs_multiple_lhs in src/CLUBB_core/tridiag_lu_solver.F90):

        ! ----------------------- Input Variables -----------------------
        integer, intent(in) :: &
          ndim,   & ! Matrix size
          ngrdcol   ! Number of grid columns

        real( kind = core_rknd ), intent(in), dimension(ngrdcol,ndim) ::  &
          rhs       !

        ! ----------------------- Input/Output Variables -----------------------
        real( kind = core_rknd ), intent(inout), dimension(-1:1,ngrdcol,ndim) :: &
          lhs   ! Matrices to solve, stored using band diagonal vectors
                ! -2 is the uppermost band, 2 is the lower most band, 0 is diagonal

        ! ----------------------- Output Variables -----------------------
        real( kind = core_rknd ), intent(out), dimension(ngrdcol,ndim) ::  &
          soln     ! Solution vector
    """
    if lhs.ndim == 3 and rhs.ndim == 2:
        return tridiag_lu_solve_single_rhs_multiple_lhs(
            ndim, ngrdcol, lhs, rhs
        )
    if lhs.ndim == 3 and rhs.ndim == 3:
        return tridiag_lu_solve_multiple_rhs_lhs(
            ndim, rhs.shape[0], ngrdcol, lhs, rhs
        )
    raise ValueError("Unsupported lhs/rhs ranks for tridiag_lu_solve")
