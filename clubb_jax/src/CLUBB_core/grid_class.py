"""JAX implementations of selected ``grid_class.F90`` helpers.

Description:

Definition of a grid class and associated functions

The grid specification is as follows for an ASCENDING grid:

    +                ================== zm(nzm) =================== top
    |
    |
1/dzt(nzt)   +       ------------------ zt(nzt) -------------------
    |        |
    |        |
    +  1/dzm(nzm-1)  ================== zm(nzm-1) =================
             |
             |
             +       ------------------ zt(nzt-1) -----------------

                                          .
                                          .
                                          .
                                          .

                     ================== zm(k+1) ===================


                     ------------------ zt(k+1) -------------------


    +                ================== zm(k+1) ===================
    |
    |
1/dzt(k)     +       ------------------ zt(k) ---------------------
    |        |
    |        |
    +    1/dzm(k)    ================== zm(k) =====================
             |
             |
             +       ------------------ zt(k-1) -------------------


                     ================== zm(k-1) ===================


                     ------------------ zt(k-2) -------------------

                                          .
                                          .
                                          .
                                          .

             +       ------------------ zt(2) ---------------------
             |
             |
    +    1/dzm(2)    ================== zm(2) =====================
    |        |
    |        |
1/dzt(1)     +       ------------------ zt(1) ---------------------
    |
    |
    +                ================== zm(1) =====================  zm_init
                     //////////////////////////////////////////////  surface


The variable zm(k) stands for the momentum level altitude at momentum
level k; the variable zt(k) stands for the thermodynamic level altitude at
thermodynamic level k; the variable invrs_dzt(k) is the inverse distance
between momentum levels (over a central thermodynamic level k); and the
variable invrs_dzm(k) is the inverse distance between thermodynamic levels
(over a central momentum level k).  Please note that in the above diagram,
"invrs_dzt" is denoted "dzt", and "invrs_dzm" is denoted "dzm", such that
1/dzt is the distance between successive momentum levels k and k+1 (over a
central thermodynamic level k), and 1/dzm is the distance between successive
thermodynamic levels k-1 and k (over a central momentum level k).

The grid setup is compatible with a stretched (unevely-spaced) grid.  Thus,
the distance between successive grid levels may not always be constant.

NOTE:  Any future code written for use in the CLUBB parameterization should
       use interpolation formulas consistent with a stretched grid.  The
       simplest way to do so is to call the appropriate interpolation
       function from this module.  Interpolations should *not* be handled in
       the form of:  ( var_zm(k+1) + var_zm(k) ) / 2; *nor* in the form of:
       0.5*( var_zt(k) + var_zt(k-1) ).

References:

https://arxiv.org/pdf/1711.03675v1.pdf#nameddest=url:clubb_grid

Section 3c, p. 3548 /Numerical discretization/ of:
 ``A PDF-Based Model for Boundary Layer Clouds. Part I:
   Method and Model Description'' Golaz, et al. (2002)
   JAS, Vol. 59, pp. 3540--3551.

Porting deviations:
  * Fortran generic interfaces include scalar/1D/2D overloads and optional
    cubic interpolation through ``l_cubic_interp``.  JAX implements the active
    2D linear operator path used by the core.
  * Fortran band selector constants are 1-based; JAX uses Python 0-based
    ``T_ABOVE``, ``T_BELOW``, ``M_ABOVE``, and ``M_BELOW``.
  * Fortran mutates output arrays.  JAX returns arrays.

Observed Fortran differences retained in this diagnostic pass:
- Fortran grid-file readers, allocation/cleanup error codes, surface-elevation validation and quintic-flag checks are absent from this reduced interface.
"""

from __future__ import annotations

from typing import NamedTuple

import jax
import jax.numpy as jnp
import numpy as np
import sys
from clubb_jax.src.CLUBB_core.error_code import clubb_at_least_debug_level
from pathlib import Path

core_rknd = np.float64

# Adaptation: keeps a zero level spacing from dividing by zero; far below any real spacing.
_DZ_FLOOR = 1.0e-30

T_ABOVE = 0
T_BELOW = 1
M_ABOVE = 0
M_BELOW = 1

GRID_TYPE_EVEN = 1
GRID_TYPE_STRETCHED_ZT = 2
GRID_TYPE_STRETCHED_ZM = 3


_GRID_ARRAY_FIELDS = (
    "zm",
    "zt",
    "dzm",
    "dzt",
    "invrs_dzm",
    "invrs_dzt",
    "weights_zt2zm",
    "weights_zm2zt",
)

_GRID_STATIC_FIELDS = (
    "nzm",
    "nzt",
    "ngrdcol",
    "k_lb_zm",
    "k_ub_zm",
    "k_lb_zt",
    "k_ub_zt",
    "grid_dir_indx",
    "grid_dir",
)


@jax.tree_util.register_pytree_node_class
class Grid(NamedTuple):
    """Grid structure for CLUBB vertical discretization."""

    nzm: int
    nzt: int
    ngrdcol: int

    zm: jnp.ndarray
    zt: jnp.ndarray

    dzm: jnp.ndarray
    dzt: jnp.ndarray

    invrs_dzm: jnp.ndarray
    invrs_dzt: jnp.ndarray

    weights_zt2zm: jnp.ndarray
    weights_zm2zt: jnp.ndarray

    k_lb_zm: int
    k_ub_zm: int
    k_lb_zt: int
    k_ub_zt: int

    grid_dir_indx: int
    grid_dir: float

    def replace(self, **kwargs):
        return self._replace(**kwargs)

    def tree_flatten(self):
        children = tuple(getattr(self, name) for name in _GRID_ARRAY_FIELDS)
        aux_data = tuple(getattr(self, name) for name in _GRID_STATIC_FIELDS)
        return children, aux_data

    @classmethod
    def tree_unflatten(cls, aux_data, children):
        data = dict(zip(_GRID_STATIC_FIELDS, aux_data))
        data.update(dict(zip(_GRID_ARRAY_FIELDS, children)))
        return cls(**data)


def setup_grid(
    ngrdcol: int,
    deltaz,
    zm_init,
    zm_top,
    l_ascending_grid: bool = True,
    grid_type: int = GRID_TYPE_EVEN,
    momentum_heights=None,
    thermodynamic_heights=None,
) -> Grid:
    """Grid Constructor

    Set up each column using its own grid bounds and a common level count.
    Host models supply the heights for every column directly.

    References:
    ``Equations for CLUBB'',  Sec. 8,  Grid Configuration.

    Fortran declarations (setup_grid in src/CLUBB_core/grid_class.F90):

        !--------------------------- Input Variables ---------------------------
        integer, intent(in) ::  &
          nzmax, &  ! Number of vertical levels in grid      [#]
          ngrdcol

        !--------------------------- Input/Output Variables ---------------------------
        type(grid), intent(inout) :: gr

        !--------------------------- Input Variables ---------------------------
        real( kind = core_rknd ), dimension(ngrdcol), intent(in) ::  &
          sfc_elevation  ! Elevation of ground level    [m AMSL]

        ! True if CLUBB is being implemented and run in a host model
        logical, intent(in) :: l_implemented

        ! Flag for having the model use its traditional ascending grid (where the
        ! lowest-numbered grid level is at the surface or model lower boundary).
        ! When this flag is turned off, a descending grid is used (where the
        ! lowest-numbered grid level is at the model upper boundary).
        logical, intent(in) :: l_ascending_grid

        ! If CLUBB is running on it's own, this option determines if it is using:
        ! 1) an evenly-spaced grid;
        ! 2) a stretched (unevenly-spaced) grid entered on the thermodynamic grid
        !    levels (with momentum levels set halfway between thermodynamic levels);
        !    or
        ! 3) a stretched (unevenly-spaced) grid entered on the momentum grid levels
        !    (with thermodynamic levels set halfway between momentum levels).
        integer, intent(in) :: grid_type

        ! If the CLUBB model is running by itself, and is using an evenly-spaced
        ! grid (grid_type = 1), it needs the vertical grid spacing and
        ! momentum-level starting altitude as input.
        real( kind = core_rknd ), dimension(ngrdcol), intent(in) ::  &
          deltaz,   & ! Vertical grid spacing                  [m]
          zm_init,  & ! Initial grid altitude (momentum level) [m]
          zm_top      ! Maximum grid altitude (momentum level) [m]

        ! If the CLUBB parameterization is implemented in a host model, it needs to
        ! use the host model's momentum level altitudes and thermodynamic level
        ! altitudes.
        ! If the CLUBB model is running by itself, but is using a stretched grid
        ! entered on thermodynamic levels (grid_type = 2), it needs to use the
        ! thermodynamic level altitudes as input.
        ! If the CLUBB model is running by itself, but is using a stretched grid
        ! entered on momentum levels (grid_type = 3), it needs to use the momentum
        ! level altitudes as input.
        real( kind = core_rknd ), intent(in), dimension(ngrdcol,nzmax) :: &
          momentum_heights    ! Momentum level altitudes (input)      [m]

        real( kind = core_rknd ), intent(in), dimension(ngrdcol,nzmax-1) :: &
          thermodynamic_heights ! Thermodynamic level altitudes (input) [m]

        !--------------------------- Input/Output Variables ---------------------------
        type(err_info_type), intent(inout) :: &
          err_info        ! err_info struct containing err_code and err_header
    """
    deltaz_arr = _as_column_input(deltaz, ngrdcol, "deltaz")
    zm_init_arr = _as_column_input(zm_init, ngrdcol, "zm_init")
    zm_top_arr = _as_column_input(zm_top, ngrdcol, "zm_top")

    if grid_type not in (
        GRID_TYPE_EVEN,
        GRID_TYPE_STRETCHED_ZT,
        GRID_TYPE_STRETCHED_ZM,
    ):
        print("Invalid grid type: ", grid_type, file=sys.stderr)
        raise ValueError(f"Unsupported grid_type={grid_type}.")
    if not l_ascending_grid:
        raise ValueError(
            "l_ascending_grid=False is not supported by the JAX grid operators."
        )

    if grid_type == GRID_TYPE_EVEN:
        nzm = np.floor((zm_top_arr - zm_init_arr + deltaz_arr) / deltaz_arr).astype(int)
        if np.any(nzm != nzm[0]):
            raise ValueError("setup_grid requires the same number of levels in every column")
        nzm = int(nzm[0])
        nzt = nzm - 1
        if nzm < 2 or nzt < 1:
            raise ValueError(
                f"Invalid derived grid dimensions: nzm={nzm}, nzt={nzt}."
            )
        zm, zt = _setup_even_grid(nzm, ngrdcol, deltaz_arr, zm_init_arr)
    elif grid_type == GRID_TYPE_STRETCHED_ZT:
        zt_in = _prepare_height_array(
            "thermodynamic_heights", thermodynamic_heights, ngrdcol
        )
        _validate_monotonic_increasing("thermodynamic_heights", zt_in)
        if np.any(zt_in[0, :] <= zm_init_arr):
            print("Stretched zt grid cannot fulfill zm_init requirement", file=sys.stderr)
            print("It is recommended to check the zm grid for all columns of the chunk", file=sys.stderr)
            raise ValueError(
                "Stretched zt grid lowest thermodynamic level must be above zm_init."
            )
        end_idx = np.array([np.searchsorted(zt_in[:, i], zm_top_arr[i], side="right") - 1 for i in range(ngrdcol)])
        if np.any(end_idx < 0):
            print("Stretched zt grid cannot fulfill zm_top requirement", file=sys.stderr)
            print("It is recommended to check the zt grid for all columns of the chunk", file=sys.stderr)
            raise ValueError("Stretched zt grid cannot fulfill zm_top requirement.")
        if np.any(end_idx != end_idx[0]):
            raise ValueError("setup_grid requires the same number of levels in every column")
        zt = zt_in[:int(end_idx[0]) + 1, :]
        nzt = zt.shape[0]
        nzm = nzt + 1
        zm = _calc_zm_from_zt(nzm, nzt, ngrdcol, zt, zm_init_arr)
    else:
        zm_in = _prepare_height_array("momentum_heights", momentum_heights, ngrdcol)
        _validate_monotonic_increasing("momentum_heights", zm_in)
        begin_idx = np.array([np.searchsorted(zm_in[:, i], zm_init_arr[i], side="left") for i in range(ngrdcol)])
        end_idx = np.array([np.searchsorted(zm_in[:, i], zm_top_arr[i], side="right") - 1 for i in range(ngrdcol)])
        if np.any(begin_idx >= zm_in.shape[0]):
            print("Stretched zm grid cannot fulfill zm_init requirement", file=sys.stderr)
            print("It is recommended to check the zm grid for all columns of the chunk", file=sys.stderr)
            raise ValueError("Stretched zm grid cannot fulfill zm_init requirement.")
        if np.any(end_idx < begin_idx):
            print("Stretched zm grid cannot fulfill zm_top requirement", file=sys.stderr)
            print("It is recommended to check the zt grid for all columns of the chunk", file=sys.stderr)
            raise ValueError("Stretched zm grid cannot fulfill zm_top requirement.")
        nzm = end_idx - begin_idx + 1
        if np.any(nzm != nzm[0]):
            raise ValueError("setup_grid requires the same number of levels in every column")
        zm = np.stack([zm_in[begin_idx[i]:end_idx[i] + 1, i] for i in range(ngrdcol)], axis=1)
        nzm = zm.shape[0]
        nzt = nzm - 1
        if nzm < 2 or nzt < 1:
            raise ValueError(
                f"Stretched zm grid produced invalid dimensions: nzm={nzm}, nzt={nzt}."
            )
        zt = 0.5 * (zm[:-1, :] + zm[1:, :])

    if nzm > 250 and clubb_at_least_debug_level(1):
        print("Warning:  running with vertical grid which is larger than", 250, "levels.", file=sys.stderr)
        print("This may take a lot of CPU time and memory.", file=sys.stderr)

    dzm, dzt, invrs_dzm, invrs_dzt = _calc_grid_spacings(
        nzm, ngrdcol, zm, zt
    )
    weights_zt2zm = _calc_zt2zm_weights(nzm, nzt, ngrdcol, zm, zt)
    weights_zm2zt = _calc_zm2zt_weights(nzt, ngrdcol, zm, zt, dzt)

    return Grid(
        nzm=nzm,
        nzt=nzt,
        ngrdcol=ngrdcol,
        zm=jnp.asarray(zm),
        zt=jnp.asarray(zt),
        dzm=jnp.asarray(dzm),
        dzt=jnp.asarray(dzt),
        invrs_dzm=jnp.asarray(invrs_dzm),
        invrs_dzt=jnp.asarray(invrs_dzt),
        weights_zt2zm=jnp.asarray(weights_zt2zm),
        weights_zm2zt=jnp.asarray(weights_zm2zt),
        k_lb_zm=0,
        k_ub_zm=nzm - 1,
        k_lb_zt=0,
        k_ub_zt=nzt - 1,
        grid_dir_indx=1,
        grid_dir=1.0,
    )


def _as_column_input(value, ngrdcol: int, name: str):
    if isinstance(value, (int, float)):
        return np.full(ngrdcol, value, dtype=core_rknd)
    arr = np.asarray(value, dtype=core_rknd)
    if arr.shape != (ngrdcol,):
        raise ValueError(f"{name} must have shape ({ngrdcol},), got {arr.shape}.")
    return arr


def _prepare_height_array(name: str, heights, ngrdcol: int):
    if heights is None:
        raise ValueError(f"{name} must be provided for stretched grid setup.")
    arr = np.asarray(heights, dtype=core_rknd)
    if arr.ndim == 1:
        arr = np.tile(arr[:, None], (1, ngrdcol))
    if arr.ndim != 2:
        raise ValueError(f"{name} must be 1D or 2D, got shape {arr.shape}.")
    if arr.shape[1] != ngrdcol:
        raise ValueError(
            f"{name} last dimension must match ngrdcol={ngrdcol}, got {arr.shape[1]}."
        )
    return arr


def _validate_monotonic_increasing(name: str, arr) -> None:
    if arr.shape[0] < 1:
        raise ValueError(f"{name} must contain at least one level.")
    if np.any(np.diff(arr, axis=0) <= 0.0):
        raise ValueError(f"{name} must be strictly increasing with level index.")


def _setup_even_grid(nzm: int, ngrdcol: int, deltaz, zm_init):
    k_indices = np.arange(nzm, dtype=core_rknd)
    zm = zm_init[None, :] + deltaz[None, :] * k_indices[:, None]
    zt = 0.5 * (zm[:-1, :] + zm[1:, :])
    return zm, zt


def _calc_zm_from_zt(nzm: int, nzt: int, ngrdcol: int, zt, zm_init):
    zm = np.zeros((nzm, ngrdcol), dtype=core_rknd)
    zm[1:-1, :] = 0.5 * (zt[:-1, :] + zt[1:, :])
    zm[0, :] = np.asarray(zm_init, dtype=core_rknd)
    if nzt > 1:
        zm[-1, :] = zt[-1, :] + 0.5 * (zt[-1, :] - zt[-2, :])
    else:
        zm[-1, :] = zt[-1, :] + (zt[-1, :] - zm[0, :])
    return zm


def _calc_grid_spacings(nzm: int, ngrdcol: int, zm, zt):
    dzm = np.zeros((nzm, ngrdcol), dtype=core_rknd)
    dzt = zm[1:, :] - zm[:-1, :]

    dzm[1:-1, :] = zt[1:, :] - zt[:-1, :]
    dzm[0, :] = 2.0 * (zt[0, :] - zm[0, :])
    dzm[-1, :] = dzm[-2, :]

    invrs_dzm = np.where(np.abs(dzm) > _DZ_FLOOR, 1.0 / dzm, 0.0)
    invrs_dzt = np.where(np.abs(dzt) > _DZ_FLOOR, 1.0 / dzt, 0.0)
    return dzm, dzt, invrs_dzm, invrs_dzt


def _calc_zt2zm_weights(nzm: int, nzt: int, ngrdcol: int, zm, zt):
    weights = np.zeros((2, nzm, ngrdcol), dtype=core_rknd)

    for k in range(1, nzm - 1):
        denom = zt[k, :] - zt[k - 1, :]
        weights[T_ABOVE, k, :] = (zm[k, :] - zt[k - 1, :]) / (denom + _DZ_FLOOR)
        weights[T_BELOW, k, :] = (zt[k, :] - zm[k, :]) / (denom + _DZ_FLOOR)

    if nzt >= 2:
        denom0 = zt[1, :] - zt[0, :]
        weights[T_ABOVE, 0, :] = (zm[0, :] - zt[0, :]) / (denom0 + _DZ_FLOOR)
        weights[T_BELOW, 0, :] = (zt[1, :] - zm[0, :]) / (denom0 + _DZ_FLOOR)

        denomn = zt[-1, :] - zt[-2, :]
        weights[T_ABOVE, -1, :] = (zm[-1, :] - zt[-2, :]) / (denomn + _DZ_FLOOR)
        weights[T_BELOW, -1, :] = (zt[-1, :] - zm[-1, :]) / (denomn + _DZ_FLOOR)
    else:
        weights[T_ABOVE, 0, :] = 1.0
        weights[T_ABOVE, -1, :] = 1.0

    return weights


def _calc_zm2zt_weights(nzt: int, ngrdcol: int, zm, zt, dzt):
    weights = np.zeros((2, nzt, ngrdcol), dtype=core_rknd)
    for k in range(nzt):
        total_dist = dzt[k, :] + _DZ_FLOOR
        weights[M_ABOVE, k, :] = (zt[k, :] - zm[k, :]) / total_dist
        weights[M_BELOW, k, :] = (zm[k + 1, :] - zt[k, :]) / total_dist
    return weights


def read_grid_file(path: str) -> np.ndarray:
    """Read a grid file and return altitude array.

    A grid file (*.grd) lists one altitude [m] per line. Stretched grids
    (grid_type 2 or 3) read their thermodynamic or momentum levels from one;
    the Fortran reads it in read_grid_heights.

    Args:
        path: Path to the .grd file

    Returns:
        1D numpy array of altitude values [m]
    """
    lines = Path(path).read_text().splitlines()
    values = []
    for line in lines:
        line = line.strip()
        if not line or line.startswith('!') or line.startswith('#'):
            continue
        values.append(float(line))
    return np.array(values)


def zt2zm(nzm: int, nzt: int, ngrdcol: int, gr, azt, zm_min=None):
    """Function to interpolate a variable located on the thermodynamic grid
    levels (azt) to the momentum grid levels (azm).  This function inputs the
    entire azt array and outputs the results as an azm array.  The
    formulation used is compatible with a stretched (unevenly-spaced) grid.
    """
    # Interpolate the value of a thermodynamic-level variable to the central
    # momentum level, k, between two successive thermodynamic levels using
    # linear interpolation.
    interior = (
        gr.weights_zt2zm[T_ABOVE, 1:nzm - 1, :] * azt[1:nzt, :]
        + gr.weights_zt2zm[T_BELOW, 1:nzm - 1, :] * azt[:nzt - 1, :]
    )

    # Set the value of the thermodynamic-level variable, azt, at momentum
    # level 1.  The name of the variable when interpolated/extended to momentum
    # levels is azm.  This is the lower boundary for an ascending grid and the
    # upper boundary for a descending grid.
    lower_ascending = azt[:1, :]
    upper_ascending = (
        gr.weights_zt2zm[T_ABOVE, nzm - 1:nzm, :] * azt[nzt - 1:nzt, :]
        + gr.weights_zt2zm[T_BELOW, nzm - 1:nzm, :] * azt[nzt - 2:nzt - 1, :]
    )
    # Use a linear extension based on the values of azt at levels 1 and 2 to
    # find the value of azm at level 1.
    lower_descending = (
        gr.weights_zt2zm[T_ABOVE, :1, :] * azt[1:2, :]
        + gr.weights_zt2zm[T_BELOW, :1, :] * azt[:1, :]
    )
    upper_descending = azt[nzt - 1:nzt, :]

    is_ascending = gr.grid_dir_indx == 1
    lower = jnp.where(is_ascending, lower_ascending, lower_descending)
    upper = jnp.where(is_ascending, upper_ascending, upper_descending)

    azm = jnp.concatenate([lower, interior, upper], axis=0)
    if zm_min is not None:
        azm = jnp.maximum(azm, zm_min)
    return azm


def zm2zt(nzm: int, nzt: int, ngrdcol: int, gr, azm, zt_min=None):
    """Function to interpolate a variable located on the momentum grid levels
    (azm) to the thermodynamic grid levels (azt).  This function inputs the
    entire azm array and outputs the results as an azt array.  The formulation
    used is compatible with a stretched (unevenly-spaced) grid.
    """
    # Interpolate the value of a momentum-level variable to the central
    # thermodynamic level, k, between two successive momentum levels using
    # linear interpolation.
    azt = (
        gr.weights_zm2zt[M_ABOVE, :, :] * azm[1:nzm, :]
        + gr.weights_zm2zt[M_BELOW, :, :] * azm[:nzt, :]
    )
    if zt_min is not None:
        azt = jnp.maximum(azt, zt_min)
    return azt


def zt2zm2zt(nzm: int, nzt: int, ngrdcol: int, gr, azt, zt_min=None):
    """Function to interpolate a variable located on the thermodynamic grid
    levels (azt) to the momentum grid levels (azm), then interpolate back
    to thermodynamic grid levels (azt).

    Note:
      This is intended for smoothing variables.

    Returns:
        zt2zm2zt

    Fortran declarations (zt2zm2zt in src/CLUBB_core/grid_class.F90):

        ! ------------------------------ Input Variable ------------------------------
        integer, intent(in) :: &
          nzm, &
          nzt, &
          ngrdcol

        type (grid), intent(in) :: gr

        real( kind = core_rknd ), intent(in), dimension(ngrdcol,nzt) :: &
          azt    ! Variable on thermodynamic grid levels    [units vary]

        ! ------------------------------ Return Variable ------------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzt) :: &
          zt2zm2zt    ! Variable when smoothed and back on thermodynamic levels

        !---------------------------- Optional Input Variable ----------------------------
        real( kind = core_rknd ), optional, intent(in) :: &
          zt_min
    """
    # Interpolate azt to momentum levels
    # Interpolate back to thermodynamic levels
    return zm2zt(nzm, nzt, ngrdcol, gr, zt2zm(nzm, nzt, ngrdcol, gr, azt), zt_min)


def zm2zt2zm(nzm: int, nzt: int, ngrdcol: int, gr, azm, zm_min=None):
    """Function to interpolate a variable located on the momentum grid
    levels(azm) to thermodynamic grid levels (azt), then interpolate
    back to momentum grid levels (azm).

    Note:
      This is intended for smoothing variables.

    Returns:
        zm2zt2zm

    Fortran declarations (zm2zt2zm in src/CLUBB_core/grid_class.F90):

        ! ------------------------------ Input Variable ------------------------------
        integer, intent(in) :: &
          nzm, &
          nzt, &
          ngrdcol

        type (grid), intent(in) :: gr

        real( kind = core_rknd ), intent(in), dimension(ngrdcol,nzm) :: &
          azm    ! Variable on momentum grid levels    [units vary]

        ! ------------------------------ Return Variable ------------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzm) :: &
          zm2zt2zm    ! Variable when smoothed and back on momentum levels

        !---------------------------- Optional Input Variable ----------------------------
        real( kind = core_rknd ), optional, intent(in) :: &
          zm_min
    """
    # Interpolate azt to termodynamic levels
    # Interpolate back to momentum levels
    return zt2zm(nzm, nzt, ngrdcol, gr, zm2zt(nzm, nzt, ngrdcol, gr, azm), zm_min)


def ddzm(nzm: int, nzt: int, ngrdcol: int, gr, azm):
    """Takes the derivative of variables that are located on momentum grid levels
    across the thermodynamic grid levels. Output is located on thermodynamic
    levels.

    Returns:
        ddzm

    Fortran declarations (ddzm in src/CLUBB_core/grid_class.F90):

        !--------------------------- Input Variables ---------------------------
        integer, intent(in) :: &
          nzm, &
          nzt, &
          ngrdcol

        type (grid), intent(in) :: gr

        real( kind = core_rknd ), intent(in), dimension(ngrdcol,nzm) :: &
          azm    ! Variable on momentum grid levels    [units vary]

        !--------------------------- Output Variables ---------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzt) :: &
          ddzm    ! Vertical derivative of azm (thermo. levs.) [units vary / m]
    """
    # Vertical derivative of azm (thermo. levs.) [units vary / m]
    ddzm = (azm[1:nzm, :] - azm[:nzt, :]) * gr.invrs_dzt
    return ddzm


def ddzt(nzm: int, nzt: int, ngrdcol: int, gr, azt):
    """Takes the derivative of variables that are located on thermodynamic
    grid levels across the momentum grid levels. Output is located on
    momentum levels.

    Returns:
        ddzt

    Fortran declarations (ddzt in src/CLUBB_core/grid_class.F90):

        !--------------------------- Input Variables ---------------------------
        integer, intent(in) :: &
          nzm, &
          nzt, &
          ngrdcol

        type (grid), intent(in) :: gr

        real( kind = core_rknd ), intent(in), dimension(ngrdcol,nzt) :: &
          azt    ! Variable on thermodynamic grid levels    [units vary]

        !--------------------------- Output Variables ---------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzm) :: &
          ddzt    ! Vertical derivative of azt (mom.levs.) [units vary / m]
    """
    # Vertical derivative of azt (mom.levs.) [units vary / m]
    interior = (azt[1:nzt, :] - azt[:nzt - 1, :]) * gr.invrs_dzm[1:nzm - 1, :]
    return jnp.concatenate([interior[:1, :], interior, interior[-1:, :]], axis=0)
