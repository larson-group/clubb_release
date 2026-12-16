"""JAX port of remapping_module.F90.

Porting deviations:
- The Fortran public ``remap_iv_from_var_name`` helper is not ported here; JAX
  callers currently pass ``iv`` directly.
- Debug-only conservation, monotonicity, consistency, and remap-matrix checks
  that only print/stop at debug level >= 2 are omitted from the jitted path.
- ``calc_mass_over_grid_intervals`` is vectorized over columns and integrates a
  cumulative piecewise-quadratic mass function rather than reproducing the
  Fortran sequential loop state.  It computes the same exact integral for the
  linear density spline, up to floating-point summation order.
- Optional ``R_ij`` accepts a previously computed matrix. A newly computed
  matrix stays local rather than mutating a Fortran allocatable cache.
- The PPM port implements the active ``kord = 4`` vertical remapping path.  The
  Fortran ``kord >= 7`` Huynh branch is not implemented because the CLUBB call
  site fixes ``kord`` to 4.
"""
from __future__ import annotations

import jax
import sys
import jax.numpy as jnp

from clubb_jax.src.CLUBB_core.constants_clubb import grav

_CONS_ULLRICH_REMAP = 1    # model_flags.F90 cons_ullrich_remap
_PPM_REMAP = 2             # model_flags.F90 ppm_remap

#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
#
#
#                GENERAL REMAPPING FUNCTIONS AND SUBROUTINES
#
#
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------


def calc_mass_over_grid_intervals(ngrdcol, total_idx_lin_spline, lin_spline_rho_vals,
                                 lin_spline_rho_levels, grid_levels_idx, grid_levels):
    """Calculate the mass over every interval (grid_levels(k) to grid_levels(k+1))
    of the grid levels (grid_levels).
    This function assumes a linear spline for rho, defined by the values of
    rho (lin_spline_rho_vals) given at the altitudes (lin_spline_rho_levels).
    So with the assumption that the linear spline is the exact rho function, this function
    computes the exact mass over each interval, such that any target grid with the same lowest
    and highest level would give the same total mass, if the linear spline is the same.

    Returns:
        mass_per_interval

    Fortran declarations (calc_mass_over_grid_intervals in src/CLUBB_core/remapping_module.F90):

        !--------------------- Input Variables ---------------------
        integer, intent(in) :: ngrdcol ! Number of grid columns
        integer, intent(in) :: &
          total_idx_lin_spline, &  ! The total numer of indices of the spline points []
          grid_levels_idx          ! The total numer of indices of the grid levels   []

        real( kind = core_rknd ), dimension(ngrdcol,total_idx_lin_spline), intent(in) ::  &
          lin_spline_rho_vals,  &    ! Dry, static density                   [kg/m^3]
          lin_spline_rho_levels      ! The altitudes of the given rho values [m]
        ! Note:  The lin_spline_rho_levels and lin_spline_rho_vals need to be arranged from
        !        lowest to highest in altitude

        real( kind = core_rknd ), dimension(ngrdcol,grid_levels_idx), intent(in) :: &
          grid_levels ! levels of grid over which the masses shoud be calculated [m]

        !--------------------- Output Variable ----------------------
        real( kind = core_rknd ), dimension(ngrdcol,grid_levels_idx-1) :: &
          mass_per_interval ! Array to store the mass of each interval
    """
    # Note:  The lin_spline_rho_levels and lin_spline_rho_vals need to be arranged from
    #        lowest to highest in altitude
    #--------------------- Begin Code ---------------------
    # check if highest value of lin spline is higher or equal to highest level of target grid
    # find first level and set initial val_below and level_below
    # find all spline connection points between the level_below and the next grid level
    # in grid_levels and add up their masses, finally the rho value on the next grid level is
    # interpolated and the last part of mass added to the total mass of that interval
    seg_mass = (lin_spline_rho_levels[1:, :] - lin_spline_rho_levels[:-1, :]) * (
        lin_spline_rho_vals[:-1, :] + lin_spline_rho_vals[1:, :]
    ) * 0.5
    mass_cumulative = jnp.concatenate(
        (jnp.zeros((1, ngrdcol), dtype=lin_spline_rho_vals.dtype), jnp.cumsum(seg_mass, axis=-2)), axis=-2,
    )
    # JAX searchsorted accepts a sorted vector; batch just that search operation.
    segment = jax.vmap(lambda levels, targets: jnp.searchsorted(levels, targets, side="right"), in_axes=-1, out_axes=-1)(
        lin_spline_rho_levels, grid_levels,
    ) - 1
    segment = jnp.clip(segment, 0, total_idx_lin_spline - 2)
    z_lo = jnp.take_along_axis(lin_spline_rho_levels, segment, axis=-2)
    z_hi = jnp.take_along_axis(lin_spline_rho_levels, segment + 1, axis=-2)
    rho_lo = jnp.take_along_axis(lin_spline_rho_vals, segment, axis=-2)
    rho_hi = jnp.take_along_axis(lin_spline_rho_vals, segment + 1, axis=-2)
    rho_z = rho_lo + (rho_hi - rho_lo) * (grid_levels - z_lo) / (z_hi - z_lo)
    mass_at_levels = jnp.take_along_axis(mass_cumulative, segment, axis=-2) + (
        grid_levels - z_lo
    ) * (rho_lo + rho_z) * 0.5
    mass_per_interval = mass_at_levels[1:grid_levels_idx, :] - mass_at_levels[:grid_levels_idx - 1, :]
    return mass_per_interval


#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
#
#                LINEAR REMAPPING METHOD BY ULLRICH ET AL.
#        formula (30) in 'Arbitrary-Order Conservative and Consistent
#                         Remapping and a Theory of Linear Maps: Part II'
#
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------

def remapping_matrix(ngrdcol, levels_source_idx, levels_target_idx, levels_source, levels_target):
    """Implements the remapping scheme proposed by Ullrich et al. in
    'Arbitrary-Order Conservative and Consistent Remapping and a Theory of Linear Maps: Part II'
    in formula (30)

    Returns:
        remapping_matrix

    Fortran declarations (remapping_matrix in src/CLUBB_core/remapping_module.F90):

        integer, intent(in) :: ngrdcol ! Number of grid columns

        !--------------------- Input Variables ---------------------
        integer, intent(in) :: &
          levels_source_idx, & ! number of levels in the target grid []
          levels_target_idx    ! number of levels in the source grid []

        real( kind = core_rknd ), dimension(ngrdcol,levels_source_idx), intent(in) :: &
          levels_source ! the pressure levels in the source grid [kg/(ms^2)]

        real( kind = core_rknd ), dimension(ngrdcol,levels_target_idx), intent(in) :: &
          levels_target ! the pressure levels in the target grid [kg/(ms^2)]

        !--------------------- Output Variable ---------------------
        real( kind = core_rknd ), dimension(ngrdcol,levels_target_idx-1,levels_source_idx-1) :: &
          remapping_matrix ! matrix to apply to input values for remapping (R_ij) []
    """
    tgt_lo = levels_target[None, :-1, :]
    tgt_hi = levels_target[None, 1:, :]
    src_lo = levels_source[:-1, None, :]
    src_hi = levels_source[1:, None, :]
    omega_upper = jnp.maximum(tgt_hi, src_hi)
    omega_lower = jnp.minimum(tgt_lo, src_lo)
    omega = jnp.where(omega_upper < omega_lower, jnp.abs(omega_upper - omega_lower), 0.0)
    remapping_matrix = omega / jnp.abs(tgt_hi - tgt_lo)
    return remapping_matrix


def matrix_vector_mult(ngrdcol, dim_input, dim_output, x_vectors, A_matrices):
    """Calculates the matrix-vector product y = Ax, where A is a matrix with dim_output x dim_input
    and y,x are vectors with x having dim_input many entries and y having dim_output many entries.
    The result y is calculated for every ngrdcol

    Returns:
        y_vectors

    Fortran declarations (matrix_vector_mult in src/CLUBB_core/remapping_module.F90):

        !--------------------- Input Variables ---------------------
        integer, intent(in) :: &
          ngrdcol, &
          dim_input, & ! dimension of the input vector []
          dim_output   ! dimension of the output vector []

        real( kind = core_rknd ), dimension(ngrdcol,dim_input), intent(in) :: &
          x_vectors  ! values of the x vectors (ngrdcol many vectors)

        real( kind = core_rknd ), dimension(ngrdcol,dim_output,dim_input), intent(in) :: &
          A_matrices ! values of the matrices (ngrdcol many matrices)

        !--------------------- Output Variable ---------------------
        real( kind = core_rknd ), dimension(ngrdcol,dim_output) :: &
          y_vectors ! values of the y vectors (ngrdcol many vectors)
    """
    #--------------------- Begin Code ---------------------
    # matrix vector multiplication
    return jnp.einsum('jki,ji->ki', A_matrices, x_vectors)


def _pressure_levels(mass_on_cells, p_sfc):
    """Hydrostatic pressure at each grid level: p[0]=p_sfc; p[k]=p[k-1] − mass[k-1]·grav. Vectorized over cols."""
    # Calculate pressure levels from altitudes and densities
    dp = mass_on_cells * grav                                        # (ncell, ngrdcol)
    p_levels = p_sfc[None, :] - jnp.concatenate(
        [jnp.zeros((1, mass_on_cells.shape[-1]), dtype=mass_on_cells.dtype), jnp.cumsum(dp, axis=-2)], axis=-2)
    return p_levels


#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
#
#                PIECEWISE PARABOLIC METHOD BY ULLRICH AND WOODWARD
#        in 'The Piecewise Parabolic Method (PPM) for gas-dynamical simulations'
#
# The implementation of the PPM was obtained from the Energy Exascale Earth
# System Model project, sponsored by the U.S.Department of Energy, Office of
# Science, Office of Biological and Environmental Research Earth Systems Model
# Development Program area of Earth and Environmental System Modeling.
#
# https://github.com/E3SM-Project/E3SM/blob/master/components/eam/src/dynamics/fv/mapz_module.F90
#
# The subroutines kmppm, steepz, ppm2m and map1_ppm were obtained
# from the E3SM code.
#
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------

def kmppm(dm, AA, AL, AR, A6, lmt):
    """the monotonicity constrained defined in the PPM paper

    Fortran declarations (kmppm in src/CLUBB_core/remapping_module.F90):

        !--------------------- Input Variables ---------------------
        real(core_rknd), intent(in) :: &
            dm(*)
        integer, intent(in) :: &
            itot      ! Total Longitudes
        integer, intent(in) :: &
            lmt     ! 0: Standard PPM constraint
                    ! 1: Improved full monotonicity constraint (Lin)
                    ! 2: Positive definite constraint
                    ! 3: do nothing (return immediately)

        !--------------------- Input/Output Variables ---------------------
        real(core_rknd), intent(inout) :: &
            a4(4,*)   ! AA <-- a4(1,i)
    """
    if lmt == 3:
        return AL, AR, A6
    if lmt == 0:
        # Standard PPM constraint
        da1 = AR - AL
        da2 = da1 ** 2
        a6da = A6 * da1
        dm0 = dm == 0.0
        lo = (~dm0) & (a6da < -da2)
        hi = (~dm0) & (a6da > da2)
        A6n = jnp.where(dm0, 0.0, jnp.where(lo, 3.0 * (AL - AA), jnp.where(hi, 3.0 * (AR - AA), A6)))
        ARn = jnp.where(dm0, AA, jnp.where(lo, AL - 3.0 * (AL - AA), AR))   # AR = AL - A6 (lo branch)
        ALn = jnp.where(dm0, AA, jnp.where(hi, AR - 3.0 * (AR - AA), AL))   # AL = AR - A6 (hi branch)
        return ALn, ARn, A6n
    if lmt == 1:
        # Improved full monotonicity constraint (Lin)
        # Note: no need to provide first guess of A6 <-- a4(4,i)
        qmp = 2.0 * dm
        ALn = AA - jnp.sign(qmp) * jnp.minimum(jnp.abs(qmp), jnp.abs(AL - AA))
        ARn = AA + jnp.sign(qmp) * jnp.minimum(jnp.abs(qmp), jnp.abs(AR - AA))
        A6n = 3.0 * (2.0 * AA - (ALn + ARn))
        return ALn, ARn, A6n
    # Positive definite constraint
    cond = jnp.abs(AR - AL) < -A6
    a6_safe = jnp.where(A6 != 0.0, A6, 1.0)
    fmin = AA + 0.25 * (AR - AL) ** 2 / a6_safe + A6 / 12.0
    neg = cond & (fmin < 0.0)
    b1 = neg & (AA < AR) & (AA < AL)
    b2 = neg & (~b1) & (AR > AL)
    b3 = neg & (~b1) & (~b2)
    ALn = jnp.where(b1, AA, jnp.where(b3, AR - 3.0 * (AR - AA), AL))
    ARn = jnp.where(b1, AA, jnp.where(b2, AL - 3.0 * (AL - AA), AR))
    A6n = jnp.where(b1, 0.0, jnp.where(b2, 3.0 * (AL - AA), jnp.where(b3, 3.0 * (AR - AA), A6)))
    return ALn, ARn, A6n


def ppm2m(AA, delp, iv, kord):
    """PPM sub-grid reconstruction (remapping_module.F90:ppm2m), top→surface ordering. AA=cell means (km, ncol),
    delp=layer thicknesses (km, ncol). Returns (AL, AR, A6) for f(s)=AL+s[(AR-AL)+A6(1-s)]. Faithful to the
    kord=4 path (the only one map1_ppm uses); the kord>=7 Huynh branch is omitted.

    Fortran declarations (ppm2m in src/CLUBB_core/remapping_module.F90):

        !--------------------- Input Variables ---------------------
        integer, intent(in):: iv    ! iv =-1: winds
                                    ! iv = 0: positive definite scalars
                                    ! iv = 1: others
        integer, intent(in):: i1   ! Starting longitude
        integer, intent(in):: i2   ! Finishing longitude
        integer, intent(in):: km   ! vertical dimension
        integer, intent(in):: kord    ! Order (or more accurately method no.):
        real (core_rknd), intent(in):: delp(i1:i2,km)     ! layer pressure thickness

        !--------------------- Input/Output Variables ---------------------
        real (core_rknd), intent(inout):: a4(4,i1:i2,km)  ! Interpolated values
    """
    km, ncol = AA.shape
    z = jnp.zeros((1, ncol), dtype=AA.dtype)
    # Developer: S.-J. Lin, NASA-GSFC
    # Developer: A. Gettelman, Feb 2013, convert to column physics
    delq = AA[1:, :] - AA[:-1, :]                      # (km-1): delq[j]=AA[j+1]-AA[j]
    d4 = delp[:-1, :] + delp[1:, :]                    # (km-1): d4f[j]=delp[j]+delp[j+1] = Fortran d4(j+2)
    # Pad to align with Fortran d4(k)=delp(k-1)+delp(k): D4[k]=delp[k-1]+delp[k], k=1..km-1
    D4 = jnp.concatenate([z, d4], axis=-2)              # (km): D4[k] valid for k>=1
    DQ = jnp.concatenate([delq, z], axis=-2)            # (km): DQ[j]=AA[j+1]-AA[j] for j<=km-2

    # dc / df2 for interior k=1..km-2 (Fortran k=2..km1)
    AA_m1, AA_0, AA_p1 = AA[:-2, :], AA[1:-1, :], AA[2:, :]      # k-1, k, k+1
    c1 = (delp[:-2, :] + 0.5 * delp[1:-1, :]) / D4[2:, :]        # d4(k+1)
    c2 = (delp[2:, :] + 0.5 * delp[1:-1, :]) / D4[1:-1, :]       # d4(k)
    tmp = delp[1:-1, :] * (c1 * DQ[1:-1, :] + c2 * DQ[:-2, :]) / (D4[1:-1, :] + delp[2:, :])
    qmax = jnp.maximum(jnp.maximum(AA_m1, AA_0), AA_p1) - AA_0
    qmin = AA_0 - jnp.minimum(jnp.minimum(AA_m1, AA_0), AA_p1)
    dc_int = jnp.sign(tmp) * jnp.minimum(jnp.minimum(jnp.abs(tmp), qmax), qmin)
    dc = jnp.concatenate([z, dc_int, z], axis=-2)                 # (km), dc[0],dc[km-1] set later
    df2 = jnp.concatenate([z, tmp, z], axis=-2)

    # 4th-order provisional left-edge AL for k=2..km-2 (Fortran k=3..km1)
    c1b = delq[1:-1, :] * delp[1:-2, :] / D4[2:-1, :]            # delq(k-1)*delp(k-1)/d4(k)
    a1 = D4[1:-2, :] / (D4[2:-1, :] + delp[1:-2, :])            # d4(k-1)/(d4(k)+delp(k-1))
    a2 = D4[3:, :] / (D4[2:-1, :] + delp[2:-1, :])             # d4(k+1)/(d4(k)+delp(k))
    AL_int = AA[1:-2, :] + c1b + 2.0 / (D4[1:-2, :] + D4[3:, :]) * (
        delp[2:-1, :] * (c1b * (a1 - a2) + a2 * dc[1:-2, :]) - delp[1:-2, :] * a1 * dc[2:-1, :])
    AL = jnp.zeros_like(AA)
    AL = AL.at[2:-1, :].set(AL_int)

    # steepz discontinuity steepening (modifies AL interior)
    AL = steepz(AA, AL, df2, dc, DQ, delp, D4)

    AR = jnp.zeros_like(AA)
    # Top boundary cubic (k=1,2 Fortran → 0,1)
    d1 = delp[0, :]; d2 = delp[1, :]
    qm = (d2 * AA[0, :] + d1 * AA[1, :]) / (d1 + d2)
    dq = 2.0 * (AA[1, :] - AA[0, :]) / (d1 + d2)
    c1t = 4.0 * (AL[2, :] - qm - d2 * dq) / (d2 * (2.0 * d2 * d2 + d1 * (d2 + 3.0 * d1)))
    c3t = dq - 0.5 * c1t * (d2 * (5.0 * d1 + d2) - 3.0 * d1 ** 2)
    AL1 = qm - 0.25 * c1t * d1 * d2 * (d2 + 3.0 * d1)          # AL(2)
    AL0 = d1 * (2.0 * c1t * d1 ** 2 - c3t) + AL1               # AL(1)
    dc0 = AA[0, :] - AL0
    cmax = jnp.maximum(AA[0, :], AA[1, :]); cmin = jnp.minimum(AA[0, :], AA[1, :])
    AL1 = jnp.minimum(jnp.maximum(AL1, cmin), cmax)
    AL = AL.at[0, :].set(AL0).at[1, :].set(AL1)
    dc = dc.at[0, :].set(dc0)
    if iv == 0:
        AL = AL.at[0, :].set(jnp.maximum(0.0, AL[0, :])).at[1, :].set(jnp.maximum(0.0, AL[1, :]))
    elif iv == -1:
        a10 = AA[0, :]
        AL0w = jnp.where(a10 * AL[0, :] <= 0.0, 0.0,
                         jnp.sign(a10) * jnp.minimum(jnp.abs(a10), jnp.abs(AL[0, :])))
        AL = AL.at[0, :].set(AL0w)

    # Bottom boundary cubic (k=km,km1 Fortran → km-1,km-2)
    d1b = delp[-1, :]; d2b = delp[-2, :]
    qmb = (d2b * AA[-1, :] + d1b * AA[-2, :]) / (d1b + d2b)
    dqb = 2.0 * (AA[-2, :] - AA[-1, :]) / (d1b + d2b)
    c1bm = (AL[-2, :] - qmb - d2b * dqb) / (d2b * (2.0 * d2b * d2b + d1b * (d2b + 3.0 * d1b)))
    c3bm = dqb - 2.0 * c1bm * (d2b * (5.0 * d1b + d2b) - 3.0 * d1b ** 2)
    ALkm = qmb - c1bm * d1b * d2b * (d2b + 3.0 * d1b)          # AL(km)
    ARkm = d1b * (8.0 * c1bm * d1b ** 2 - c3bm) + ALkm         # AR(km)
    dckm = ARkm - AA[-1, :]
    cmaxb = jnp.maximum(AA[-1, :], AA[-2, :]); cminb = jnp.minimum(AA[-1, :], AA[-2, :])
    ALkm = jnp.minimum(jnp.maximum(ALkm, cminb), cmaxb)
    AL = AL.at[-1, :].set(ALkm)
    AR = AR.at[-1, :].set(ARkm)
    dc = dc.at[-1, :].set(dckm)
    if iv == 0:
        AR = AR.at[-1, :].set(jnp.maximum(0.0, AR[-1, :]))
    elif iv == -1:
        a1km = AA[-1, :]
        ARkmw = jnp.where(a1km * AR[-1, :] <= 0.0, 0.0,
                          jnp.sign(a1km) * jnp.minimum(jnp.abs(a1km), jnp.abs(AR[-1, :])))
        AR = AR.at[-1, :].set(ARkmw)

    # AR(k) = AL(k+1) for k=1..km-1 (0-based 0..km-2); AR(km) already set above
    AR = AR.at[:-1, :].set(AL[1:, :])

    # A6 + kmppm per level group. lmt=0 for the top-2 and bottom-2 layers, lmt=kord-3 for the interior.
    A6 = 3.0 * (2.0 * AA - (AL + AR))
    lmt_int = max(0, kord - 3)
    if iv == 0:
        lmt_int = min(2, lmt_int)
    # interior uses kmppm(lmt_int) which (for lmt 1/2) recomputes AL/AR/A6 internally.
    AL0g, AR0g, A60g = kmppm(dc, AA, AL, AR, A6, 0)
    ALig, ARig, A6ig = kmppm(dc, AA, AL, AR, A6, lmt_int)
    k = jnp.arange(km)
    interior = (k >= 2) & (k <= km - 3)                          # Fortran k=3..km-2
    sel = interior[:, None]
    AL = jnp.where(sel, ALig, AL0g)
    AR = jnp.where(sel, ARig, AR0g)
    A6 = jnp.where(sel, A6ig, A60g)
    return AL, AR, A6


def steepz(AA, AL, df2, dm, dq, dp, d4):
    """the discontinuity adjustment defined in the PPM paper

    Fortran declarations (steepz in src/CLUBB_core/remapping_module.F90):

        !--------------------- Input Variables ---------------------
        integer, intent(in) :: km                   ! Total levels
        integer, intent(in) :: i1                   ! Starting longitude
        integer, intent(in) :: i2                   ! Finishing longitude
        real(core_rknd), intent(in) ::  dp(i1:i2,km)       ! grid size
        real(core_rknd), intent(in) ::  dq(i1:i2,km)       ! backward diff of q
        real(core_rknd), intent(in) ::  d4(i1:i2,km)       ! backward sum:  dp(k)+ dp(k-1)
        real(core_rknd), intent(in) :: df2(i1:i2,km)       ! first guess mismatch
        real(core_rknd), intent(in) ::  dm(i1:i2,km)       ! monotonic mismatch

        !--------------------- Input/Output Variables ---------------------
        real(core_rknd), intent(inout) ::  a4(4,i1:i2,km)  ! first guess/steepened
    """
    km, ncol = AA.shape
    z = jnp.zeros((1, ncol), dtype=AA.dtype)
    #--------------------- Begin Code ---------------------
    # Compute ratio of dq/dp
    # rat(k) = dq(k-1)/d4(k) for k=2..km (Fortran) → 0-based k=1..km-1: rat[k]=DQ[k-1]/D4[k]
    d4_safe = jnp.where(d4 != 0.0, d4, 1.0)
    rat = jnp.concatenate([z, dq[:-1, :] / d4_safe[1:, :]], axis=-2)   # rat[0]=0, rat[k]=DQ[k-1]/D4[k]
    # f(k) = (rat(k+1)-rat(k))/(dp(k-1)+dp(k)+dp(k+1)) for k=2..km-1 (0-based 1..km-2)
    f = jnp.zeros_like(AA)
    denom_f = dp[:-2, :] + dp[1:-1, :] + dp[2:, :]
    f = f.at[1:-1, :].set((rat[2:, :] - rat[1:-1, :]) / denom_f)
    # alfa(k) for Fortran k=3..km-2 (0-based k=2..km-3, km-4 elements). f(k±1) etc. shift accordingly.
    fkm1, fk, fkp1 = f[1:-3, :], f[2:-2, :], f[3:-1, :]         # f(k-1), f(k), f(k+1)
    df2k = df2[2:-2, :]
    dg2 = (fkp1 - fkm1) * ((dp[3:-1, :] - dp[1:-3, :]) ** 2 + d4[2:-2, :] * d4[3:-1, :])
    df2_safe = jnp.where(df2k != 0.0, df2k, 1.0)
    alfa_int = jnp.where((fkp1 * fkm1 < 0.0) & (df2k != 0.0),
                         jnp.maximum(0.0, jnp.minimum(0.5, -3.0 / 16.0 * dg2 / df2_safe)), 0.0)
    alfa = jnp.zeros_like(AA)
    alfa = alfa.at[2:-2, :].set(alfa_int)
    # AL(k) update for k=4..km-2 (0-based 3..km-3)
    a_km1, a_k = alfa[2:-3, :], alfa[3:-2, :]                   # alfa(k-1), alfa(k) for 0-based k=3..km-3
    AL_new = ((1.0 - a_km1 - a_k) * AL[3:-2, :]
              + a_km1 * (AA[3:-2, :] - dm[3:-2, :])
              + a_k * (AA[2:-3, :] + dm[2:-3, :]))
    return AL.at[3:-2, :].set(AL_new)


def map1_ppm(pe1, q1, pe2, iv, kord):
    """E3SM PPM vertical remap (remapping_module.F90:map1_ppm), all arrays TOP→SURFACE (increasing pressure).
    pe1 (km+1, ncol) source edges, q1 (km, ncol) source means, pe2 (kn+1, ncol) target edges. Returns q2
    (kn, ncol). Conservative: integrates the PPM sub-grid parabola of each source cell over each target cell.

    Fortran declarations (map1_ppm in src/CLUBB_core/remapping_module.F90):

        !--------------------- Input Variables ---------------------
        integer, intent(in) :: i1                ! Starting longitude
        integer, intent(in) :: i2                ! Finishing longitude
        integer, intent(in) :: itot              ! Total latitudes
        integer, intent(in) :: iv                ! Mode: 0 ==  constituents  1 == ???
        integer, intent(in) :: kord              ! Method order
        integer, intent(in) :: j                 ! Current latitude
        integer, intent(in) :: jfirst            ! Starting latitude
        integer, intent(in) :: jlast             ! Finishing latitude
        integer, intent(in) :: ng_s              ! Ghosted latitudes south
        integer, intent(in) :: ng_n              ! Ghosted latitudes north
        integer, intent(in) :: km                ! Original vertical dimension
        integer, intent(in) :: kn                ! Target vertical dimension

        real( core_rknd ), intent(in) ::  pe1(itot,km+1)  ! pressure at layer edges
                                                          ! (from model top to bottom surface)
                                                          ! in the original vertical coordinate
        real( core_rknd ), intent(in) ::  pe2(itot,kn+1)  ! pressure at layer edges
                                                          ! (from model top to bottom surface)
                                                          ! in the new vertical coordinate
        real( core_rknd ), intent(in) ::  q1(itot,jfirst-ng_s:jlast+ng_n,km) ! Field input

        !--------------------- Input/Output Variables ---------------------
        real( core_rknd ), intent(inout)::  q2(itot,jfirst-ng_s:jlast+ng_n,kn) ! Field output
    """
    kmp1, ncol = pe1.shape
    km = kmp1 - 1
    kn = pe2.shape[-2] - 1
    dp1 = pe1[1:, :] - pe1[:-1, :]                              # (km)
    AL, AR, A6 = ppm2m(q1, dp1, iv, kord)
    AA = q1

    # k0(k): smallest source cell kk with pe2(k) <= pe1(kk+1). pe1 increasing → searchsorted.
    # For each target edge pe2[k, :], k0 = clip(searchsorted(pe1_row, pe2val, 'left')-1, 0, km-1).
    def _k0_row(pe1r, pe2r):
        idx = jnp.searchsorted(pe1r, pe2r, side='left') - 1
        return jnp.clip(idx, 0, km - 1)
    k0 = jax.vmap(_k0_row, in_axes=-1, out_axes=-1)(pe1, pe2)                            # (kn+1, ncol)

    # cumulative cell masses for the whole-cell contribution sum
    dpq = dp1 * AA                                              # (km)
    cum = jnp.concatenate([jnp.zeros((1, ncol), dtype=AA.dtype), jnp.cumsum(dpq, axis=-2)], axis=-2)  # (km+1)


    r3 = 1.0 / 3.0
    r23 = 2.0 / 3.0

    def _remap_row(pe1r, pe2r, dp1r, ALr, ARr, A6r, AAr, k0r, cumr):
        kk = k0r[:-1]                                           # (kn) source cell of pe2(k)
        kk2 = k0r[1:]                                           # (kn) source cell of pe2(k+1)
        dpkk = dp1r[kk]
        # Consider contribution between pe1(i,kk) and pe2(i,k)
        pl = (pe2r[:-1] - pe1r[kk]) / dpkk
        # Check to see if pe2(i,k+1) and pe2(i,k) are in same pe1 interval
        pr = (pe2r[1:] - pe1r[kk]) / dpkk
        q_same = ALr[kk] + 0.5 * (A6r[kk] + ARr[kk] - ALr[kk]) * (pr + pl) - A6r[kk] * r3 * (pr * (pr + pl) + pl ** 2)
        # Consider contribution between pe2(i,k) and pe1(i,kk+1)
        qsum1 = (pe1r[kk + 1] - pe2r[:-1]) * (
            ALr[kk] + 0.5 * (A6r[kk] + ARr[kk] - ALr[kk]) * (1.0 + pl) - A6r[kk] * (r3 * (1.0 + pl * (1.0 + pl))))
        # Next consider contribution between pe1(i,kk+1) and pe1(i,k0(i,k+1))
        qsum_mid = cumr[jnp.maximum(kk2, 0)] - cumr[jnp.minimum(kk + 1, km)]   # sum dp1*AA over (kk+1 .. kk2-1)
        klb = kk2
        delp = pe2r[1:] - pe1r[klb]
        esl = delp / dp1r[klb]
        # Now consider contribution between pe1(i,k0(i,k+1)) and pe2(i,k+1)
        qsum3 = delp * (ALr[klb] + 0.5 * esl * (ARr[klb] - ALr[klb] + A6r[klb] * (1.0 - r23 * esl)))
        q_multi = (qsum1 + qsum_mid + qsum3) / (pe2r[1:] - pe2r[:-1])
        return jnp.where(kk2 == kk, q_same, q_multi)

    return jax.vmap(_remap_row, in_axes=-1, out_axes=-1)(pe1, pe2, dp1, AL, AR, A6, AA, k0, cum)


def remap_vals_ppm(ngrdcol, levels_source_idx, levels_target_idx, levels_source, levels_target, source_values, iv):
    """Pass all columns to the existing Piecewise Parabolic Method (PPM).
    Reverse the vertical ordering at this boundary because CLUBB pressure
    levels run from the surface to the top and PPM expects top to surface.

    Returns:
        remap_vals_ppm

    Fortran declarations (remap_vals_ppm in src/CLUBB_core/remapping_module.F90):

        !--------------------- Input Variables ---------------------
        integer, intent(in) :: &
          ngrdcol, &
          levels_source_idx, & ! number of levels in the target grid []
          levels_target_idx    ! number of levels in the source grid []

        real( kind = core_rknd ), dimension(ngrdcol,levels_source_idx), intent(in) :: &
          levels_source ! the pressure levels of the source grid [kg/(ms^2)]

        real( kind = core_rknd ), dimension(ngrdcol,levels_target_idx), intent(in) :: &
          levels_target ! the pressure levels of the target grid [kg/(ms^2)]

        real( kind = core_rknd ), dimension(ngrdcol,levels_source_idx-1), intent(in) :: &
          source_values  ! given values on the source grid that should be remapped
                         ! to the target grid

        integer, intent(in) :: &
          iv  ! setting for E3SM's PPM method, that sets what type of value is remapped,
              ! the following are the three valid settings:
              ! iv =-1: winds
              ! iv = 0: positive definite scalars
              ! iv = 1: others

        !--------------------- Output Variable ---------------------
        real( kind = core_rknd ), dimension(ngrdcol,levels_target_idx-1) :: &
          remap_vals_ppm ! remapped values with the dimension following the target grid
    """
    kord = 4  # Source remap_vals_ppm uses the fourth-order reconstruction.
    # the pressure levels and values are flipped, since map1_ppm takes in the grids
    # from top to surface instead of surface to top, like CLUBB does
    pe1 = levels_source[::-1, :]                   # top→surface (increasing pressure)
    pe2 = levels_target[::-1, :]
    q1 = source_values[::-1, :]
    # remap values using E3SM's PPM implementation
    q2 = map1_ppm(pe1, q1, pe2, iv, kord)
    # flip output values back so they correspond to the surface to top ordering in CLUBB's grid
    return q2[..., ::-1, :]                                          # back to surface→top


def remap_vals_to_target_helper(
    ngrdcol, levels_source_idx, levels_target_idx, levels_source, levels_target,
    total_idx_rho_lin_spline, rho_lin_spline_vals, rho_lin_spline_levels,
    source_values, iv, p_sfc, grid_remap_method, R_ij=None,
):
    """Remaps all column fields using pressure intervals derived from density.

    Returns:
        remap_vals_to_target

    Fortran declarations (remap_vals_to_target_helper in src/CLUBB_core/remapping_module.F90):

        !--------------------- Input Variables ---------------------
        integer, intent(in) :: &
          ngrdcol, &
          levels_source_idx, & ! number of levels in the target grid []
          levels_target_idx    ! number of levels in the source grid []

        real( kind = core_rknd ), intent(in), dimension(ngrdcol,levels_source_idx) :: &
          levels_source           ! altitudes for the source grid [m]

        real( kind = core_rknd ), intent(in), dimension(ngrdcol,levels_target_idx) :: &
          levels_target           ! altitudes for the target grid [m]

        integer, intent(in) :: &
          total_idx_rho_lin_spline ! dimension of the linear spline definition arrays for rho []

        real( kind = core_rknd ), dimension(ngrdcol,total_idx_rho_lin_spline), intent(in) :: &
          rho_lin_spline_vals, & ! rho values at the given altitudes  [kg/m^3]
          rho_lin_spline_levels  ! altitudes for the given rho values [m]
        ! Note: both these arrays need to be sorted from low to high altitude
        !       rho_lin_spline_vals, rho_lin_spline_levels build an array of (x,y) points that are
        !       used to construct a piecewise linear function for rho, such that the exact
        !       integral can be calculated

        real( kind = core_rknd ), dimension(ngrdcol,levels_source_idx-1), intent(in) :: &
          source_values  ! given values on the source grid that should be remapped
                         ! to the target grid

        integer, intent(in) :: &
          iv ! setting for E3SM's PPM method, that sets what type of value is remapped,
             ! the following are the three valid settings:
             ! iv =-1: winds
             ! iv = 0: positive definite scalars
             ! iv = 1: others

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          p_sfc ! prescribed pressure at the surface [Pa]

        integer, intent(in) :: &
          grid_remap_method ! specifies which remapping method should be used
                            ! options: 1. Ullrich linear remapping scheme (first order)
                            !          2. Piecewise Parabolic Method (PPM) (high order)

        real( kind = core_rknd ), dimension(ngrdcol,levels_target_idx-1,levels_source_idx-1), &
        intent(in), optional :: &
          R_ij      ! remapping matrix for Ullrich linear remapping scheme
                    ! if remapping matrix was already calculated before it can be used again,
                    ! to save computation time, otherwise it will be calculated

        !--------------------- Output Variable ---------------------
        real( kind = core_rknd ), dimension(ngrdcol,levels_target_idx-1) :: &
          remap_vals_to_target ! remapped values with the dimension of the target grid
    """
    if grid_remap_method not in (_CONS_ULLRICH_REMAP, _PPM_REMAP):
        print(
            "There is no remapping method implemented for grid_remap_method=",
            grid_remap_method,
            file=sys.stderr,
        )
        raise ValueError(f"no remapping method for grid_remap_method={grid_remap_method}")

    # Calculate pressure levels from altitudes and densities
    mass_src = calc_mass_over_grid_intervals(
        ngrdcol, total_idx_rho_lin_spline, rho_lin_spline_vals,
        rho_lin_spline_levels, levels_source_idx, levels_source,
    )
    mass_tgt = calc_mass_over_grid_intervals(
        ngrdcol, total_idx_rho_lin_spline, rho_lin_spline_vals,
        rho_lin_spline_levels, levels_target_idx, levels_target,
    )
    p_src = _pressure_levels(mass_src, p_sfc)
    p_tgt = _pressure_levels(mass_tgt, p_sfc)
    # Remap values with the selected remapping method
    if grid_remap_method == _PPM_REMAP:
        return remap_vals_ppm(ngrdcol, levels_source_idx, levels_target_idx, p_src, p_tgt, source_values, iv)
    # Construct remapping matrix for cons_ullrich_remap method, if not
    # already given as an optional parameter
    R = R_ij
    if R is None:
        R = remapping_matrix(ngrdcol, levels_source_idx, levels_target_idx, p_src, p_tgt)
    return matrix_vector_mult(ngrdcol, levels_source_idx - 1, levels_target_idx - 1, source_values, R)


def remap_vals_to_target(
    ngrdcol, gr_source, gr_target, source_values_idx, source_values,
    target_values_idx, total_idx_rho_lin_spline, rho_lin_spline_vals,
    rho_lin_spline_levels, iv, p_sfc, grid_remap_method, l_zt_variable, l_remap=None,
):
    """Conservatively remap each column to its target grid.  An optional selection
    preserves source values exactly in unchanged columns of an equal-size grid.

    Returns:
        remap_vals_to_target

    Fortran declarations (remap_vals_to_target in src/CLUBB_core/remapping_module.F90):

        !--------------------- Input Variables ---------------------
        integer, intent(in) :: &
          ngrdcol, &
          source_values_idx, & ! dimension of source_values []
          target_values_idx    ! dimension of remapped source_values on target grid []

        type( grid ) :: &
          gr_source, & ! source grid object, where source_values are given
          gr_target    ! target grid object, where source_values are remapped to

        integer, intent(in) :: &
          total_idx_rho_lin_spline ! number of indices for the linear spline definition arrays []

        real( kind = core_rknd ), dimension(ngrdcol,total_idx_rho_lin_spline), intent(in) :: &
          rho_lin_spline_vals, & ! rho values at the given altitudes [kg/m^3]
          rho_lin_spline_levels  ! altitudes for the given rho values [m]
        ! Note: both these arrays need to be sorted from low to high altitude
        !       rho_lin_spline_vals, rho_lin_spline_levels build an array of (x,y) points that are
        !       used to construct a piecewise linear function for rho, such that the exact
        !       integral can be calculated

        real( kind = core_rknd ), dimension(ngrdcol,source_values_idx), intent(in) :: &
          source_values  ! given values on the source grid that should be remapped
                         ! to the target grid

        integer, intent(in) :: &
          iv ! setting for E3SM's PPM method, that sets what type of value is remapped,
             ! the following are the three valid settings:
             ! iv =-1: winds
             ! iv = 0: positive definite scalars
             ! iv = 1: others

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          p_sfc ! prescribed pressure at the surface [Pa]

        integer, intent(in) :: &
          grid_remap_method ! specifies which remapping method should be used
                            ! options: 1. Ullrich linear remapping scheme (first order)
                            !          2. Piecewise Parabolic Method (PPM) (high order)

        logical, intent(in) :: &
          l_zt_variable ! if .true., the variable that was input is given on the zt levels of
                        ! the grid, if it is .false., it is given on the zm levels

        !--------------------- Optional Input Variables ---------------------
        logical, intent(in), optional :: l_remap(ngrdcol) ! Columns whose grid changed [-]

        !--------------------- Output Variable ---------------------
        real( kind = core_rknd ), dimension(ngrdcol,target_values_idx) :: &
          remap_vals_to_target ! remapped values with the dimension of the target grid
    """
    if l_zt_variable:
        levels_source = gr_source.zm
        levels_target = gr_target.zm
    else:
        levels_source = jnp.concatenate((gr_source.zm[:1, :], gr_source.zt, gr_source.zm[-1:, :]), axis=-2)
        levels_target = jnp.concatenate((gr_target.zm[:1, :], gr_target.zt, gr_target.zm[-1:, :]), axis=-2)
    remap_vals_to_target = remap_vals_to_target_helper(
        ngrdcol, source_values_idx + 1, target_values_idx + 1,
        levels_source, levels_target, total_idx_rho_lin_spline,
        rho_lin_spline_vals, rho_lin_spline_levels, source_values,
        iv, p_sfc, grid_remap_method,
    )
    if l_remap is not None:
        if source_values_idx != target_values_idx:
            raise ValueError("Selected remapping requires equal source and target sizes")
        remap_vals_to_target = jnp.where(jnp.asarray(l_remap)[None, :], remap_vals_to_target, source_values)
    return remap_vals_to_target
