"""JAX port of `src/CLUBB_core/advance_helper_module.F90`.

Description:
  This module contains helper methods for the advance_* modules.

Porting deviations:
- The public routine names mirror the Fortran module where practical, while
  returning arrays instead of mutating Fortran out-arguments.
- The Fortran generic interfaces for ``smooth_min`` and ``smooth_max`` use
  JAX functions that broadcast their scalar/array inputs.
- Optional Fortran stats side effects are returned as diagnostic arrays from
  JAX helpers so callers can update stats outside JIT-compiled code.

These functions smooth the output of the min function
by introducing a varyingly steep path between the two input variables.
The degree to which smoothing is applied depends on the value of 'smth_coef'.
If 'smth_coef' goes toward 0, the output of the min function will be
       0.5 * ((a+b) - abs(a-b))
If a > b, then this comes out to be b. Likewise, if a < b, abs(a-b)=b-a so we get a.
Increasing the smoothing coefficient will lead to a greater degree of smoothing
in the smooth min and max functions. Generally, the coefficient should roughly scale
with the magnitude of data in the data structure that is to be smoothed, in order to
obtain a sensible degree of smoothing (not too much, not too little).

These functions smooth the output of the max functions
by introducing a varyingly steep path between the two input variables.
The degree to which smoothing is applied depends on the value of 'smth_coef'.
If 'smth_coef' goes toward 0, the output of the max function will be
       0.5 * ((a+b) + abs(a-b))
If a > b, then this comes out to be a. Likewise, if a < b, abs(a-b)=b-a so we get b.
Increasing the smoothing coefficient will lead to a greater degree of smoothing
in the smooth min and max functions. Generally, the coefficient should roughly scale
with the magnitude of data in the data structure that is to be smoothed, in order to
obtain a sensible degree of smoothing (not too much, not too little).
"""

from __future__ import annotations

from functools import partial

import jax

import jax.numpy as jnp

from clubb_jax.src import VERTICAL_UNROLL
from clubb_jax.src.CLUBB_core.T_in_K_module import thlm2T_in_K
from clubb_jax.src.CLUBB_core.constants_clubb import (
    Cp,
    Lv,
    Rd,
    ep,
    grav,
    invrs_pi,
    min_max_smth_mag,
    one_half,
    pi,
    rc_tol,
    three,
    w_tol_sqd,
    zero_threshold,
)
from clubb_jax.src.CLUBB_core.parameter_indices import (
    iCx_max,
    iCx_min,
    iRichardson_num_max,
    iRichardson_num_min,
    ithlp2_rad_coef,
)
from clubb_jax.src.CLUBB_core.grid_class import (
    ddzt,
    zm2zt,
    zm2zt2zm,
    zt2zm,
)
from clubb_jax.src.CLUBB_core.saturation import sat_mixrat_liq


def sqrt_clipped(value):
    """Return sqrt(max(value, 0)), choosing zero derivative at value <= 0.

    Guard the input as well as the output: masking sqrt(0) afterward still
    allows its infinite derivative to contaminate inactive branches. This is
    a boundary convention, not a finite classical derivative of sqrt at zero.
    Positive inputs are unmodified, and NaN inputs remain NaN.
    """
    clipped = value <= 0.0
    clipped_sqrt = jnp.where(clipped, 0.0, jnp.sqrt(jnp.where(clipped, 1.0, value)))
    return clipped_sqrt


def set_boundary_conditions_lhs(
    diag_index,
    low_bound,
    high_bound,
    lhs,
    diag_index2=None,
    low_bound2=None,
    high_bound2=None,
):
    """Sets the boundary conditions for a left-hand side matrix.

    The Fortran level indices are 1-based; they are converted to 0-based
    indices before lhs is updated.

    Returns:
        lhs

    Fortran declarations (set_boundary_conditions_lhs in src/CLUBB_core/advance_helper_module.F90):

        !--------------------------- Input Variables ---------------------------
        integer, intent(in) :: &
          diag_index, low_bound, high_bound ! boundary indexes for the first variable

        !--------------------------- Input/Output Variables ---------------------------
        ! Input / Output Variables
        real( kind = core_rknd ), dimension(:,:), intent(inout) :: &
          lhs ! left hand side of the LAPACK matrix equation

        !--------------------------- Optional Input Variables ---------------------------
        integer, intent(in), optional :: &
          diag_index2, low_bound2, high_bound2 ! boundary indexes for the second variable
    """
    diag = int(diag_index) - 1
    low = int(low_bound) - 1
    high = int(high_bound) - 1

    # Set the lower boundaries for the first variable.
    lhs = lhs.at[low, :].set(0.0).at[low, diag].set(1.0)

    # Set the upper boundaries for the first variable.
    lhs = lhs.at[high, :].set(0.0).at[high, diag].set(1.0)

    if low_bound2 is not None:
        if diag_index2 is None:
            raise ValueError("Boundary index provided without diag_index.")
        low2 = int(low_bound2) - 1
        diag2 = int(diag_index2) - 1
        # Set the lower boundaries for the second variable, if it is provided.
        lhs = lhs.at[low2, :].set(0.0).at[low2, diag2].set(1.0)

    if high_bound2 is not None:
        if diag_index2 is None:
            raise ValueError("Boundary index provided without diag_index.")
        high2 = int(high_bound2) - 1
        diag2 = int(diag_index2) - 1
        # Set the upper boundaries for the second variable, if it is provided.
        lhs = lhs.at[high2, :].set(0.0).at[high2, diag2].set(1.0)

    return lhs


@partial(jax.jit, static_argnames=("nzm", "nzt", "ngrdcol"))
def calc_ddzt_umvm_sqd(nzm: int, nzt: int, ngrdcol: int, gr, um, vm):
    """Computes the squared vertical norm of the derivative of the mean
    horizontal wind.

    Returns:
        ddzt_umvm_sqd

    Fortran declarations (calc_ddzt_umvm_sqd in src/CLUBB_core/advance_helper_module.F90):

        !--------------------------- Input Variables ---------------------------
        integer, intent(in) :: &
          nzm,     & ! Number of momentum levels
          nzt,     & ! Number of thermodynamic levels
          ngrdcol    ! Number of grid columns

        type(grid), intent(in) :: &
          gr    ! Grid structure

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(in) :: &
          um, & ! Mean u wind on thermodynamic levels [m/s]
          vm    ! Mean v wind on thermodynamic levels [m/s]

        !--------------------------- Output Variables --------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(out) :: &
          ddzt_umvm_sqd    ! Squared vertical shear of horizontal wind [s^-2]
    """
    ddzt_um = ddzt(nzm, nzt, ngrdcol, gr, um)
    ddzt_vm = ddzt(nzm, nzt, ngrdcol, gr, vm)
    ddzt_umvm_sqd = ddzt_um ** 2 + ddzt_vm ** 2
    return ddzt_umvm_sqd


@partial(jax.jit, static_argnames=("nzm", "nzt", "ngrdcol"))
def calc_wp3_on_wp2(nzm: int, nzt: int, ngrdcol: int, gr, wp2, wp3):
    """Computes a smoothed ratio of w'^3 to w'^2 on thermodynamic and momentum
    levels.

    Returns:
        (wp3_on_wp2, wp3_on_wp2_zt)

    Fortran declarations (calc_wp3_on_wp2 in src/CLUBB_core/advance_helper_module.F90):

        !--------------------------- Input Variables ---------------------------
        integer, intent(in) :: &
          nzm,     & ! Number of momentum levels
          nzt,     & ! Number of thermodynamic levels
          ngrdcol    ! Number of grid columns

        type(grid), intent(in) :: &
          gr    ! Grid structure

        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(in) :: &
          wp2    ! Variance of vertical velocity on momentum levels [m^2/s^2]

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(in) :: &
          wp3    ! Third moment of vertical velocity on thermodynamic levels [m^3/s^3]

        !--------------------------- Output Variables --------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(out) :: &
          wp3_on_wp2    ! Ratio of wp3 to wp2 on momentum levels [m/s]

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(out) :: &
          wp3_on_wp2_zt    ! Ratio of wp3 to wp2 on thermodynamic levels [m/s]
    """
    wp2_zt = zm2zt(nzm, nzt, ngrdcol, gr, wp2, w_tol_sqd)

    # Compute wp3 / wp2 on zt levels. Always use the interpolated value in the
    # denominator since it is less likely to create spikes.
    wp3_on_wp2_zt = wp3 / jnp.maximum(wp2_zt, w_tol_sqd)
    wp3_on_wp2_zt = jnp.where(
        wp3_on_wp2_zt < 0.0,
        jnp.maximum(-1000.0, wp3_on_wp2_zt),
        jnp.minimum(1000.0, wp3_on_wp2_zt),
    )

    wp3_on_wp2 = zt2zm(nzm, nzt, ngrdcol, gr, wp3_on_wp2_zt)
    wp3_on_wp2_zt = zm2zt(nzm, nzt, ngrdcol, gr, wp3_on_wp2)
    return wp3_on_wp2, wp3_on_wp2_zt


@partial(jax.jit, static_argnames=("nzm", "ngrdcol"))
def calc_stability_correction(
    nzm: int,
    ngrdcol: int,
    brunt_vaisala_freq_sqd,
    Lscale_zm,
    em,
    lambda0_stability_coef,
):
    """Stability Factor

    Returns:
        stability_correction

    Fortran declarations (calc_stability_correction in src/CLUBB_core/advance_helper_module.F90):

        ! ---------------- Input Variables ----------------
        integer, intent(in) :: &
          nzm, &
          ngrdcol

        real( kind = core_rknd ), intent(in), dimension(ngrdcol,nzm) :: &
          brunt_vaisala_freq_sqd, & ! Brunt-Vaisala frequency squared      [1/s^2]
          Lscale_zm,              & ! Turbulent mixing length interp to m levs  [m]
          em                        ! Turbulent Kinetic Energy (TKE)            [m^2/s^2]

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          lambda0_stability_coef        ! CLUBB tunable parameter lambda0_stability_coef

        ! ---------------- Output Variables ----------------
        real( kind = core_rknd ), intent(out), dimension(ngrdcol,nzm) :: &
          stability_correction
    """
    del nzm, ngrdcol
    lambda0_stability = jnp.where(
        brunt_vaisala_freq_sqd > 0.0,
        lambda0_stability_coef[None, :],
        0.0,
    )
    stability_correction = 1.0 + jnp.minimum(
        lambda0_stability * brunt_vaisala_freq_sqd * Lscale_zm ** 2 / em,
        three,
    )
    return stability_correction


@partial(
    jax.jit,
    static_argnames=(
        "nzm",
        "nzt",
        "ngrdcol",
        "saturation_formula",
        "l_brunt_vaisala_freq_moist",
        "l_use_thvm_in_bv_freq",
        "l_modify_limiters_for_cnvg_test",
    ),
)
def calc_brunt_vaisala_freq_sqd(
    nzm: int,
    nzt: int,
    ngrdcol: int,
    gr,
    thlm,
    exner,
    rtm,
    rcm,
    p_in_Pa,
    thvm,
    ice_supersat_frac,
    saturation_formula: int,
    l_brunt_vaisala_freq_moist: bool,
    l_use_thvm_in_bv_freq: bool,
    l_modify_limiters_for_cnvg_test: bool,
    bv_efold,
    T0: float,
):
    """Calculate the Brunt-Vaisala frequency squared, N^2.

    References:
    ?

    Returns:
        (brunt_vaisala_freq_sqd, brunt_vaisala_freq_sqd_mixed,
          brunt_vaisala_freq_sqd_smth, brunt_vaisala_freq_sqd_dry,
          brunt_vaisala_freq_sqd_moist)

    Fortran declarations (calc_brunt_vaisala_freq_sqd in src/CLUBB_core/advance_helper_module.F90):

        !---------------------------- Input Variables ----------------------------
        integer, intent(in) :: &
          nzm, &
          nzt, &
          ngrdcol

        type (grid), intent(in) :: gr

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(in) :: &
          thlm,              &  ! th_l (thermo. levels)              [K]
          exner,             &  ! Exner function                     [-]
          rtm,               &  ! total water mixing ratio, r_t      [kg/kg]
          rcm,               &  ! cloud water mixing ratio, r_c      [kg/kg]
          p_in_Pa,           &  ! Air pressure                       [Pa]
          thvm,              &  ! Virtual potential temperature      [K]
          ice_supersat_frac

        integer, intent(in) :: &
          saturation_formula ! Integer that stores the saturation formula to be used

        logical, intent(in) :: &
          l_brunt_vaisala_freq_moist, & ! Use a different formula for the Brunt-Vaisala frequency in
                                        ! saturated atmospheres (from Durran and Klemp, 1982)
          l_use_thvm_in_bv_freq         ! Use thvm in the calculation of Brunt-Vaisala frequency

        ! Flag to activate modifications on limiters for convergence test
        ! (smoothed max and min for Cx_fnc_Richardson in advance_helper_module.F90)
        ! (remove the clippings on brunt_vaisala_freq_sqd_smth in mixing_length.F90)
        ! (reduce threshold on limiters for Ri_zm in mixing_length.F90)
        logical, intent(in) :: &
          l_modify_limiters_for_cnvg_test

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          bv_efold                      ! Control parameter for inverse e-folding of
                                        ! cloud fraction in the mixed Brunt Vaisala frequency

        real( kind = core_rknd ), intent(in) :: &
          T0                    ! Reference temperature (usually 300)  [K]

        !---------------------------- Output Variables ----------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(out) :: &
          brunt_vaisala_freq_sqd, & ! Brunt-Vaisala frequency squared, N^2 [1/s^2]
          brunt_vaisala_freq_sqd_mixed, &
          brunt_vaisala_freq_sqd_smth

        type(stats_type), intent(inout), optional :: &
          stats
    """
    ddzt_thlm = ddzt(nzm, nzt, ngrdcol, gr, thlm)
    thvm_zm = zt2zm(nzm, nzt, ngrdcol, gr, thvm, zero_threshold)
    ddzt_thvm = ddzt(nzm, nzt, ngrdcol, gr, thvm)

    # Dry Brunt-Vaisala frequency
    if l_use_thvm_in_bv_freq:
        brunt_vaisala_freq_sqd = (grav / thvm_zm) * ddzt_thvm
    else:
        brunt_vaisala_freq_sqd = (grav / T0) * ddzt_thlm

    T_in_K = thlm2T_in_K(thlm, exner, rcm)
    T_in_K_zm = zt2zm(nzm, nzt, ngrdcol, gr, T_in_K, zero_threshold)
    rsat = sat_mixrat_liq(p_in_Pa, T_in_K, saturation_formula)
    rsat_zm = zt2zm(nzm, nzt, ngrdcol, gr, rsat, zero_threshold)
    ddzt_rsat = ddzt(nzm, nzt, ngrdcol, gr, rsat)

    thm = thlm + Lv / (Cp * exner) * rcm
    thm_zm = zt2zm(nzm, nzt, ngrdcol, gr, thm, zero_threshold)
    ddzt_thm = ddzt(nzm, nzt, ngrdcol, gr, thm)
    ddzt_rtm = ddzt(nzm, nzt, ngrdcol, gr, rtm)

    brunt_vaisala_freq_sqd_dry = (grav / thm_zm) * ddzt_thm

    # In-cloud Brunt-Vaisala frequency. This is Eq. (36) of Durran and
    # Klemp (1982)
    brunt_vaisala_freq_sqd_moist = grav * (
        (
            (1.0 + Lv * rsat_zm / (Rd * T_in_K_zm))
            / (1.0 + ep * (Lv ** 2) * rsat_zm / (Cp * Rd * T_in_K_zm ** 2))
        )
        * ((1.0 / thm_zm * ddzt_thm) + (Lv / (Cp * T_in_K_zm)) * ddzt_rsat)
        - ddzt_rtm
    )

    ice_supersat_frac_zm = zt2zm(nzm, nzt, ngrdcol, gr, ice_supersat_frac, zero_threshold)
    brunt_vaisala_freq_sqd_mixed = (
        brunt_vaisala_freq_sqd_moist
        + jnp.exp(-bv_efold[None, :] * ice_supersat_frac_zm)
        * (brunt_vaisala_freq_sqd_dry - brunt_vaisala_freq_sqd_moist)
    )

    # The min function below smooths the slope discontinuity in brunt freq
    #  and thereby allows tau to remain large in Sc layers in which thlm may
    #  be slightly stably stratified.
    if l_modify_limiters_for_cnvg_test:
        # Remove the limiters to improve the solution convergence
        brunt_vaisala_freq_sqd_smth = zm2zt2zm(
            nzm, nzt, ngrdcol, gr, brunt_vaisala_freq_sqd_mixed
        )
    else:
        brunt_vaisala_freq_clipped = jnp.minimum(
            brunt_vaisala_freq_sqd_mixed,
            1.0e8 * jnp.abs(brunt_vaisala_freq_sqd_mixed) ** 3,
        )
        brunt_vaisala_freq_sqd_smth = zm2zt2zm(
            nzm, nzt, ngrdcol, gr, brunt_vaisala_freq_clipped
        )

    if l_brunt_vaisala_freq_moist:
        brunt_vaisala_freq_sqd = brunt_vaisala_freq_sqd_moist

    # The Fortran routine updates statistics here when `stats` is present and
    # sampling. This JAX routine returns the diagnostic arrays to the caller so
    # stats side effects stay outside the compiled helper.
    return (
        brunt_vaisala_freq_sqd,
        brunt_vaisala_freq_sqd_mixed,
        brunt_vaisala_freq_sqd_smth,
        brunt_vaisala_freq_sqd_dry,
        brunt_vaisala_freq_sqd_moist,
    )


@partial(jax.jit, static_argnames=("nzm", "ngrdcol"))
def calc_Ri_zm(nzm: int, ngrdcol: int, bv_freq_sqd, shear, lim_bv: float, lim_shear: float):
    """Calculate the Richardson number as a quotient of a clipped Brunt-Vaisala frequency
    and a clipped shear

    References:
    ?

    Returns:
        Ri_zm

    Fortran declarations (calc_Ri_zm in src/CLUBB_core/advance_helper_module.F90):

        !-------------------------- Input Variables --------------------------
        integer, intent(in) :: &
            nzm, &
            ngrdcol

        real ( kind = core_rknd ), dimension(ngrdcol, nzm), intent(in) :: &
            bv_freq_sqd, &      ! Square of Brunt Vaisala frequency
            shear               ! Shear variable, usually norm squared of horizontal wind speeds

        real ( kind = core_rknd ), intent(in) :: &
            lim_bv, &           ! Clipping value in numerator
            lim_shear           ! Clipping value in denominator

        !-------------------------- Result Variable --------------------------
        real (kind = core_rknd ), dimension(ngrdcol, nzm), intent(out) :: &
            Ri_zm               ! Richardson number
    """
    del nzm, ngrdcol
    Ri_zm = jnp.maximum(bv_freq_sqd, lim_bv) / jnp.maximum(shear, lim_shear)
    return Ri_zm


@partial(
    jax.jit,
    static_argnames=(
        "nzm",
        "nzt",
        "ngrdcol",
        "l_use_shear_Richardson",
        "l_modify_limiters_for_cnvg_test",
    ),
)
def compute_Cx_fnc_Richardson(
    nzm: int,
    nzt: int,
    ngrdcol: int,
    gr,
    Lscale_zm,
    ddzt_umvm_sqd,
    rho_ds_zm,
    brunt_vaisala_freq_sqd,
    brunt_vaisala_freq_sqd_mixed,
    clubb_params,
    l_use_shear_Richardson: bool,
    l_modify_limiters_for_cnvg_test: bool,
):
    """Compute Cx as a function of the Richardson number

    References:
    cam:ticket:59

    The Fortran routine also contains a disabled path that vertically averages
    Cx_fnc_Richardson over a distance of Lscale. Its flag is a compile-time
    .false. parameter there, so only the active path is ported; Lscale_zm and
    rho_ds_zm, used only by that path, are accepted for parity with Fortran.

    Returns:
        Cx_fnc_Richardson

    Fortran declarations (compute_Cx_fnc_Richardson in src/CLUBB_core/advance_helper_module.F90):

                                                    !  distance of Lscale

        !------------------------------ Input Variables ------------------------------
        integer, intent(in) :: &
          nzm, &
          nzt, &
          ngrdcol

        type (grid), intent(in) :: gr

        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(in) :: &
          brunt_vaisala_freq_sqd, &         ! Brunt-Vaisala frequency squared, N^2  [1/s^2]
          brunt_vaisala_freq_sqd_mixed, &   ! A mixture of dry and moist N^2        [s^-2]
          ddzt_umvm_sqd, &                  ! Squared vertical norm of derivative of
                                            ! mean horizontal wind speed            [s^-2]
          Lscale_zm, &                      ! Length scale on momentum levels       [m]
          rho_ds_zm                         ! Dry static density on momentum levels [kg/m^3]

        real( kind = core_rknd ), dimension(ngrdcol,nparams), intent(in) :: &
          clubb_params    ! Array of CLUBB's tunable parameters    [units vary]

        logical, intent(in) :: &
          l_use_shear_Richardson        ! Use shear in the calculation of Richardson number

        ! Flag to activate modifications on limiters for convergence test
        ! (smoothed max and min for Cx_fnc_Richardson in advance_helper_module.F90)
        ! (remove the clippings on brunt_vaisala_freq_sqd_smth in mixing_length.F90)
        ! (reduce threshold on limiters for sqrt_Ri_zm in mixing_length.F90)
        logical, intent(in) :: &
          l_modify_limiters_for_cnvg_test

        !------------------------------ Output Variable ------------------------------
        real( kind = core_rknd), dimension(ngrdcol,nzm), intent(out) :: &
          Cx_fnc_Richardson
    """
    del Lscale_zm, rho_ds_zm
    Richardson_num_divisor_threshold = 1.0e-6
    invrs_num_div_thresh = 1.0 / Richardson_num_divisor_threshold

    if l_use_shear_Richardson:
        Ri_zm_Cx = calc_Ri_zm(
            nzm,
            ngrdcol,
            brunt_vaisala_freq_sqd_mixed,
            ddzt_umvm_sqd,
            1.0e-7,
            1.0e-7,
        )
    else:
        # Note1: We kind of want this calculation to be done in calc_Ri_zm, as well.
        # But multiplying by the inverse and dividing are not numerically equal.
        # So to preserve BFBness, we decided to keep this as is, for now.
        # Note2: Keep in mind, that this Brunt Vaisala variable can contain negative values.
        Ri_zm_Cx = brunt_vaisala_freq_sqd * invrs_num_div_thresh

    Richardson_num_max = clubb_params[iRichardson_num_max, :][..., None, :]
    Richardson_num_min = clubb_params[iRichardson_num_min, :][..., None, :]
    Cx_max = clubb_params[iCx_max, :][..., None, :]
    Cx_min = clubb_params[iCx_min, :][..., None, :]
    invrs_min_max_diff = 1.0 / (Richardson_num_max - Richardson_num_min)

    # Cx_fnc_Richardson is interpolated based on the value of Richardson_num
    # The min function ensures that Cx does not exceed Cx_max, regardless of the
    #     value of Richardson_num_max.
    if l_modify_limiters_for_cnvg_test:
        fnc_Richardson = (Ri_zm_Cx - Richardson_num_min) * invrs_min_max_diff
        fnc_Richardson_clipped = smooth_min(
            nzm, ngrdcol, 1.0, fnc_Richardson, min_max_smth_mag
        )
        fnc_Richardson_smooth = smooth_max(
            nzm, ngrdcol, 0.0, fnc_Richardson_clipped, min_max_smth_mag
        )
        # use smoothed max amd min to achive smoothed profile and avoid discontinuities
        Cx_fnc_interp = fnc_Richardson_smooth * (Cx_max - Cx_min) + Cx_min
        Cx_fnc_Richardson = zm2zt2zm(nzm, nzt, ngrdcol, gr, Cx_fnc_interp)
    else:
        Cx_fnc_Richardson = (
            jnp.maximum(
                jnp.minimum(Richardson_num_max, Ri_zm_Cx),
                Richardson_num_min,
            )
            - Richardson_num_min
        ) * invrs_min_max_diff * (Cx_max - Cx_min) + Cx_min

    # On some compilers, roundoff error can result in Cx_fnc_Richardson being
    # slightly outside the range [0,1]. Thus, it is clipped here.
    Cx_fnc_Richardson = jnp.maximum(0.0, jnp.minimum(1.0, Cx_fnc_Richardson))
    return Cx_fnc_Richardson


@partial(jax.jit, static_argnames=("nzm", "ngrdcol", "smth_type"))
def Lscale_width_vert_avg(
    nzm: int,
    ngrdcol: int,
    gr,
    smth_type: int,
    var_profile,
    Lscale_zm,
    rho_ds_zm,
    var_below_ground_value: float,
):
    """Averages a profile with a running mean of width Lscale_zm

    References:
    cam:ticket:59

    Returns:
        Lscale_width_vert_avg_output

    Fortran declarations (Lscale_width_vert_avg in src/CLUBB_core/advance_helper_module.F90):

        !-------------------------- Input Variables --------------------------
        integer, intent(in) :: &
          nzm, &
          ngrdcol, &
          smth_type

        type (grid), intent(in) :: gr

        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(in) :: &
          var_profile, &      ! Profile on momentum levels
          Lscale_zm, &        ! Lscale on momentum levels
          rho_ds_zm           ! Dry, static density on momentum levels [kg/m^3]

        real( kind = core_rknd ), intent(in) :: &
          var_below_ground_value ! Value to use below ground

        !-------------------------- Result Variable --------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzm) :: &
          Lscale_width_vert_avg_output ! Vertically averaged profile (on momentum levels)
    """
    del nzm, ngrdcol
    if smth_type == 1:
        one_half_avg_width = jnp.maximum(Lscale_zm, 500.0)
    elif smth_type == 2:
        one_half_avg_width = jnp.full_like(var_profile, 60.0)
    else:
        raise ValueError(f"Unsupported Lscale_width_vert_avg smth_type={smth_type}")

    # Pre calculate numerator and denominator terms
    numer_terms = rho_ds_zm * gr.grid_dir * gr.dzm * var_profile
    denom_terms = rho_ds_zm * gr.grid_dir * gr.dzm

    # For every grid level
    # -----------------------------------------------------------------------
    # Hunt down all vertical levels with one_half_avg_width(k) of gr%zm(k).
    #
    # Note: Outdated explanation of version that improves CPU performance
    #       below. Reworked due to it requiring a k dependency. Now we
    #       begin looking for k_avg_upper and k_avg_lower starting at
    #       the kth level.
    #
    # Outdated but potentially useful note:
    #     k_avg_upper and k_avg_lower can be saved each loop iteration, this
    #     reduces iterations beacuse the kth values are likely to be within
    #     one or two grid levels of the k-1th values. Less searching is required
    #     by starting the search at the previous values and incrementing or
    #     decrement as needed.
    #
    # On a monotone grid, the first excluded neighbor bounds all more
    # distant levels. Check both ends of each pair on a stretched grid.
    # -----------------------------------------------------------------------
    # Six neighbors on either side cover a 60 m half-width at 10 m spacing.
    radius = 6  # known magic number
    outside = radius + 1
    gap = jnp.abs(gr.zm[outside:, :] - gr.zm[:-outside, :])
    l_only_neighbors = jnp.all(
        gap > jnp.maximum(one_half_avg_width[:-outside, :], one_half_avg_width[outside:, :])
    )

    # Compute the number of levels below ground to include.
    #
    # The number of below-ground levels included is equal to the distance
    # below the lowest level spanned by one_half_avg_width(k)
    # divided by the distance between vertical levels below ground; the
    # latter is assumed to be the same as the distance between the first and
    # second vertical levels.
    zm_lb = gr.zm[None, gr.k_lb_zm, :]
    dz_lb = gr.zm[None, gr.k_lb_zm + gr.grid_dir_indx, :] - zm_lb
    below_dist = one_half_avg_width - (gr.zm - zm_lb)
    n_below_ground_levels = jnp.where(
        below_dist > 0.0,
        jnp.floor(below_dist / dz_lb),
        0.0,
    )
    denom_below = n_below_ground_levels * denom_terms[None, gr.k_lb_zm, :]
    numer_below = denom_below * var_below_ground_value

    # Add numerator and denominator terms for all above-ground levels.
    def nearby_levels():
        """Sum the local window in physical bottom-to-top order."""
        padding = ((radius, radius), (0, 0))
        heights = jnp.pad(gr.zm, padding)
        numer_padded = jnp.pad(numer_terms, padding)
        denom_padded = jnp.pad(denom_terms, padding)
        numer, denom = numer_below, denom_below
        for offset in range(-radius, radius + 1):
            start = radius + gr.grid_dir_indx * offset
            levels = slice(start, start + gr.zm.shape[0])
            in_window = jnp.abs(heights[levels] - gr.zm) <= one_half_avg_width
            numer = numer + jnp.where(in_window, numer_padded[levels], 0.0)
            denom = denom + jnp.where(in_window, denom_padded[levels], 0.0)
        return numer, denom

    def all_levels():
        """Limit wide-window storage to a block of destination levels."""
        def average_at_level(inputs):
            """Include both endpoints of the window around this momentum level."""
            height, half_width = inputs
            in_window = jnp.abs(gr.zm - height) <= half_width
            numer = jnp.sum(jnp.where(in_window, numer_terms, 0.0), axis=0)
            denom = jnp.sum(jnp.where(in_window, denom_terms, 0.0), axis=0)
            return numer, denom

        # A loop keeps the wide reduction inside this branch. Otherwise XLA
        # can evaluate every level pair even for narrow windows. Keep at
        # least two blocks when the grid has fewer than 64 levels.
        block_size = min(32, max(1, gr.zm.shape[0] // 2))  # known magic number
        numer, denom = jax.lax.map(
            average_at_level, (gr.zm, one_half_avg_width), batch_size=block_size,
        )
        return numer_below + numer, denom_below + denom

    numer_integral, denom_integral = jax.lax.cond(l_only_neighbors, nearby_levels, all_levels)
    denom_safe = jnp.where(denom_integral != 0.0, denom_integral, 1.0)
    Lscale_width_vert_avg_output = numer_integral / denom_safe
    return Lscale_width_vert_avg_output


@partial(jax.jit, static_argnames=("nzm", "nzt", "ngrdcol"))
def wp23_term_splat_lhs(
    nzm: int,
    nzt: int,
    ngrdcol: int,
    gr,
    C_wp2_splat,
    brunt_vaisala_freq_sqd_mixed,
    Lscale_zm,
    rho_ds_zm,
):
    """Description
      Calculate the LHS coefficients for the wp2 and wp3 splatting terms.

    Returns:
        (lhs_splat_wp2, lhs_splat_wp3, brunt_vaisala_freq_sqd_splat)

    Fortran declarations (wp23_term_splat_lhs in src/CLUBB_core/advance_helper_module.F90):

        ! --------------------- Input Variables ---------------------
        integer, intent(in) :: &
          nzm,    & ! Number of momentum levels
          nzt,    & ! Number of thermodynamic levels
          ngrdcol   ! Number of grid columns

        type (grid), intent(in) :: &
          gr   ! Grid structure

        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(in) :: &
          brunt_vaisala_freq_sqd_mixed, & ! Mixture of dry and moist Brunt-Vaisala frequency squared [s^-2]
          Lscale_zm,                    & ! Turbulent mixing length on momentum levels [m]
          rho_ds_zm                       ! Dry, static density on momentum levels [kg/m^3]

        real( kind = core_rknd ), dimension(ngrdcol), intent(in) :: &
          C_wp2_splat    ! Model parameter C_wp2_splat             [ -]

        ! --------------------- Input/Output Variables ---------------------
        type(stats_type), intent(inout) :: &
          stats   ! Statistics accumulator

        ! --------------------- Output Variable ---------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(out) :: &
          lhs_splat_wp2    ! LHS coefficient of wp2 splatting term  [1/s]

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(out) :: &
          lhs_splat_wp3    ! LHS coefficient of wp3 splatting term [1/s]
    """
    below_grnd_val = 0.01
    smth_type = 2

    # Calculate Brunt-Vaisala frequency used for splatting.
    brunt_vaisala_freq_sqd_splat = Lscale_width_vert_avg(
        nzm,
        ngrdcol,
        gr,
        smth_type,
        brunt_vaisala_freq_sqd_mixed,
        Lscale_zm,
        rho_ds_zm,
        below_grnd_val,
    )
    brunt_vaisala_freq_splat_clipped = sqrt_clipped(brunt_vaisala_freq_sqd_splat)
    brunt_vaisala_freq_splat_smooth = zm2zt2zm(
        nzm, nzt, ngrdcol, gr, brunt_vaisala_freq_splat_clipped
    )
    brunt_vaisala_freq_splat_clipped_zt = zm2zt(
        nzm, nzt, ngrdcol, gr, brunt_vaisala_freq_splat_clipped
    )

    # Vertical compression of eddies causes gustiness (increase in up2 and vp2).
    lhs_splat_wp2 = C_wp2_splat[None, :] * brunt_vaisala_freq_splat_smooth

    # Vertical compression of eddies also diminishes w'3.
    lhs_splat_wp3 = (
        one_half * three * C_wp2_splat[None, :] * brunt_vaisala_freq_splat_clipped_zt
    )
    # The Fortran routine updates `bv_freq_sqd_splat` stats here when sampling.
    # Return it so the caller can handle that side effect outside this JIT.
    return lhs_splat_wp2, lhs_splat_wp3, brunt_vaisala_freq_sqd_splat


@partial(jax.jit, static_argnames=("nz", "ngrdcol"))
def smooth_min(nz: int, ngrdcol: int, input_var1, input_var2, smth_coef: float):
    """Computes a smoothed version of the min function, using two fields on the (level, column) grid.
    This single JAX function covers all Fortran versions of the smooth_min
    interface (array and scalar inputs broadcast); the declarations below
    are those of smooth_min_arrays.

    References:
    See clubb:ticket:894, updated version: 965

    Returns:
        output_var

    Fortran declarations (smooth_min_arrays in src/CLUBB_core/advance_helper_module.F90):

        !----------------------------- Input Variables-----------------------------
        integer, intent(in) :: &
          nz, &
          ngrdcol

        real ( kind = core_rknd ), dimension(ngrdcol, nz), intent(in) :: &
          input_var1, &       ! Units vary
          input_var2          ! Units vary

        real ( kind = core_rknd ), intent(in) :: &
          smth_coef           ! "intensity" of the smoothing. Should be of a similar magnitude to
                              ! that of the data structures input_var1 and input_var2

        !----------------------------- Output Variables -----------------------------
        real( kind = core_rknd ), dimension(ngrdcol, nz) :: &
          output_var          ! Same unit as input_var1 and input_var2
    """
    del nz, ngrdcol
    output_var = one_half * (
        (input_var1 + input_var2)
        - jnp.sqrt((input_var1 - input_var2) ** 2 + smth_coef ** 2)
    )
    return output_var


@partial(jax.jit, static_argnames=("nz", "ngrdcol"))
def smooth_max(nz: int, ngrdcol: int, input_var1, input_var2, smth_coef: float):
    """Computes a smoothed version of the max function, using two fields on the (level, column) grid.
    This single JAX function covers all Fortran versions of the smooth_max
    interface (array and scalar inputs broadcast); the declarations below
    are those of smooth_max_arrays.

    References:
    See clubb:ticket:894, updated version: 965

    Returns:
        output_var

    Fortran declarations (smooth_max_arrays in src/CLUBB_core/advance_helper_module.F90):

        !----------------------------- Input Variables -----------------------------
        integer, intent(in) :: &
          nz, &
          ngrdcol

        real ( kind = core_rknd ), dimension(ngrdcol, nz), intent(in) :: &
          input_var1, &       ! Units vary
          input_var2          ! Units vary

        real( kind = core_rknd ), intent(in) :: &
          smth_coef           ! "intensity" of the smoothing. Should be of a similar magnitude to
                              ! that of the data structures input_var1 and input_var2

        !----------------------------- Output Variables -----------------------------
        real( kind = core_rknd ), dimension(ngrdcol, nz) :: &
          output_var          ! Same unit as input_var1 and input_var2
    """
    del nz, ngrdcol
    output_var = one_half * (
        (input_var1 + input_var2)
        + jnp.sqrt((input_var1 - input_var2) ** 2 + smth_coef ** 2)
    )
    return output_var


@partial(jax.jit, static_argnames=("nz", "ngrdcol"))
def smooth_heaviside_peskin(nz: int, ngrdcol: int, input, smth_range: float):
    """Computes a smoothed heaviside function as in
        [Lin, Lee et al., 2005, A level set characteristic Galerkin
        finite element method for free surface flows], equation (2)

    References:
    See clubb:ticket:965

    Returns:
        smth_output

    Fortran declarations (smooth_heaviside_peskin in src/CLUBB_core/advance_helper_module.F90):

        !------------------------- Input Variables -------------------------
        integer, intent(in) :: &
          nz, &
          ngrdcol

        real ( kind = core_rknd ), dimension(ngrdcol,nz), intent(in) :: &
          input    ! Units vary

        real ( kind = core_rknd ), intent(in) :: &
          smth_range  ! Smooth Heaviside function on [-smth_range, smth_range]

        !------------------------- Output Variables -------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nz) :: &
          smth_output    ! Same units as input
    """
    del nz, ngrdcol
    input_over_smth_range = input / smth_range
    interior = one_half * (
        1.0
        + input_over_smth_range
        + invrs_pi * jnp.sin(pi * input_over_smth_range)
    )
    # Note that this case will only ever be reached if smth_range != 0,
    # so this division is fine and should not cause any issues
    #
    # JAX evaluates both branches, so callers should use the same nonzero
    # smoothing range assumed by the active formula.
    smth_output = jnp.where(input < -smth_range, 0.0, jnp.where(input > smth_range, 1.0, interior))
    return smth_output


@partial(jax.jit, static_argnames=("nzm", "nzt", "ngrdcol"))
def calc_xpwp(nzm: int, nzt: int, ngrdcol: int, gr, Km_zm, xm):
    """Compute x'w' from x<k>, x<k+1>, Kh and invrs_dzm

    Fortran declarations (calc_xpwp in src/CLUBB_core/advance_helper_module.F90):

        ! ----------------------- Input variables -----------------------
        integer, intent(in) :: &
          nzm, &
          nzt, &
          ngrdcol

        type (grid), intent(in) :: gr

        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(in) :: &
          Km_zm    ! Eddy diff. (k momentum level)                 [m^2/s]

          real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(in) :: &
          xm       ! x (k thermo level)                            [units vary]

        ! ----------------------- Output variable -----------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(out) :: &
          xpwp ! x'w'   [(units vary)(m/s)]
    """
    if Km_zm.shape != (nzm, ngrdcol) or xm.shape != (nzt, ngrdcol):
        raise ValueError("calc_xpwp requires complete column/level fields")
    xpwp = jnp.zeros((nzm, ngrdcol), dtype=Km_zm.dtype)
    # Solve for x'w' at all intermediate model levels.
    interior = Km_zm[1:nzm - 1, :] * gr.invrs_dzm[1:nzm - 1, :] * (xm[1:, :] - xm[:-1, :])
    return xpwp.at[1:nzm - 1, :].set(interior)


def vertical_avg(ngrdcol: int, total_idx: int, rho_ds, field, dz):
    """Computes the density-weighted vertical average of each column of a field.
    Accumulate levels in their input order, preserving each column's sum.

    The average value of a function, f, over a set domain, [a,b], is
    calculated by the equation:

    f_avg = ( INT(a:b) f*g ) / ( INT(a:b) g );

    as long as f is continous and g is nonnegative and integrable.  Therefore,
    the density-weighted (by dry, static, base-static density) vertical
    average value of any model field, x, is calculated by the equation:

    x_avg|_z = ( INT(z_bot:z_top) x rho_ds dz )
               / ( INT(z_bot:z_top) rho_ds dz );

    where z_bot is the bottom of the vertical domain, and z_top is the top of
    the vertical domain.

    This calculation is done slightly differently depending on whether x is a
    thermodynamic-level or a momentum-level variable.

    Thermodynamic-level computation:

    Returns:
        vertical_avg_result

    Fortran declarations (vertical_avg in src/CLUBB_core/advance_helper_module.F90):

        !--------------------------- Input Variables ---------------------------
        integer, intent(in) :: &
          ngrdcol, & ! Number of columns [-]
          total_idx  ! Number of levels within the averaging range [-]

        real( kind = core_rknd ), dimension(ngrdcol,total_idx), intent(in) ::  &
          rho_ds, & ! Dry, static density on either thermodynamic or momentum levels    [kg/m^3]
          field,  & ! The field (e.g. wp2) to be vertically averaged                    [Units vary]
          dz  ! Thermodynamic or momentum level thickness [m]
                    ! depending on whether we're on zt or zm grid.
        ! Note:  The rho_ds and field points need to be arranged from
        !        lowest to highest in altitude in each column, with rho_ds(i,1)
        !        and field(i,1) holding their values at the first supplied level.

        !--------------------------- Output Variables ---------------------------
        real( kind = core_rknd ), dimension(ngrdcol) :: &
          vertical_avg  ! Vertical average of field    [Units of field]
    """
    if any(value.shape != (total_idx, ngrdcol) for value in (rho_ds, field, dz)):
        raise ValueError("Vertical reductions require complete column/level fields")

    # Carry one sum per column through levels in the Fortran input order.
    def accumulate(k, integrals):
        numer_integral, denom_integral = integrals
        numer_integral = numer_integral + rho_ds[k, :] * dz[k, :] * field[k, :]
        denom_integral = denom_integral + rho_ds[k, :] * dz[k, :]
        return numer_integral, denom_integral

    numer_integral, denom_integral = jax.lax.fori_loop(
        0, total_idx, accumulate,
        (jnp.zeros((ngrdcol,), dtype=field.dtype), jnp.zeros((ngrdcol,), dtype=field.dtype)),
        unroll=VERTICAL_UNROLL,
    )
    vertical_avg_result = numer_integral / denom_integral
    return vertical_avg_result


def vertical_integral(ngrdcol: int, total_idx: int, rho_ds, field, dz, l_active=None):
    """Integrate field * rho_ds * dz independently over each column's levels.
    The arrays start at the same level. Optional l_active skips columns
    whose integrals are not needed, returning zero without reading them.
    Accumulate levels in input order to preserve the original SUM ordering.

    Returns:
        vertical_integral

    Fortran declarations (vertical_integral in src/CLUBB_core/advance_helper_module.F90):

        !--------------------------- Input Variables ---------------------------
        integer, intent(in) :: &
          ngrdcol, & ! Number of columns [-]
          total_idx  ! Number of levels within the integration range [-]

        real( kind = core_rknd ), dimension(ngrdcol,total_idx), intent(in) :: &
          rho_ds, & ! Dry, static density [kg/m^3]
          field,  & ! Field to integrate [units vary]
          dz        ! Level thickness [m]

        !--------------------------- Optional Input Variables ---------------------------
        logical, dimension(ngrdcol), optional, intent(in) :: &
          l_active ! Columns whose integrals are needed [-]

        !--------------------------- Output Variables ---------------------------
        real( kind = core_rknd ), dimension(ngrdcol) :: &
          vertical_integral ! Density-weighted vertical integral [field units kg/m^2]
    """
    if any(value.shape != (total_idx, ngrdcol) for value in (rho_ds, field, dz)):
        raise ValueError("Vertical reductions require complete column/level fields")

    l_reduce = jnp.ones((ngrdcol,), dtype=bool) if l_active is None else l_active

    def accumulate(k, integral):
        # Mask operands before arithmetic so inactive columns cannot introduce NaNs.
        field_k = jnp.where(l_reduce, field[k, :], 0.0)
        rho_k = jnp.where(l_reduce, rho_ds[k, :], 0.0)
        dz_k = jnp.where(l_reduce, dz[k, :], 0.0)
        return integral + field_k * rho_k * dz_k

    vertical_integral = jax.lax.fori_loop(
        0, total_idx, accumulate, jnp.zeros((ngrdcol,), dtype=field.dtype),
        unroll=VERTICAL_UNROLL,
    )
    return vertical_integral


def pvertinterp(nzt: int, ngrdcol: int, gr, p_mid, p_out: float, input_var):
    """Interpolate a variable from model pressure levels to target pressure.

    `p_mid` contains input pressure levels, `p_out` is the output pressure
    level, and `input_var` is the input array. The result is the interpolated
    output array.

    Fortran declarations (pvertinterp in src/CLUBB_core/advance_helper_module.F90):

        !------------------------ Input Variables ------------------------
        integer , intent(in)  :: &
          nzt, &
          ngrdcol

        type( grid ), intent(in) :: &
          gr

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(in)  :: &
          p_mid,      & ! input level pressure levels
          input_var     ! input  array

        real( kind = core_rknd ), intent(in)  :: &
          p_out         ! output pressure level

        !------------------------ Output Variables ------------------------
        real( kind = core_rknd ), dimension(ngrdcol), intent(out) :: &
          interp_var    ! output array (interpolated)
    """
    del nzt, ngrdcol, gr
    # Initialize index array and logical flags
    # If we've fallen through the k=1,nz-1 loop, we cannot interpolate and
    # must extrapolate from the bottom or top data level for at least some
    # of the longitude points.
    #
    # Store level indices for interpolation.
    # If all indices for this level have been found,
    # do the interpolation
    return jax.vmap(lambda p_col, v_col: jnp.interp(p_out, p_col[::-1], v_col[::-1]), in_axes=-1, out_axes=-1)(
        p_mid,
        input_var,
    )


@partial(jax.jit, static_argnames=("ngrdcol", "nzm", "nzt"))
def calculate_thlp2_rad(
    ngrdcol: int,
    nzm: int,
    nzt: int,
    gr,
    rcm,
    thlprcp,
    radht,
    clubb_params,
    thlp2_forcing,
):
    """Computes the contribution of radiative cooling to thlp2

    References:
    See clubb:ticket:632

    Returns:
        thlp2_forcing

    Fortran declarations (calculate_thlp2_rad in src/CLUBB_core/advance_helper_module.F90):

        !--------------------------- Input Variables ---------------------------
        integer, intent(in) :: &
          ngrdcol, &            ! Number of grid columns
          nzm, &                ! Number of thermod vertical levels              [-]
          nzt                   ! Number of momentum vertical levels             [-]

        type( grid ), intent(in) :: &
          gr

        real( kind = core_rknd ), dimension(ngrdcol,nzt), intent(in) :: &
          rcm, &             ! Cloud water mixing ratio on momentum grid      [kg/kg]
          radht              ! SW + LW heating rate (on momentum grid)        [K/s]

        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(in) :: &
          thlprcp            ! thl'rc'                                        [K kg/kg]

        real( kind = core_rknd ), dimension(ngrdcol,nparams), intent(in) :: &
          clubb_params    ! Array of CLUBB's tunable parameters    [units vary]

        !--------------------------- Input/Output Variables ---------------------------
        real( kind = core_rknd ), dimension(ngrdcol,nzm), intent(inout) :: &
          thlp2_forcing         ! <th_l'^2> forcing (momentum levels)            [K^2/s]
    """
    rcm_zm = zt2zm(nzm, nzt, ngrdcol, gr, rcm)
    radht_zm = zt2zm(nzm, nzt, ngrdcol, gr, radht)
    increment = (
        clubb_params[ithlp2_rad_coef, :][..., None, :]
        * 2.0
        * radht_zm
        / jnp.where(rcm_zm > rc_tol, rcm_zm, 1.0)
        * thlprcp
    )
    thlp2_forcing = jnp.where(rcm_zm > rc_tol, thlp2_forcing + increment, thlp2_forcing)
    return thlp2_forcing
