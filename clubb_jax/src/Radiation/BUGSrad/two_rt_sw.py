"""Two-stream shortwave radiative-transfer solver — port of two_rt_sw.F.

Computes the spectral direct/diffuse SW fluxes for band `ib` via delta-Eddington two-stream + the
adding technique, with the direct solar beam. The standard build sets `sel_rules_sw=.false.`
(bugs_rad.F:432), so only the FULL calculation is ported; `usenewexp` is not defined, so `exp()` is
the intrinsic exp (jnp.exp).

Per layer: delta-scale → direct-beam attenuation `exptau=exp(-τ*/μ0)` (cumulative product → `direct`),
the SW two-stream tr/rr, and the beam-driven layer sources sigu/sigd. Then the same top-down adding
(re/vd/vu/td) and bottom-up diffuse-flux propagation (fudif/fddif) as the LW solver, plus the direct
downward flux `fddir = μ0·slr·direct`.
"""
from clubb_jax.src import VERTICAL_UNROLL
import jax.numpy as jnp
import jax.lax as lax

_EPS = 1.0e-02


def two_rt_sw(ib, slr, amu0, wc, asym, tau, asdir, asdif, mbs):
    """Return upward diffuse and downward direct and diffuse fluxes for one band.

    Layer properties and level fluxes have one column per model column.
    The first axis of asdir and asdif selects the shortwave band.
    """
    nlm, ncol = wc.shape
    mu0 = amu0[None, :]
    inv_mu0 = 1.0 / mu0

    # ---- per-layer SW delta-Eddington coefficients ----
    fact = asym * asym
    oms = ((1.0 - fact) * wc) / (1.0 - fact * wc)
    taus = (1.0 - fact * wc) * tau
    asy = asym / (1.0 + asym)
    exptau = jnp.exp(-taus * inv_mu0)                  # direct-beam transmission per layer
    t = 0.25 * (7.0 - oms * (4.0 + 3.0 * asy))
    r = -0.25 * (1.0 - oms * (4.0 - 3.0 * asy))
    kappa = jnp.sqrt(t ** 2 - r ** 2)
    rinf = r / (kappa + t)
    eggtau = jnp.exp(-kappa * taus)
    denom = 1.0 - rinf ** 2 * eggtau ** 2
    tr = (1.0 - rinf ** 2) * eggtau / denom
    rr = rinf * (1.0 - eggtau ** 2) / denom
    diff = kappa ** 2 - inv_mu0 ** 2
    near = jnp.abs(diff) < _EPS
    factb = jnp.where(near, 1.0 / _EPS, 1.0 / jnp.where(near, 1.0, diff))
    cc = oms * slr[None, :] * factb
    g3 = 0.5 - 0.75 * asy * mu0
    g4 = 1.0 - g3
    aa = g3 * (t - inv_mu0) + g4 * r
    bb = g4 * (t + inv_mu0) + g3 * r

    # Unit direct beam at cloud top. Each layer transmits to the level below.
    direct = jnp.concatenate([jnp.ones((1, ncol)), jnp.cumprod(exptau, axis=0)], axis=0)
    dlay = direct[:-1]
    sigu = cc * ((aa - rr * bb) - aa * tr * exptau) * dlay
    sigd = cc * (-bb * tr + (bb - rr * aa) * exptau) * dlay

    # ---- 1. adding, top → down (carry re[l], vd[l]) ----
    def _add(carry, layer):
        re_l, vd_l = carry
        rr_l, tr_l, sigu_l, sigd_l = layer
        prop = 1.0 / (1.0 - re_l * rr_l)
        re_n = rr_l + tr_l ** 2 * re_l * prop
        vd_n = sigd_l + (tr_l * vd_l + tr_l * re_l * sigu_l) * prop
        vu_l = (rr_l * vd_l + sigu_l) * prop
        return (re_n, vd_n), (re_n, vd_n, vu_l, prop)

    z = jnp.zeros(ncol)
    _, (re, vd, vu, td) = lax.scan(
        _add, (z, z), (rr, tr, sigu, sigd), unroll=VERTICAL_UNROLL,
    )

    # Upward surface flux starts the bottom-to-top sweep. Each stored re and
    # vd applies at the lower face of its layer, as in the adding recurrence.
    fudif_sfc = (asdif[ib] * vd[-1] + asdir[ib] * slr * amu0 * direct[-1]) / (1.0 - asdif[ib] * re[-1])

    def _flux(fu_below, layer):
        re_below, vd_below, tr_layer, td_layer, vu_layer = layer
        fd_below = re_below * fu_below + vd_below
        fu_above = tr_layer * fu_below * td_layer + vu_layer
        return fu_above, (fd_below, fu_above)

    _, (downward, upward) = lax.scan(
        _flux, fudif_sfc, (re, vd, tr, td, vu), reverse=True, unroll=VERTICAL_UNROLL,
    )
    fddif = jnp.concatenate((z[None, :], downward), axis=0)
    fudif = jnp.concatenate((upward, fudif_sfc[None, :]), axis=0)
    fddir = (amu0 * slr)[None, :] * direct
    return fudif, fddir, fddif
