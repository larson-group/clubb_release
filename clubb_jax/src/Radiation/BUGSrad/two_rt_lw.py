"""Two-stream longwave radiative-transfer solver — port of two_rt_lw.F.

Computes the spectral up/down LW fluxes for band `ib` using the delta-Eddington two-stream method
with the adding technique. The standard BUGSrad build sets `sel_rules_lw=.false.` (bugs_rad.F:432),
so the selection-rules emission-only branch is dead — only the FULL calculation is ported. The build
does NOT define `usenewexp` (CPPDEFS has no -Dusenewexp), so `exp()` is the INTRINSIC exp (jnp.exp),
NOT the newexp approximation.

Per layer: delta-scale (fact=asym²) → diffusivity-two-stream tr/rr + the layer sources sigu/sigd.
Then two sequential recursions (lax.scan): the top-down adding (re/vd/vu/td) and the bottom-up flux
propagation (fu/fd).
"""
from clubb_jax.src import VERTICAL_UNROLL
import jax.numpy as jnp
import jax.lax as lax

_DIFFAC = 2.0


def two_rt_lw(ib, wc, asym, tau, es, bf, mbs):
    """Return upward and downward spectral fluxes for the zero-based longwave band.

    Layer properties and level Planck functions have one column per model column.
    The first axis of es selects the longwave band.
    """
    nlm, ncol = wc.shape
    ibms = ib - mbs
    bfl, bfr = bf[:-1], bf[1:]

    # ---- per-layer delta-Eddington two-stream coefficients ----
    fact = asym * asym
    oms = ((1.0 - fact) * wc) / (1.0 - fact * wc)
    taus = (1.0 - fact * wc) * tau
    beta0 = (4.0 + asym) / (8.0 * (1.0 + asym))
    t = _DIFFAC * (1.0 - oms * (1.0 - beta0))
    r = _DIFFAC * oms * beta0
    kappa = jnp.sqrt(t ** 2 - r ** 2)
    rinf = r / (kappa + t)
    ggtau = kappa * taus
    eggtau = jnp.exp(-ggtau)
    denom = 1.0 - rinf ** 2 * eggtau ** 2
    tr = (1.0 - rinf ** 2) * eggtau / denom
    rr = rinf * (1.0 - eggtau ** 2) / denom
    # layer sources sigu/sigd: thin-layer limit vs full
    thin = taus < 0.1481e-2
    sigu_thin = 0.5 * _DIFFAC * (bfl + bfr) * taus
    aa = (t + r) * (1.0 - rr) - (1.0 + rr - tr) / jnp.where(thin, 1.0, taus)
    bb = -(t + r) * tr + (1.0 + rr - tr) / jnp.where(thin, 1.0, taus)
    cc = _DIFFAC * (1.0 - oms) / kappa ** 2
    sigu = jnp.where(thin, sigu_thin, cc * (aa * bfl + bb * bfr))
    sigd = jnp.where(thin, sigu_thin, cc * (bb * bfl + aa * bfr))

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
    fu_sfc = es[ibms] * bf[nlm]

    def _flux(fu_below, layer):
        re_below, vd_below, tr_layer, td_layer, vu_layer = layer
        fd_below = re_below * fu_below + vd_below
        fu_above = tr_layer * fu_below * td_layer + vu_layer
        return fu_above, (fd_below, fu_above)

    _, (downward, upward) = lax.scan(
        _flux, fu_sfc, (re, vd, tr, td, vu), reverse=True, unroll=VERTICAL_UNROLL,
    )
    fd = jnp.concatenate((z[None, :], downward), axis=0)
    fu = jnp.concatenate((upward, fu_sfc[None, :]), axis=0)
    return fu, fd
