"""Synthetic P3 columns and a Fortran p3_main reference for the JAX P3 tests.

make_p3_inputs builds deterministic columns (levels by columns, ice categories
first, as JAX p3_main takes them) with cloud, rain and rimed ice of every
category in a cold upper part. Fortran p3_init initializes only once per
process, so the Fortran reference runs in a subprocess per initialization:

    python -m clubb_jax.auto_llm_generated_tests.pytests.p3_reference \
        <table dir> <init.json> <configs.json> <output.npz>

init.json holds nCat, trplMomI and the warm-rain options; configs.json a list
of make_p3_inputs keyword sets with the p3_main switches. The output holds
each configuration's p3_main results under '<index>/<name>', in the JAX layout.
"""

import json
import sys

import numpy as np

P3_SWITCHES = ("l_types", "l_vis", "l_hail")


def make_p3_inputs(nCat, nk=24, ncol=6, seed=0, model="WRF", it=5, dt=60.0,
                   log_predictNc=True, typeDiags_ON=False, debug_on=False, scpf_on=False,
                   l_3mom=False, l_diss=False, **switches):
    """Return p3_main's positional arguments and optional keyword arguments.

    Columns span 0-12 km with a moist, partly cloudy profile; cloud and rain
    exist above 245 K and ice of all categories below 268 K. For model = 'GEM' the levels are reversed
    (k = 1 at the top). switches holds P3_SWITCHES, which only select outputs.
    """
    rng = np.random.default_rng(seed)
    f32 = np.float32
    z = np.linspace(0.0, 12000.0, nk)[:, None] * np.ones((1, ncol))
    pres = (100000.0 * np.exp(-z / 8000.0)).astype(f32)
    t = (295.0 - 0.0065 * z + rng.uniform(-2.0, 2.0, (nk, ncol))).astype(f32)
    th = (t * (1.0e5 / pres) ** (287.15 / 1005.0)).astype(f32)
    qvs = 0.622 * 611.2 * np.exp(17.67 * (t - 273.15) / (t - 29.65)) / pres
    qv = (qvs * rng.uniform(0.9, 1.05, (nk, ncol))).astype(f32)
    # Liquid only above 245 K: colder cloud would freeze completely within one step,
    # where the remaining cloud cancels to roundoff and its clipping decides whether the
    # remnant's droplets freeze, an outcome that differs between compilers.
    liquid = t > 245.0
    cloud = (rng.uniform(0.0, 1.0, (nk, ncol)) < 0.6) & liquid
    qc = np.where(cloud, rng.uniform(1.0e-5, 1.0e-3, (nk, ncol)), 0.0).astype(f32)
    nc = np.where(cloud, rng.uniform(2.0e7, 2.0e8, (nk, ncol)), 0.0).astype(f32)
    rain = (rng.uniform(0.0, 1.0, (nk, ncol)) < 0.5) & liquid
    qr = np.where(rain, rng.uniform(1.0e-6, 5.0e-4, (nk, ncol)), 0.0).astype(f32)
    nr = np.where(rain, rng.uniform(1.0e3, 1.0e5, (nk, ncol)), 0.0).astype(f32)
    ice = (rng.uniform(0.0, 1.0, (nCat, nk, ncol)) < 0.6) & (t < 268.0)[None]
    qitot = np.where(ice, rng.uniform(1.0e-6, 1.0e-3, (nCat, nk, ncol)), 0.0).astype(f32)
    nitot = np.where(ice, rng.uniform(1.0e3, 1.0e6, (nCat, nk, ncol)), 0.0).astype(f32)
    qirim = (qitot * rng.uniform(0.0, 0.9, (nCat, nk, ncol))).astype(f32)
    birim = (qirim / rng.uniform(100.0, 900.0, (nCat, nk, ncol))).astype(f32)
    # reflectivity of a gamma distribution with mu = 2..8 and density 400 kg m-3
    mu = rng.uniform(2.0, 8.0, (nCat, nk, ncol))
    mom3 = 6.0 / (400.0 * np.pi) * qitot
    g_mu = (6.0 + mu) * (5.0 + mu) * (4.0 + mu) / ((3.0 + mu) * (2.0 + mu) * (1.0 + mu))
    zitot = np.where(ice, g_mu * mom3 ** 2 / np.maximum(nitot, 1.0), 0.0).astype(f32)
    dzq = np.full((nk, ncol), z[1, 0] - z[0, 0], f32)
    uzpl = rng.uniform(-1.0, 1.0, (nk, ncol)).astype(f32)
    th_old = (th + rng.uniform(-0.3, 0.3, (nk, ncol))).astype(f32)
    qv_old = (qv * rng.uniform(0.99, 1.01, (nk, ncol))).astype(f32)
    ssat = np.zeros((nk, ncol), f32)
    diss = rng.uniform(1.0e-4, 5.0e-2, (nk, ncol)).astype(f32)

    fields = [qc, nc, qr, nr, th_old, th, qv_old, qv, qitot, qirim, nitot, birim, ssat, uzpl,
              pres, dzq, zitot, diss]
    if model == "GEM":
        fields = [np.ascontiguousarray(field[..., ::-1, :]) for field in fields]
    (qc, nc, qr, nr, th_old, th, qv_old, qv, qitot, qirim, nitot, birim, ssat, uzpl, pres, dzq,
     zitot, diss) = fields

    n_diag_2d, n_diag_3d = 1, 4
    args = (qc, nc, qr, nr, th_old, th, qv_old, qv, dt, qitot, qirim, nitot, birim, ssat, uzpl,
            pres, dzq, it, 1, ncol, 1, nk, nCat, n_diag_2d, n_diag_3d, log_predictNc,
            typeDiags_ON, model, 1.0, 1.0, debug_on, scpf_on, 0.5, 1.0)
    kwargs = {}
    if switches.get("l_types"):
        kwargs.update({name: True for name in ("prt_drzl", "prt_rain", "prt_crys", "prt_snow",
                                               "prt_grpl", "prt_pell", "prt_hail", "prt_sndp",
                                               "qi_type")})
    if switches.get("l_vis"):
        kwargs.update(diag_vis=True, diag_vis1=True, diag_vis2=True, diag_vis3=True)
    if switches.get("l_hail"):
        kwargs.update(diag_dhmax=True, diag_lami=True, diag_mui=True)
    if l_3mom:
        kwargs["zitot"] = zitot
    if l_diss:
        kwargs["diss"] = diss
    return args, kwargs


def _to_fortran(field):
    # JAX (nk, ni) or (nCat, nk, ni) to Fortran (ni, nk) or (ni, nk, nCat)
    return np.asfortranarray(field.T)


def _from_fortran(field):
    return np.ascontiguousarray(np.asarray(field).T)


def run_fortran(table_dir, init, configs):
    """Initialize Fortran P3 once and run p3_main for each configuration."""
    from clubb_python import clubb_api

    clubb_api.p3_set_options(init["iparam_host"], init["log_turbcoal"], 2, False, 1.0)
    stat = clubb_api.p3_init(table_dir, init["nCat"], init["trplMomI"], "CLUBB")
    if stat != 0:
        raise RuntimeError(f"Fortran p3_init returned status {stat}")

    results = {}
    for index, config in enumerate(configs):
        args, kwargs = make_p3_inputs(**config)
        (qc, nc, qr, nr, th_old, th, qv_old, qv, dt, qitot, qirim, nitot, birim, ssat, uzpl, pres,
         dzq, it, its, ite, kts, kte, nCat, n_diag_2d, n_diag_3d, log_predictNc, typeDiags_ON,
         model, clbfact_dep, clbfact_sub, debug_on, scpf_on, scpf_pfrac, scpf_resfact) = args
        out = clubb_api.p3_main(
            *(_to_fortran(a) for a in (qc, nc, qr, nr, th_old, th, qv_old, qv)), dt,
            *(_to_fortran(a) for a in (qitot, qirim, nitot, birim, ssat, uzpl, pres, dzq)), it,
            n_diag_2d, n_diag_3d, log_predictNc, typeDiags_ON, model, clbfact_dep, clbfact_sub,
            debug_on, scpf_on, scpf_pfrac, scpf_resfact,
            l_types=bool(config.get("l_types")),
            zitot=_to_fortran(kwargs["zitot"]) if "zitot" in kwargs else None,
            l_vis=bool(config.get("l_vis")), l_hail=bool(config.get("l_hail")),
            diss=_to_fortran(kwargs["diss"]) if "diss" in kwargs else None)

        result = {name: _from_fortran(value) for name, value in out.items()
                  if name not in ("prt_types", "diag_vis", "diag_hail", "qi_type")}
        if config.get("l_types"):
            prt_types = np.asarray(out["prt_types"])
            for j, name in enumerate(("prt_drzl", "prt_rain", "prt_crys", "prt_snow", "prt_grpl",
                                      "prt_pell", "prt_hail", "prt_sndp")):
                result[name] = prt_types[:, j].copy()
            result["qi_type"] = _from_fortran(out["qi_type"])
        if config.get("l_vis"):
            for j, name in enumerate(("diag_vis", "diag_vis1", "diag_vis2", "diag_vis3")):
                result[name] = _from_fortran(np.asarray(out["diag_vis"])[:, :, j])
        if config.get("l_hail"):
            for j, name in enumerate(("diag_dhmax", "diag_lami", "diag_mui")):
                result[name] = _from_fortran(np.asarray(out["diag_hail"])[:, :, :, j])
        if "zitot" not in kwargs:
            del result["zitot"]
        for name, value in result.items():
            results[f"{index}/{name}"] = value
    return results


if __name__ == "__main__":
    table_dir, init_file, config_file, output_file = sys.argv[1:5]
    with open(init_file) as handle:
        init = json.load(handle)
    with open(config_file) as handle:
        configs = json.load(handle)
    np.savez(output_file, **run_fortran(table_dir, init, configs))
