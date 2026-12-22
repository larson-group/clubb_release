"""Check module_mp_p3.py:p3_main against Fortran p3_main on synthetic columns.

CLUBB calls P3 with one two-moment ice category, so CLUBB runs cannot reach
most of p3_main. These checks call Fortran p3_main directly (through
clubb_python's p3_main) and JAX p3_main on the same columns, for several ice
categories (ice-ice collection, category destination, merging), 3-moment ice,
the subgrid cloud fractions (scpf_on), GEM level order with the hydrometeor
type and visibility diagnostics, the first time step, specified droplet number,
the debug checks, the hail/PSD diagnostics and each warm-rain scheme with
turbulent coalescence.

Fortran p3_init initializes once per process, so each initialization (warm-rain
scheme, nCat of the tables, 2- or 3-moment ice) runs the Fortran reference in a
subprocess (p3_reference.py). The lookup tables come from CLUBB_P3_TABLE_DIRS
(directories separated by ':') and /home/pub/p3_microphys_input_table; a group
whose tables are not found is skipped with the missing file named.

Tolerance: P3 runs in single precision, and compiled JAX contracts a*b+c into
fused multiply-adds where Fortran -O0 rounds twice, so results agree to about
1e-5 relative (largest observed 4e-5). Fields are compared to
1e-4 relative plus 1e-5 of the field's largest magnitude; NaN must occur in
the same places. The synthetic columns keep liquid above 245 K: colder cloud
freezes completely in one step, where the cloud left after the source's
limiter cancels to roundoff and clipping it or not changes ice number by
percent, which is not a porting difference.
"""

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from clubb_jax.auto_llm_generated_tests.pytests.p3_reference import make_p3_inputs
from clubb_jax.src.Microphys.P3_microphys import module_mp_p3

_TABLE_1_2MOM = "p3_lookupTable_1.dat-2momI_v5.1.6_oldDimax"
_TABLE_1_3MOM = "p3_lookupTable_1.dat-3momI_v5.1.6"
_TABLE_2 = "p3_lookupTable_2.dat-4.1"
_RTOL = 1.0e-4
_ATOL_FRACTION = 1.0e-5

# (id, p3_init settings, p3_main configurations)
_GROUPS = [
    ("kk2000_3cat", dict(nCat=3, trplMomI=False, iparam_host=3, log_turbcoal=False), [
        dict(nCat=1),
        dict(nCat=2),
        dict(nCat=3, seed=7),
        dict(nCat=2, model="GEM", typeDiags_ON=True, l_types=True, l_vis=True, it=1),
        dict(nCat=1, log_predictNc=False, l_hail=True),
        dict(nCat=2, scpf_on=True),
        dict(nCat=3, debug_on=True, it=1, seed=3),
    ]),
    ("sb2001_turbcoal_2cat", dict(nCat=2, trplMomI=False, iparam_host=1, log_turbcoal=True), [
        dict(nCat=1, l_diss=True),
        dict(nCat=2, l_diss=True, seed=2),
        dict(nCat=2, l_diss=True, log_predictNc=False, seed=5),
    ]),
    ("beheng1994_1cat", dict(nCat=1, trplMomI=False, iparam_host=2, log_turbcoal=False), [
        dict(nCat=1, seed=4),
        dict(nCat=1, model="KIN1D", seed=6),
    ]),
    ("kk2000_3mom", dict(nCat=1, trplMomI=True, iparam_host=3, log_turbcoal=False), [
        dict(nCat=1, l_3mom=True, l_hail=True),
        dict(nCat=1, l_3mom=True, model="GEM", typeDiags_ON=True, l_types=True, seed=8),
        dict(nCat=1, l_3mom=True, it=1, scpf_on=True, seed=9),
    ]),
]


def _table_dir(tmp_path, init):
    """Link the lookup tables this initialization needs into one directory."""
    search = [Path(path) for path in os.environ.get("CLUBB_P3_TABLE_DIRS", "").split(":") if path]
    search.append(Path("/home/pub/p3_microphys_input_table"))
    needed = [_TABLE_1_3MOM if init["trplMomI"] else _TABLE_1_2MOM]
    if init["nCat"] > 1:
        needed.append(_TABLE_2)
    table_dir = tmp_path / "tables"
    table_dir.mkdir()
    for name in needed:
        found = [path / name for path in search if (path / name).is_file()]
        if not found:
            pytest.skip(f"P3 lookup table {name} not found in {[str(p) for p in search]}; "
                        "set CLUBB_P3_TABLE_DIRS to its directory")
        (table_dir / name).symlink_to(found[0])
    return table_dir


def _fortran_results(tmp_path, table_dir, init, configs):
    init_file = tmp_path / "init.json"
    config_file = tmp_path / "configs.json"
    output_file = tmp_path / "fortran.npz"
    init_file.write_text(json.dumps(init))
    config_file.write_text(json.dumps(configs))
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(sys.path))
    subprocess.run(
        [sys.executable, "-m", "clubb_jax.auto_llm_generated_tests.pytests.p3_reference",
         str(table_dir), str(init_file), str(config_file), str(output_file)],
        check=True, env=env)
    return dict(np.load(output_file))


@pytest.mark.parametrize("group_id, init, configs", _GROUPS, ids=[g[0] for g in _GROUPS])
def test_p3_main_vs_fortran(tmp_path, monkeypatch, group_id, init, configs):
    table_dir = _table_dir(tmp_path, init)
    reference = _fortran_results(tmp_path, table_dir, init, configs)

    monkeypatch.setattr(module_mp_p3, "iparam_host", init["iparam_host"])
    monkeypatch.setattr(module_mp_p3, "log_turbcoal", init["log_turbcoal"])
    monkeypatch.setattr(module_mp_p3, "is_init", False)
    assert module_mp_p3.p3_init(str(table_dir), init["nCat"], init["trplMomI"]) == 0

    failures = []
    for index, config in enumerate(configs):
        args, kwargs = make_p3_inputs(**config)
        out = module_mp_p3.p3_main(*args, **kwargs)
        assert int(out["global_status"]) == module_mp_p3.STATUS_OK, config
        names = sorted(key.split("/", 1)[1] for key in reference if key.startswith(f"{index}/"))
        assert names, f"no Fortran results for {config}"
        for name in names:
            expected = reference[f"{index}/{name}"].astype(np.float64)
            actual = np.asarray(out[name], np.float64)
            assert actual.shape == expected.shape, (config, name, actual.shape, expected.shape)
            nan_mismatch = np.isnan(actual) != np.isnan(expected)
            finite = ~np.isnan(expected) & ~np.isnan(actual)
            scale = np.max(np.abs(expected[finite]), initial=0.0)
            excess = np.abs(actual - expected) - (_RTOL * np.abs(expected) + _ATOL_FRACTION * scale)
            if np.any(nan_mismatch) or np.any(excess[finite] > 0.0):
                worst = np.unravel_index(np.argmax(np.where(finite, excess, -np.inf)), excess.shape)
                failures.append(f"{config} {name}: NaN mismatches {int(nan_mismatch.sum())}, "
                                f"worst at {worst}: JAX {actual[worst]:.8e} Fortran "
                                f"{expected[worst]:.8e}")
    assert not failures, "\n".join(failures)
