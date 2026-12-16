#!/usr/bin/env python3
"""test_simple_rad_lba.py — validate the LBA prescribed-radiation port against the real data + a literal loop."""
from utilities.output_paths import REPO_ROOT as _REPO_ROOT
import os

_ROOT = str(_REPO_ROOT)

import numpy as np
from clubb_jax.auto_llm_generated_tests.pytests.array_inputs import call_jax

from clubb_jax.src.Radiation.simple_rad_module import (
    simple_rad_lba_init, lba_radhtz, simple_rad_lba, lba_ntimes, lba_nzrad)
from clubb_jax.src.CLUBB_core.interpolation import zlinterp
from clubb_jax.src.Radiation.parameters_radiation import initialize_radiation_parameters
from clubb_jax.src.CLUBB_core.grid_class import setup_grid

_FORCINGS = os.path.join(_ROOT, "input", "case_data", "lba_forcings")


def _ref_radhtz(time, krad):
    """Literal transcription of the simple_rad_lba time interpolation (Fortran)."""
    if time <= 600.0:
        return krad[..., 0, :].copy()
    if time >= lba_ntimes * 600.0:
        return krad[..., lba_ntimes - 1, :].copy()
    i1 = 1
    while i1 <= lba_ntimes - 1:
        i2 = i1 + 1
        if 600.0 * i1 <= time < 600.0 * i2:
            a = (time - 600.0 * i1) / (600.0 * i2 - 600.0 * i1)
            return a * (krad[..., i2 - 1, :] - krad[..., i1 - 1, :]) + krad[..., i1 - 1, :]   # 1-based -> 0-based
        i1 = i2
    return krad[..., -1, :].copy()


def test_table_load():
    zrad, krad = simple_rad_lba_init(_FORCINGS)
    assert zrad.shape == (lba_nzrad,) and krad.shape == (lba_ntimes, lba_nzrad)
    assert zrad[0] == 42.5 and abs(krad[..., 0, 0] - (-0.000016042)) < 1e-15, "first values mismatch"
    assert np.all(np.diff(zrad, axis=0) > 0), "heights not ascending"
    # Physically reasonable radiative tendencies (mostly cooling, |rate| < ~4 K/day).
    assert np.all(np.abs(krad) < 5e-5) and (krad <= 0).mean() > 0.5, "heating rates out of physical range"
    print(f"  simple_rad_lba_init: zrad{zrad.shape} krad{krad.shape}, zrad[0]={zrad[0]}, krad[0,0]={krad[..., 0, 0]:.3e}  PASS")


def test_time_interp_vs_literal():
    _, krad = simple_rad_lba_init(_FORCINGS)
    worst = 0.0
    for time in (0.0, 300.0, 600.0, 601.0, 900.0, 1500.0, 12345.0, 21000.0, 21600.0, 30000.0):
        got = np.asarray(lba_radhtz(time, krad))
        ref = _ref_radhtz(time, krad)
        worst = max(worst, np.max(np.abs(got - ref)))
    assert worst < 1e-15, f"lba_radhtz vs literal {worst:.2e}"
    print(f"  lba_radhtz vs literal time-interp (10 times incl. boundaries): max diff {worst:.1e}  PASS")


def test_full_radht_vs_literal():
    zrad, krad = simple_rad_lba_init(_FORCINGS)
    gr = setup_grid(ngrdcol=1, deltaz=400.0, zm_init=0.0, zm_top=24000.0, grid_type=1)
    zt = np.asarray(gr.zt[..., 0])
    radiation_parameters = initialize_radiation_parameters({"forcings_file_path": _FORCINGS}, "lba")
    worst = 0.0
    for time in (300.0, 1500.0, 12345.0, 25000.0):
        got = np.asarray(simple_rad_lba(gr, 1, time, 0.0, radiation_parameters))[:, 0]
        ref = np.asarray(call_jax(zlinterp, 1, zt.size, zrad.size, zt[:, None], zrad[..., :, None], _ref_radhtz(time, krad)[:, None]))[:, 0]
        worst = max(worst, np.max(np.abs(got - ref)))
    # zero-extrapolation above the table top
    rad = np.asarray(simple_rad_lba(gr, 1, 1500.0, 0.0, radiation_parameters))[:, 0]
    assert np.all(rad[zt > zrad[-1]] == 0.0), "should be 0 above the rad table top"
    assert worst < 1e-15, f"simple_rad_lba vs literal {worst:.2e}"
    print(f"  simple_rad_lba (time-interp + vertical zlinterp) vs literal: max diff {worst:.1e}; zero-extrap top  PASS")
