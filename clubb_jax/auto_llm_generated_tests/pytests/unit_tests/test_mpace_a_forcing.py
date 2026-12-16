"""Check M-PACE A forcing interpolation on distinct model-column grids."""

from types import SimpleNamespace

import jax.numpy as jnp
import numpy as np
import pytest

from clubb_jax.src.Benchmark_cases import mpace_a
from clubb_jax.src.CLUBB_core.constants_clubb import g_per_kg, sec_per_hr
from clubb_jax.src.CLUBB_core.sclr_idx import SclrIdx


@pytest.mark.parametrize("ngrdcol", [3, 38])
def test_mpace_a_forcing_uses_each_column_height(monkeypatch, ngrdcol):
    """A linear forcing table gives a known value at every height and time."""
    height = 100. * np.arange(mpace_a.file_nlevels)
    times = np.array([0., 600.])
    monkeypatch.setattr(mpace_a, "file_heights", jnp.asarray(height))
    monkeypatch.setattr(mpace_a, "file_ntimes", times.size)
    monkeypatch.setattr(mpace_a, "file_times", jnp.asarray(times))
    table = times[:, None] / 600. + height[None, :] / 100.
    fields = ("dTdt_forcing", "dqdt_forcing", "vertT_forcing", "vertq_forcing", "um_obs", "vm_obs")
    for multiplier, name in enumerate(fields, start=1):
        monkeypatch.setattr(mpace_a, name, jnp.asarray(multiplier * table))

    zt = np.array([50., 280., 810., 1470.])[:, None] + np.arange(ngrdcol)
    gr = SimpleNamespace(nzt=zt.shape[0], nzm=zt.shape[0] + 1, zt=jnp.asarray(zt))
    sclr_idx = SclrIdx(iisclr_rt=2, iisclr_thl=1, iisclr_CO2=-1,
                      iiedsclr_rt=1, iiedsclr_thl=2, iiedsclr_CO2=-1)
    wm_zt, wm_zm, thl, rt, um, vm, sclrm, edsclrm = mpace_a.mpace_a_tndcy(
        ngrdcol, 2, 2, sclr_idx, gr, 150., jnp.full(zt.shape, 101000.),
    )
    assert wm_zt.shape == thl.shape == rt.shape == um.shape == vm.shape == zt.shape
    assert wm_zm.shape == (gr.nzm, ngrdcol)
    assert sclrm.shape == edsclrm.shape == (2, gr.nzt, ngrdcol)
    expected = 0.25 + zt / 100.
    np.testing.assert_allclose(um, 5. * expected)
    np.testing.assert_allclose(vm, 6. * expected)
    np.testing.assert_allclose(thl, 4. * expected / sec_per_hr)
    np.testing.assert_allclose(rt, 6. * expected / g_per_kg / sec_per_hr)
    np.testing.assert_array_equal(sclrm, np.stack((thl, rt)))
    np.testing.assert_array_equal(edsclrm, np.stack((rt, thl)))
