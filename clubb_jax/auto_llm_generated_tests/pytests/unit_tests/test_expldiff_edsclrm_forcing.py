"""With l_do_expldiff_rtm_thlm, the thlm/rtm eddy-scalar copies get no forcing."""

from types import SimpleNamespace

import jax.numpy as jnp
import numpy as np
import pytest

from clubb_jax.src.Benchmark_cases import time_dependent_input
from clubb_jax.src.Benchmark_cases.time_dependent_input import (
    apply_time_dependent_forcings_from_array,
)
from clubb_jax.src.CLUBB_core.sclr_idx import SclrIdx
from clubb_jax.src.Input_fields.input_names import rt_f_name, thetal_f_name


@pytest.mark.parametrize("l_do_expldiff_rtm_thlm", [False, True])
def test_expldiff_copies_get_no_time_dependent_forcing(monkeypatch, l_do_expldiff_rtm_thlm):
    nzt, ngrdcol, edsclr_dim = 4, 2, 3
    names = [thetal_f_name, rt_f_name]
    names += [rt_f_name] * (time_dependent_input.nforcings - 1 - len(names))
    monkeypatch.setattr(time_dependent_input, "forcing_names", ("z[m]", *names))

    thl_forcing = jnp.linspace(-2.0e-5, 1.0e-5, nzt)
    rt_forcing = jnp.linspace(-4.0e-8, 1.0e-8, nzt)
    # Rows after thetal_f and rtm_f are -999.9, i.e. missing, and are skipped.
    forcings_array = jnp.full((time_dependent_input.nforcings, nzt, ngrdcol), -999.9)
    forcings_array = forcings_array.at[1, :, :].set(thl_forcing[:, None]).at[2, :, :].set(rt_forcing[:, None])

    sclr_idx = SclrIdx(iisclr_rt=-1, iisclr_thl=-1, iisclr_CO2=-1,
                       iiedsclr_rt=3, iiedsclr_thl=2, iiedsclr_CO2=1)
    zeros_zt = jnp.zeros((nzt, ngrdcol))
    edsclrm_forcing = jnp.full((edsclr_dim, nzt, ngrdcol), 7.0)

    result = apply_time_dependent_forcings_from_array(
        ngrdcol, nzt - 1, nzt, 0, edsclr_dim, sclr_idx, l_do_expldiff_rtm_thlm,
        SimpleNamespace(nzt=nzt, nzm=nzt - 1, ngrdcol=ngrdcol),
        zeros_zt, jnp.ones_like(zeros_zt), jnp.ones_like(zeros_zt),
        forcings_array,
        zeros_zt, zeros_zt, zeros_zt, zeros_zt, zeros_zt, zeros_zt,
        zeros_zt, jnp.zeros((nzt - 1, ngrdcol)), zeros_zt, zeros_zt,
        jnp.zeros((0, nzt, ngrdcol)), edsclrm_forcing,
    )
    thlm_f, rtm_f, edsclrm_forcing = result[0], result[1], np.asarray(result[-1])

    # thlm and rtm themselves are always forced.
    np.testing.assert_array_equal(thlm_f, jnp.broadcast_to(thl_forcing[:, None], (nzt, ngrdcol)))
    np.testing.assert_array_equal(rtm_f, jnp.broadcast_to(rt_forcing[:, None], (nzt, ngrdcol)))
    # Other eddy scalars keep their forcing.
    np.testing.assert_array_equal(edsclrm_forcing[0, :, :], 7.0)
    if l_do_expldiff_rtm_thlm:
        np.testing.assert_array_equal(edsclrm_forcing[1, :, :], 0.0)
        np.testing.assert_array_equal(edsclrm_forcing[2, :, :], 0.0)
    else:
        np.testing.assert_array_equal(edsclrm_forcing[1, :, :], thlm_f)
        np.testing.assert_array_equal(edsclrm_forcing[2, :, :], rtm_f)
