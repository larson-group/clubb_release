"""P3 turbulent coalescence pieces that the Fortran comparison does not reach.

The JAX-vs-Fortran P3 comparison runs sample_p3_eddy_diss_rate with
l_lh_deterministic_test. These checks cover its native-random branch with the
properties that src/G_unit_test_types/p3_diss_sample_test.F90 checks for the
Fortran: each column fills every stratum once, a sample has the same quantile
at every level, the sample mean is close to the requested mean, and the
samples repeat for the same timestep and change for another. They also check
the deterministic variates and the SO16 factors against their formulas.
"""

import jax
import jax.numpy as jnp
import numpy as np
from scipy.special import ndtr, ndtri

from clubb_jax.src.Microphys.p3_microphys_module import sample_p3_eddy_diss_rate
from clubb_jax.src.Microphys.P3_microphys import module_mp_p3

nzt, ngrdcol, lh_seed = 3, 2, 5489
dissp2_on_dissm2 = 1.72
ln_var = np.log(1.0 + dissp2_on_dissm2)
mean = jnp.array([[1.0e-3, 2.0e-2], [5.0e-3, 0.0], [1.0e-2, 3.0e-1]])


def sample(num_samples, itime, l_lh_deterministic_test):
    run = jax.jit(sample_p3_eddy_diss_rate, static_argnums=(0, 1, 2, 4, 5, 6))
    return np.asarray(run(
        nzt, ngrdcol, num_samples,           # In
        itime, lh_seed, dissp2_on_dissm2,    # In
        l_lh_deterministic_test,             # In
        mean,                                # In
    ))


def quantile(diss):
    """Uniform variate of each sample, recovered from the first level."""
    z = (np.log(diss[0] / np.asarray(mean)[0][None, :]) + 0.5 * ln_var) / np.sqrt(ln_var)
    return ndtr(z)


def test_random_samples_are_stratified_reproducible_and_keep_the_mean():
    num_samples = 100
    l_lh_deterministic_test = False
    diss = sample(num_samples, 7, l_lh_deterministic_test)
    assert diss.shape == (nzt, num_samples, ngrdcol)

    # Every stratum once per column (cdfnorminv has single-precision accuracy)
    strata = np.floor(quantile(diss) * num_samples + 1.0e-4).astype(int)
    for i in range(ngrdcol):
        np.testing.assert_array_equal(np.sort(strata[:, i]), np.arange(num_samples))

    # Same quantile at every level; zero mean gives zero samples
    ratio = diss / np.where(np.asarray(mean) > 0.0, np.asarray(mean), 1.0)[:, None, :]
    np.testing.assert_allclose(ratio[2], ratio[0], rtol=1.0e-12)
    np.testing.assert_array_equal(diss[1, :, 1], 0.0)

    # A Latin hypercube keeps the sample mean close to the requested mean. The
    # top stratum dominates the error, so this needs many samples, as in the
    # Fortran test.
    many = sample(100000, 7, l_lh_deterministic_test)
    np.testing.assert_allclose(many[0].mean(axis=0), np.asarray(mean)[0], rtol=2.0e-3)

    np.testing.assert_array_equal(sample(num_samples, 7, l_lh_deterministic_test), diss)
    assert not np.array_equal(sample(num_samples, 8, l_lh_deterministic_test), diss)


def test_deterministic_samples_follow_the_fortran_formula():
    num_samples, itime = 4, 3
    l_lh_deterministic_test = True
    diss = sample(num_samples, itime, l_lh_deterministic_test)

    # Sample j gets stratum j and offset (0.125, 0.625, 0.375, 0.875)[(j+itime-1) % 4]
    j = np.arange(num_samples)
    X_u = (j + np.array([0.125, 0.625, 0.375, 0.875])[(j + itime - 1) % 4]) / num_samples
    expected = np.asarray(mean)[:, None, :] * np.exp(
        np.sqrt(ln_var) * ndtri(X_u)[None, :, None] - 0.5 * ln_var
    )
    np.testing.assert_allclose(diss, expected, rtol=1.0e-5)


def test_so16_factors_follow_their_formulas(monkeypatch):
    # Constants that p3_init would set from its lookup-table setup
    for name, value in (("qsmall", 1.0e-14), ("nsmall", 1.0e-16), ("rhow", 1000.0),
                        ("thrd", 1.0 / 3.0), ("piov3", 3.14159265 / 3.0)):
        monkeypatch.setattr(module_mp_p3, name, np.float32(value), raising=False)
    monkeypatch.setattr(module_mp_p3, "iso16_kern", 2)

    f32 = np.float32
    qc, nc, nu = f32(5.0e-4), f32(5.0e7), f32(2.5)
    qr, nr = f32(1.0e-4), f32(1.0e5)
    diss = jnp.array([0.0, 0.01, 0.5], jnp.float32)  # zero, typical, above the 0.1 cap

    fkcc = np.asarray(module_mp_p3.so16_kcc_fac(qc, nc, nu, diss))
    eta = np.asarray(module_mp_p3.so16_eta(qr, nr, diss))

    # SO16 Eqs. 13-16 (Onishi kernel) and Eq. 20 in float64, with the cap on eps
    eps = np.minimum(np.array([1.0, 0.01, 0.5]), 0.1)
    re_lambda = np.sqrt(15.0) * (2.02 * (eps / 0.04) ** (1 / 3)) ** 2 / np.sqrt(1.41e-5 * eps)
    rc_um = (5.0e-4 / 5.0e7 / (np.pi / 3.0 * 4.0 * 1000.0)) ** (1 / 3) * 1.0e6
    alp = (3.985e-3 + 6.210e-3 * nu) / (1.0 + 1.331 * nu)
    rcc = (13.81 + 9.980 * nu) / (1.0 + 0.5018 * nu)
    sig = (6.325 - 0.9238 * nu) / (1.0 - 0.1528 * nu)
    f = 1.0 + eps * 1.0e4 * re_lambda ** -0.125 * (alp * np.exp(-((rc_um - rcc) / sig) ** 2)
                                                  + 2.026e-3)
    e = 1.0 + 0.8e-3 * eps * 1.0e4 * min(2.6e-10 * 1.0e5 / 1.0e-4, 1.0) ** (2 / 3)

    np.testing.assert_array_equal(fkcc[0], 1.0)
    np.testing.assert_array_equal(eta[0], 1.0)
    np.testing.assert_allclose(fkcc[1:], np.maximum(f[1:], 1.0), rtol=1.0e-5)
    np.testing.assert_allclose(eta[1:], e[1:], rtol=1.0e-5)
    assert fkcc[1] > 1.0 and eta[1] > 1.0
    np.testing.assert_array_equal(fkcc[2], np.asarray(module_mp_p3.so16_kcc_fac(
        qc, nc, nu, jnp.float32(0.1))))
