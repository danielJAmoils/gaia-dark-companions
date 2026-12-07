import numpy as np
import pytest

from gaiadc import epoch_fit as ef
from gaiadc.physics import campbell_to_thiele_innes, inclination_from_ti, semimajor_axis_from_ti


def synth(P=400.0, e=0.4, T0=50.0, a0=2.0, inc=60.0, omega=40.0, Omega=110.0, plx=1.5, n=250, span=2000.0,
          noise=0.05, seed=3):
    rng = np.random.default_rng(seed)
    t = np.sort(rng.uniform(-span / 2, span / 2, n))
    psi = rng.uniform(0, 2 * np.pi, n)
    # crude parallax factor: projection of a yearly circle on the scan direction
    lam = 2 * np.pi * t / 365.25
    fw = np.sin(psi) * np.cos(lam) + np.cos(psi) * 0.6 * np.sin(lam)
    A, B, F, G = campbell_to_thiele_innes(a0, np.radians(inc), np.radians(omega), np.radians(Omega))
    d = ef.EpochData(t, psi, fw, np.zeros(n), np.full(n, noise))
    truth = np.array([0.3, -0.2, plx, 5.0, -3.0, A, B, F, G])
    d.w = ef.design(d, P, e, T0) @ truth + rng.normal(0, noise, n)
    return d, truth


def test_kepler_solution():
    M = np.linspace(0, 2 * np.pi, 50)
    for e in (0.0, 0.5, 0.95):
        E = ef.kepler_E(M, e)
        assert np.allclose(np.mod(E - e * np.sin(E), 2 * np.pi), np.mod(M, 2 * np.pi), atol=1e-10)


def test_linear_solve_exact_at_truth():
    d, truth = synth(noise=1e-6)
    p, chi2, _ = ef.linear_solve(d, 400.0, 0.4, 50.0)
    assert np.allclose(p, truth, atol=1e-4)


def test_recover_injected_orbit():
    d, truth = synth()
    fit = ef.fit_orbit(d, P_min=50, P_max=3000, n_periods=200)
    c = fit.campbell()
    assert abs(fit.P - 400) < 3 * c["P_err"] + 1
    assert abs(c["a0"] - 2.0) < 0.05
    assert abs(c["inc"] - 60.0) < 2.0
    assert abs(fit.e - 0.4) < 0.03
    assert abs(c["plx"] - 1.5) < 0.02


def test_ti_campbell_round_trip_via_fit():
    d, truth = synth(inc=120.0, a0=1.0, noise=1e-4)
    p, _, _ = ef.linear_solve(d, 400.0, 0.4, 50.0)
    assert np.isclose(semimajor_axis_from_ti(*p[5:9]), 1.0, atol=1e-3)
    assert np.isclose(inclination_from_ti(*p[5:9]), 120.0, atol=0.1)


def test_jitter_absorbs_extra_noise():
    d, _ = synth(noise=0.05)
    rng = np.random.default_rng(9)
    d.w = d.w + rng.normal(0, 0.2, len(d.w))      # true per-transit scatter ~0.206, quoted 0.05
    fit = ef.fit_orbit(d, P_init=400.0)
    assert 0.15 < fit.jitter < 0.26
