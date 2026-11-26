"""Physics and unit tests. Every number cited from a paper names its source."""
import numpy as np
import pytest

from gaiadc import physics as ph

rng = np.random.default_rng(0)


# ---- Thiele-Innes round trip ---------------------------------------------
def test_ti_roundtrip_semimajor_axis_and_inclination():
    n = 10_000
    a = rng.uniform(0.01, 50, n)
    inc = np.arccos(rng.uniform(-1, 1, n))          # isotropic, includes retrograde
    omega = rng.uniform(0, 2 * np.pi, n)
    Omega = rng.uniform(0, np.pi, n)
    A, B, F, G = ph.campbell_to_thiele_innes(a, inc, omega, Omega)
    np.testing.assert_allclose(ph.semimajor_axis_from_ti(A, B, F, G), a, rtol=1e-9)
    np.testing.assert_allclose(ph.inclination_from_ti(A, B, F, G), np.degrees(inc), atol=1e-5)


def test_face_on_circle():
    # i = 0, omega = Omega = 0: A = a, G = a, B = F = 0
    A, B, F, G = ph.campbell_to_thiele_innes(2.0, 0.0, 0.0, 0.0)
    np.testing.assert_allclose([A, B, F, G], [2.0, 0, 0, 2.0], atol=1e-12)
    assert ph.semimajor_axis_from_ti(A, B, F, G) == pytest.approx(2.0)


def test_edge_on_still_gives_a():
    A, B, F, G = ph.campbell_to_thiele_innes(3.0, np.pi / 2, 0.3, 1.0)
    assert ph.semimajor_axis_from_ti(A, B, F, G) == pytest.approx(3.0)
    assert ph.inclination_from_ti(A, B, F, G) == pytest.approx(90.0)


# ---- Mass function units ---------------------------------------------------
def test_mass_function_units_known_binary():
    """Build a binary from Kepler's law and check that f_M = M2^3/(M1+M2)^2.

    M1 = 1, M2 = 10 (dark), P = 1 yr: a^3 = 11 au^3, primary orbit
    a1 = a * 10/11. At a distance of 500 pc (parallax 2 mas),
    a0[mas] = a1[au] * parallax[mas].
    """
    m1, m2, p_yr, plx = 1.0, 10.0, 1.0, 2.0
    a_rel = (m1 + m2) ** (1 / 3) * p_yr ** (2 / 3)
    a0_mas = a_rel * m2 / (m1 + m2) * plx
    f = ph.astrometric_mass_function(a0_mas, plx, p_yr * ph.DAYS_PER_YEAR)
    assert f == pytest.approx(m2**3 / (m1 + m2) ** 2, rel=1e-12)
    assert ph.companion_mass_dark(f, m1) == pytest.approx(m2, rel=1e-9)


def test_distance_invariance():
    """Moving the same system twice as far halves a0 and the parallax; f_M is unchanged."""
    f1 = ph.astrometric_mass_function(3.0, 2.0, 400)
    f2 = ph.astrometric_mass_function(1.5, 1.0, 400)
    assert f1 == pytest.approx(f2)


def test_earth_sun_sanity():
    """Sun seen from 1 pc (parallax 1000 mas) wobbling due to Earth (3.0e-6 Msun):
    the Sun's orbit is a_sun = 1 au * m_E/(1 + m_E), i.e. about 3 microarcsec at 1 pc.
    Solving for M2 must give Earth's mass back."""
    m_e = 3.003e-6
    a_rel = (1 + m_e) ** (1 / 3)  # Kepler: a^3 = M_tot P^2, so not exactly 1 au
    a0 = 1000.0 * a_rel * m_e / (1 + m_e)  # mas
    f = ph.astrometric_mass_function(a0, 1000.0, ph.DAYS_PER_YEAR)
    assert ph.companion_mass_dark(f, 1.0) == pytest.approx(m_e, rel=1e-6)


# ---- Companion-mass solver -------------------------------------------------
def test_companion_mass_solver_vectorised_and_monotonic():
    m1 = rng.uniform(0.1, 5, 5000)
    m2 = rng.uniform(1e-3, 100, 5000)
    f = m2**3 / (m1 + m2) ** 2
    np.testing.assert_allclose(ph.companion_mass_dark(f, m1), m2, rtol=1e-9)


def test_companion_mass_invalid_inputs_nan():
    out = ph.companion_mass_dark([np.nan, -1.0, 1.0], [1.0, 1.0, np.nan])
    assert np.isnan(out).all()


def test_m1_zero_limit_gives_m2_equal_f():
    assert ph.companion_mass_dark(7.0, 0.0) == pytest.approx(7.0)


# ---- Validation on published Gaia-only numbers for Gaia BH1 / BH2 ---------
def test_bh1_published_numbers():
    """El-Badry et al. 2023a, Sect. 4.3.1: DR3 a0 = 3.00 mas, a0/plx = 1.44 au,
    'total dynamical mass' (= f_M in the dark-companion limit) 11.5 +/- 2.7 Msun,
    and with M1 = 0.93 Msun, AMRF = 2.32 and q = M2/M1 = 14.2 +/- 2.8.
    We reproduce these from a0/plx and P; P = 185.6 d is the BH1 period
    (El-Badry+2023a)."""
    a_au, p_days = 1.44, 185.6
    f = ph.astrometric_mass_function(a_au, 1.0, p_days)  # plx=1 => a0 in au
    assert f == pytest.approx(11.5, abs=0.5)
    assert (f / 0.93) ** (1 / 3) == pytest.approx(2.32, abs=0.05)
    assert ph.companion_mass_dark(f, 0.93) / 0.93 == pytest.approx(14.2, abs=0.6)


def test_bh2_published_numbers():
    """El-Badry et al. 2023b, Sect. 1: f_M(ast) = 6.72 Msun, M1 = 1 Msun -> M2 ~ 8.4 Msun."""
    assert ph.companion_mass_dark(6.72, 1.0) == pytest.approx(8.4, abs=0.1)
