import numpy as np
import pytest

from gaiadc import dr2dr3 as m
from gaiadc import physics as ph


def test_window_jds_match_esa_dates():
    from astropy.time import Time
    assert Time("2014-07-25T10:30:00", scale="utc").jd == pytest.approx(m.JD_START, abs=1e-6)
    assert Time("2016-05-23T11:35:00", scale="utc").jd == pytest.approx(m.JD_DR2_END, abs=1e-6)
    assert Time("2017-05-28T08:44:00", scale="utc").jd == pytest.approx(m.JD_DR3_END, abs=1e-6)
    assert Time("J2016.0").jd == pytest.approx(m.JD_J2016, abs=1e-6)
    dr2 = m.WINDOWS_DAYS["dr2"]
    assert dr2[1] - dr2[0] == pytest.approx(668, abs=1)   # ESA: "668 days"


def test_kepler_solver():
    rng = np.random.default_rng(0)
    e = rng.uniform(0, 0.97, 5000); M = rng.uniform(0, 2 * np.pi, 5000)
    E = m.solve_kepler(M, e)
    np.testing.assert_allclose(np.mod(E - e * np.sin(E), 2 * np.pi), M, atol=1e-10)


def test_face_on_circular_orbit_is_a_circle():
    A, B, F, G = ph.campbell_to_thiele_innes(2.0, 0.0, 0.0, 0.0)
    t = np.linspace(0, 100, 50)
    da, dd = m.photocentre_offsets(t, [100.0], [0.0], [0.0], [A], [B], [F], [G])
    np.testing.assert_allclose(np.hypot(da, dd), 2.0, rtol=1e-10)


def test_offsets_consistent_with_thiele_innes_size():
    """The sky-projected ellipse has semi-major axis <= a0 (equal when face-on)."""
    rng = np.random.default_rng(1)
    for _ in range(20):
        a, i, w, O = 3.0, rng.uniform(0, np.pi), rng.uniform(0, 2*np.pi), rng.uniform(0, np.pi)
        e = rng.uniform(0, 0.9)
        A, B, F, G = ph.campbell_to_thiele_innes(a, i, w, O)
        t = np.linspace(0, 1, 20001)
        da, dd = m.photocentre_offsets(t, [1.0], [0.0], [e], [A], [B], [F], [G])
        # centre of the orbital ellipse is at X = -e, Y = 0
        cx, cy = B * (-e), A * (-e)
        r = np.hypot(da - cx, dd - cy)
        assert r.max() <= a * (1 + 1e-6)
        # face-on version of the same orbit: projected = true ellipse
        A0, B0, F0, G0 = ph.campbell_to_thiele_innes(a, 0.0, w, O)
        da0, dd0 = m.photocentre_offsets(t, [1.0], [0.0], [e], [A0], [B0], [F0], [G0])
        r0 = np.hypot(da0 - B0 * (-e), dd0 - A0 * (-e))
        assert r0.max() == pytest.approx(a, rel=1e-6)


def test_slope_over_n_full_periods_shrinks_as_one_over_n():
    """A line fitted to n whole cycles of a sinusoid keeps a residual slope ~ A/(n T),
    tiny compared with the orbital velocity 2 pi A / P."""
    A, B, F, G = ph.campbell_to_thiele_innes(5.0, 0.7, 1.0, 0.4)
    w = m.WINDOWS_DAYS["dr3"]
    s = {}
    for n in (10, 40, 160):
        P = (w[1] - w[0]) / n
        sa, sd = m.window_slope(w, [P], [0.0], [0.0], [A], [B], [F], [G], n_samples=40000)
        s[n] = np.hypot(sa[0], sd[0])
    assert s[40] < 0.2                                  # vs orbital velocity ~70 mas/yr
    # ~1/n scaling (exact ratio 16 is modulated by the orbit's phase in the window)
    assert 10 < s[10] / s[160] < 22


def test_slope_equals_orbital_velocity_for_very_long_period():
    """P >> window: the track is nearly linear, so the slope = instantaneous velocity."""
    a, P = 10.0, 1e6                     # mas, days
    A, B, F, G = ph.campbell_to_thiele_innes(a, 0.0, 0.0, 0.0)   # face-on circle
    w = m.WINDOWS_DAYS["dr3"]
    t_mid = 0.5 * (w[0] + w[1])
    sa, sd = m.window_slope(w, [P], [t_mid], [0.0], [A], [B], [F], [G])
    v = 2 * np.pi * a / (P / 365.25)    # mas/yr, tangential at periastron
    assert np.hypot(sa[0], sd[0]) == pytest.approx(v, rel=1e-3)


def test_chi2_2d_reduces_to_sum_of_squares():
    assert m.chi2_2d(3.0, 4.0, 1.0, 2.0, 0.0) == pytest.approx(9 + 4)


def test_mc_matches_dense_for_long_period_and_scatter_grows_for_short():
    """Long P: random sparse visits give ~the same dmu as dense sampling, with small scatter.
    Short P (~0.5 yr): scatter becomes comparable to a0 / window."""
    A, B, F, G = ph.campbell_to_thiele_innes(3.0, 0.8, 1.0, 0.5)
    long_args = ([3000.0], [200.0], [0.3], [A], [B], [F], [G])
    dense = m.predicted_dmu(*long_args)[0]
    mean, std = m.predicted_dmu_mc(*long_args, n_vis_dr3=[20], n_mc=400)
    assert np.hypot(*(mean[0] - dense)) < 0.25 * np.hypot(*dense) + 0.05
    short_args = ([186.0], [0.0], [0.5], [A], [B], [F], [G])
    _, std_s = m.predicted_dmu_mc(*short_args, n_vis_dr3=[20], n_mc=400)
    assert np.hypot(*std_s[0]) > 0.5          # mas/yr: sparse sampling matters for P ~ 0.5 yr
    assert np.hypot(*std[0]) < np.hypot(*std_s[0])
