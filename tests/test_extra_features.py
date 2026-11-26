import numpy as np
import pytest

from gaiadc import extra_features as xf
from gaiadc import physics as ph


@pytest.mark.parametrize("Omega_deg", [0, 30, 75, 120, 170])
def test_edge_on_orbit_lies_along_node_angle(Omega_deg):
    """i = 90 deg: the orbit projects to a line along the line of nodes, PA = Omega.
    This also checks that B, G map to RA* (east) and A, F to Dec (north)."""
    A, B, F, G = ph.campbell_to_thiele_innes(2.0, np.pi / 2, 0.7, np.radians(Omega_deg))
    pa, elong = xf.orbit_sky_ellipse(A, B, F, G, 0.3)
    assert pa == pytest.approx(Omega_deg % 180, abs=1e-6)
    assert elong > 1e6                           # degenerate (a line)


def test_face_on_circle_is_round():
    A, B, F, G = ph.campbell_to_thiele_innes(2.0, 0.0, 0.3, 1.0)
    _, elong = xf.orbit_sky_ellipse(A, B, F, G, 0.0)
    assert elong == pytest.approx(1.0, abs=1e-9)


def test_pa_matches_dense_track_pca():
    """Cross-check the analytic covariance against a brute-force track."""
    from gaiadc import dr2dr3 as m
    rng = np.random.default_rng(3)
    for _ in range(10):
        e = rng.uniform(0, 0.8)
        A, B, F, G = ph.campbell_to_thiele_innes(1.0, rng.uniform(0.2, 2.9), rng.uniform(0, 6), rng.uniform(0, 3))
        E = np.linspace(0, 2 * np.pi, 20001)
        X, Y = np.cos(E) - e, np.sqrt(1 - e**2) * np.sin(E)
        da, dd = B * X + G * Y, A * X + F * Y
        w, v = np.linalg.eigh(np.cov(np.vstack([da, dd])))
        vx, vy = v[:, -1]
        pa_brute = np.degrees(np.arctan2(vx, vy)) % 180
        pa, _ = xf.orbit_sky_ellipse(A, B, F, G, e)
        diff = (pa - pa_brute + 90) % 180 - 90
        assert abs(diff) < 0.05


def test_alignment_range():
    assert xf.ipd_alignment(30, 30) == pytest.approx(1)
    assert xf.ipd_alignment(30, 120) == pytest.approx(-1)
    assert xf.ipd_alignment(10, 190) == pytest.approx(1)     # axial: mod 180
