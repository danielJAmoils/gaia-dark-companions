"""Physics and units tests for the archival-RV orbit check, including known systems (BH1, BH2)."""
import numpy as np
import pandas as pd
import pytest

from gaiadc import physics as ph
from gaiadc import rv_archival as rv


def test_ti_round_trip_up_to_joint_pi():
    rng = np.random.default_rng(0)
    for _ in range(200):
        a, inc, om, Om = rng.uniform(0.5, 5), rng.uniform(0.05, 3.1), rng.uniform(0, 2 * np.pi), rng.uniform(0, 2 * np.pi)
        A, B, F, G = ph.campbell_to_thiele_innes(a, inc, om, Om)
        a2, i2, om2, Om2 = rv.ti_to_campbell(A, B, F, G)
        assert abs(a2 - a) < 1e-9 and abs(i2 - inc) < 1e-9 and 0 <= Om2 < np.pi
        # either the same (omega, Omega) or both shifted by pi
        d_om = np.angle(np.exp(1j * (om2 - om))); d_Om = np.angle(np.exp(1j * (Om2 - Om)))
        assert (abs(d_om) < 1e-7 and abs(d_Om) < 1e-7) or (abs(abs(d_om) - np.pi) < 1e-7 and abs(abs(d_Om) - np.pi) < 1e-7)


def test_kepler_and_rv_curve_properties():
    # circular orbit: pure cosine of amplitude K
    t = np.linspace(0, 100, 1001)
    v = rv.rv_curve(t, 100.0, 0.0, 0.0, 0.0, 10.0)
    assert abs(v.max() - 10) < 1e-6 and abs(v.min() + 10) < 1e-3
    # eccentric: Kepler solved (E - e sinE = M), and the time-average of v - gamma is zero
    M = np.linspace(0, 2 * np.pi, 50); E = rv.eccentric_anomaly(M, 0.7)
    np.testing.assert_allclose(np.mod(E - 0.7 * np.sin(E), 2 * np.pi), np.mod(M, 2 * np.pi), atol=1e-10)
    tt = np.linspace(0, 300, 300001)[:-1]
    assert abs(rv.rv_curve(tt, 300.0, 0.6, 17.0, 1.1, 25.0).mean()) < 1e-3
    # peak-to-peak of an eccentric orbit is 2K
    assert abs(np.ptp(rv.rv_curve(tt, 300.0, 0.6, 17.0, 1.1, 25.0)) - 50.0) < 1e-2


def test_k_units_earth_sun():
    """The Sun's reflex from a 1 Msun companion at 1 au: a1 = 0.5 au, P = 1/sqrt(2) yr, i = 90 deg:
    K = 2 pi 0.5 / 0.7071 * 4.74047 = 21.06 km/s."""
    plx = 100.0                      # 10 pc: a0 [mas] = a1 [au] * plx
    K = rv.k_dark_kms(0.5 * plx, plx, np.pi / 2, 365.25 / np.sqrt(2), 0.0)
    assert abs(K - 2 * np.pi * 0.5 / (1 / np.sqrt(2)) * 4.740470) < 1e-6
    assert abs(K - 21.06) < 0.01


def test_injection_recovery():
    """RVs drawn from the DR3-like orbit itself pass; RVs from a 1.5x period fail; RV sign flip allowed."""
    r = pd.Series(dict(period=400.0, period_error=2.0, eccentricity=0.3, eccentricity_error=0.02,
                       t_periastron=50.0, t_periastron_error=3.0, parallax=2.0, parallax_error=0.02,
                       nss_solution_type="Orbital", c_thiele_innes=np.nan, h_thiele_innes=np.nan))
    A, B, F, G = ph.campbell_to_thiele_innes(2.0, 1.0, 0.7, 2.0)
    for c, x in zip("abfg", (A, B, F, G)):
        r[c + "_thiele_innes"] = x; r[c + "_thiele_innes_error"] = 0.02
    _, inc, om, _ = rv.ti_to_campbell(A, B, F, G)
    K = rv.k_dark_kms(2.0, 2.0, inc, 400.0, 0.3)
    rng = np.random.default_rng(1)
    t = np.sort(rng.uniform(-1500, 2500, 8))
    ok, bad = 0, 0
    for k in range(50):
        sign = -1 if k % 2 else 1
        v_true = 30 + sign * rv.rv_curve(t, 400.0, 0.3, 50.0, om, K) + rng.normal(0, 0.5, t.size)
        v_wrong = 30 + rv.rv_curve(t, 600.0, 0.3, 50.0, om, K) + rng.normal(0, 0.5, t.size)
        obs = lambda v: pd.DataFrame(dict(t_days=t, v=v, sigma=np.full(t.size, np.hypot(0.5, 0.5)), survey="apogee"))
        ok += rv.test_source(r, obs(v_true), 300)["verdict"] == "supported"
        bad += rv.test_source(r, obs(v_wrong), 300)["verdict"] == "inconsistent"
    assert ok >= 45 and bad >= 45


DERIVED = None


def _derived():
    from gaiadc.paths import INTERIM_DIR
    p = INTERIM_DIR / "derived.parquet"
    if not p.exists():
        pytest.skip("derived.parquet not built")
    return pd.read_parquet(p).set_index("source_id")


def test_known_bh1_bh2_k_and_omega():
    """Gaia DR3 orbits vs the published RV orbits (El-Badry et al. 2023a,b).
    BH1 ('Orbital'): K* = 66.7 +/- 0.6 km/s, omega ~ 14 deg (RV only); omega known only mod 180 from astrometry.
    BH2 ('AstroSpectroSB1'): K* = 25.23 +/- 0.04 km/s, omega = 130.9 +/- 0.4 deg (joint fit)."""
    from gaiadc.known_systems import KNOWN
    d = _derived()
    b1 = d.loc[KNOWN["Gaia BH1"]["source_id"]]; b2 = d.loc[KNOWN["Gaia BH2"]["source_id"]]
    _, _, _, K1 = rv.predict(b1, np.array([0.0]), 2000)
    _, _, _, K2 = rv.predict(b2, np.array([0.0]), 2000)
    # DR3 a0 for BH1 is 3.00 +/- 0.22 mas vs 2.67 in the joint fit, so a ~15-25% high K is expected
    assert 0.9 * 66.7 < K1 < 1.35 * 66.7, K1
    assert 0.85 * 25.23 < K2 < 1.15 * 25.23, K2
    om1 = np.degrees(rv.ti_to_campbell(b1.a_thiele_innes, b1.b_thiele_innes, b1.f_thiele_innes, b1.g_thiele_innes)[2])
    assert min(abs(np.angle(np.exp(1j * np.radians(om1 - x)), deg=True)) for x in (14.0, 194.0)) < 30, om1
    om2 = np.degrees(np.arctan2(b2.c_thiele_innes, b2.h_thiele_innes)) % 360
    assert abs(om2 - 130.9) < 10, om2
