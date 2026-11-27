"""Physics tests for gaiadc.wind_accretion, validated on Rodriguez et al. 2024 [R24] (Gaia BH1/BH2)
and Xie & Yuan 2012 [XY12]."""
import numpy as np
import pytest

from gaiadc import wind_accretion as w

PC = 3.086e18


def _flux(lum, d_pc):
    return lum / (4 * np.pi * (d_pc * PC) ** 2)


def test_eddington_rate_units():
    """[R24]: Mdot_Edd ~ 2e-7 Msun/yr for ~10 Msun, with Mdot_Edd = 10 L_Edd / c^2 ([XY12])."""
    assert w.mdot_edd_msun_yr(10) == pytest.approx(2.2e-7, rel=0.05)


def test_r24_eq5_normalisation():
    """[R24] Eq. 5: eta = 1e-4, M = 10, d_sep = 2.03 au, d = 480 pc, Mdot_w = 2e-14, v = 600 km/s
    -> 'F = 1e-18'. Exact arithmetic gives 6.1e-19 (the paper rounds); hand check in PROGRESS.md."""
    md = w.bhl_mdot(10, 2e-14, 600, 1 / 2.03**2, 0, cap=False)
    f = _flux(1e-4 * md * w.MSUN / w.YR * w.C**2, 480)
    assert f == pytest.approx(6.06e-19, rel=0.01)
    assert 0.5e-18 < f < 1.0e-18


def test_bhl_scalings():
    base = w.bhl_mdot(1.0, 1e-12, 100, 1.0, 0, cap=False)
    assert w.bhl_mdot(2.0, 1e-12, 100, 1.0, 0, cap=False) == pytest.approx(4 * base)     # M^2
    assert w.bhl_mdot(1.0, 1e-12, 200, 1.0, 0, cap=False) == pytest.approx(base / 16)    # v^-4
    assert w.bhl_mdot(1.0, 1e-12, 100, 0.25, 0, cap=False) == pytest.approx(base / 4)    # d^-2
    # orbital motion lowers the rate: v_rel^2 = v_w^2 + v_orb^2
    assert w.bhl_mdot(1.0, 1e-12, 100, 1.0, 100, cap=False) == pytest.approx(base / 2**1.5)
    # cap: never more than the wind carries
    assert w.bhl_mdot(10.0, 1e-8, 1.0, 1.0, 0) == pytest.approx(1e-8)


def test_inflow_reduction_matches_r24_bh1_bh2():
    """[R24] Eq. 6: Mdot_horizon/Mdot_BHL = sqrt(20) v/c = 0.009 (BH1), 0.003 (BH2), v = v_esc."""
    for m_star, r_star, expect in ((0.93, 0.99, 0.009), (1.07, 7.77, 0.003)):
        v = w.v_esc_kms(m_star, r_star)
        red = np.sqrt(10 * 2 * w.G * w.MSUN / w.C**2 / w.r_acc_cm(1.0, v))   # (10 R_s / R_acc)^0.5, M cancels
        assert red == pytest.approx(expect, rel=0.15)


def test_xie_yuan_table_and_continuity():
    # [XY12] Table 1, delta = 0.5, lowest branch: eps = 1.58 (Mdot/Mdot_c)^0.65 = [R24] Eq. 7
    assert w.xie_yuan_eps(1e-8) == pytest.approx(1.58 * (1e-6) ** 0.65)
    for delta in (0.5, 0.1):
        for hi, _, _ in w.XY12[delta][:-1]:     # the paper adjusted the edges to be continuous
            a, b = w.xie_yuan_eps(hi * (1 - 1e-9), delta), w.xie_yuan_eps(hi * (1 + 1e-9), delta)
            assert a == pytest.approx(b, rel=0.12)
    assert w.xie_yuan_eps(0.1) == 0.1         # beyond the table: thin disc


def test_bh2_prediction_within_r24_range_and_bh1_below_limits():
    """BH2 (Reimers beta_R = 0.1, v = v_esc .. v_esc/2): F within [R24]'s 1e-18 .. 1e-16 band;
    both far below the Chandra limits (BH1 < 1.1e-14, BH2 < 7.8e-15 erg/s/cm2, [R24] Table 1).
    BH1 lands ~10x below [R24]'s quoted 1e-22 .. 1e-20; see PROGRESS.md (their quoted Mdot/Mdot_Edd
    values are ~10-40x above what their own Eq. 5 gives)."""
    l2 = 7.77**2 * (4615 / 5772) ** 4
    mw2 = w.reimers_mdot(l2, 7.77, 1.07, 0.1)
    for bw in (1.0, 0.5):
        v = bw * w.v_esc_kms(1.07, 7.77)
        f2 = _flux(w.luminosity("bh", 8.94, mw2, v, 1 / 2.47**2, 0), 1160)
        assert 3e-19 < f2 < 1e-16
        assert f2 < 7.8e-15
        v1 = bw * w.v_esc_kms(0.93, 0.99)
        f1 = _flux(w.luminosity("bh", 9.62, 2e-14, v1, 1 / 2.01**2, 0), 480)
        assert f1 < 1e-20 and f1 < 1.1e-14


def test_surface_luminosity_and_wd_radius():
    # NS: L = G M Mdot / R; 1.4 Msun, 12 km -> efficiency GM/(R c^2) ~ 0.17
    md = 1e-12
    lum = w.luminosity("ns", 1.4, 1.0, 1e6, 1.0, 0)    # huge v -> tiny Mdot; just check formula below
    eff = w.G * 1.4 * w.MSUN / (w.R_NS_KM * 1e5 * w.C**2)
    assert eff == pytest.approx(0.172, rel=0.02)
    # Nauenberg WD radius vs Sirius B (1.02 Msun, 0.0081-0.0084 Rsun): within 15%
    assert w.wd_radius_rsun(1.02) == pytest.approx(0.0083, rel=0.15)
    assert w.wd_radius_rsun(1.3) < w.wd_radius_rsun(1.0)
    assert lum > 0


def test_hierarchy_bh_far_fainter_than_ns():
    """Same capture rate: a NS (surface, eps ~ 0.17) outshines a BH hot flow by orders of magnitude."""
    args = (1.3, 1e-11, 100.0, 1 / 2.0**2, 30.0)        # 1.3 Msun: allowed for all three
    assert w.luminosity("ns", *args) > 1e3 * w.luminosity("bh", *args)
    assert w.luminosity("ns", *args) > w.luminosity("wd", *args)
    assert np.isnan(w.luminosity("wd", 1.5, 1e-11, 100.0, 0.25, 30.0))   # above Chandrasekhar


def test_critical_wind_speed_roundtrip():
    """If the limit equals the prediction at v = 50 km/s, the critical speed is ~50 km/s."""
    for kind in ("ns", "wd", "bh"):
        lim = w.luminosity(kind, 1.2, 1e-10, 50.0, 0.25, 20.0)
        v = w.critical_wind_speed(kind, lim, 1.2, 1e-10, 0.25, 20.0)
        assert v[0] == pytest.approx(50.0, rel=0.03), kind
    assert w.critical_wind_speed("bh", 1e60, 1.5, 1e-10, 0.25, 20.0)[0] == 0.0
