"""Units and physics checks for the eRASS:3 triage (L_bol, L_X, the match rule)."""
import numpy as np
import pandas as pd
import pytest

from gaiadc import primary_mass as pm
from gaiadc import triage_erass3 as t3

pytestmark = pytest.mark.skipif(not pm.MAMAJEK_FILE.exists(), reason="Mamajek table not downloaded")


def test_lbol_reproduces_mamajek_logl_at_10pc():
    """At d = 10 pc (parallax 100 mas) G = M_G. Our M_G + BC_G route must give the table's own logL
    over the validity range Bp-Rp <= 4 (B9V to ~M4V), and nothing beyond it."""
    tab = t3.bc_g_table()
    ok = tab.m_g.notna() & tab.logl.notna()
    L = t3.lbol_erg_s(tab.m_g[ok], 100.0, 0.0, tab.bp_rp[ok], table=tab)
    resid = np.log10(L / t3.L_SUN_ERG_S) - tab.logl[ok]
    # 0.052 dex worst case: the table's own BCv, G-V and logL are not perfectly consistent; this is
    # below the ~0.1 dex conversion uncertainty of the eROSITA fluxes, so it is acceptable here.
    assert np.nanmax(np.abs(resid)) < 0.06
    assert len(resid) > 50
    assert np.isnan(t3.lbol_erg_s(14.5, 100.0, 0.0, 4.5, table=tab))


def test_lbol_sun_like_star():
    """A G2V dwarf (Bp-Rp ~ 0.82, M_G ~ 4.67) is ~1 L_sun; moving it to 100 pc changes nothing."""
    tab = t3.bc_g_table()
    g2 = tab.iloc[(tab.bp_rp - 0.82).abs().argmin()]
    L10 = t3.lbol_erg_s(g2.m_g, 100.0, 0.0, g2.bp_rp, table=tab)
    L100 = t3.lbol_erg_s(g2.m_g + 5.0, 10.0, 0.0, g2.bp_rp, table=tab)
    assert 0.8 < L10 / t3.L_SUN_ERG_S < 1.25
    np.testing.assert_allclose(L100, L10, rtol=1e-10)
    # extinction: A_G = 1 mag makes the intrinsic star 10^0.4 brighter
    LA = t3.lbol_erg_s(g2.m_g + 1.0, 100.0, 1.0, g2.bp_rp, table=tab)
    np.testing.assert_allclose(LA, L10, rtol=1e-10)


def test_lx_hand_computed():
    """F = 1e-13 erg/s/cm^2 at 1 kpc: L = 4 pi (3.0857e21 cm)^2 F = 1.1965e31 erg/s."""
    np.testing.assert_allclose(t3.lx_erg_s(1e-13, 1.0), 1.1965e31, rtol=1e-3)
    assert np.isnan(t3.lx_erg_s(1e-13, -0.5))


def test_match_rule():
    ra, dec = 100.0, -30.0
    cosd = np.cos(np.radians(dec))
    rows = [{"ra": ra + 5 / 3600 / cosd, "dec": dec, "pos_err": 2.0},      # 5" off, limit 3*sqrt(5) = 6.7"
            {"ra": ra, "dec": dec + 3 / 3600, "pos_err": 0.5}]              # 3" off, limit 3*sqrt(1.25) = 3.35"
    m = t3.match(rows, ra, dec)
    assert m is not None and abs(m.sep - 3.0) < 1e-6
    assert t3.match([{"ra": ra, "dec": dec + 10 / 3600, "pos_err": 2.0}], ra, dec) is None   # 10" > 6.7"
    assert t3.match([], ra, dec) is None


def test_phase2_lr_test_calibration_and_power():
    """Synthetic data in which detection is confounded with brightness (as in the real sample).
    Under no effect the one-sided test must reject at ~5% (raw rates mislead through the confound);
    with a strong effect (beta = -1.5) it must find beta < 0 nearly always and recover beta."""
    from gaiadc.phase2_xray_test import lr_test
    def sim(seed, eff, n=1000):
        rng = np.random.default_rng(seed)
        g = rng.uniform(8, 16, n); log_plx = rng.normal(0, 0.3, n); log_sig = rng.normal(1.3, 0.3, n)
        det = rng.random(n) < 1 / (1 + np.exp(g - 9.5))
        p = 1 / (1 + np.exp(-(2.0 * (log_sig - 1.3) - 0.3 * (g - 12) + eff * det)))
        return pd.DataFrame(dict(detected=det, log_sig=log_sig, g=g, log_plx=log_plx,
                                 Y=(rng.random(n) < p).astype(float)))
    null = [lr_test(sim(s, 0.0)) for s in range(60)]
    assert np.mean([r["supported"] for r in null]) < 0.15
    assert np.mean([r["frac_confirmed_detected"] > r["frac_confirmed_not_detected"] for r in null]) > 0.9
    alt = [lr_test(sim(s, -1.5)) for s in range(20)]
    assert np.mean([r["supported"] for r in alt]) > 0.9
    assert abs(np.median([r["beta_detected"] for r in alt]) + 1.5) < 0.3
