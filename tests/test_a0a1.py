"""Tests for the AstroSpectroSB1 a0-vs-a1 consistency check (gaiadc.a0a1)."""
import numpy as np
import pandas as pd
import pytest

from gaiadc import a0a1 as q
from gaiadc.known_systems import KNOWN
from gaiadc.paths import DATA_DIR
from gaiadc.physics import campbell_to_thiele_innes

CORR = DATA_DIR / "raw" / "nss_corr_vec_asb1_plus_orbital_sample.parquet"
NSS = DATA_DIR / "raw" / "nss_orbital_dr3.parquet"
needs_data = pytest.mark.skipif(not (CORR.exists() and NSS.exists()), reason="corr_vec not downloaded")


def test_corr_matrix_column_major_upper_triangle():
    # rho01, rho02, rho12, rho03, rho13, rho23
    m = q.corr_matrix([0.1, 0.2, 0.3, 0.4, 0.5, 0.6], 4)
    assert m[0, 1] == 0.1 and m[0, 2] == 0.2 and m[1, 2] == 0.3
    assert m[0, 3] == 0.4 and m[1, 3] == 0.5 and m[2, 3] == 0.6
    assert np.allclose(m, m.T) and np.allclose(np.diag(m), 1)


def test_dark_companion_gives_ratio_one_and_units():
    """Synthetic AstroSpectroSB1: star orbit a1 = 0.8 AU, parallax 2 mas, any angles.
    Photocentre = star (dark companion) -> a0 = 1.6 mas, C = a1 sin(w) sin(i), H = a1 cos(w) sin(i) in AU."""
    rng = np.random.default_rng(0)
    for _ in range(50):
        inc, w, W = rng.uniform(0.1, 3.0), rng.uniform(0, 2 * np.pi), rng.uniform(0, 2 * np.pi)
        a1_au, plx = 0.8, 2.0
        A, B, F, G = campbell_to_thiele_innes(a1_au * plx, inc, w, W)
        C, H = a1_au * np.sin(w) * np.sin(inc), a1_au * np.cos(w) * np.sin(inc)
        assert q.ratio(plx, A, B, F, G, C, H) == pytest.approx(1.0, rel=1e-9)


def test_luminous_companion_lowers_ratio():
    """Photocentre a0 = a_rel |q/(1+q) - beta|, star a1 = a_rel q/(1+q): r = |1 - beta (1+q)/q|."""
    qm, beta, a_rel, plx, inc, w, W = 0.8, 0.2, 2.0, 1.5, 1.0, 0.7, 2.0
    a1 = a_rel * qm / (1 + qm)
    a0 = a_rel * abs(qm / (1 + qm) - beta)
    A, B, F, G = campbell_to_thiele_innes(a0 * plx, inc, w, W)
    C, H = a1 * np.sin(w) * np.sin(inc), a1 * np.cos(w) * np.sin(inc)
    assert q.ratio(plx, A, B, F, G, C, H) == pytest.approx(abs(1 - beta * (1 + qm) / qm))
    assert q.ratio(plx, A, B, F, G, C, H) < 1


@needs_data
def test_corr_vec_order_reproduces_published_significance():
    """Orbital: sigma(a0) through corr_vec with our parameter order reproduces significance = a0/sigma(a0)
    to < 0.5% (median ratio 1.0000 on 400 orbits, 27 Nov 2026). A shifted order does not."""
    c = pd.read_parquet(CORR).merge(pd.read_parquet(NSS), on=["source_id", "nss_solution_type"])
    s = c[c.nss_solution_type == "Orbital"].sample(100, random_state=5)
    a0 = q.a0_from_ti(s.a_thiele_innes, s.b_thiele_innes, s.f_thiele_innes, s.g_thiele_innes)
    good = np.array([q.sigma_a0_linear(r) for _, r in s.iterrows()])
    assert np.nanmedian(a0 / good / s.significance) == pytest.approx(1.0, abs=0.005)
    o = q.ORDER["Orbital"]; rest = [x for x in o if x not in "ABFG"]
    bad = np.array([q.sigma_a0_linear(r, list("ABFG") + rest) for _, r in s.iterrows()])
    assert abs(np.nanmedian(a0 / bad / s.significance) - 1) > 0.2


@needs_data
def test_bh2_consistent_with_dark_companion():
    c = pd.read_parquet(CORR).merge(pd.read_parquet(NSS), on=["source_id", "nss_solution_type"])
    row = c[c.source_id == KNOWN["Gaia BH2"]["source_id"]].iloc[0]
    res = q.ratio_mc(row, n=4000)
    assert abs(res["z"]) < 3
    assert 0.7 < res["r"] < 1.3
