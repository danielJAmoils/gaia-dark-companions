"""Test the preregistered scoring on synthetic 'fake DR4' data."""
import numpy as np
import pandas as pd
import pytest

from gaiadc import physics as ph
from gaiadc import score_dr4 as sc


def _fake(n=2000, seed=0):
    rng = np.random.default_rng(seed)
    a0 = rng.uniform(0.5, 5, n); sig = rng.uniform(5, 50, n)
    P = rng.uniform(50, 1000, n); sP = P * 0.01
    A, B, F, G = ph.campbell_to_thiele_innes(a0, rng.uniform(0.1, 3), rng.uniform(0, 6, n), rng.uniform(0, 3, n))
    dr3 = pd.DataFrame(dict(period=P, period_error=sP, a0_mas=a0, significance=sig),
                       index=pd.Index(np.arange(n), name="source_id"))
    real = rng.random(n) < 0.6
    # DR4: real orbits re-measured with smaller errors; spurious ones changed or vanished
    P4 = np.where(real, P + rng.normal(0, sP / 2), P * rng.uniform(0.5, 2, n))
    scale = np.where(real, 1 + rng.normal(0, 0.5 / sig), rng.uniform(0.3, 0.8, n))
    has4 = real | (rng.random(n) < 0.3)
    dr4 = pd.DataFrame(dict(period=P4, period_error=sP / 2, a=A * scale, b=B * scale, f=F * scale,
                            g=G * scale, significance=sig * 1.5), index=dr3.index)[has4]
    matched = pd.Series(True, index=dr3.index)
    return dr3, dr4, matched, real


def test_outcome_recovers_truth():
    dr3, dr4, matched, real = _fake()
    y = sc.orbit_outcome(dr3, dr4, matched)
    assert y.notna().all()
    acc = (y.to_numpy() == real.astype(float)).mean()
    assert acc > 0.97          # 3-sigma rule recovers the injected truth


def test_unmatched_sources_are_excluded_and_no_orbit_handling():
    dr3, dr4, matched, real = _fake()
    matched.iloc[:100] = False
    y = sc.orbit_outcome(dr3, dr4.drop(dr4.index[dr4.index < 100], errors="ignore"), matched)
    assert y.iloc[:100].isna().all()
    y_excl = sc.orbit_outcome(dr3, dr4, pd.Series(True, index=dr3.index), no_orbit_is_zero=False)
    no_orbit = ~dr3.index.isin(dr4.index)
    assert y_excl[no_orbit].isna().all()


def test_auc_and_paired_difference():
    rng = np.random.default_rng(1)
    y = rng.random(3000) < 0.5
    good = y + rng.normal(0, 0.5, 3000); bad = rng.normal(0, 1, 3000)
    auc, ci, n = sc.auc_with_ci(y, good, n_boot=300)
    assert 0.8 < auc < 1 and ci[0] < auc < ci[1] and n == 3000
    d, dci = sc.paired_auc_difference(y, good, bad, n_boot=300)
    assert dci[0] > 0.2
    frac = sc.topn_confirmed_fraction(y, good, ns=(100,))
    assert frac[100] > 0.9


def test_match_dr4_closest_and_magnitude_cut():
    neigh = pd.DataFrame({
        "source_id":      [10, 11, 12, 13, 14],     # DR4 ids
        "dr3_source_id":  [1, 1, 2, 3, 4],
        "angular_distance": [5.0, 0.5, 1.0, 1.0, 0.2],
        "magnitude_difference": [0.0, 0.1, 0.9, 0.0, 0.0],   # 12 fails |dG| < 0.5
    })
    m = sc.match_dr4(neigh)
    assert m.loc[1, "dr4_source_id"] == 11          # closer of two candidates
    assert 2 not in m.index                         # magnitude mismatch -> no match
    assert set(m.index) == {1, 3, 4}


def test_match_dr4_never_reuses_a_dr4_source():
    neigh = pd.DataFrame({"source_id": [10, 10], "dr3_source_id": [1, 2],
                          "angular_distance": [0.3, 0.1], "magnitude_difference": [0.0, 0.0]})
    m = sc.match_dr4(neigh)
    assert list(m.index) == [2]                     # merged DR3 pair: closest keeps the DR4 source


def test_prepare_dr4_orbits_keeps_astrometric_and_best():
    raw = pd.DataFrame({
        "source_id": [11, 11, 13, 14], "solution_type": ["Orbital", "Orbital", "SB1", "AstroSpectroSB1"],
        "period": [100, 101, 50, 300], "period_error": [1, 1, 1, 3],
        "semi_major_axis": [1.0, 1.1, np.nan, 2.0], "semi_major_axis_error": [0.1, 0.1, np.nan, 0.2],
        "a_thiele_innes": [1, 1, np.nan, 2], "b_thiele_innes": [0, 0, np.nan, 0],
        "f_thiele_innes": [0, 0, np.nan, 0], "g_thiele_innes": [1, 1, np.nan, 2],
        "significance": [10, 20, 5, 10], "gof": [0, 0, 0, 0], "parallax": [1, 1, 1, 1]})
    match = pd.DataFrame({"dr4_source_id": [11, 13, 14]}, index=pd.Index([1, 3, 4], name="dr3_source_id"))
    o = sc.prepare_dr4_orbits(raw, match)
    assert set(o.index) == {1, 4}                   # SB1 (no Thiele-Innes) is not an astrometric orbit
    assert o.loc[1, "period"] == 101                # higher-significance duplicate kept


def test_outcome_uses_published_a0_error():
    dr3 = pd.DataFrame({"period": [100.0], "period_error": [1.0], "a0_mas": [1.0], "significance": [10.0]},
                       index=pd.Index([1], name="source_id"))
    dr4 = pd.DataFrame({"period": [100.5], "period_error": [0.5], "a0": [1.25], "a0_error": [0.05],
                        "a": [1.0], "b": [0.0], "f": [0.0], "g": [1.0], "significance": [1000.0]},
                       index=pd.Index([1], name="source_id"))
    # sigma3 = a0/sig = 0.1, sigma4 = published 0.05 -> z = 0.25 / 0.112 = 2.2 < 3 -> confirmed.
    y = sc.orbit_outcome(dr3, dr4, pd.Series(True, index=dr3.index))
    assert y.iloc[0] == 1.0
    dr4.loc[1, "a0"] = 1.5                          # z = 0.5 / 0.112 = 4.5 -> not confirmed
    assert sc.orbit_outcome(dr3, dr4, pd.Series(True, index=dr3.index)).iloc[0] == 0.0


def test_metrics_return_nan_for_single_class():
    y = np.ones(10)
    assert np.isnan(sc.auc_with_ci(y, np.arange(10), n_boot=10)[0])
    assert np.isnan(sc.paired_auc_difference(y, np.arange(10), np.arange(10)[::-1], n_boot=10)[0])
