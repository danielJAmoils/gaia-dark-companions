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
