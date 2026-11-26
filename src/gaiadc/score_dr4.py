"""Preregistered DR4 scoring (written BEFORE DR4 was released, Nov 2026).

Primary test: DR3 orbit reliability
-----------------------------------
For every DR3 source in predictions/dr3_frozen.csv:
  1. Match to DR4 (`match_dr4`): via the official DR4<->DR3 cross-match table
     if DR4 publishes one; otherwise by identical source_id, verified by
     position and magnitude (the same procedure we used for DR2 -> DR3).
  2. Outcome Y (`orbit_outcome`):
       Y = 1  "confirmed": the DR4 two-body orbital solution has a period
              AND a photocentre semi-major axis a0 consistent with DR3
              within N_SIGMA (= 3) combined sigma:
                |P4 - P3| / sqrt(sP3^2 + sP4^2) < 3  and
                |a0_4 - a0_3| / sqrt(sa3^2 + sa4^2) < 3,
              with sigma_a0 = a0 / significance (significance = a0 / sigma_a0
              as defined for DR3 orbital solutions).
       Y = 0  "not confirmed": DR4 has an orbit that fails either test, OR
              DR4 has no orbital solution for the matched source.
       NaN    excluded: no DR4 counterpart at all.
     Sensitivity analyses: N_SIGMA = 2 and 5; and "no DR4 orbit" excluded
     instead of counted as 0.
  3. Metrics for each frozen score: ROC AUC with a 95% bootstrap CI (2000
     resamples); the AUC difference vs the primary model with a paired
     bootstrap CI; AUC per DR3 mass bin; confirmed fraction in the top-N.

Secondary test: dark companion survives
---------------------------------------
On sources with DR3 m2_dark >= 1.4 Msun: Y2 = 1 if Y = 1 AND the DR4 orbit
implies m2_dark >= 1.4 Msun, using the frozen primary-mass method
(Mamajek main sequence, DR4 orbital parallax). Metrics as above, plus
precision in the top 50 by the frozen candidate rank.

ASSUMPTION (unverifiable before release): DR4 orbital solutions use the DR3
column names. All DR4 column access goes through DR4_COLUMNS, so a schema
change is a one-line edit, and any such edit must be logged in PROGRESS.md.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

N_SIGMA = 3.0
SENSITIVITY_N_SIGMA = (2.0, 5.0)
M2_DARK_MIN = 1.4

DR4_COLUMNS = {  # our name -> DR4 column name (assumed identical to DR3)
    "source_id": "source_id", "period": "period", "period_error": "period_error",
    "a": "a_thiele_innes", "b": "b_thiele_innes", "f": "f_thiele_innes", "g": "g_thiele_innes",
    "significance": "significance", "parallax": "parallax",
}


def a0_and_error(A, B, F, G, significance):
    from gaiadc.physics import semimajor_axis_from_ti
    a0 = semimajor_axis_from_ti(A, B, F, G)
    return a0, a0 / np.asarray(significance, float)


def orbit_outcome(dr3: pd.DataFrame, dr4: pd.DataFrame | None, matched: pd.Series,
                  n_sigma: float = N_SIGMA, no_orbit_is_zero: bool = True) -> pd.Series:
    """dr3: frozen table with period, period_error, a0_mas, significance (index source_id).
    dr4: DR4 orbital solutions, already renamed to our names (index = DR3 source_id).
    matched: bool Series (index = DR3 source_id), True if the source has ANY DR4
    counterpart. Returns Y in {1, 0, NaN} indexed like dr3."""
    y = pd.Series(np.nan, index=dr3.index)
    has_match = matched.reindex(dr3.index).fillna(False).astype(bool)
    has_orbit = dr3.index.isin(dr4.index) if dr4 is not None else np.zeros(len(dr3), bool)
    if no_orbit_is_zero:
        y[has_match & ~has_orbit] = 0.0
    if dr4 is not None and len(dr4):
        j = dr3.join(dr4, rsuffix="_4", how="inner")
        a4, sa4 = a0_and_error(j.a, j.b, j.f, j.g, j.significance_4)
        sa3 = j.a0_mas / j.significance
        zp = (j.period_4 - j.period).abs() / np.hypot(j.period_error, j.period_error_4)
        za = (a4 - j.a0_mas).abs() / np.hypot(sa3, sa4)
        y[j.index] = ((zp < n_sigma) & (za < n_sigma)).astype(float)
    return y


def auc_with_ci(y, score, n_boot: int = 2000, seed: int = 0):
    y = np.asarray(y, float); s = np.asarray(score, float)
    ok = np.isfinite(y) & np.isfinite(s)
    y, s = y[ok], s[ok]
    if len(np.unique(y)) < 2:
        return np.nan, (np.nan, np.nan), int(ok.sum())
    auc = roc_auc_score(y, s)
    rng = np.random.default_rng(seed); boots = []
    for _ in range(n_boot):
        i = rng.integers(0, len(y), len(y))
        if len(np.unique(y[i])) == 2:
            boots.append(roc_auc_score(y[i], s[i]))
    return auc, tuple(np.percentile(boots, [2.5, 97.5])), int(ok.sum())


def paired_auc_difference(y, s_a, s_b, n_boot: int = 2000, seed: int = 0):
    """AUC(s_a) - AUC(s_b) on the same sources, with a paired bootstrap 95% CI."""
    y = np.asarray(y, float); a = np.asarray(s_a, float); b = np.asarray(s_b, float)
    ok = np.isfinite(y) & np.isfinite(a) & np.isfinite(b)
    y, a, b = y[ok], a[ok], b[ok]
    d = roc_auc_score(y, a) - roc_auc_score(y, b)
    rng = np.random.default_rng(seed); boots = []
    for _ in range(n_boot):
        i = rng.integers(0, len(y), len(y))
        if len(np.unique(y[i])) == 2:
            boots.append(roc_auc_score(y[i], a[i]) - roc_auc_score(y[i], b[i]))
    return d, tuple(np.percentile(boots, [2.5, 97.5]))


def topn_confirmed_fraction(y, score, ns=(50, 100, 500, 1000)):
    df = pd.DataFrame({"y": y, "s": score}).dropna().sort_values("s", ascending=False)
    return {n: float(df.y.head(n).mean()) for n in ns if len(df) >= n}
