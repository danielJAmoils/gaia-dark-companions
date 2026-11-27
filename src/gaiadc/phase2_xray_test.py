"""Pre-DR4 exploratory X-ray test (phase2/XRAY_HYPOTHESIS_PRE_DR4.md). Written 26 Nov 2026, before DR4.

Logistic regression  Y ~ detected + log10(significance) + G + log10(parallax)
on the in_primary_analysis frozen candidates inside the eROSITA-DE footprint. One-sided
likelihood-ratio test of beta_detected < 0. Y comes from the preregistered outcome code (score_dr4).

Run after `dr4_runner fetch`:  python -m gaiadc.phase2_xray_test
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import chi2

from gaiadc.paths import INTERIM_DIR, REPO_ROOT

FLAGS = REPO_ROOT / "phase2" / "erass3_flags_pre_dr4.csv"


def _loglik(X: np.ndarray, y: np.ndarray):
    """Unpenalised maximum-likelihood logistic fit (scikit-learn). Returns (log-likelihood, [b0, b1, ...]).
    Covariates are standardised for the optimiser; coefficients are returned on the original scale."""
    from sklearn.linear_model import LogisticRegression
    mu, sd = X.mean(0), X.std(0)
    sd[sd == 0] = 1.0
    m = LogisticRegression(C=np.inf, max_iter=10000, tol=1e-10).fit((X - mu) / sd, y)
    p = np.clip(m.predict_proba((X - mu) / sd)[:, 1], 1e-15, 1 - 1e-15)
    ll = float(np.sum(y * np.log(p) + (1 - y) * np.log(1 - p)))
    beta = m.coef_[0] / sd
    return ll, np.concatenate([[m.intercept_[0] - np.sum(beta * mu)], beta]), m


def lr_test(df: pd.DataFrame, outcome: str = "Y") -> dict:
    """df: one row per source with columns detected, log_sig, g, log_plx and the outcome (0/1, NaN dropped)."""
    d = df.dropna(subset=[outcome, "log_sig", "g", "log_plx"])
    y = d[outcome].to_numpy(float)
    cov = d[["log_sig", "g", "log_plx"]].to_numpy(float)
    full = np.column_stack([d.detected.to_numpy(float), cov])
    ll1, p1, m1 = _loglik(full, y)
    ll0, _, _ = _loglik(cov, y)
    beta = float(p1[1])
    stat = 2 * (ll1 - ll0)
    p_two = float(chi2.sf(stat, 1))
    p_one = p_two / 2 if beta < 0 else 1 - p_two / 2
    return {"outcome": outcome, "n": int(len(d)), "n_detected": int(d.detected.sum()),
            "beta_detected": beta, "lr_stat": float(stat), "p_one_sided": float(p_one),
            "supported": bool(beta < 0 and p_one < 0.05),
            "frac_confirmed_detected": float(d.loc[d.detected, outcome].mean()) if d.detected.any() else np.nan,
            "frac_confirmed_not_detected": float(d.loc[~d.detected, outcome].mean())}


def table(frozen: pd.DataFrame, y: pd.Series, y2: pd.Series | None = None) -> pd.DataFrame:
    f = pd.read_csv(FLAGS)
    f = f[f.covered & (f.in_primary_analysis == True)]
    d = pd.read_parquet(INTERIM_DIR / "derived.parquet", columns=["source_id", "phot_g_mean_mag", "parallax"])
    fz = frozen.set_index("source_id")
    t = f.merge(d, on="source_id")
    t["log_sig"] = np.log10(t.source_id.map(fz.score_significance))
    t["g"] = t.phot_g_mean_mag
    t["log_plx"] = np.log10(t.parallax.where(t.parallax > 0))
    t["detected"] = t.detected.astype(bool)
    t["Y"] = t.source_id.map(y)
    if y2 is not None:
        t["Y2"] = t.source_id.map(y2)
    return t


def main() -> None:
    import json
    from gaiadc import score_dr4 as sc
    from gaiadc.dr4_runner import DR4_DIR, FROZEN_FILE
    frozen = pd.read_csv(FROZEN_FILE)
    neigh = pd.read_parquet(DR4_DIR / "neighbourhood.parquet")
    orbits = pd.read_parquet(DR4_DIR / "orbits.parquet")
    fz = frozen.set_index("source_id")
    match = sc.match_dr4(neigh)
    dr4 = sc.prepare_dr4_orbits(orbits, match)
    matched = pd.Series(fz.index.isin(match.index), index=fz.index)
    y = sc.orbit_outcome(fz[["period", "period_error", "a0_mas", "significance"]], dr4, matched)
    cand = fz.candidate_score.notna()
    y2 = sc.dark_companion_outcome(y[cand], sc.dr4_dark_mass(fz.loc[cand], dr4))
    t = table(frozen, y, y2)
    res = [lr_test(t, "Y"), lr_test(t, "Y2")]
    out = REPO_ROOT / "results" / "phase2_xray_test.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
