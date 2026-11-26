"""Milestone 6: baseline orbit-reliability model and honest cross-validation.

Design (decided with the user, 2026-11-25):
  * The reliability model sees NO companion-mass information (f_M, M2, AMRF,
    M1, a0). All labels lie in the extreme-M2 tail, where higher M2 means
    more likely spurious, partly from how the labelled sample was selected.
    A model given mass would learn to push real black holes down.
  * Mass enters only through (a) an explicit physics veto, f_M > 50 Msun is
    implausible (M2 >= f_M for any dark companion; the most massive known
    Galactic stellar BH is Gaia BH3 at 32.70 +/- 0.82 Msun, Panuzzo+2024),
    and (b) mass bins for stratified reporting and the final ranking.

Benchmarks compared under identical CV folds:
  * significance alone (DR3's own a0 / sigma_a0)
  * Simon+2026 cut: significance >= 10 AND goodness_of_fit <= 4. This cut was
    tuned on largely the same sources, so it is optimistic in CV.
  * gradient-boosted trees on quality/photometry/RV features.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score, brier_score_loss
from sklearn.model_selection import RepeatedStratifiedKFold

from gaiadc.features import FEATURES

F_M_IMPLAUSIBLE = 50.0          # Msun; physics veto
MASS_BINS = [0, 1.4, 2.0, 3.0, np.inf]
MASS_BIN_NAMES = ["<1.4", "1.4-2", "2-3", ">=3"]
MASS_FEATURES = {"log_f_m", "log_m2_dark", "amrf", "m1_ms", "log_a0_mas"}
RELIABILITY_FEATURES = [f for f in FEATURES if f not in MASS_FEATURES]

GBT_PARAMS = dict(max_depth=2, max_iter=150, learning_rate=0.05, min_samples_leaf=5,
                  l2_regularization=1.0, random_state=0)


def implausible(f_m) -> np.ndarray:
    return np.asarray(f_m) > F_M_IMPLAUSIBLE


def simon_cut(X: pd.DataFrame) -> np.ndarray:
    return ((X["significance"] >= 10) & (X["goodness_of_fit"] <= 4)).astype(float).to_numpy()


def make_gbt() -> HistGradientBoostingClassifier:
    return HistGradientBoostingClassifier(**GBT_PARAMS)


def cross_validate(X: pd.DataFrame, y: np.ndarray, n_splits=5, n_repeats=50, seed=0):
    """Repeated stratified K-fold. Returns per-fold AUCs for each method plus
    out-of-fold GBT probabilities averaged over repeats."""
    rskf = RepeatedStratifiedKFold(n_splits=n_splits, n_repeats=n_repeats, random_state=seed)
    res = {"GBT (quality only)": [], "significance alone": [], "Simon+2026 cut": []}
    briers = []
    oof_sum = np.zeros(len(y)); oof_n = np.zeros(len(y))
    for tr, te in rskf.split(X, y):
        if len(set(y[te])) < 2:
            continue
        m = make_gbt().fit(X.iloc[tr][RELIABILITY_FEATURES], y[tr])
        p = m.predict_proba(X.iloc[te][RELIABILITY_FEATURES])[:, 1]
        oof_sum[te] += p; oof_n[te] += 1
        res["GBT (quality only)"].append(roc_auc_score(y[te], p))
        briers.append(brier_score_loss(y[te], p))
        res["significance alone"].append(roc_auc_score(y[te], X.iloc[te]["significance"]))
        res["Simon+2026 cut"].append(roc_auc_score(y[te], simon_cut(X.iloc[te])))
    return res, np.array(briers), oof_sum / np.maximum(oof_n, 1)


def bootstrap_auc_ci(y, s, n=2000, seed=0):
    rng = np.random.default_rng(seed); out = []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        if len(set(y[i])) == 2:
            out.append(roc_auc_score(y[i], s[i]))
    return np.percentile(out, [2.5, 50, 97.5])
