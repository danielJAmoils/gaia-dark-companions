"""Milestone 7: write predictions/dr3_frozen.csv (one row per DR3 orbit).

Run: python -m gaiadc.freeze
Once committed before 2 Dec 2026, the output file must NEVER be modified.

Frozen columns
--------------
DR3 inputs that DR4 scoring needs: source_id, nss_solution_type, period,
  period_error, a0_mas, significance, goodness_of_fit, f_m, m1_ms, m2_dark,
  mass_bin.
veto_implausible : f_M > 50 Msun (physics veto).
score_primary    : quality-only GBT (v1 feature set, no mass) trained on
                   labels_v2 (El-Badry/Simon tail + SBX spectroscopic orbits).
                   PRIMARY, per the pre-specified rule (labels_v2 >= 200).
                   For labelled sources this is the out-of-fold score.
score_gbt_tail   : the same model trained on labels_v1 only (the former primary).
score_gbt_v2feat : GBT with the v2 failure-mode features, trained on labels_v2.
score_significance, score_simon_cut : benchmarks.
hyp_*            : failure-mode features frozen as stated hypotheses (see
                   PREREGISTRATION.md for the predicted direction of each).
expl_*           : exploratory columns (DR2-DR3 check, variability, ECL).
candidate_score  : score_primary for non-vetoed sources with m2_dark >= 1.4,
                   else empty; candidate_rank = descending rank of it;
                   candidate_rank_in_bin = the same rank within each mass bin.
subset           : 'labelled', 'unresolved' (named in the preregistration),
                   or ''.
in_primary_analysis : False for labelled sources (the model was trained on
                   them).
"""
from __future__ import annotations

import hashlib

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold

from gaiadc import model as M
from gaiadc.paths import INTERIM_DIR, PREDICTIONS_DIR, REPO_ROOT

FROZEN_FILE = PREDICTIONS_DIR / "dr3_frozen.csv"
V2_ONLY = ["log_crowd_p", "dist_1yr_dex", "gof_resid", "log_aen_over_a0", "plx_consistency"]
HYPOTHESIS_FEATURES = ["log_aen_over_a0", "gof_resid", "log_crowd_p", "plx_consistency",
                       "dist_1yr_dex", "log_rv_ratio", "ipd_align"]
EXPLORATORY_FEATURES = ["dr2_dchi2", "is_variable", "is_ecl"]   # frozen, not in the Holm set

# Unresolved candidates named in the preregistration (not labelled; see PROGRESS.md):
#  - El-Badry+2026 Table 7 sources excluded from labels (orbit_ok NaN in labels_v1.csv)
#  - El-Badry+2024 NS Table 3 sources NOT in Table 7 with status "fainter than G = 15"
#    or "RV follow-up not yet completed"
ELBADRY2024_UNRESOLVED = [
    1525829295599805184, 1947292821452944896, 2196619383835483648, 2885872059004028800,
    4271998639836225920, 4578398926673187328, 4638295715945158144, 4744087975990080896,
    5590962927271507712, 5681911574178198400, 5693240254808387584, 5847919241396757888,
]


LOGISTIC_FEATURES = ["log_sig", "gof_resid", "log_aen_over_a0"]


def make_logistic():
    """Post-hoc 3-feature physics model (chosen AFTER labels_v2 CV; disclosed)."""
    from sklearn.impute import SimpleImputer
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    return make_pipeline(SimpleImputer(), StandardScaler(), LogisticRegression(C=1.0, max_iter=1000))


def _oof_scores(L: pd.DataFrame, y: np.ndarray, feats, n_repeats: int = 20,
                factory=None) -> np.ndarray:
    factory = factory or M.make_gbt
    s = np.zeros(len(y)); n = np.zeros(len(y))
    for r in range(n_repeats):
        for tr, te in StratifiedKFold(5, shuffle=True, random_state=r).split(L, y):
            m = factory().fit(L.iloc[tr][feats], y[tr])
            s[te] += m.predict_proba(L.iloc[te][feats])[:, 1]; n[te] += 1
    return s / n


def _train_set(labels: pd.DataFrame, X: pd.DataFrame):
    L = labels.dropna(subset=["orbit_ok"]).merge(X, on="source_id")
    L = L[~M.implausible(L.f_m)].reset_index(drop=True)
    return L, L.orbit_ok.to_numpy().astype(int)


CANDIDATE_SOURCES = {"primary": "score_primary", "tail": "score_gbt_tail"}


def build_frozen(d: pd.DataFrame, F: pd.DataFrame, labels_v2: pd.DataFrame,
                 labels_v1: pd.DataFrame, candidate_source: str = "primary",
                 with_logistic: bool = True) -> pd.DataFrame:
    """d: derived table; F: features (incl. extras); same row order.
    candidate_source: which frozen score ranks the dark-companion candidates
    ('primary' = rule-consistent; 'tail' = domain-matched two-stage, chosen
    post hoc and disclosed). with_logistic: add score_logistic_posthoc."""
    X = F.copy(); X["source_id"] = d.source_id.values; X["f_m"] = d.f_m.values
    X["log_sig"] = np.log10(d.significance.values)
    veto = M.implausible(d.f_m.values)
    v1 = [f for f in M.RELIABILITY_FEATURES if f not in V2_ONLY]
    v2 = M.RELIABILITY_FEATURES
    sets = {"v2": _train_set(labels_v2, X), "v1": _train_set(labels_v1, X)}

    out = pd.DataFrame({"source_id": d.source_id.values})
    for c in ["nss_solution_type", "period", "period_error", "a0_mas", "significance",
              "goodness_of_fit", "f_m", "m1_ms", "m2_dark",
              "phot_g_mean_mag", "a_g_used"]:   # DR3 photometry + extinction: needed for the DR4 M2 (Y2)
        out[c] = d[c].values
    out["mass_bin"] = pd.cut(d.m2_dark, M.MASS_BINS, labels=M.MASS_BIN_NAMES).astype(str).values
    out["veto_implausible"] = veto
    specs = [("score_primary", v1, "v2", M.make_gbt), ("score_gbt_tail", v1, "v1", M.make_gbt),
             ("score_gbt_v2feat", v2, "v2", M.make_gbt)]
    if with_logistic:
        specs.append(("score_logistic_posthoc", LOGISTIC_FEATURES, "v2", make_logistic))
    for name, feats, lab_key, factory in specs:
        L, y = sets[lab_key]
        model = factory().fit(L[feats], y)
        s = model.predict_proba(X[feats])[:, 1]
        oof = pd.Series(_oof_scores(L, y, feats, factory=factory), index=L.source_id)
        is_lab = out.source_id.isin(oof.index)
        s[is_lab.values] = oof.reindex(out.source_id[is_lab]).values
        s[veto] = 0.0
        out[name] = s
    out["score_significance"] = d.significance.values
    out["score_simon_cut"] = M.simon_cut(d).astype(int)
    for h in HYPOTHESIS_FEATURES:
        out[f"hyp_{h}"] = X[h].values if h in X else np.nan
    for h in EXPLORATORY_FEATURES:
        out[f"expl_{h}"] = X[h].values if h in X else np.nan
    out["candidate_source"] = CANDIDATE_SOURCES[candidate_source]
    cand = out[CANDIDATE_SOURCES[candidate_source]].where((out.m2_dark >= 1.4) & ~out.veto_implausible)
    out["candidate_score"] = cand
    out["candidate_rank"] = cand.rank(ascending=False, method="first")
    out["candidate_rank_in_bin"] = cand.groupby(out.mass_bin).rank(ascending=False, method="first")
    lab_ids = set(labels_v2.source_id[labels_v2.orbit_ok.notna() | labels_v2.dark_ok.notna()])
    unres = set(labels_v1.source_id[labels_v1.orbit_ok.isna()]) | set(ELBADRY2024_UNRESOLVED)
    out["subset"] = np.where(out.source_id.isin(unres), "unresolved",
                             np.where(out.source_id.isin(lab_ids), "labelled", ""))
    out["in_primary_analysis"] = ~out.source_id.isin(set(labels_v2.source_id) | set(labels_v1.source_id))
    return out


def validate_frozen(out: pd.DataFrame) -> None:
    """Sanity checks that must pass before anything is written."""
    from gaiadc.known_systems import KNOWN
    assert len(out) == 168_065 and out.source_id.is_unique
    for c in ("score_primary", "score_gbt_tail", "score_gbt_v2feat", "score_significance", "score_simon_cut"):
        assert out[c].notna().all(), f"NaN in {c}"
    assert out.score_primary.between(0, 1).all()
    assert out.veto_implausible.sum() == 2
    assert (out.subset == "unresolved").sum() == 24
    for name, v in KNOWN.items():
        r = out[out.source_id == v["source_id"]].iloc[0]
        assert r.score_primary > 0.5, f"{name} scored {r.score_primary}"
        print(f"  {name}: score_primary {r.score_primary:.2f}, candidate_rank_in_bin {r.candidate_rank_in_bin:.0f}")


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser(description="Write the frozen predictions (ONCE).")
    ap.add_argument("--candidate-source", choices=sorted(CANDIDATE_SOURCES), required=True,
                    help="score used for candidate_score/rank (see PREREGISTRATION.md)")
    ap.add_argument("--no-logistic", action="store_true", help="omit score_logistic_posthoc")
    args = ap.parse_args()
    if FROZEN_FILE.exists():
        raise SystemExit(f"{FROZEN_FILE} exists. It is FROZEN and must never be overwritten.")
    d = pd.read_parquet(INTERIM_DIR / "derived.parquet")
    F = pd.read_parquet(INTERIM_DIR / "features_full.parquet")
    labels_v1 = pd.read_csv(REPO_ROOT / "labels" / "labels_v1.csv")
    labels_v2 = pd.read_csv(REPO_ROOT / "labels" / "labels_v2.csv")
    assert (F.source_id.values == d.source_id.values).all()
    out = build_frozen(d, F.drop(columns="source_id"), labels_v2, labels_v1,
                       candidate_source=args.candidate_source, with_logistic=not args.no_logistic)
    validate_frozen(out)
    out.to_csv(FROZEN_FILE, index=False, float_format="%.6g")
    print(f"wrote {FROZEN_FILE}: {len(out)} rows; candidate_source={args.candidate_source}; "
          f"logistic={'no' if args.no_logistic else 'yes'}; sha256 {sha256(FROZEN_FILE)}")


if __name__ == "__main__":
    main()
