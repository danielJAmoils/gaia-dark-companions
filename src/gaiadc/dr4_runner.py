"""DR4 release-day runner: fetch DR4 counterparts and orbits for the frozen DR3
sources, then compute every preregistered metric.

Usage (on/after 2 Dec 2026):
    python -m gaiadc.dr4_runner fetch   --tap https://gea.esac.esa.int/tap-server/tap
    python -m gaiadc.dr4_runner score
Rehearsal (before release; DR3 posing as DR4):
    python -m gaiadc.dr4_runner rehearse

Table names `gaiadr4.dr3_neighbourhood` and `gaiadr4.nss_two_body_orbit` follow
the draft DR4 data model (its example ADQL uses `gaiadr4.gaia_source`). They
are module constants so a release-day rename is a one-line, logged change.
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np
import pandas as pd

from gaiadc import score_dr4 as sc
from gaiadc.paths import DATA_DIR, PREDICTIONS_DIR, REPO_ROOT

DR4_DIR = DATA_DIR / "dr4"
NEIGH_TABLE = "gaiadr4.dr3_neighbourhood"
ORBIT_TABLE = "gaiadr4.nss_two_body_orbit"
FROZEN_FILE = PREDICTIONS_DIR / "dr3_frozen.csv"
RESULTS_FILE = REPO_ROOT / "results" / "dr4_scoring.json"

SCORES = ["score_primary", "score_gbt_tail", "score_gbt_v2feat", "score_logistic_posthoc",
          "score_significance", "score_simon_cut"]
# Preregistered hypotheses: column, predicted sign of association with Y (+1: higher -> more confirmed)
HYPOTHESES = {"H2": ("hyp_log_aen_over_a0", +1), "H3": ("hyp_gof_resid", -1),
              "H4": ("hyp_log_crowd_p", -1), "H5": ("hyp_log_rv_ratio", +1),
              "H7": ("hyp_ipd_align", -1), "H8": ("hyp_plx_consistency", 0),
              "H9": ("hyp_dist_1yr_dex", +1)}


# ---------------------------------------------------------------------------
def fetch(tap_url: str, chunk: int = 5000) -> None:
    """Download neighbourhood rows and DR4 orbits for all frozen DR3 sources."""
    import pyvo
    from astropy.table import Table
    from gaiadc.query import _to_dataframe
    DR4_DIR.mkdir(parents=True, exist_ok=True)
    ids = np.sort(pd.read_csv(FROZEN_FILE, usecols=["source_id"]).source_id.to_numpy(np.int64))
    svc = pyvo.dal.TAPService(tap_url)
    parts = []
    for k in range(0, len(ids), chunk):
        up = Table({"dr3_source_id": ids[k:k + chunk]})
        q = (f"SELECT n.source_id, n.dr3_source_id, n.angular_distance, n.magnitude_difference "
             f"FROM TAP_UPLOAD.ids AS u JOIN {NEIGH_TABLE} AS n ON n.dr3_source_id = u.dr3_source_id")
        parts.append(_to_dataframe(svc.run_sync(q, uploads={"ids": up}, maxrec=20 * chunk).to_table()))
        print(f"neighbourhood {min(k + chunk, len(ids))}/{len(ids)}", flush=True)
    neigh = pd.concat(parts, ignore_index=True); neigh.to_parquet(DR4_DIR / "neighbourhood.parquet")
    dr4_ids = np.unique(neigh.source_id.to_numpy(np.int64))
    cols = ", ".join(f"o.{c}" for c in sc.DR4_COLUMNS.values() if c != "source_id")
    parts = []
    for k in range(0, len(dr4_ids), chunk):
        up = Table({"source_id": dr4_ids[k:k + chunk]})
        q = (f"SELECT o.source_id, {cols} FROM TAP_UPLOAD.ids AS u "
             f"JOIN {ORBIT_TABLE} AS o ON o.source_id = u.source_id")
        parts.append(_to_dataframe(svc.run_sync(q, uploads={"ids": up}, maxrec=20 * chunk).to_table()))
        print(f"orbits {min(k + chunk, len(dr4_ids))}/{len(dr4_ids)}", flush=True)
    pd.concat(parts, ignore_index=True).to_parquet(DR4_DIR / "orbits.parquet")


# ---------------------------------------------------------------------------
def holm(pvals: dict) -> dict:
    items = sorted(pvals.items(), key=lambda kv: kv[1]); m = len(items); out = {}; running = 0.0
    for i, (k, p) in enumerate(items):
        running = max(running, min(1.0, (m - i) * p)); out[k] = running
    return out


def _auc_pvalue(y, x, n_perm: int = 2000, seed: int = 0):
    """Two-sided permutation p-value for AUC != 0.5."""
    from sklearn.metrics import roc_auc_score
    ok = np.isfinite(x) & np.isfinite(y); y, x = y[ok], x[ok]
    a = roc_auc_score(y, x); rng = np.random.default_rng(seed)
    null = np.array([roc_auc_score(rng.permutation(y), x) for _ in range(n_perm)])
    return a, (np.sum(np.abs(null - 0.5) >= abs(a - 0.5)) + 1) / (n_perm + 1)


def secondary(fz: pd.DataFrame, dr4: pd.DataFrame, y: pd.Series, prim: pd.Series, n_boot: int = 2000) -> dict:
    """Preregistered secondary test (Sect. 4-5): on in-primary-analysis, non-vetoed sources with DR3
    m2_dark >= 1.4, Y2 = dark companion survives. AUC of candidate_score (headline) and of every
    frozen score (exploratory, Sect. 3b), plus precision in the top 50 by candidate_score."""
    cand = prim & (fz.m2_dark >= sc.M2_DARK_MIN) & ~fz.veto_implausible.astype(bool)
    m2_4 = sc.dr4_dark_mass(fz.loc[cand], dr4) if len(dr4) else pd.Series(np.nan, index=fz.index[cand])
    y2 = sc.dark_companion_outcome(y[cand], m2_4)
    out = {"candidate_source": str(fz.candidate_source.iloc[0]), "n_candidates": int(cand.sum()),
           "n_Y2_1": int((y2 == 1).sum()), "n_Y2_0": int((y2 == 0).sum()),
           "n_excluded": int(y2.isna().sum()), "auc": {}}
    a, ci, n = sc.auc_with_ci(y2, fz.loc[cand, "candidate_score"], n_boot=n_boot)
    out["auc_candidate_score"] = {"auc": a, "ci95": ci, "n": n}
    for s_ in SCORES:
        if s_ in fz:
            a, ci, n = sc.auc_with_ci(y2, fz.loc[cand, s_], n_boot=n_boot)
            out["auc"][s_] = {"auc": a, "ci95": ci, "n": n}
    out["top50_precision_candidate_score"] = sc.topn_confirmed_fraction(y2, fz.loc[cand, "candidate_score"], ns=(50,))
    out["top50_precision_significance"] = sc.topn_confirmed_fraction(y2, fz.loc[cand, "score_significance"], ns=(50,))
    out["by_mass_bin_counts"] = {str(b): {"n": int(len(g)), "n_Y2_1": int((y2[g.index] == 1).sum())}
                                 for b, g in fz[cand].groupby("mass_bin")}
    return out


GIANT_CSV = REPO_ROOT / "phase2" / "giant_mass_pre_dr4.csv"
GIANT_CSV_SHA256 = "793caa6d001461d09e49f2371f353072ffe8e478335eef52bb76c9570c773752"


def exploratory_giants(fz: pd.DataFrame, dr4: pd.DataFrame, y: pd.Series, prim: pd.Series,
                       dm_ms: pd.Series, n_boot: int = 2000) -> dict:
    """EXPLORATORY analyses fixed before DR4 (prereg Sect. 9.1 and 9.2).
    9.1: primary (Y) and secondary (Y2) metrics separately for dm_ms < -2 (giants) and >= -2.
    9.2: on the 'giant_calibrated' candidates of phase2/giant_mass_pre_dr4.csv, Y2 recomputed
         with the pre-DR4 asteroseismic M1 (m1_cal, and its 16/84% values), same DR4 f_M."""
    import hashlib
    out = {"label": "EXPLORATORY (prereg Sect. 9.1, 9.2)"}
    dm = dm_ms.reindex(fz.index)
    strata = {"giant_dm_ms_lt_-2": dm < -2, "dwarf_dm_ms_ge_-2": dm >= -2}
    cand = prim & (fz.m2_dark >= sc.M2_DARK_MIN) & ~fz.veto_implausible.astype(bool)
    m2_4 = sc.dr4_dark_mass(fz.loc[cand], dr4) if len(dr4) else pd.Series(np.nan, index=fz.index[cand])
    y2 = sc.dark_companion_outcome(y[cand], m2_4)
    out["sect_9_1"] = {}
    for name, s in strata.items():
        p = prim & s
        blk = {"n_primary": int(p.sum()), "n_Y1": int((y[p] == 1).sum()), "n_Y0": int((y[p] == 0).sum())}
        for s_ in ("score_primary", "score_significance"):
            a, ci, n = sc.auc_with_ci(y[p], fz.loc[p, s_], n_boot=n_boot)
            blk[f"auc_Y_{s_}"] = {"auc": a, "ci95": ci, "n": n}
        c = cand & s
        yy = y2.reindex(fz.index[c])
        blk.update({"n_candidates": int(c.sum()), "n_Y2_1": int((yy == 1).sum()), "n_Y2_0": int((yy == 0).sum())})
        a, ci, n = sc.auc_with_ci(yy, fz.loc[c, "candidate_score"], n_boot=n_boot)
        blk["auc_Y2_candidate_score"] = {"auc": a, "ci95": ci, "n": n}
        blk["top50_Y2_candidate_score"] = sc.topn_confirmed_fraction(yy, fz.loc[c, "candidate_score"], ns=(50,))
        out["sect_9_1"][name] = blk
    if not GIANT_CSV.exists():
        out["sect_9_2"] = {"status": "phase2/giant_mass_pre_dr4.csv missing"}
        return out
    sha = hashlib.sha256(GIANT_CSV.read_bytes()).hexdigest()
    g = pd.read_csv(GIANT_CSV).set_index("source_id")
    g = g[g.giant_status == "giant_calibrated"]
    g = g[g.index.isin(fz.index[cand])]
    blk = {"csv_sha256": sha, "csv_sha256_matches_note": sha == GIANT_CSV_SHA256, "n_giant_calibrated": int(len(g)),
           "n_Y2_1_frozen_M1": int((y2.reindex(g.index) == 1).sum())}
    for col in ("m1_cal", "m1_cal_lo", "m1_cal_hi"):
        m2c = sc.dr4_dark_mass_given_m1(dr4, g[col]) if len(dr4) else pd.Series(np.nan, index=g.index)
        y2c = sc.dark_companion_outcome(y.reindex(g.index), m2c)
        r = {"n_Y2_1": int((y2c == 1).sum()), "n_Y2_0": int((y2c == 0).sum()), "n_excluded": int(y2c.isna().sum())}
        if col == "m1_cal":
            a, ci, n = sc.auc_with_ci(y2c, fz.loc[g.index, "candidate_score"], n_boot=n_boot)
            r["auc_candidate_score"] = {"auc": a, "ci95": ci, "n": n}
            r["top50_candidate_score"] = sc.topn_confirmed_fraction(y2c, fz.loc[g.index, "candidate_score"], ns=(50,))
        blk[f"Y2_with_{col}"] = r
    out["sect_9_2"] = blk
    return out


def _load_dm_ms() -> pd.Series:
    from gaiadc.paths import INTERIM_DIR
    d = pd.read_parquet(INTERIM_DIR / "derived.parquet", columns=["source_id", "dm_ms"])
    return d.set_index("source_id")["dm_ms"]


def score(frozen: pd.DataFrame, neigh: pd.DataFrame, orbits_raw: pd.DataFrame,
          n_boot: int = 2000) -> dict:
    """All preregistered analyses. Returns a JSON-serialisable dict."""
    fz = frozen.set_index("source_id")
    match = sc.match_dr4(neigh)
    dr4 = sc.prepare_dr4_orbits(orbits_raw, match)
    matched = pd.Series(fz.index.isin(match.index), index=fz.index)
    dr3 = fz[["period", "period_error", "a0_mas", "significance"]]
    res = {"n_frozen": int(len(fz)), "n_matched": int(matched.sum()),
           "n_dr4_orbits_matched": int(len(dr4)), "analyses": {}}
    prim = fz.in_primary_analysis.astype(bool)
    variants = {"primary_3sigma": dict(n_sigma=3.0, no_orbit_is_zero=True),
                "sens_2sigma": dict(n_sigma=2.0, no_orbit_is_zero=True),
                "sens_5sigma": dict(n_sigma=5.0, no_orbit_is_zero=True),
                "sens_no_orbit_excluded": dict(n_sigma=3.0, no_orbit_is_zero=False)}
    for vname, kw in variants.items():
        y = sc.orbit_outcome(dr3, dr4, matched, **kw)
        block = {"n_Y1": int((y[prim] == 1).sum()), "n_Y0": int((y[prim] == 0).sum()), "auc": {}}
        for s_ in SCORES:
            if s_ not in fz: continue
            a, ci, n = sc.auc_with_ci(y[prim], fz.loc[prim, s_], n_boot=n_boot)
            block["auc"][s_] = {"auc": a, "ci95": ci, "n": n}
        for other in ["score_significance", "score_simon_cut"]:
            d, ci = sc.paired_auc_difference(y[prim], fz.loc[prim, "score_primary"], fz.loc[prim, other], n_boot=n_boot)
            block[f"primary_minus_{other}"] = {"delta_auc": d, "ci95": ci}
        if vname == "primary_3sigma":
            block["by_mass_bin"] = {}
            for b, g in fz[prim].groupby("mass_bin"):
                yy = y[g.index]
                if yy.nunique() == 2:
                    block["by_mass_bin"][b] = {s_: sc.auc_with_ci(yy, g[s_], n_boot=500)[0] for s_ in SCORES if s_ in g}
            block["topN_confirmed"] = {s_: sc.topn_confirmed_fraction(y[prim], fz.loc[prim, s_])
                                       for s_ in SCORES if s_ in fz}
            # labelled subset, reported separately (scores there are out-of-fold)
            labd = fz.subset.eq("labelled")
            block["labelled_subset_auc"] = {s_: dict(zip(("auc", "ci95", "n"),
                                                         sc.auc_with_ci(y[labd], fz.loc[labd, s_], n_boot=n_boot)))
                                            for s_ in SCORES if s_ in fz}
            hyp = {}
            for h, (col, sign) in HYPOTHESES.items():
                x = fz.loc[prim, col].to_numpy(float); yy = y[prim].to_numpy(float)
                ok = np.isfinite(x) & np.isfinite(yy)
                if ok.sum() < 50 or len(np.unique(yy[ok])) < 2:
                    hyp[h] = {"col": col, "status": "insufficient data"}; continue
                a, p = _auc_pvalue(yy[ok], x[ok], n_perm=500)
                hyp[h] = {"col": col, "predicted_sign": sign, "auc": a, "p_two_sided": p,
                          "direction_as_predicted": bool(sign == 0 or np.sign(a - 0.5) == sign)}
            adj = holm({h: v["p_two_sided"] for h, v in hyp.items() if "p_two_sided" in v})
            for h, v in adj.items(): hyp[h]["p_holm"] = v
            block["hypotheses"] = hyp
            # named subsets reported individually
            sub = fz[fz.subset.isin(["unresolved", "labelled"])].copy(); sub["Y"] = y.reindex(sub.index)
            block["named_subsets"] = sub[["subset", "score_primary", "candidate_score", "Y"]].reset_index().to_dict("records")
            block["secondary_Y2"] = secondary(fz, dr4, y, prim, n_boot=n_boot)
            block["exploratory_giants"] = exploratory_giants(fz, dr4, y, prim, _load_dm_ms(), n_boot=n_boot)
        res["analyses"][vname] = block
    return res


# ---------------------------------------------------------------------------
def rehearse(seed: int = 0) -> None:
    """Pose DR3 as DR4 (identity neighbourhood; same orbits, a0_error = a0/sig),
    then corrupt 30% of orbits and delete 10%, and check the pipeline reacts."""
    from gaiadc.paths import INTERIM_DIR
    from gaiadc.query import CACHE_FILE
    import tempfile
    src = FROZEN_FILE
    if not src.exists():   # pre-freeze: build an in-memory frozen table
        from gaiadc.freeze import build_frozen
        d = pd.read_parquet(INTERIM_DIR / "derived.parquet"); F = pd.read_parquet(INTERIM_DIR / "features_full.parquet")
        frozen = build_frozen(d, F.drop(columns="source_id"), pd.read_csv(REPO_ROOT / "labels" / "labels_v2.csv"),
                              pd.read_csv(REPO_ROOT / "labels" / "labels_v1.csv"), candidate_source="tail")
    else:
        frozen = pd.read_csv(src)
    raw = pd.read_parquet(CACHE_FILE)
    rng = np.random.default_rng(seed)
    neigh = pd.DataFrame({"source_id": raw.source_id + 7, "dr3_source_id": raw.source_id,
                          "angular_distance": rng.uniform(0, 2, len(raw)), "magnitude_difference": 0.0})
    from gaiadc.physics import semimajor_axis_from_ti
    a0 = semimajor_axis_from_ti(raw.a_thiele_innes, raw.b_thiele_innes, raw.f_thiele_innes, raw.g_thiele_innes)
    orb = pd.DataFrame({"source_id": raw.source_id + 7, "solution_type": raw.nss_solution_type,
                        "period": raw.period, "period_error": raw.period_error,
                        "semi_major_axis": a0, "semi_major_axis_error": a0 / raw.significance,
                        "a_thiele_innes": raw.a_thiele_innes, "b_thiele_innes": raw.b_thiele_innes,
                        "f_thiele_innes": raw.f_thiele_innes, "g_thiele_innes": raw.g_thiele_innes,
                        "significance": raw.significance, "gof": raw.goodness_of_fit, "parallax": raw.parallax})
    t0 = time.time()
    r_ident = score(frozen, neigh, orb, n_boot=50)
    blk = r_ident["analyses"]["primary_3sigma"]
    print(f"[identity] matched {r_ident['n_matched']}/{r_ident['n_frozen']}, DR4 orbits {r_ident['n_dr4_orbits_matched']}, "
          f"Y1={blk['n_Y1']} Y0={blk['n_Y0']}  ({time.time()-t0:.0f}s)")
    assert blk["n_Y0"] == 0, "identity rehearsal must confirm every orbit"
    s2 = blk["secondary_Y2"]
    print(f"[identity] secondary: {s2['n_candidates']} candidates, Y2=1 {s2['n_Y2_1']}, Y2=0 {s2['n_Y2_0']}, "
          f"excluded {s2['n_excluded']}")
    assert s2["n_Y2_0"] == 0 and s2["n_excluded"] == 0, "identity rehearsal must keep every dark companion"
    eg = blk["exploratory_giants"]
    for k, v in eg["sect_9_1"].items():
        print(f"[identity] 9.1 {k}: primary n={v['n_primary']} (Y0={v['n_Y0']}), candidates {v['n_candidates']}, Y2=1 {v['n_Y2_1']}")
    e2 = eg["sect_9_2"]
    print(f"[identity] 9.2: {e2['n_giant_calibrated']} giant_calibrated, csv hash ok {e2['csv_sha256_matches_note']}; "
          f"Y2=1 with frozen M1 {e2['n_Y2_1_frozen_M1']}, with m1_cal {e2['Y2_with_m1_cal']['n_Y2_1']} "
          f"(lo {e2['Y2_with_m1_cal_lo']['n_Y2_1']}, hi {e2['Y2_with_m1_cal_hi']['n_Y2_1']})")
    assert e2["csv_sha256_matches_note"]
    gc = pd.read_csv(GIANT_CSV).query("giant_status == 'giant_calibrated'")
    for col in ("m1_cal", "m1_cal_lo", "m1_cal_hi"):   # identity: DR4 = DR3, so Y2_cal must equal the pre-DR4 counts
        m2col = col.replace("m1", "m2")
        assert e2[f"Y2_with_{col}"]["n_Y2_1"] == int((gc[m2col] >= sc.M2_DARK_MIN).sum()), col
    assert sum(v["n_candidates"] for v in eg["sect_9_1"].values()) <= s2["n_candidates"]
    # corrupted: scale period by x1.5 for 30% ("wrong"), drop 10% ("no DR4 orbit")
    bad = rng.random(len(orb)) < 0.30; gone = rng.random(len(orb)) < 0.10
    orb2 = orb.copy(); orb2.loc[bad, "period"] *= 1.5; orb2 = orb2[~gone]
    r_bad = score(frozen, neigh, orb2, n_boot=50)
    b2 = r_bad["analyses"]["primary_3sigma"]
    frac0 = b2["n_Y0"] / (b2["n_Y0"] + b2["n_Y1"])
    exp = 1 - 0.9 * 0.7
    print(f"[corrupted] Y1={b2['n_Y1']} Y0={b2['n_Y0']}  fraction not confirmed {frac0:.3f} (expected ~{exp:.3f})")
    assert abs(frac0 - exp) < 0.02
    print("[corrupted] AUC primary (should be ~0.5, corruption is random):",
          round(b2["auc"]["score_primary"]["auc"], 3))
    print("rehearsal passed")


def main() -> None:
    ap = argparse.ArgumentParser(); sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fetch"); f.add_argument("--tap", required=True)
    sub.add_parser("score"); sub.add_parser("rehearse")
    a = ap.parse_args()
    if a.cmd == "fetch":
        fetch(a.tap)
    elif a.cmd == "score":
        r = score(pd.read_csv(FROZEN_FILE), pd.read_parquet(DR4_DIR / "neighbourhood.parquet"),
                  pd.read_parquet(DR4_DIR / "orbits.parquet"))
        RESULTS_FILE.parent.mkdir(exist_ok=True)
        RESULTS_FILE.write_text(json.dumps(r, indent=1, default=float))
        print(f"wrote {RESULTS_FILE}")
    else:
        rehearse()


if __name__ == "__main__":
    main()
