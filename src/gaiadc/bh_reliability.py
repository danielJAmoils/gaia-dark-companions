"""Reliability map in (P/T, significance) from the DR3 -> DR4 pairs, applied to the DPAC DR4 black holes.
EXPLORATORY (post-DR4).

Map: for DR3 orbits in bins of x = P3/T3 and DR3 significance, the fraction that DR4 shows to be physically wrong
(|dln P| > ln 1.1 or |dln a0| > ln 1.2) and the robust scatter of ln f_M (DR3 vs DR4). A logistic model
P(wrong | log sig, x, x^2, log sig * x) gives a smooth version.
Transfer to DR4: each DPAC BH is placed at x4 = P4/T4 and its DR4 significance. The full-sky SBX test showed DR4 is
BETTER behaved than DR3 at matched P/T (scripts/sbx_dr4_cdn.py --full), so the DR3-trained numbers are a
CONSERVATIVE (upper-bound) risk for DR4. Combined (RV-anchored) DPAC solutions are flagged: their periods are pinned
by RVs, so the astrometric period risk mostly does not apply to them.
Run: PYTHONPATH=src python -m gaiadc.bh_reliability
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from gaiadc import longp_calib as lc
from gaiadc.paths import DATA_DIR

T4_DAYS = 2008.0
X_BINS = (0.0, 0.5, 0.7, 0.9, 1.2, 1.6, 3.0)
SIG_BINS = (5, 10, 20, 50, 100, 1e9)
COMBINED = {"Gaia-BH1", "Gaia-BH2", "Gaia-BH3", "Gaia-BH4", "Gaia-BH15", "Gaia-BH17"}   # DPAC Sect. 2.4 (PDF)


def pairs() -> pd.DataFrame:
    d = lc.differences(pd.read_parquet(lc.AUDIT))
    d["wrong"] = (d.dlnP.abs() > np.log(1.1)) | (d.dlnA.abs() > np.log(1.2))
    return d


def grid(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for xl, xh in zip(X_BINS[:-1], X_BINS[1:]):
        for sl, sh in zip(SIG_BINS[:-1], SIG_BINS[1:]):
            s = d[(d.x3 >= xl) & (d.x3 < xh) & (d.sig3 >= sl) & (d.sig3 < sh)]
            if len(s) < 20:
                rows.append((xl, xh, sl, sh, len(s), np.nan, np.nan, np.nan))
                continue
            rows.append((xl, xh, sl, sh, len(s), s.wrong.mean(), lc.rsig(s.dlnF), lc.rsig(s.dlnP / s.slnP)))
    return pd.DataFrame(rows, columns=["x_lo", "x_hi", "sig_lo", "sig_hi", "n", "frac_wrong", "scat_lnF", "infl_P"])


def model(d: pd.DataFrame):
    from sklearn.linear_model import LogisticRegression
    X = np.c_[np.log(d.sig3), d.x3, d.x3 ** 2, np.log(d.sig3) * d.x3]
    m = LogisticRegression(max_iter=2000).fit(X, d.wrong)
    f = lambda sig, x: m.predict_proba(np.c_[np.log(sig), x, x ** 2, np.log(sig) * x])[:, 1]
    return f


def bh_table(g: pd.DataFrame, f) -> pd.DataFrame:
    b = pd.read_parquet(DATA_DIR / "dr4" / "bh_two_body_orbit.parquet")
    b = b[b.confidence_level == 1].copy()
    nss = pd.read_parquet(DATA_DIR / "dr4" / "epoch" / "bh_solid_nss_orbits.parquet")
    nss = nss[nss.solution_type.isin(["Orbital", "AstroSpectroSB1"])].sort_values("significance", ascending=False) \
        .drop_duplicates("source_id")[["source_id", "period", "significance"]].rename(
        columns={"period": "P_astrom", "significance": "sig_astrom"})
    b = b.merge(nss, on="source_id", how="left")
    b["x4"] = b.P_astrom.fillna(b.period) / T4_DAYS
    b["sig"] = b.sig_astrom.fillna(b.significance)
    b["p_wrong_dr3cal"] = f(b.sig.clip(lower=5).to_numpy(), b.x4.clip(upper=2.9).to_numpy())
    cell = []
    for _, r in b.iterrows():
        c = g[(g.x_lo <= min(r.x4, 2.99)) & (g.x_hi > min(r.x4, 2.99)) & (g.sig_lo <= max(r.sig, 5)) & (g.sig_hi > max(r.sig, 5))]
        cell.append((c.scat_lnF.iloc[0], c.n.iloc[0]) if len(c) else (np.nan, 0))
    b["scat_lnF_cell"] = [c[0] for c in cell]
    b["n_cell"] = [c[1] for c in cell]
    b["rv_anchored"] = b.gaia_black_hole_name.isin(COMBINED)
    b["quoted_rel_m2"] = (b.m2_upper - b.m2_lower) / 2 / b.m2
    # dln M2 / dln f_M = 1 / (1 + 2 M1 / (M1 + M2))  (from f_M = M2^3 / (M1 + M2)^2)
    b["dlnM2_dlnF"] = 1 / (1 + 2 * b.m1 / (b.m1 + b.m2))
    b["calib_rel_m2_dr3"] = b.scat_lnF_cell * b.dlnM2_dlnF
    b["flag"] = np.select(
        [b.rv_anchored, (b.x4 > 1.5), (b.p_wrong_dr3cal > 0.3), (b.p_wrong_dr3cal > 0.1)],
        ["RV-anchored", "beyond 1.5 T4 (SBX: P biased short ~11%)", "high risk", "moderate risk"], "low risk")
    return b.sort_values("p_wrong_dr3cal", ascending=False)


def main() -> None:
    d = pairs()
    g = grid(d)
    f = model(d)
    out = DATA_DIR / "dr4" / "longp_calib"
    g.to_csv(out / "reliability_grid.csv", index=False)
    b = bh_table(g, f)
    b.to_csv(out / "dpac_bh_risk.csv", index=False)
    pd.set_option("display.width", 250)
    print(g.pivot_table(index=["x_lo", "x_hi"], columns="sig_lo", values="frac_wrong").round(3).to_string())
    print(b[["gaia_black_hole_name", "solution_type", "x4", "sig", "p_wrong_dr3cal", "m2", "quoted_rel_m2",
             "calib_rel_m2_dr3", "n_cell", "flag"]].to_string(index=False, float_format=lambda v: f"{v:.3g}"))


if __name__ == "__main__":
    main()
