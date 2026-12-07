"""Task B step 1: how wrong are Gaia orbits near the mission time span? A DR3 -> DR4 calibration vs P/T.
EXPLORATORY (phase 2; categories and bins chosen after DR4).

Idea. DR4 (T4 ~ 2008 d) measures periods ~10-50x more precisely than DR3 (T3 ~ 1038 d). For orbits that are short
compared with DR4's span (P4/T4 <~ 0.5), DR4 is close to the truth, so the DR3-DR4 differences measure how DR3's
parameters and errors behave as a function of x3 = P/T3. If the processing behaves self-similarly in P/T (Arenou+2026
Sect. 4.2: DR3 and DR4 P/T distributions have the same shape), the same curves describe DR4 at x4 = P/T4, which is
what matters for the DR4 BHs with P/T4 ~ 0.6-1.3. The transfer is an ASSUMPTION, to be tested with epoch-astrometry
truncation (fit DR4 data cut to a shorter window) and with gaiamock injections.

Input: data/dr4/audit_joined.parquet (160,542 DR3 orbits with a DR4 astrometric orbit; built 3 Dec). Columns used:
period/period_error (DR3), period_4/period_error_4, a0_mas (DR3 a0), significance (DR3; sigma_a3 = a0/significance,
the DR3 rule), a4/sa4 (DR4 a0 and error), t3 = DR3 solution type.

Per bin of x3 we report, for P, a0 and the photocentre mass function f_M ~ a0^3 / P^2 (parallax held fixed: it
cancels to first order in the ratio):
  * bias: median ln(DR3 / DR4)
  * scatter: robust sigma (1.4826 MAD) of ln(DR3/DR4)
  * quoted: median quoted sigma of ln(DR3) (DR4's error added in quadrature)
  * inflation: robust sigma of the normalised difference z = ln(DR3/DR4) / sigma_quoted  (1 = errors are right)
The f_M error is propagated WITHOUT the P-a0 correlation (not in the audit file): an approximation, flagged.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from gaiadc.paths import DATA_DIR

T3_DAYS = 1038.0
T4_DAYS = 2008.0
AUDIT = DATA_DIR / "dr4" / "audit_joined.parquet"
BINS = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 3.0)


def rsig(x) -> float:
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) else np.nan


def differences(t: pd.DataFrame) -> pd.DataFrame:
    """Log differences DR3 - DR4 and their quoted errors (DR3 and DR4 added in quadrature)."""
    d = pd.DataFrame(index=t.index)
    d["x3"] = t.period / T3_DAYS
    d["x4"] = t.period_4 / T4_DAYS
    sa3 = t.a0_mas / t.significance
    d["dlnP"] = np.log(t.period / t.period_4)
    d["slnP"] = np.hypot(t.period_error / t.period, t.period_error_4 / t.period_4)
    d["dlnA"] = np.log(t.a0_mas / t.a4)
    d["slnA"] = np.hypot(sa3 / t.a0_mas, t.sa4 / t.a4)
    d["dlnF"] = 3 * d.dlnA - 2 * d.dlnP
    d["slnF"] = np.sqrt((3 * d.slnA) ** 2 + (2 * d.slnP) ** 2)      # no P-a0 correlation (approximation)
    d["slnP3_only"] = t.period_error / t.period
    d["slnP4_only"] = t.period_error_4 / t.period_4
    d["type"] = t.t3
    d["sig3"] = t.significance
    return d


def calibrate(d: pd.DataFrame, by: str = "x3", bins=BINS) -> pd.DataFrame:
    rows = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        s = d[(d[by] >= lo) & (d[by] < hi)]
        if len(s) < 30:
            continue
        r = {"bin": f"{lo:.1f}-{hi:.1f}", "n": len(s), "x4_median": s.x4.median()}
        for q in ("P", "A", "F"):
            dl, sl = s[f"dln{q}"], s[f"sln{q}"]
            r[f"bias_{q}"] = np.expm1(dl.median())                     # median fractional DR3/DR4 - 1
            r[f"scat_{q}"] = rsig(dl)
            r[f"quoted_{q}"] = sl.median()
            r[f"infl_{q}"] = rsig(dl / sl)
            r[f"p84_{q}"] = np.expm1(dl.quantile(0.84)); r[f"p16_{q}"] = np.expm1(dl.quantile(0.16))
        r["frac_P_off10"] = float((np.abs(s.dlnP) > np.log(1.1)).mean())
        rows.append(r)
    return pd.DataFrame(rows)


def main() -> None:
    t = pd.read_parquet(AUDIT)
    d = differences(t)
    # "DR4 as truth" is only safe where DR4 itself is well inside its span
    good4 = d.x4 < 0.5
    print(f"orbits: {len(d)}; with x4 < 0.5: {int(good4.sum())}; DR4/DR3 median quoted P-error ratio "
          f"{(d.slnP4_only / d.slnP3_only).median():.3f}")
    pd.set_option("display.width", 250)
    f = lambda v: f"{v:.3g}"
    for name, sel in [("all", np.ones(len(d), bool)), ("DR4 x4<0.5", good4)]:
        c = calibrate(d[sel])
        print(f"\n== {name} ==")
        print(c[["bin", "n", "x4_median", "bias_P", "scat_P", "quoted_P", "infl_P", "bias_A", "scat_A", "infl_A",
                 "bias_F", "p16_F", "p84_F", "scat_F", "quoted_F", "infl_F", "frac_P_off10"]].to_string(index=False,
                                                                                                    float_format=f))
    out = DATA_DIR / "dr4" / "longp_calib"
    out.mkdir(parents=True, exist_ok=True)
    calibrate(d).to_csv(out / "calib_x3_all.csv", index=False)
    calibrate(d[good4]).to_csv(out / "calib_x3_x4lt05.csv", index=False)
    for typ, s in d[good4].groupby("type"):
        calibrate(s).to_csv(out / f"calib_x3_x4lt05_{typ}.csv", index=False)


if __name__ == "__main__":
    main()


# --------------------------------------------------------------------------- correlation-aware f_M errors (DR3)
def sigma_lnfm_corr(row) -> tuple[float, float]:
    """sigma of ln(a0^3 / P^2) for one DR3 row with corr_vec, by linear propagation through the full
    (A, B, F, G, P) covariance; also returns the correlation of ln a0 with ln P. Parallax held fixed (as in the
    DR3/DR4 comparison, where it cancels to first order)."""
    from gaiadc.a0a1 import COLS, a0_from_ti, sub_covariance
    names = ["A", "B", "F", "G", "P"]
    p = np.array([row[COLS[k]] for k in names], float)
    cov = sub_covariance(row, names)
    lnf = lambda q: 3 * np.log(a0_from_ti(*q[:4])) - 2 * np.log(q[4])
    lna = lambda q: np.log(a0_from_ti(*q[:4]))
    eps = 1e-6 * np.maximum(np.abs(p), 1e-3)
    J = np.array([(lnf(p + eps[i] * np.eye(5)[i]) - lnf(p - eps[i] * np.eye(5)[i])) / (2 * eps[i]) for i in range(5)])
    Ja = np.array([(lna(p + eps[i] * np.eye(5)[i]) - lna(p - eps[i] * np.eye(5)[i])) / (2 * eps[i]) for i in range(5)])
    Jp = np.array([0, 0, 0, 0, 1 / p[4]])
    va, vp, cap = Ja @ cov @ Ja, Jp @ cov @ Jp, Ja @ cov @ Jp
    return float(np.sqrt(J @ cov @ J)), float(cap / np.sqrt(va * vp))


def corr_check() -> pd.DataFrame:
    """f_M error inflation with correlation-aware DR3 errors, for the DR3 rows whose corr_vec we have
    (all AstroSpectroSB1 + a random 3,000 Orbital sample; data/raw, fetched 27 Nov)."""
    from gaiadc.query import CACHE_FILE
    cv = pd.read_parquet(DATA_DIR / "raw" / "nss_corr_vec_asb1_plus_orbital_sample.parquet")
    raw = pd.read_parquet(CACHE_FILE)
    t = pd.read_parquet(AUDIT)
    keep = [c for c in raw.columns if c.split("_error")[0] in
            ("a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes", "period")] + ["source_id"]
    r = cv.merge(raw[keep], on="source_id")
    r = r[r.source_id.isin(t.index) & r.nss_solution_type.isin(["Orbital", "AstroSpectroSB1"])]
    out = [sigma_lnfm_corr(row) for _, row in r.iterrows()]
    r["slnF3_corr"] = [o[0] for o in out]
    r["rho_aP"] = [o[1] for o in out]
    d = differences(t.loc[r.source_id])
    s4 = np.sqrt((3 * t.loc[r.source_id].sa4 / t.loc[r.source_id].a4) ** 2
                 + (2 * t.loc[r.source_id].period_error_4 / t.loc[r.source_id].period_4) ** 2)
    d["slnF"] = np.hypot(r.slnF3_corr.to_numpy(), s4.to_numpy())    # DR4 part uncorrelated (small)
    d["rho_aP"] = r.rho_aP.to_numpy()
    return d
