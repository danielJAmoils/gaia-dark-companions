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

DR4 schema: taken from the DRAFT Gaia DR4 data model (PDF, pre-released June
2026; data/external/dr4_datamodel/). Relevant differences from DR3:
`solution_type` (not nss_solution_type), `gof` (not goodness_of_fit), and
`semi_major_axis` / `semi_major_axis_error` published directly. DR4 defines
significance for astrometric binaries as a0 / sigma(a0), but for
AstroSpectroSB1 "before the uncertainties are corrected", so sigma(a0, DR4)
is taken from `semi_major_axis_error`, NOT a0/significance. Matching uses the
DR4 table `dr3_neighbourhood` (columns source_id [DR4], dr3_source_id,
angular_distance [mas], magnitude_difference). The draft warns users "must
not simply extract the record from DR4 having the same source identifier".
Any change in the final release schema goes through DR4_COLUMNS and must be
logged in PROGRESS.md.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

N_SIGMA = 3.0
SENSITIVITY_N_SIGMA = (2.0, 5.0)
M2_DARK_MIN = 1.4

DR4_COLUMNS = {  # our name -> DR4 column name (draft data model, June 2026)
    "source_id": "source_id", "solution_type": "solution_type",
    "period": "period", "period_error": "period_error",
    "a0": "semi_major_axis", "a0_error": "semi_major_axis_error",
    "a": "a_thiele_innes", "b": "b_thiele_innes", "f": "f_thiele_innes", "g": "g_thiele_innes",
    "significance": "significance", "gof": "gof", "parallax": "parallax",
}
NEIGHBOUR_MAX_DG = 0.5   # mag, same as our DR2 match verification


def match_dr4(neigh: pd.DataFrame) -> pd.DataFrame:
    """One DR4 counterpart per DR3 source from gaiadr4.dr3_neighbourhood rows
    (source_id = DR4 id, dr3_source_id, angular_distance, magnitude_difference).
    Keep |dG| < 0.5 mag; the closest wins on both sides (no DR4 source used twice).
    Returns DataFrame indexed by dr3_source_id with column dr4_source_id."""
    n = neigh[neigh.magnitude_difference.abs() < NEIGHBOUR_MAX_DG].sort_values("angular_distance")
    n = n.drop_duplicates("dr3_source_id").drop_duplicates("source_id")
    return n.set_index("dr3_source_id")[["source_id"]].rename(columns={"source_id": "dr4_source_id"})


ASTROMETRIC_TYPE_PREFIXES = ("Orbital", "AstroSpectro")   # semi_major_axis = photocentre orbit (not VIM*)


def _is_astrometric_type(t: pd.Series) -> pd.Series:
    return t.astype("string").fillna("").str.startswith(ASTROMETRIC_TYPE_PREFIXES)


def prepare_dr4_orbits(dr4_raw: pd.DataFrame, match: pd.DataFrame) -> pd.DataFrame:
    """Rename DR4 columns to ours, keep solutions with an astrometric orbit, one per source
    (highest significance), and re-index by the matched DR3 source_id.

    Astrometric orbit (prereg Sect. 4 as clarified in Sect. 9.3, 2 Dec 2026, before DR4):
    Thiele-Innes constants present, OR a published semi_major_axis on an astrometric solution
    type (Orbital*, AstroSpectro*). The DR4 draft lists Campbell elements as the fitted
    parameters for Orbital and AstroSpectroSB1, so Thiele-Innes may be empty for those rows."""
    inv = {v: k for k, v in DR4_COLUMNS.items()}
    o = dr4_raw.rename(columns=inv)
    for c in ("a", "b", "f", "g", "a0", "a0_error", "solution_type"):
        if c not in o:
            o[c] = np.nan
    if "orbit_table" in o:
        # Sect. 9.4: "Astrometric results in these supplementary tables supersede those in the main tables"
        # (DR4 documentation, Sect. 11.1.3.4). A source with any _supp row keeps only its _supp rows.
        in_supp = set(o.loc[o["orbit_table"].eq("supp"), "source_id"])
        o = o[o["orbit_table"].eq("supp") | ~o["source_id"].isin(in_supp)]
    has_ti = o[["a", "b", "f", "g"]].notna().all(axis=1)
    has_a0 = o["a0"].notna() & _is_astrometric_type(o["solution_type"])
    o = o[has_ti | has_a0].sort_values("significance", ascending=False).drop_duplicates("source_id")
    m = match.reset_index().merge(o, left_on="dr4_source_id", right_on="source_id", how="inner")
    return m.drop(columns=["source_id"]).set_index("dr3_source_id")


def a0_and_error(A, B, F, G, significance):
    from gaiadc.physics import semimajor_axis_from_ti
    a0 = semimajor_axis_from_ti(A, B, F, G)
    return a0, a0 / np.asarray(significance, float)


def dr4_a0(j: pd.DataFrame, significance_col: str = "significance"):
    """DR4 a0 and its error, ROW BY ROW (Sect. 9.3): published semi_major_axis(_error) where
    present; otherwise a0 from Thiele-Innes; a missing error is replaced by a0/significance,
    the rule already used for DR3. Returns two float Series aligned with j."""
    nan = pd.Series(np.nan, index=j.index)
    pub = j["a0"].astype(float) if "a0" in j else nan
    pub_e = j["a0_error"].astype(float) if "a0_error" in j else nan
    if all(c in j for c in ("a", "b", "f", "g")):
        ti, _ = a0_and_error(j.a, j.b, j.f, j.g, np.ones(len(j)))
        ti = pd.Series(np.asarray(ti, float), index=j.index)
    else:
        ti = nan
    a0 = pub.where(pub.notna(), ti)
    sig = j[significance_col].astype(float) if significance_col in j else nan
    err = pub_e.where(pub_e.notna() & pub.notna(), a0 / sig)
    return a0, err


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
        a4, sa4 = dr4_a0(j, significance_col="significance_4")
        sa3 = j.a0_mas / j.significance
        zp = (j.period_4 - j.period).abs() / np.hypot(j.period_error, j.period_error_4)
        za = (a4 - j.a0_mas).abs() / np.hypot(sa3, sa4)
        ok = zp.notna() & za.notna()
        # Sect. 9.3: a missing input is not a failure -> excluded (NaN), and counted
        y[j.index[ok]] = ((zp[ok] < n_sigma) & (za[ok] < n_sigma)).astype(float)
        y[j.index[~ok]] = np.nan
        y.attrs["n_orbit_missing_inputs"] = int((~ok).sum())
    else:
        y.attrs["n_orbit_missing_inputs"] = 0
    return y


def dr4_dark_mass(dr3: pd.DataFrame, dr4: pd.DataFrame, ms: pd.DataFrame | None = None) -> pd.Series:
    """Dark-companion mass implied by the DR4 orbit, with the frozen primary-mass method.

    dr3: frozen columns phot_g_mean_mag and a_g_used (DR3 photometry and extinction), index = DR3 source_id.
    dr4: DR4 orbits renamed to our names (period, a0 or Thiele-Innes, parallax), index = DR3 source_id.
    M1 = Mamajek main-sequence mass at M_G = G + 5 log10(plx_DR4) - 10 - A_G (no extrapolation);
    f_M = (a0_DR4 / plx_DR4)^3 / P_DR4^2; M2 solves M2^3 / (M1 + M2)^2 = f_M.
    Returns NaN where M1 or the parallax is undefined."""
    from gaiadc.physics import astrometric_mass_function, companion_mass_dark
    from gaiadc.primary_mass import absolute_g, load_main_sequence, mass_from_mg
    ms = load_main_sequence() if ms is None else ms
    j = dr3[["phot_g_mean_mag", "a_g_used"]].join(dr4, how="inner")
    a4, _ = dr4_a0(j)
    plx = j["parallax"].to_numpy(float)
    m1 = mass_from_mg(absolute_g(j.phot_g_mean_mag.to_numpy(float), plx, j.a_g_used.fillna(0).to_numpy(float)), ms)
    with np.errstate(divide="ignore", invalid="ignore"):
        fm = np.where(plx > 0, astrometric_mass_function(np.asarray(a4, float), plx, j.period.to_numpy(float)), np.nan)
    return pd.Series(companion_mass_dark(fm, m1), index=j.index).reindex(dr3.index)


def dr4_dark_mass_given_m1(dr4: pd.DataFrame, m1: pd.Series) -> pd.Series:
    """Exploratory (prereg Sect. 9.2): dark-companion mass from the DR4 orbit's mass function
    with a FIXED, externally supplied M1 (e.g. the pre-DR4 asteroseismic calibration).
    f_M = (a0_DR4 / plx_DR4)^3 / P_DR4^2 exactly as in dr4_dark_mass; index = DR3 source_id."""
    from gaiadc.physics import astrometric_mass_function, companion_mass_dark
    j = dr4.join(m1.rename("m1_fixed"), how="inner")
    a4, _ = dr4_a0(j)
    plx = j["parallax"].to_numpy(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        fm = np.where(plx > 0, astrometric_mass_function(np.asarray(a4, float), plx, j.period.to_numpy(float)), np.nan)
    return pd.Series(companion_mass_dark(fm, j["m1_fixed"].to_numpy(float)), index=j.index).reindex(m1.index)


def dark_companion_outcome(y: pd.Series, m2_dr4: pd.Series) -> pd.Series:
    """Secondary outcome Y2 (defined only for the DR3 m2_dark >= 1.4 candidates passed in):
    Y2 = 1 if Y = 1 and the DR4 orbit implies m2_dark >= 1.4 Msun;
    Y2 = 0 if Y = 0, or Y = 1 with a DR4-implied m2_dark < 1.4;
    NaN if Y is NaN (no DR4 counterpart) or Y = 1 but the DR4 mass is undefined."""
    m2 = m2_dr4.reindex(y.index)
    y2 = pd.Series(np.nan, index=y.index)
    y2[y == 0] = 0.0
    ok = (y == 1) & m2.notna()
    y2[ok] = (m2[ok] >= M2_DARK_MIN).astype(float)
    return y2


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
    if len(np.unique(y)) < 2:
        return np.nan, (np.nan, np.nan)
    d = roc_auc_score(y, a) - roc_auc_score(y, b)
    rng = np.random.default_rng(seed); boots = []
    for _ in range(n_boot):
        i = rng.integers(0, len(y), len(y))
        if len(np.unique(y[i])) == 2:
            boots.append(roc_auc_score(y[i], a[i]) - roc_auc_score(y[i], b[i]))
    return d, tuple(np.percentile(boots, [2.5, 97.5]))


def topn_confirmed_fraction(y, score, ns=(50, 100, 500, 1000), rank=None):
    """Confirmed fraction among the top N (Sect. 9.3 rule, fixed before DR4): order by `rank`
    if given (e.g. the frozen candidate_rank), else by score descending with ties broken by
    source_id ascending; take the top N BEFORE dropping missing outcomes; report the fraction
    among those with a defined outcome, plus how many were undefined.
    y, score (and rank) are Series indexed by source_id."""
    df = pd.DataFrame({"y": pd.Series(y), "s": pd.Series(score)})
    if rank is not None:
        df["r"] = pd.Series(rank).reindex(df.index)
        df = df[df.r.notna()].sort_values("r", kind="mergesort")
    else:
        df = df[df.s.notna()]
        df = df.assign(sid=df.index.to_numpy()).sort_values(["s", "sid"], ascending=[False, True], kind="mergesort")
    out = {}
    for n in ns:
        if len(df) < n:
            continue
        top = df.y.head(n)
        out[n] = {"fraction": float(top.mean()) if top.notna().any() else float("nan"),
                  "n_defined": int(top.notna().sum()), "n_undefined": int(top.isna().sum())}
    return out
