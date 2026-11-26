"""Phase-2 triage, rotation step: TESS photometric (starspot) periods.

Hypothesis (from the X-ray step): X-ray-detected candidates sit near the
coronal saturation limit, which requires fast rotation (P_rot of days), but
their Gaia/Muller-Horn orbital periods (34-1600 d) cannot tidally spin them
up. If they are spun up (hidden inner binary, or youth), TESS should show
spot modulation with P_rot << P_orb.

Test design: 18 X-ray-detected candidates vs a control group of X-ray-
UNDETECTED Muller-Horn candidates inside the eRASS1 footprint, matched in G.

Method:
  * lightkurve search by COORDINATES (CDS name resolution was down), 10";
    prefer SPOC, otherwise QLP/TESS-SPOC FFI light curves; up to 4 sectors.
  * Per sector: remove NaNs, normalise, clip 5-sigma outliers, then a
    Lomb-Scargle periodogram over 0.2-13 d (a sector spans ~27 d).
  * Record the best period, power, false-alarm probability (astropy,
    Baluev) and semi-amplitude of a sinusoid at that period.
  * Detected rotation = FAP < 1e-3 in >= 1 sector AND (single sector, or
    periods agreeing within 10% across sectors). Periods within 10% of
    13.7 d (TESS orbit) or 1 d are flagged as possible systematics.
Caveat: TESS pixels are 21", so a neighbour can contribute the signal.

Run: python -m gaiadc.triage_tess
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

from gaiadc.paths import INTERIM_DIR, RAW_DIR, REPO_ROOT

OUT = INTERIM_DIR / "triage_tess.csv"
PMIN, PMAX = 0.2, 13.0
FAP_MAX = 1e-3


def targets(n_control: int = 30, seed: int = 0) -> pd.DataFrame:
    x = pd.read_csv(INTERIM_DIR / "xray_combined.csv").drop_duplicates("source_id")
    gs = pd.read_parquet(RAW_DIR / "extra_gs.parquet", columns=["source_id", "ra", "dec"])
    mh = pd.concat([pd.read_csv(REPO_ROOT / "data/external/mullerhorn2026" / f"{f}.csv") for f in ["RGB", "MS"]])
    pos = pd.concat([gs, mh[["source_id", "ra", "dec"]]]).drop_duplicates("source_id")
    det = x[["source_id", "set", "phot_g_mean_mag"]].merge(pos, on="source_id").assign(group="xray_detected")
    em = pd.read_csv(INTERIM_DIR / "triage_xray_mullerhorn.csv")
    und = em[em.covered & ~em.detected & ~em.source_id.isin(det.source_id)]
    # G-matched controls: sample with weights from the detected G distribution
    rng = np.random.default_rng(seed)
    bins = np.arange(9, 15, 0.5)
    hd, _ = np.histogram(det.phot_g_mean_mag, bins)
    und = und[(und.phot_g_mean_mag >= bins[0]) & (und.phot_g_mean_mag < bins[-1])].copy()
    und["w"] = hd[np.digitize(und.phot_g_mean_mag, bins) - 1] + 1e-3
    ctrl = und.sample(n=min(n_control, len(und)), weights="w", random_state=rng)
    ctrl = ctrl[["source_id", "set", "phot_g_mean_mag", "ra", "dec"]].assign(group="control_undetected")
    return pd.concat([det, ctrl], ignore_index=True)


def analyse_lc(lc):
    from astropy.timeseries import LombScargle
    lc = lc.remove_nans().normalize()
    lc = lc.remove_outliers(sigma=5)
    t = np.asarray(lc.time.value, float); y = np.asarray(lc.flux.value, float)
    if len(t) < 200:
        return None
    ls = LombScargle(t, y)
    freq = np.linspace(1 / PMAX, 1 / PMIN, 20000)
    pw = ls.power(freq)
    i = int(np.argmax(pw)); f = freq[i]
    fap = float(ls.false_alarm_probability(pw[i], minimum_frequency=freq[0], maximum_frequency=freq[-1]))
    model = ls.model(t, f)
    return {"period": 1 / f, "power": float(pw[i]), "fap": fap,
            "amp_ppt": 1e3 * 0.5 * (np.percentile(model, 95) - np.percentile(model, 5))}


def run_one(ra, dec, max_sectors: int = 4):
    import lightkurve as lk
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    sr = lk.search_lightcurve(SkyCoord(ra * u.deg, dec * u.deg), radius=10 * u.arcsec)
    if len(sr) == 0:
        return []
    tab = sr.table.to_pandas()
    order = np.argsort([0 if "SPOC" in str(a) and "TESS-SPOC" not in str(a) else 1 for a in tab.author])
    out, seen = [], set()
    for j in order:
        sec = str(sr[int(j)].mission[0])
        if sec in seen:
            continue
        try:
            lc = sr[int(j)].download(quality_bitmask="default")
            r = analyse_lc(lc)
        except Exception as e:  # corrupt/partial download etc.
            r = {"error": type(e).__name__}
        if r:
            r.update(sector=sec, author=str(sr[int(j)].author[0])); out.append(r); seen.add(sec)
        if len(seen) >= max_sectors:
            break
    return out


def summarise(rows):
    good = [r for r in rows if "period" in r]
    sig = [r for r in good if r["fap"] < FAP_MAX]
    if not sig:
        return {"n_sectors": len(good), "rot_detected": False}
    ps = np.array([r["period"] for r in sig])
    agree = len(ps) == 1 or (np.max(ps) / np.min(ps) < 1.10)
    p = float(np.median(ps))
    syst = abs(p / 13.7 - 1) < 0.1 or abs(p - 1.0) < 0.1
    return {"n_sectors": len(good), "n_sig": len(sig), "p_rot": p, "p_spread": float(np.max(ps) / np.min(ps)),
            "amp_ppt": float(np.median([r["amp_ppt"] for r in sig])), "rot_detected": bool(agree and not syst),
            "flag_systematic": bool(syst), "sectors_disagree": bool(not agree)}


def main() -> None:
    import argparse, time
    ap = argparse.ArgumentParser(); ap.add_argument("--n-control", type=int, default=30)
    n_control = ap.parse_args().n_control
    warnings.filterwarnings("ignore")
    T = targets(n_control=n_control)
    print(T.group.value_counts().to_dict(), flush=True)
    cache = INTERIM_DIR / "triage_tess_rows.csv"
    done = pd.read_csv(cache) if cache.exists() else pd.DataFrame(columns=["source_id"])
    rows = done.to_dict("records")
    for _, t in T.iterrows():
        if t.source_id in set(done.source_id):
            continue
        t0 = time.time()
        try:
            res = run_one(t.ra, t.dec)
        except Exception as e:
            res = [{"error": type(e).__name__}]
        for r in res or [{"no_data": True}]:
            r["source_id"] = t.source_id; rows.append(r)
        pd.DataFrame(rows).to_csv(cache, index=False)
        print(f"{t.group:20s} {t.source_id}: {len(res)} sectors, {time.time() - t0:.0f}s", flush=True)
    allr = pd.DataFrame(rows)
    summ = [dict(source_id=sid, **summarise(g.to_dict("records"))) for sid, g in allr.groupby("source_id")]
    S = T.merge(pd.DataFrame(summ), on="source_id", how="left")
    S.to_csv(OUT, index=False)
    print(S.groupby("group").agg(n=("source_id", "size"), with_tess=("n_sectors", lambda s: int((s > 0).sum())),
                                 rot=("rot_detected", lambda s: int(s.fillna(False).sum()))).to_string())


if __name__ == "__main__":
    main()


# ---------------------------------------------------------------------------
# Blend contamination: could a Gaia neighbour produce the TESS signal?
# ---------------------------------------------------------------------------
CONTAM_RADIUS_ARCSEC = 42.0       # ~2 TESS pixels (21"/px)
CONTAM_PLAUSIBLE_AMP_PCT = 10.0   # a neighbour needing < 10% intrinsic amplitude is a plausible blend


def contamination(source_id: int, amp_ppt: float, svc=None) -> dict:
    """For the brightest Gaia neighbour within 42", the amplitude it would need to
    produce the observed blended amplitude: A_nb = A_obs * (1 + r) / r, where
    r = F_nb / F_target. 'plausible_blend' if any neighbour needs < 10%."""
    from gaiadc.query_extra import make_service
    svc = svc or make_service()
    q = (f"SELECT n.source_id, n.phot_g_mean_mag, DISTANCE(POINT('ICRS', t.ra, t.dec), POINT('ICRS', n.ra, n.dec))*3600 AS sep "
         f"FROM gaiadr3.gaia_source AS t JOIN gaiadr3.gaia_source AS n ON 1 = CONTAINS(POINT('ICRS', n.ra, n.dec), "
         f"CIRCLE('ICRS', t.ra, t.dec, {CONTAM_RADIUS_ARCSEC / 3600})) WHERE t.source_id = {int(source_id)}")
    nb = svc.run_sync(q).to_table().to_pandas()
    tg = nb.loc[nb.source_id == source_id, "phot_g_mean_mag"].iloc[0]
    nb = nb[nb.source_id != source_id]
    if nb.empty:
        return {"needed_amp_pct": np.inf, "plausible_blend": False}
    r = 10 ** (-0.4 * (nb.phot_g_mean_mag - tg))
    need = 0.1 * amp_ppt * (1 + r) / r
    return {"needed_amp_pct": float(need.min()), "plausible_blend": bool(need.min() < CONTAM_PLAUSIBLE_AMP_PCT)}


def compare(out_csv=INTERIM_DIR / "triage_tess_compare.csv") -> pd.DataFrame:
    """Final comparison: fast (<10 d, consistent) rotation rates for X-ray-detected
    vs X-ray-undetected candidates, all fast rotators checked for blends."""
    from scipy.stats import fisher_exact
    from gaiadc.query_extra import make_service
    S = pd.read_csv(OUT)
    S["fast"] = S.rot_detected.fillna(False).astype(bool) & (S.p_rot < 10)
    svc = make_service()
    S["plausible_blend"] = False
    for i, r in S[S.fast].iterrows():
        S.loc[i, "plausible_blend"] = contamination(int(r.source_id), float(r.amp_ppt), svc)["plausible_blend"]
    S["fast_clean"] = S.fast & ~S.plausible_blend
    S.to_csv(out_csv, index=False)
    for col in ["fast", "fast_clean"]:
        a = int(S[S.group == "xray_detected"][col].sum()); n1 = int((S.group == "xray_detected").sum())
        c = int(S[S.group == "control_undetected"][col].sum()); n2 = int((S.group == "control_undetected").sum())
        _, p = fisher_exact([[a, n1 - a], [c, n2 - c]], alternative="greater")
        print(f"{col:11s}: X-ray detected {a}/{n1} ({a/n1:.0%}) vs controls {c}/{n2} ({c/n2:.0%}); Fisher one-sided p = {p:.4f}")
    return S
