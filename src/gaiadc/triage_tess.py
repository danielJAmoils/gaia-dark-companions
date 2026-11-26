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
    import time
    warnings.filterwarnings("ignore")
    T = targets()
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
