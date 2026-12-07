"""Phase-2 triage, X-ray step 2: all-sky and archival X-ray catalogues via HEASARC TAP.

Complements eRASS1 (half sky) with:
  rass2rxs   Second ROSAT All-Sky Survey point-source catalogue (whole sky, shallow)
  xmmssc     XMM-Newton serendipitous catalogue, 5XMM-DR15 (pointed; patchy)
  csc        Chandra Source Catalog v2.2 (pointed; patchy)
  swift2sxps Swift-XRT point-source catalogue 2SXPS (pointed; patchy)
Cross-match by uploading the candidate positions (TAP_UPLOAD + CONTAINS),
1' search, then a per-catalogue acceptance radius:
  xmmssc:     sep < 3 * sqrt(error_radius^2 + 1") and < 10"
  csc:        sep < error_ellipse_r0 (95%) + 1" and < 5"
  swift2sxps: sep < error_radius (90%, deg -> ") + 1" and < 10"
  rass2rxs:   sep < 30" (no positional-error column in the HEASARC table;
              fixed radius; separations are reported for inspection)
Bands differ between catalogues (2RXS PL flux; XMM EPIC total 0.2-12 keV;
CSC broad 0.5-7 keV; 2SXPS 0.3-10 keV PL); fluxes are recorded but are not
directly comparable.

Run: python -m gaiadc.triage_xray_multi
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from gaiadc.paths import INTERIM_DIR, RAW_DIR, REPO_ROOT

HEASARC_TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap"
OUT = INTERIM_DIR / "triage_xray_multi.csv"
CATS = {
    "rass2rxs":   {"err": None,               "flux": "plaw_flux"},
    "xmmssc":     {"err": "error_radius",     "flux": "ep_flux"},
    "csc":        {"err": "error_ellipse_r0", "flux": "b_flux_ap"},
    "swift2sxps": {"err": "error_radius",     "flux": "pow_flux_a"},
}


def accept(cat: str, sep, err):
    sep = np.asarray(sep, float); err = np.asarray(err, float)
    if cat == "rass2rxs":
        return sep < 30.0
    if cat == "xmmssc":
        return (sep < 3 * np.sqrt(err**2 + 1.0)) & (sep < 10.0)
    if cat == "csc":
        return (sep < err + 1.0) & (sep < 5.0)
    if cat == "swift2sxps":
        return (sep < err * 3600 + 1.0) & (sep < 10.0)
    raise ValueError(cat)


def candidate_union() -> pd.DataFrame:
    """Shortlist UNION over models (102), unresolved (24), labelled tail, Muller-Horn (668), BH3."""
    from gaiadc.freeze import build_frozen, ELBADRY2024_UNRESOLVED
    from gaiadc.triage_xray import mullerhorn_candidates
    d = pd.read_parquet(INTERIM_DIR / "derived.parquet")
    F = pd.read_parquet(INTERIM_DIR / "features_full.parquet")
    l1 = pd.read_csv(REPO_ROOT / "labels" / "labels_v1.csv"); l2 = pd.read_csv(REPO_ROOT / "labels" / "labels_v2.csv")
    fz = build_frozen(d, F.drop(columns="source_id"), l2, l1, candidate_source="tail").merge(
        d[["source_id", "amrf"]], on="source_id")
    lab = set(l1.source_id) | set(l2.source_id)
    pool = fz[(fz.m2_dark >= 1.4) & ~fz.veto_implausible & ~fz.source_id.isin(lab)
              & (fz.subset != "unresolved") & (fz.amrf > 0.6)]
    n = 69
    sets = [set(pool[pool.score_gbt_tail > 0.8].source_id)] + [
        set(pool.nlargest(n, s).source_id) for s in
        ["score_primary", "score_logistic_posthoc", "score_gbt_v2feat", "score_significance"]]
    union = set().union(*sets); core = set.intersection(*sets)
    gs = pd.read_parquet(RAW_DIR / "extra_gs.parquet", columns=["source_id", "ra", "dec"])
    rows = [pd.DataFrame({"source_id": sorted(union)}).assign(set="shortlist_union")]
    unres = set(l1[l1.orbit_ok.isna()].source_id) | set(ELBADRY2024_UNRESOLVED)
    rows.append(pd.DataFrame({"source_id": sorted(unres)}).assign(set="unresolved"))
    rows.append(l1[l1.orbit_ok.notna()][["source_id"]].assign(set="labelled_tail"))
    c = pd.concat(rows, ignore_index=True).drop_duplicates("source_id").merge(gs, on="source_id", how="left")
    c["in_core"] = c.source_id.isin(core)
    mh = mullerhorn_candidates()[["source_id", "set", "ra", "dec"]]
    import pyvo
    ari = pyvo.dal.TAPService("https://gaia.ari.uni-heidelberg.de/tap")   # BH3 position from gaia_source
    bh3 = ari.run_sync("SELECT source_id, ra, dec FROM gaiadr3.gaia_source WHERE source_id = 4318465066420528000"
                       ).to_table().to_pandas().assign(set="known_bh")
    return pd.concat([c, mh, bh3], ignore_index=True).drop_duplicates("source_id")


def xmatch(c: pd.DataFrame, batch: int = 200, cache_dir=None) -> pd.DataFrame:
    """cache_dir: where the per-catalogue raw matches are cached. The cache is keyed only by catalogue,
    so a different input sample MUST use a different cache_dir."""
    import time
    import pyvo
    from astropy.table import Table
    from gaiadc.query_extra import _TimeoutSession
    svc = pyvo.dal.TAPService(HEASARC_TAP, session=_TimeoutSession(timeout=(30, 300)))
    out = []
    for cat, cfg in CATS.items():
        cache = (cache_dir or INTERIM_DIR) / f"xmatch_raw_{cat}.parquet"
        if cache.exists():
            out.append(pd.read_parquet(cache)); print(f"{cat}: cached", flush=True); continue
        parts = []
        cols = "r.name, r.ra, r.dec" + (f", r.{cfg['err']}" if cfg["err"] else "") + f", r.{cfg['flux']}"
        for k in range(0, len(c), batch):
            s = c.iloc[k:k + batch]
            up = Table({"sid": s.source_id.astype(str).values, "ra0": s.ra.values, "dec0": s.dec.values})
            q = (f"SELECT u.sid, u.ra0, u.dec0, {cols} FROM TAP_UPLOAD.c AS u JOIN {cat} AS r "
                 "ON CONTAINS(POINT('ICRS', r.ra, r.dec), CIRCLE('ICRS', u.ra0, u.dec0, 0.0167)) = 1")
            for attempt in range(4):
                try:
                    t0 = time.time()
                    r = svc.run_sync(q, uploads={"c": up}).to_table().to_pandas()
                    print(f"  {cat} batch {k // batch + 1}: {len(r)} rows, {time.time() - t0:.0f}s", flush=True)
                    break
                except Exception as e:
                    print(f"  {cat} batch {k // batch + 1} attempt {attempt + 1} failed: {type(e).__name__}", flush=True)
                    time.sleep(20 * (attempt + 1))
            else:
                raise RuntimeError(f"{cat} batch {k} failed after retries")
            # HEASARC prefixes columns with the table alias (u_sid, r_ra, ...)
            r.columns = [c_[2:] if c_[:2] in ("u_", "r_") else c_ for c_ in r.columns]
            if len(r):
                r["catalog"] = cat
                parts.append(r)
        df = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
        df.to_parquet(cache); out.append(df)
        print(f"{cat}: done ({len(df)} rows within 1')", flush=True)
    m = pd.concat([o for o in out if len(o)], ignore_index=True)
    m["source_id"] = m.sid.astype("int64")
    cosd = np.cos(np.radians(m.dec0))
    m["sep_arcsec"] = np.hypot((m.ra - m.ra0) * cosd, m.dec - m.dec0) * 3600
    m["err"] = [row[CATS[row.catalog]["err"]] if CATS[row.catalog]["err"] else np.nan for _, row in m.iterrows()]
    m["flux"] = [row[CATS[row.catalog]["flux"]] for _, row in m.iterrows()]
    m["accepted"] = [bool(accept(cat, s_, e)) for cat, s_, e in zip(m.catalog, m.sep_arcsec, m.err)]
    return m[["source_id", "catalog", "name", "sep_arcsec", "err", "flux", "accepted"]]


def main() -> None:
    c = candidate_union()
    print("candidates:", c.groupby("set").size().to_dict())
    m = xmatch(c)
    acc = m[m.accepted].sort_values("sep_arcsec").drop_duplicates(["source_id", "catalog"])
    res = c.merge(acc.pivot_table(index="source_id", columns="catalog", values="sep_arcsec", aggfunc="first")
                  .add_prefix("sep_"), on="source_id", how="left")
    res["n_xray_cats"] = res.filter(like="sep_").notna().sum(axis=1)
    res.to_csv(OUT, index=False); m.to_csv(INTERIM_DIR / "triage_xray_multi_raw.csv", index=False)
    print(f"wrote {OUT}")
    print(res.groupby("set").agg(n=("source_id", "size"), any_xray=("n_xray_cats", lambda s: int((s > 0).sum()))).to_string())
    print(acc.merge(c[["source_id", "set"]], on="source_id").to_string(index=False))


if __name__ == "__main__":
    main()
