"""Phase-2 triage, X-ray step: eROSITA eRASS1 (0.2-2.3 keV) counterparts.

Data: eRASS1 Main catalogue (Merloni+2024) via NASA HEASARC TAP, table
`erass1main` (CDS was unreachable on 26 Nov). Footprint MEASURED from the
catalogue itself: all 930,203 sources have Galactic longitude 179.94-359.94
deg, so a candidate at l < 180 deg is "not covered", never "not detected".

Match rule: the nearest eRASS1 source with separation < 3 * sqrt(err^2 + 1")
(err = 1-sigma positional error `error_radius`; 1" systematic floor) and
< 20". The chance-coincidence rate is low: eRASS1 averages about 45 sources
per deg^2 over its half sky, so a 15" circle holds a random source ~0.25%
of the time.

Physics interpretation (for the write-up, not automated):
  * Detection: accretion onto a compact object, OR (much more commonly) coronal
    emission from an active, rapidly rotating star (often a tidally locked or
    young luminous companion), OR an unrelated source. It is a flag to inspect,
    not a confirmation.
  * Non-detection inside the footprint: an upper limit (to be quantified with
    the eRASS1 upper-limit products in a later step). Expected for dormant
    BHs in wide orbits (cf. Rodriguez+2024 for BH1/BH2).
L_X = 4 pi d^2 F with d = 1/parallax (DR3 orbital parallax).

Run: python -m gaiadc.triage_xray
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from gaiadc.paths import INTERIM_DIR, RAW_DIR, REPO_ROOT

HEASARC_TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap"
FOOTPRINT_L_MIN = 179.94   # deg, measured
SEARCH_RADIUS_DEG = 30 / 3600
MAX_SEP_ARCSEC = 20.0
SYS_ARCSEC = 1.0
PC_CM = 3.0857e18
OUT = INTERIM_DIR / "triage_xray.csv"

BH3 = {"source_id": 4318465066420528000, "name": "Gaia BH3"}   # Panuzzo+2024; not in DR3 orbit table


def candidate_table() -> pd.DataFrame:
    """Shortlist (69) + unresolved (24) + labelled tail (labels_v1) with positions."""
    gs = pd.read_parquet(RAW_DIR / "extra_gs.parquet", columns=["source_id", "ra", "dec"])
    d = pd.read_parquet(INTERIM_DIR / "derived.parquet", columns=["source_id", "l", "b", "parallax", "m2_dark", "phot_g_mean_mag"])
    short = pd.read_csv(INTERIM_DIR / "shortlist_dr3.csv")[["source_id"]].assign(set="shortlist")
    lab = pd.read_csv(REPO_ROOT / "labels" / "labels_v1.csv")
    unres = lab[lab.orbit_ok.isna()][["source_id"]].assign(set="unresolved")
    from gaiadc.freeze import ELBADRY2024_UNRESOLVED
    unres = pd.concat([unres, pd.DataFrame({"source_id": ELBADRY2024_UNRESOLVED, "set": "unresolved"})])
    tail = lab[lab.orbit_ok.notna()][["source_id", "orbit_ok", "dark_ok"]].assign(set="labelled_tail")
    c = pd.concat([short, unres, tail], ignore_index=True).drop_duplicates("source_id")
    return c.merge(gs, on="source_id", how="left").merge(d, on="source_id", how="left")


def cone(svc, ra, dec):
    q = ("SELECT name, ra, dec, error_radius, b1_flux, b1_flux_error, b0_detect_likelihood "
         f"FROM erass1main WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {SEARCH_RADIUS_DEG:.6f})) = 1")
    return svc.run_sync(q).to_table().to_pandas()


def match_one(svc, ra, dec):
    r = cone(svc, ra, dec)
    if r.empty:
        return None
    cosd = np.cos(np.radians(dec))
    r["sep"] = np.hypot((r.ra - ra) * cosd, r.dec - dec) * 3600
    r["lim"] = np.minimum(3 * np.sqrt(r.error_radius**2 + SYS_ARCSEC**2), MAX_SEP_ARCSEC)
    r = r[r.sep < r.lim].sort_values("sep")
    return None if r.empty else r.iloc[0]


def run() -> pd.DataFrame:
    import pyvo
    svc = pyvo.dal.TAPService(HEASARC_TAP)
    c = candidate_table()
    # add BH3 (not in the DR3 orbit table) with its gaia_source position from the ARI mirror
    ari = pyvo.dal.TAPService("https://gaia.ari.uni-heidelberg.de/tap")
    b3 = ari.run_sync(f"SELECT source_id, ra, dec, l, b, parallax, phot_g_mean_mag FROM gaiadr3.gaia_source "
                      f"WHERE source_id = {BH3['source_id']}").to_table().to_pandas()
    c = pd.concat([c, b3.assign(set="known_bh")], ignore_index=True)
    rows = []
    for _, s in c.iterrows():
        covered = s.l >= FOOTPRINT_L_MIN
        m = match_one(svc, s.ra, s.dec) if covered else None
        row = {"source_id": s.source_id, "covered": bool(covered), "detected": m is not None}
        if m is not None:
            d_cm = 1000.0 / s.parallax * PC_CM if s.parallax > 0 else np.nan
            row.update(erass_name=str(m["name"]).strip(), sep_arcsec=m.sep, pos_err=m.error_radius,
                       flux_0p2_2p3=m.b1_flux, flux_err=m.b1_flux_error, det_like=m.b0_detect_likelihood,
                       lx_erg_s=4 * np.pi * d_cm**2 * m.b1_flux)
        rows.append(row)
    out = c.merge(pd.DataFrame(rows), on="source_id")
    out.to_csv(OUT, index=False)
    return out


def main() -> None:
    out = run()
    print(f"wrote {OUT}")
    print(out.groupby("set").agg(n=("source_id", "size"), covered=("covered", "sum"),
                                 detected=("detected", "sum")).to_string())
    det = out[out.detected]
    if len(det):
        cols = ["set", "source_id", "erass_name", "sep_arcsec", "det_like", "flux_0p2_2p3", "lx_erg_s",
                "m2_dark", "phot_g_mean_mag", "orbit_ok"]
        print(det[[c for c in cols if c in det]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()


# ---------------------------------------------------------------------------
# Muller-Horn+2026 dormant BH/NS candidates (DR3 summary statistics)
# Zenodo doi:10.5281/zenodo.17271785 (record 19181131, v2, 2026-02-26).
# Authors' recipe: fit_companion_mass > 3.0 and flag_quality == True
# -> 389 RGB + 279 MS candidates (reproduced exactly).
# ---------------------------------------------------------------------------
MH_DIR = REPO_ROOT / "data" / "external" / "mullerhorn2026"
OUT_MH = INTERIM_DIR / "triage_xray_mullerhorn.csv"


def mullerhorn_candidates() -> pd.DataFrame:
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    parts = []
    for f in ("RGB", "MS"):
        t = pd.read_csv(MH_DIR / f"{f}.csv")
        fq = t.flag_quality.astype(str).str.lower().isin(["true", "1"])
        sel = t[(t.fit_companion_mass > 3.0) & fq].copy()
        sel["set"] = f"mullerhorn_{f}"
        parts.append(sel)
    c = pd.concat(parts, ignore_index=True)
    g = SkyCoord(ra=c.ra.values * u.deg, dec=c.dec.values * u.deg).galactic
    c["l"], c["b"] = g.l.deg, g.b.deg
    return c


def run_mullerhorn() -> pd.DataFrame:
    import pyvo
    svc = pyvo.dal.TAPService(HEASARC_TAP)
    c = mullerhorn_candidates()
    rows = []
    for _, s in c.iterrows():
        covered = s.l >= FOOTPRINT_L_MIN
        m = match_one(svc, s.ra, s.dec) if covered else None
        row = {"source_id": s.source_id, "covered": bool(covered), "detected": m is not None}
        if m is not None:
            d_cm = 1000.0 / s.parallax * PC_CM if s.parallax > 0 else np.nan
            row.update(erass_name=str(m["name"]).strip(), sep_arcsec=m.sep, pos_err=m.error_radius,
                       flux_0p2_2p3=m.b1_flux, flux_err=m.b1_flux_error, det_like=m.b0_detect_likelihood,
                       lx_erg_s=4 * np.pi * d_cm**2 * m.b1_flux)
        rows.append(row)
    out = c[["source_id", "set", "ra", "dec", "l", "b", "parallax", "phot_g_mean_mag", "ruwe",
             "fit_companion_mass", "fit_period"]].merge(pd.DataFrame(rows), on="source_id")
    out.to_csv(OUT_MH, index=False)
    return out
