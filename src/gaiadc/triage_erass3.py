"""Phase-2 X-ray triage with eROSITA-DE DR2 (eRASS:3, Ramos-Ceja et al. 2026, A&A 712, A171).

POST HOC / EXPLORATORY: this is not part of the preregistered DR4 test and never touches
predictions/dr3_frozen.csv (read only).

What it does, for every frozen dark-companion candidate (DR3 m2_dark >= 1.4, not vetoed),
every Muller-Horn+2026 candidate, and Gaia BH3:
  1. Footprint: eROSITA-DE covers Galactic l > 179.944 deg (DR2 FAQ: 359.944 > l > 179.944).
  2. Detection: nearest DR2 Main (0.2-2.3 keV) source within 3*sqrt(pos_err^2 + 1") and < 20",
     the same rule as the eRASS1 step (triage_xray.py). Cone search via the official eRODat
     JSON API (https://erosita.mpe.mpg.de/erodat/catalogue/json_cone_search, CAT=DR2_Main).
  3. Non-detections: 3-sigma (99.87%, one-sided) flux upper limit UL_B from the eRODat multi-position
     API (service_multi, <= 10000 per call), dr_survey DR2_eRASSc3. BAND CODES (inferred, not stated on
     the DR2 page): '024' = 0.2-2.3 keV (main band) and '023' = 2.3-5 keV (hard). Evidence at Gaia BH2:
     '024' gives 3.1e-14 (DR2) vs 5.2e-14 (DR1), the expected ~2x gain in depth; '023' gives 3.2e-13,
     ten times shallower, as expected for the hard band. Using '023' by mistake would weaken every
     limit ~10x.
     UL_B assumes an absorbed power law, Gamma = 2, N_H = 3e20 cm^-2. For a ~1 keV coronal spectrum
     the conversion differs by up to ~30% (DR2 upper-limit documentation), so limits are good to ~0.1 dex.
  4. L_X = 4 pi d^2 F with d = 1/parallax; L_bol from G with the Mamajek dwarf bolometric correction.

Units: fluxes in erg s^-1 cm^-2 (VizieR lists the same values as mW/m^2, which is identical);
luminosities in erg s^-1; L_bol in erg s^-1 with L_sun = 3.828e33 erg s^-1 (IAU 2015 B3).

Run: python -m gaiadc.triage_erass3
"""
from __future__ import annotations

import json
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

from gaiadc.paths import DATA_DIR, INTERIM_DIR, RAW_DIR, REPO_ROOT

FOOTPRINT_L_MIN = 179.944          # deg, DR2 FAQ
CONE_URL = "https://erosita.mpe.mpg.de/erodat/catalogue/json_cone_search"
UL_URL = "https://erosita.mpe.mpg.de/erodat/upperlimit/service_multi"
SEARCH_RADIUS_DEG = 30 / 3600
MAX_SEP_ARCSEC = 20.0
SYS_ARCSEC = 1.0
PC_CM = 3.0857e18
L_SUN_ERG_S = 3.828e33
MBOL_SUN = 4.74                    # Mamajek table convention
BPRP_MAX = 4.0                     # BC_G validity limit (see bc_g_table)
CACHE = INTERIM_DIR / "erass3_cache"
OUT = INTERIM_DIR / "triage_erass3.csv"
UA = {"User-Agent": "gaia-dark-companions research script (python-requests)"}
BH3 = 4318465066420528000          # Gaia BH3 (Panuzzo+2024); not in the DR3 orbit table


# ---------------------------------------------------------------------------
# Bolometric luminosity
# ---------------------------------------------------------------------------
def bc_g_table(ms_path=None) -> pd.DataFrame:
    """Mamajek dwarf sequence: BC_G = BCv - (G-V), so that M_bol = M_G + BC_G.
    (M_bol = M_V + BCv and M_G = M_V + (G-V).) Returns columns bp_rp, bc_g, sorted by colour."""
    from gaiadc.primary_mass import MAMAJEK_FILE
    lines = (ms_path or MAMAJEK_FILE).read_text().splitlines()
    start = next(i for i, l in enumerate(lines) if l.startswith("#SpT"))
    header = lines[start].lstrip("#").split()
    rows = []
    for l in lines[start + 1:]:
        if l.startswith("#"):
            break
        p = l.split()
        if len(p) == len(header):
            rows.append(p)
    t = pd.DataFrame(rows, columns=header)
    out = pd.DataFrame({k: pd.to_numeric(t[c], errors="coerce") for k, c in
                        [("bp_rp", "Bp-Rp"), ("bcv", "BCv"), ("g_v", "G-V"), ("m_g", "M_G"), ("logl", "logL")]})
    out["bc_g"] = out.bcv - out.g_v
    # Validity: for Bp-Rp > 4 (late M) the table's BCv and G-V do not reproduce its own logL (up to
    # 0.3 dex off; tested), and colours repeat. Not used there; candidates there have no L_bol.
    out = out[out.bp_rp <= BPRP_MAX]
    return out.dropna(subset=["bp_rp", "bc_g"]).sort_values("bp_rp").reset_index(drop=True)


def lbol_erg_s(g_mag, parallax_mas, a_g, bp_rp0, table: pd.DataFrame | None = None):
    """L_bol from G, parallax, extinction A_G and dereddened Bp-Rp (no extrapolation in colour)."""
    t = bc_g_table() if table is None else table
    plx = np.asarray(parallax_mas, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        m_g = np.where(plx > 0, np.asarray(g_mag, float) + 5 * np.log10(plx) - 10 - np.asarray(a_g, float), np.nan)
    bc = np.interp(np.asarray(bp_rp0, float), t.bp_rp, t.bc_g, left=np.nan, right=np.nan)
    return L_SUN_ERG_S * 10 ** (-0.4 * (m_g + bc - MBOL_SUN))


def lx_erg_s(flux, parallax_mas):
    plx = np.asarray(parallax_mas, float)
    d_cm = np.where(plx > 0, 1000.0 / plx * PC_CM, np.nan)
    return 4 * np.pi * d_cm**2 * np.asarray(flux, float)


# ---------------------------------------------------------------------------
# Sample
# ---------------------------------------------------------------------------
def sample() -> pd.DataFrame:
    """Frozen candidates (read-only) + Muller-Horn candidates + BH3, with positions and photometry."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from gaiadc.triage_xray import mullerhorn_candidates
    fz = pd.read_csv(REPO_ROOT / "predictions" / "dr3_frozen.csv",
                     usecols=["source_id", "candidate_score", "candidate_rank", "in_primary_analysis",
                              "subset", "m2_dark", "mass_bin", "period", "score_primary", "score_significance"])
    fz = fz[fz.candidate_score.notna()].assign(set="frozen_candidate")
    d = pd.read_parquet(INTERIM_DIR / "derived.parquet",
                        columns=["source_id", "parallax", "phot_g_mean_mag", "bp_rp", "a_g_used",
                                 "ebpminrp_gspphot", "l", "b"])
    pos = pd.read_parquet(RAW_DIR / "extra_gs.parquet", columns=["source_id", "ra", "dec"])
    fz = fz.merge(d, on="source_id").merge(pos, on="source_id")
    mh = mullerhorn_candidates()
    mh = mh.rename(columns={"fit_companion_mass": "m2_mh", "fit_period": "period_mh"})
    keep = ["source_id", "set", "ra", "dec", "l", "b", "parallax", "phot_g_mean_mag", "m2_mh", "period_mh"]
    mh = mh[[c for c in keep if c in mh]]
    if "bp_rp" not in mh:
        mh = mh.merge(d[["source_id", "bp_rp", "a_g_used", "ebpminrp_gspphot"]], on="source_id", how="left")
    b3 = pd.DataFrame({"source_id": [BH3], "set": ["known_bh3"]})
    c = pd.concat([fz, mh, b3], ignore_index=True)
    # one row per source; remember every set it belongs to
    sets = c.groupby("source_id")["set"].apply(lambda s: "+".join(sorted(set(s))))
    c = c.drop_duplicates("source_id").drop(columns="set").merge(sets.rename("sets"), on="source_id")
    c = fill_gaia(c)
    g = SkyCoord(ra=c.ra.values * u.deg, dec=c.dec.values * u.deg).galactic
    c["l"], c["b"] = g.l.deg, g.b.deg
    c["covered"] = c.l > FOOTPRINT_L_MIN
    return c


def fill_gaia(c: pd.DataFrame) -> pd.DataFrame:
    """Fill missing Gaia DR3 gaia_source values (Muller-Horn sources and BH3 are mostly not in
    the orbit table) from the ARI Heidelberg TAP mirror; cached."""
    cols = ["ra", "dec", "parallax", "phot_g_mean_mag", "bp_rp", "ag_gspphot", "ebpminrp_gspphot"]
    path = CACHE / "gaia_source_fill.parquet"
    need = c[c[["ra", "parallax", "phot_g_mean_mag", "bp_rp"]].isna().any(axis=1) |
             c.a_g_used.isna()].source_id.unique()
    have = pd.read_parquet(path) if path.exists() else pd.DataFrame(columns=["source_id"] + cols)
    todo = np.setdiff1d(need, have.source_id.to_numpy(np.int64))
    if len(todo):
        import pyvo
        from astropy.table import Table
        svc = pyvo.dal.TAPService("https://gaia.ari.uni-heidelberg.de/tap")
        q = (f"SELECT g.source_id, {', '.join('g.' + x for x in cols)} FROM TAP_UPLOAD.ids AS u "
             "JOIN gaiadr3.gaia_source AS g ON g.source_id = u.source_id")
        r = svc.run_sync(q, uploads={"ids": Table({"source_id": todo.astype(np.int64)})}).to_table().to_pandas()
        have = pd.concat([have, r], ignore_index=True)
        CACHE.mkdir(parents=True, exist_ok=True)
        have.to_parquet(path)
    h = have.set_index("source_id")
    for col, src in [("ra", "ra"), ("dec", "dec"), ("parallax", "parallax"), ("phot_g_mean_mag", "phot_g_mean_mag"),
                     ("bp_rp", "bp_rp"), ("ebpminrp_gspphot", "ebpminrp_gspphot"), ("a_g_used", "ag_gspphot")]:
        if col not in c:
            c[col] = np.nan
        fill = c.source_id.map(h[src]) if src in h else np.nan
        c[col] = c[col].fillna(fill)
    c["a_g_used"] = c.a_g_used.fillna(0.0)
    c["ebpminrp_gspphot"] = c.ebpminrp_gspphot.fillna(0.0)
    return c


# ---------------------------------------------------------------------------
# eRODat queries (cached on disk; safe to re-run)
# ---------------------------------------------------------------------------
def _cone(sid: int, ra: float, dec: float, session) -> list:
    path = CACHE / "cone" / f"{sid}.json"
    if path.exists():
        return json.loads(path.read_text())
    for attempt in range(4):
        try:
            r = session.get(CONE_URL, params={"CAT": "DR2_Main", "RA": f"{ra:.7f}", "DEC": f"{dec:.7f}",
                                              "SR": f"{SEARCH_RADIUS_DEG:.6f}"}, headers=UA, timeout=60)
            r.raise_for_status()
            rows = r.json()
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(rows))
            return rows
        except Exception:
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"cone search failed for {sid}")


def match(rows: list, ra: float, dec: float):
    """Nearest DR2 source inside 3*sqrt(pos_err^2 + 1") and < 20"; None if none."""
    if not rows:
        return None
    r = pd.DataFrame(rows)
    cosd = np.cos(np.radians(dec))
    r["sep"] = np.hypot((r.ra - ra) * cosd, r.dec - dec) * 3600
    r["lim"] = np.minimum(3 * np.sqrt(r.pos_err.astype(float)**2 + SYS_ARCSEC**2), MAX_SEP_ARCSEC)
    r = r[r.sep < r.lim].sort_values("sep")
    return None if r.empty else r.iloc[0]


def detections(c: pd.DataFrame, workers: int = 4) -> pd.DataFrame:
    import requests
    s = requests.Session()
    cov = c[c.covered]
    with ThreadPoolExecutor(workers) as ex:
        res = list(ex.map(lambda t: _cone(int(t.source_id), t.ra, t.dec, s), cov.itertuples()))
    out = []
    for t, rows in zip(cov.itertuples(), res):
        m = match(rows, t.ra, t.dec)
        rec = {"source_id": t.source_id, "detected": m is not None, "n_within_30": len(rows)}
        if m is not None:
            fl = lambda v: float(v) if v is not None else float("nan")      # some catalogue fields can be null
            rec.update(iauname=m.iauname, sep_arcsec=m.sep, pos_err=fl(m.pos_err), det_like=fl(m.det_like_0),
                       flux=fl(m.ml_flux_1), flux_err=fl(m.ml_flux_err_1), cts=fl(m.ml_cts_1),
                       exp_s=fl(m.ml_exp_1), flag_opt=int(m.flag_opt) if m.flag_opt is not None else -1,
                       ext_like=fl(m.ext_like))
        out.append(rec)
    return pd.DataFrame(out)


def upper_limits(c: pd.DataFrame, band: str = "024") -> pd.DataFrame:
    """UL_B (erg/s/cm^2, 3 sigma) for the given positions, via the multi-position API; cached."""
    import requests
    path = CACHE / f"ul_{band}.parquet"
    have = pd.read_parquet(path) if path.exists() else pd.DataFrame(columns=["source_id"])
    todo = c[~c.source_id.isin(have.source_id)]
    parts = [have]
    for k in range(0, len(todo), 5000):
        chunk = todo.iloc[k:k + 5000]
        q = [{"ra": float(t.ra), "dec": float(t.dec), "band": band, "dr_survey": "DR2_eRASSc3"} for t in chunk.itertuples()]
        r = requests.post(UL_URL, json=q, headers=UA, timeout=600)
        r.raise_for_status()
        js = r.json()
        if js.get("error") not in (None, "None"):
            raise RuntimeError(js["error"])
        lim = pd.DataFrame(js["limits"])
        lim.insert(0, "source_id", chunk.source_id.to_numpy())
        parts.append(lim)
    out = pd.concat(parts, ignore_index=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    out.to_parquet(path)
    return out


# ---------------------------------------------------------------------------
def run() -> pd.DataFrame:
    c = sample()
    det = detections(c)
    ul = upper_limits(c[c.covered], band="024")
    ul = ul[["source_id"] + [x for x in ("UL_B", "UL_S", "Exposure", "Flag_pos", "de_sky") if x in ul]]
    ul = ul.rename(columns={"UL_B": "ul_b", "UL_S": "ul_s", "Exposure": "ul_exp_s", "Flag_pos": "ul_flag_pos"})
    hard = upper_limits(c[c.covered], band="023")[["source_id", "UL_B"]].rename(columns={"UL_B": "ul_hard_2p3_5"})
    out = c.merge(det, on="source_id", how="left").merge(ul, on="source_id", how="left").merge(hard, on="source_id", how="left")
    out["detected"] = out.detected.fillna(False).astype(bool)
    out["lbol"] = lbol_erg_s(out.phot_g_mean_mag, out.parallax, out.a_g_used,
                             out.bp_rp - out.ebpminrp_gspphot)
    out["lx"] = np.where(out.detected, lx_erg_s(out.flux, out.parallax), np.nan)
    out["lx_ul"] = np.where(out.covered & ~out.detected, lx_erg_s(out.ul_b, out.parallax), np.nan)
    out["log_lx_lbol"] = np.log10(out.lx / out.lbol)
    out["log_lx_lbol_ul"] = np.log10(out.lx_ul / out.lbol)
    out.to_csv(OUT, index=False)
    return out


def main() -> None:
    out = run()
    print(f"wrote {OUT}: {len(out)} sources, {out.covered.sum()} in the eROSITA-DE footprint, "
          f"{out.detected.sum()} detected")
    print(out.groupby("sets").agg(n=("source_id", "size"), covered=("covered", "sum"),
                                  detected=("detected", "sum")).to_string())


if __name__ == "__main__":
    main()
