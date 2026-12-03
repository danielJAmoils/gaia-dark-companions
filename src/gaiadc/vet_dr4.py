"""Fast vetting of NEW Gaia DR4 dark-companion candidates (phase 2; not part of the preregistration).

Run on DR4 day, after `dr4_runner fetch` works (so the DR4 TAP URL and table names are known):

    PYTHONPATH=src python -m gaiadc.vet_dr4 --tap <DR4 TAP url> [--fm-min 0.2] [--xray]

Steps
1. DR4 query, server side: astrometric orbits (Orbital, AstroSpectroSB1) with a photocentre mass function
   f_M = (a0/plx)^3 / P_yr^2 >= fm_min (Msun) and significance >= 5. A 1.4 Msun dark companion of a
   1 Msun star has f_M = 0.48, so fm_min = 0.2 is deliberately inclusive.
2. DR4 -> DR3 counterpart via gaiadr4.dr3_neighbourhood (same matching rule as the preregistered scoring).
3. DR3 side (ARI mirror; these queries already work): photometry and GSP-Phot extinction from
   gaiadr3.gaia_source, and 2MASS/AllWISE photometry (giant_mass.fetch_ir_photometry). DR4 extinction
   moved to astrophysical_parameters, so DR3 values are used to avoid depending on an unseen schema.
4. vet(): every check below is computed per star, nothing is thrown away. The output is a ranked table.
   * m1_ms, dm_ms, m2_dark: the frozen method, with the DR4 parallax and orbit.
   * giant (dm_ms < -2): asteroseismic-calibrated M1 (giant_mass, IR CMD + RJCE) -> m2_cal.
   * simon_cut: significance >= 10 and gof <= 4 (Simon et al. 2026: in DR3 this kept BH1, BH2 and NS1 and
     removed all but one false > 2 Msun orbit). DR4's `gof` is described as "goodness of fit in the
     Hipparcos sense" (draft data model), as DR3's goodness_of_fit (F2) was; the same scale is ASSUMED.
   * AstroSpectroSB1 luminous-companion ratio r = a0 sin i / a1 sin i, with a1 sin i = K P sqrt(1-e^2)/(2 pi)
     (DR4 gives K = semi_amplitude_primary instead of DR3's C, H). Errors are propagated WITHOUT the
     correlation vector (approximate); z < -3 means luminous.
   * known: in our frozen DR3 file, El-Badry 2026 tables, Muller-Horn 2026 lists.
   * optional --xray: eRASS:3 detection or 0.2-2.3 keV upper limit (triage_erass3).
"""
from __future__ import annotations

import argparse
import glob

import numpy as np
import pandas as pd

from gaiadc.paths import DATA_DIR, REPO_ROOT

OUT_DIR = DATA_DIR / "dr4" / "vetting"
SOL_TYPES = ("Orbital", "AstroSpectroSB1")
AU_KM = 1.495978707e8
DAY_S = 86400.0
SIMON_SIG_MIN, SIMON_GOF_MAX = 10.0, 4.0


def build_query(fm_min: float = 0.2, sig_min: float = 5.0, orbit_table: str = "gaiadr4.nss_two_body_orbit") -> str:
    types = ", ".join(f"'{t}'" for t in SOL_TYPES)
    return (
        "SELECT o.source_id, o.solution_type, o.period, o.period_error, o.eccentricity, o.eccentricity_error, "
        "o.semi_major_axis, o.semi_major_axis_error, o.inclination, o.inclination_error, o.parallax, "
        "o.parallax_error, o.significance, o.gof, o.semi_amplitude_primary, o.semi_amplitude_primary_error "
        f"FROM {orbit_table} AS o WHERE o.solution_type IN ({types}) AND o.parallax > 0 "
        f"AND o.significance >= {sig_min} "
        f"AND POWER(o.semi_major_axis / o.parallax, 3) / POWER(o.period / 365.25, 2) >= {fm_min}")


# --------------------------------------------------------------------------- pure physics (tested offline)
def a1sini_mas(k_kms, period_d, ecc, parallax_mas):
    """Primary's orbit from the RV semi-amplitude: a1 sin i = K P sqrt(1-e^2) / (2 pi), in AU, times parallax."""
    au = np.asarray(k_kms, float) * np.asarray(period_d, float) * DAY_S * np.sqrt(1 - np.asarray(ecc, float) ** 2) \
        / (2 * np.pi) / AU_KM
    return au * np.asarray(parallax_mas, float)


def luminous_ratio(df: pd.DataFrame) -> pd.DataFrame:
    """r = a0 sin i / a1 sin i for rows with a K; naive (uncorrelated) error propagation."""
    inc = np.radians(df["inclination"].to_numpy(float))
    a0s = df["semi_major_axis"].to_numpy(float) * np.sin(inc)
    a1s = a1sini_mas(df["semi_amplitude_primary"], df["period"], df["eccentricity"], df["parallax"])
    r = a0s / a1s
    rel = np.sqrt(np.nan_to_num(df["semi_major_axis_error"] / df["semi_major_axis"]) ** 2
                  + np.nan_to_num(df["semi_amplitude_primary_error"] / df["semi_amplitude_primary"]) ** 2
                  + np.nan_to_num(df["parallax_error"] / df["parallax"]) ** 2
                  + np.nan_to_num(df["period_error"] / df["period"]) ** 2)
    sig = r * rel
    with np.errstate(invalid="ignore", divide="ignore"):
        z = (r - 1) / sig
    return pd.DataFrame({"r_a0a1": r, "r_a0a1_err": sig, "z_a0a1": z}, index=df.index)


def vet(df: pd.DataFrame, ref_ir: pd.DataFrame | None = None) -> pd.DataFrame:
    """df: one row per DR4 orbit with the orbit columns of build_query plus DR3 photometry
    (phot_g_mean_mag, bp_rp, ag_gspphot, ebpminrp_gspphot) and optionally j_m, h_m, k_m, w2mpro.
    Returns df with the vetting columns added and a ranking column."""
    from gaiadc import giant_mass as gm
    from gaiadc.physics import astrometric_mass_function, companion_mass_dark
    from gaiadc.primary_mass import primary_mass_table
    t = df.copy()
    t = pd.concat([t, primary_mass_table(t)], axis=1)          # uses DR4 parallax
    t["f_m"] = astrometric_mass_function(t.semi_major_axis.to_numpy(float), t.parallax.to_numpy(float),
                                         t.period.to_numpy(float))
    t["m2_dark"] = companion_mass_dark(t.f_m, t.m1_ms)
    t["giant"] = t.dm_ms < gm.GIANT_DM_MS
    t["m1_cal"] = t.m1_ms
    t["m1_cal_lo"] = t["m1_cal_hi"] = np.nan
    t["calib_status"] = np.where(t.giant, "giant_no_ir", "dwarf_unchanged")
    if ref_ir is not None and {"j_m", "h_m", "k_m", "w2mpro"} <= set(t.columns) and t.giant.any():
        t = pd.concat([t, gm.ir_cmd(t)], axis=1)
        cal = gm.calibrated_m1(t, ref_ir, space="ir")
        g = t.giant & cal.knn_dist.notna()
        t.loc[g, ["m1_cal", "m1_cal_lo", "m1_cal_hi"]] = cal.loc[g, ["m1_cal", "m1_cal_lo", "m1_cal_hi"]].to_numpy()
        t.loc[g, "calib_status"] = np.where(cal.loc[g, "knn_dist"] <= gm.COVERAGE_DIST, "giant_calibrated",
                                           "giant_outside_coverage")
    t["m2_cal"] = companion_mass_dark(t.f_m, t.m1_cal)
    t["m2_cal_lo"] = companion_mass_dark(t.f_m, t.m1_cal_lo)
    t["simon_cut"] = (t.significance >= SIMON_SIG_MIN) & (t.gof <= SIMON_GOF_MAX)
    t = pd.concat([t, luminous_ratio(t)], axis=1)
    t.loc[t.solution_type != "AstroSpectroSB1", ["r_a0a1", "r_a0a1_err", "z_a0a1"]] = np.nan
    t["luminous_flag"] = t.z_a0a1 < -3
    # ranking: survivors first (quality cut passed, not luminous), then by calibrated companion mass
    # giants need the asteroseismic M1 to pass (giant_no_ir / giant_outside_coverage keep an inflated M1)
    t["vet_pass"] = t.simon_cut & ~t.luminous_flag & t.calib_status.isin(["dwarf_unchanged", "giant_calibrated"])
    return t.sort_values(["vet_pass", "m2_cal"], ascending=[False, False])


def known_lists() -> pd.DataFrame:
    """DR3 source_ids already studied: our frozen file (with subset), El-Badry 2026 tables, Muller-Horn 2026."""
    rows = []
    fz = pd.read_csv(REPO_ROOT / "predictions" / "dr3_frozen.csv", usecols=["source_id", "subset", "m2_dark"])
    rows.append(fz.assign(known="frozen_dr3_orbit").rename(columns={"m2_dark": "m2_dark_dr3"})[
        ["source_id", "known", "subset", "m2_dark_dr3"]])
    for f in sorted(glob.glob(str(DATA_DIR / "external" / "elbadry2026" / "data_release" / "tables" / "*.csv"))):
        t = pd.read_csv(f)
        col = next((c for c in t.columns if "source_id" in c.lower()), None)
        if col:
            rows.append(pd.DataFrame({"source_id": pd.to_numeric(t[col], errors="coerce").dropna().astype("int64"),
                                      "known": "ElBadry2026:" + f.replace("\\", "/").split("/")[-1][:6]}))
    for name in ("RGB", "MS"):
        f = DATA_DIR / "external" / "mullerhorn2026" / f"{name}.csv"
        if f.exists():
            rows.append(pd.DataFrame({"source_id": pd.read_csv(f).source_id, "known": f"MullerHorn2026:{name}"}))
    k = pd.concat(rows, ignore_index=True)
    agg = k.groupby("source_id").agg(known=("known", lambda s: "+".join(sorted(set(s)))),
                                     subset=("subset", "first"), m2_dark_dr3=("m2_dark_dr3", "first"))
    return agg.reset_index().rename(columns={"source_id": "dr3_source_id"})


# --------------------------------------------------------------------------- network steps (DR4 day)
def fetch_dr4(tap_url: str, fm_min: float, sig_min: float = 5.0) -> pd.DataFrame:
    import pyvo
    from astropy.table import Table
    from gaiadc import dr4_runner as dr
    from gaiadc import score_dr4 as sc
    esa = tap_url == "esa"
    if esa:
        from gaiadc import esa_archive
        run = lambda q, up=None: esa_archive.run(q, upload=up)
    else:
        svc = pyvo.dal.TAPService(tap_url)
        def run(q, up=None):
            if up is None:
                job = svc.submit_job(q, maxrec=2_000_000)
                job.run(); job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=7200); job.raise_if_error()
                return job.fetch_result().to_table().to_pandas()
            return svc.run_sync(q, uploads={"ids": up}, maxrec=10 * len(up) + 10).to_table().to_pandas()
    raw_cache = OUT_DIR / "dr4_highfm_orbits_raw.parquet"
    if raw_cache.exists():
        o = pd.read_parquet(raw_cache)
    else:
        parts = []
        for tag, table in dr.ORBIT_TABLES.items():       # main table and nss_two_body_orbit_supp (Sect. 9.4)
            parts.append(run(build_query(fm_min, sig_min, table)).assign(orbit_table=tag))
            print(f"[vet] {tag}: {len(parts[-1])} orbits", flush=True)
        o = pd.concat(parts, ignore_index=True)
    for c in o.select_dtypes(include=["object"]).columns:
        o[c] = o[c].map(lambda v: v.decode() if isinstance(v, bytes) else v)
    print(f"[vet] DR4 orbits with f_M >= {fm_min}: {len(o)}", flush=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    o.to_parquet(OUT_DIR / "dr4_highfm_orbits_raw.parquet")      # cache before the slow steps
    ids = Table({"source_id": o.source_id.astype("int64").to_numpy()})
    q = ("SELECT n.source_id, n.dr3_source_id, n.angular_distance, n.magnitude_difference FROM TAP_UPLOAD.ids AS u "
         f"JOIN {dr.NEIGH_TABLE} AS n ON n.source_id = u.source_id")
    neigh = run(q, ids)
    # sc.match_dr4 returns one DR4 counterpart per DR3 source (index = DR3 id, column 'dr4_source_id')
    m = sc.match_dr4(neigh).reset_index()
    m.columns = ["dr3_source_id", "source_id"] + list(m.columns[2:])
    # nullable integers: a left merge with missing matches would otherwise turn the 19-digit ids into float64
    # and corrupt them (bug found 3 Dec 2026: 17 of DPAC's 26 BHs silently lost their DR3 photometry)
    m["dr3_source_id"] = m["dr3_source_id"].astype("Int64")
    o["source_id"] = o["source_id"].astype("int64")
    out = o.merge(m[["source_id", "dr3_source_id"]], on="source_id", how="left")
    assert out["dr3_source_id"].dtype == "Int64"
    return out


def fetch_dr3_side(dr3_ids, use_esa: bool = False, with_ir: bool = True) -> pd.DataFrame:
    import pyvo
    from astropy.table import Table
    from gaiadc import giant_mass as gm
    ids = np.unique(np.asarray([i for i in dr3_ids if pd.notna(i)], dtype=np.int64))
    svc = pyvo.dal.TAPService(gm.ARI_TAP)
    q = ("SELECT u.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.ag_gspphot, g.ebpminrp_gspphot, g.ruwe "
         "FROM TAP_UPLOAD.ids AS u JOIN gaiadr3.gaia_source AS g ON g.source_id = u.source_id")
    if use_esa:
        from gaiadc import esa_archive
        parts = []
        for k in range(0, len(ids), 5000):          # per-chunk cache so a restart resumes
            f = OUT_DIR / "phot_parts" / f"phot_{k // 5000:03d}.parquet"
            f.parent.mkdir(parents=True, exist_ok=True)
            if not f.exists():
                esa_archive.run(q, upload=Table({"source_id": ids[k:k + 5000]})).to_parquet(f)
            parts.append(pd.read_parquet(f))
            print(f"[vet] DR3 photometry {min(k + 5000, len(ids))}/{len(ids)}", flush=True)
    else:
        parts = [svc.run_sync(q, uploads={"ids": Table({"source_id": ids[k:k + 5000]})}, maxrec=6000).to_table().to_pandas()
                 for k in range(0, len(ids), 5000)]
    ph = pd.concat(parts, ignore_index=True)
    if not with_ir:
        return ph.rename(columns={"source_id": "dr3_source_id"})
    # the cache is keyed on the exact ID list: fetch_ir_photometry returns any existing cache file as is
    import hashlib
    key = hashlib.sha1(ids.tobytes()).hexdigest()[:12]
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ir = gm.fetch_ir_photometry(ids, OUT_DIR / f"ir_photometry_{key}.parquet", use_esa=use_esa)[
        ["source_id", "j_m", "h_m", "k_m", "w2mpro"]]
    return ph.merge(ir, on="source_id", how="left").rename(columns={"source_id": "dr3_source_id"})


def xray(t: pd.DataFrame) -> pd.DataFrame:
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from gaiadc import triage_erass3 as te
    c = t[["dr3_source_id", "ra", "dec", "parallax"]].dropna(subset=["ra", "dec"]).rename(
        columns={"dr3_source_id": "source_id"})
    c["covered"] = SkyCoord(ra=c.ra.values * u.deg, dec=c.dec.values * u.deg).galactic.l.deg > te.FOOTPRINT_L_MIN
    det = te.detections(c)
    ul = te.upper_limits(c[c.covered])
    out = c.merge(det, on="source_id", how="left")
    if len(ul) and "UL_B" in ul:
        out = out.merge(ul[["source_id", "UL_B"]], on="source_id", how="left")
    for col in ("flux", "UL_B"):          # absent when nothing is detected / nothing is covered
        if col not in out:
            out[col] = np.nan
    out["detected"] = out["detected"].fillna(False).astype(bool)
    out["lx"] = np.where(out.detected, te.lx_erg_s(out.flux, out.parallax), np.nan)
    out["lx_ul"] = np.where(out.covered & ~out.detected, te.lx_erg_s(out.UL_B, out.parallax), np.nan)
    return out[["source_id", "covered", "detected", "lx", "lx_ul"]].rename(columns={"source_id": "dr3_source_id"})


def main() -> None:
    """Two-stage run (3 Dec 2026): cheap frozen-method masses for every high-f_M DR4 orbit, then the expensive
    IR (giant calibration) and X-ray steps only for stars whose companion could be >= M2_STAGE2 Msun.
    The giant calibration can only lower M1 (and so M2), so nothing above the threshold is lost."""
    from gaiadc import giant_mass as gm
    ap = argparse.ArgumentParser()
    ap.add_argument("--tap", required=True)
    ap.add_argument("--fm-min", type=float, default=0.2)
    ap.add_argument("--m2-stage2", type=float, default=1.3)
    ap.add_argument("--giant-fm-min", type=float, default=0.4)
    ap.add_argument("--xray", action="store_true")
    a = ap.parse_args()
    esa = a.tap == "esa"
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cache = OUT_DIR / "dr4_highfm_orbits.parquet"
    if cache.exists():
        o = pd.read_parquet(cache)
    else:
        o = fetch_dr4(a.tap, a.fm_min)
        o.to_parquet(cache)
    print(f"[vet] stage 1: {len(o)} orbits", flush=True)
    phot_cache = OUT_DIR / "dr3_photometry.parquet"
    if phot_cache.exists():
        d3 = pd.read_parquet(phot_cache)
    else:
        d3 = fetch_dr3_side(o.dr3_source_id, use_esa=esa, with_ir=False)
        d3.to_parquet(phot_cache)
    t = vet(o.merge(d3, on="dr3_source_id", how="left"))
    # dwarfs: frozen-method m2 >= threshold. Giants (dm_ms < -2, on or off the MS table): require f_M >= 0.4 Msun,
    # the f_M of a 1.3 Msun dark companion around a 1.0 Msun primary (calibrated giant M1 ~1.0-1.5; 3 Dec 2026).
    giant = t.dm_ms < gm.GIANT_DM_MS
    sel = (~giant & (t.m2_dark >= a.m2_stage2)) | (giant & (t.f_m >= a.giant_fm_min))
    print(f"[vet] stage 1 done: dwarfs m2_dark >= {a.m2_stage2}: {int((~giant & (t.m2_dark >= a.m2_stage2)).sum())}; "
          f"giants f_M >= {a.giant_fm_min}: {int((giant & (t.f_m >= a.giant_fm_min)).sum())}; stage 2: {int(sel.sum())}", flush=True)
    t.to_parquet(OUT_DIR / "dr4_stage1.parquet")
    s2 = t[sel][list(o.columns) + [c for c in d3.columns if c != "dr3_source_id"]].copy()
    ids = np.unique(s2.dr3_source_id.dropna().astype("int64"))
    import hashlib
    key = hashlib.sha1(ids.tobytes()).hexdigest()[:12]
    ir = gm.fetch_ir_photometry(ids, OUT_DIR / f"ir_photometry_{key}.parquet", use_esa=esa)[
        ["source_id", "j_m", "h_m", "k_m", "w2mpro"]].rename(columns={"source_id": "dr3_source_id"})
    v2 = vet(s2.merge(ir, on="dr3_source_id", how="left"), gm.reference_ir())
    v2 = v2.merge(known_lists(), on="dr3_source_id", how="left")
    v2["new_in_dr4"] = v2.known.isna() | ~v2.known.fillna("").str.contains("frozen_dr3_orbit")
    v2.to_csv(OUT_DIR / "dr4_vetted_noxray.csv", index=False)
    if a.xray:
        xr = v2[v2.vet_pass & (v2.m2_cal >= a.m2_stage2)]
        print(f"[vet] X-ray for {len(xr)} passing candidates", flush=True)
        v2 = v2.merge(xray(xr), on="dr3_source_id", how="left")
    out = OUT_DIR / "dr4_vetted.csv"
    v2.to_csv(out, index=False)
    s = v2[v2.vet_pass]
    print(f"[vet] stage 2: {len(v2)}; pass quality+luminous+coverage: {len(s)}; m2_cal >= 1.4: "
          f"{int((s.m2_cal >= 1.4).sum())}, >= 3: {int((s.m2_cal >= 3).sum())}; new in DR4: "
          f"{int((s.new_in_dr4 & (s.m2_cal >= 1.4)).sum())}", flush=True)
    print("[vet] wrote", out)


if __name__ == "__main__":
    main()
