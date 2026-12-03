"""Calibrate photometric primary masses of GIANTS against asteroseismology.

Why: `primary_mass.py` assumes every primary is a main-sequence star. A giant
is far brighter than a dwarf of the same mass, so reading its mass off the
dwarf sequence gives too large an M1 (and therefore too large a dark-companion
M2). Gaia BH2 (measured 1.07 Msun) gets 2.02 this way, and 2.60 from Gaia FLAME.
One star is not a calibration, so here we use thousands of Kepler red giants
with asteroseismic masses.

Truth sample: APOKASC-3 (Pinsonneault et al. 2025, ApJS 276, 69; VizieR
J/ApJS/276/69, table4 "Catalog of recommended stellar properties"). Verified
in the paper (arXiv:2410.00102v1, Sect. 3.3.1 and Sect. 2.2):
  * `Mass` is the asteroseismic scaling-relation mass on the Garstec+Mosser
    f_Dnu scale, the catalogue's base case;
  * `CatTab` Gold = >= 5 valid measurements of both Dnu and numax; Silver =
    both detected, larger uncertainties; "Detect" = numax only (no mass);
  * `EvolSt` = RGB / RC (red clump) / ... from asteroseismology or spectroscopy
    (`EvolSrc`);
  * `GaiaDR3` = Gaia DR3 source_id, given in the table (no positional match).
Not independent of Gaia at the few-% level: the numax zero-point is set using
Gaia radii (paper Sect. 3.2). That cannot produce a factor-2 bias.

Calibrated M1 (exploratory, phase 2): for a star with dm_ms < GIANT_DM_MS,
M1 = median asteroseismic mass of its K nearest APOKASC-3 Gold/Silver
neighbours (parallax S/N > 10) in a dereddened CMD, with the 16-84% range as
its uncertainty. Dwarfs (dm_ms >= GIANT_DM_MS) keep the frozen m1_ms.

Default CMD = near-infrared, M_Ks vs (J-Ks)_0 (`space="ir"`), dereddened star
by star with RJCE (H - W2). Why not Gaia G, Bp-Rp: 469 of the 879 giant
candidates have no GSP-Phot extinction, so their optical CMD position is wrong
(too red and too faint). Ks is ~7x less affected by dust than G, and RJCE needs
no dust map. The Gaia space is kept for comparison (`space="gaia"`).

A star is "in coverage" if its k-th neighbour distance is <= COVERAGE_DIST, the
99th percentile of the same distance for the reference stars themselves.

Run: PYTHONPATH=src python -m gaiadc.giant_mass   (needs the cached downloads)
"""
from __future__ import annotations

import io

import numpy as np
import pandas as pd

from gaiadc.paths import DATA_DIR
from gaiadc.primary_mass import load_main_sequence, primary_mass_table

APOKASC_DIR = DATA_DIR / "external" / "apokasc3"
APOKASC_TSV = APOKASC_DIR / "table4.tsv"
APOKASC_GAIA = APOKASC_DIR / "gaia_dr3.parquet"
VIZIER_URL = ("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/276/69/table4"
              "&-out.max=unlimited&-out.all")

GIANT_DM_MS = -2.0      # same giant definition as prereg Sect. 9.1
K_NEIGHBOURS = 50


def load_apokasc3(path=APOKASC_TSV) -> pd.DataFrame:
    """Parse the VizieR TSV (comment lines, header, units line, dashes line)."""
    lines = [l for l in open(path, encoding="utf-8") if not l.startswith("#") and l.strip()]
    t = pd.read_csv(io.StringIO("".join([lines[0]] + lines[3:])), sep="\t")
    t.columns = t.columns.str.strip()
    for c in ("EvolSt", "EvolSrc", "CatTab"):
        t[c] = t[c].astype("string").str.strip()
    for c in ("Mass", "e_Mass", "Radius", "loggSeis", "Teff", "[Fe/H]"):
        t[c] = pd.to_numeric(t[c], errors="coerce")
    t["GaiaDR3"] = pd.to_numeric(t["GaiaDR3"], errors="coerce").astype("Int64")
    return t


def truth_sample(ak: pd.DataFrame, gaia: pd.DataFrame, ms: pd.DataFrame | None = None) -> pd.DataFrame:
    """APOKASC-3 Gold+Silver with masses, joined to Gaia DR3, with m1_ms and dm_ms
    computed exactly as for the orbits (gaia_source parallax here)."""
    ms = load_main_sequence() if ms is None else ms
    ok = ak["CatTab"].isin(["Gold", "Silver"]) & ak["Mass"].notna() & ak["GaiaDR3"].notna()
    t = ak[ok].assign(source_id=ak.loc[ok, "GaiaDR3"].astype("int64"))
    g = gaia.drop(columns=["teff_gspphot"], errors="ignore")   # keep APOKASC Teff unambiguous
    t = t.merge(g, on="source_id", how="inner", validate="many_to_one")
    pm = primary_mass_table(t, ms)
    t = pd.concat([t.reset_index(drop=True), pm.reset_index(drop=True)], axis=1)
    t["bp_rp0"] = t["bp_rp"] - t["ebpminrp_gspphot"].fillna(0.0)
    t["plx_snr"] = t["parallax"] / t["parallax_error"]
    return t


ARI_TAP = "https://gaia.ari.uni-heidelberg.de/tap"
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP"


def fetch_ir_photometry(source_ids, cache, chunk: int = 1000, use_esa: bool = False) -> pd.DataFrame:
    """2MASS J,H,Ks and AllWISE W2 for Gaia DR3 source_ids.

    Identity comes from Gaia's own cross-match (gaiadr3.tmass_psc_xsc_best_neighbour,
    gaiadr3.allwise_best_neighbour, ARI mirror). Photometry comes from IRSA
    (fp_psc, allwise_p3as_psd) by a 3" cone around the Gaia position moved back to
    J2000.0 with the proper motion; we keep only the row whose designation equals
    Gaia's best-neighbour ID (the 2MASS designation has no 'J' prefix; AllWISE has one).
    """
    import pyvo
    from astropy.table import Table
    cache = __import__("pathlib").Path(cache)
    if cache.exists():
        return pd.read_parquet(cache)
    ids = np.unique(np.asarray(source_ids, dtype=np.int64))
    ari, irsa = pyvo.dal.TAPService(ARI_TAP), pyvo.dal.TAPService(IRSA_TAP)
    # Three separate inner joins: one query with two LEFT OUTER JOINs hung for > 20 min
    # on the ARI mirror (27 Nov 2026), while each join alone takes ~1 s per 2,000 ids.
    queries = {
        "gs": "SELECT u.source_id, g.ra, g.dec, g.pmra, g.pmdec FROM TAP_UPLOAD.ids AS u "
              "JOIN gaiadr3.gaia_source AS g ON g.source_id = u.source_id",
        "tm": "SELECT u.source_id, t.original_ext_source_id AS tmass_id FROM TAP_UPLOAD.ids AS u "
              "JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS t ON t.source_id = u.source_id",
        "aw": "SELECT u.source_id, w.original_ext_source_id AS allwise_id FROM TAP_UPLOAD.ids AS u "
              "JOIN gaiadr3.allwise_best_neighbour AS w ON w.source_id = u.source_id",
    }
    got = {}
    for name, q in queries.items():
        parts = []
        for k in range(0, len(ids), 5000):
            up = Table({"source_id": ids[k:k + 5000]})
            if use_esa:     # authenticated ESA archive (same gaiadr3 tables); see gaiadc.esa_archive
                from gaiadc import esa_archive
                parts.append(esa_archive.run(q, upload=up))
            else:
                parts.append(ari.run_sync(q, uploads={"ids": up}, maxrec=10_000).to_table().to_pandas())
        got[name] = pd.concat(parts, ignore_index=True)
        print(f"[ir] ARI {name}: {len(got[name])} rows", flush=True)
    pos = (got["gs"].merge(got["tm"].drop_duplicates("source_id"), on="source_id", how="left")
           .merge(got["aw"].drop_duplicates("source_id"), on="source_id", how="left"))
    for c in ("tmass_id", "allwise_id"):
        pos[c] = pos[c].map(lambda x: x.decode() if isinstance(x, bytes) else x).astype("string").str.strip()
    # Gaia positions are at epoch J2016.0; move them back 16 yr (pm in mas/yr).
    dt = -16.0
    cosd = np.cos(np.radians(pos["dec"]))
    pos["ra2000"] = pos["ra"] + dt * pos["pmra"].fillna(0) / 3.6e6 / cosd
    pos["dec2000"] = pos["dec"] + dt * pos["pmdec"].fillna(0) / 3.6e6
    q_tm = ("SELECT u.source_id, p.designation, p.j_m, p.j_msigcom, p.h_m, p.h_msigcom, "
            "p.k_m, p.k_msigcom, p.ph_qual, p.cc_flg FROM fp_psc p, TAP_UPLOAD.u u WHERE "
            "CONTAINS(POINT('ICRS', p.ra, p.dec), CIRCLE('ICRS', u.ra_in, u.dec_in, 0.000833)) = 1")
    q_w = ("SELECT u.source_id, w.designation, w.w2mpro, w.w2sigmpro, w.ph_qual AS w_ph_qual, "
           "w.cc_flags FROM allwise_p3as_psd w, TAP_UPLOAD.u u WHERE "
           "CONTAINS(POINT('ICRS', w.ra, w.dec), CIRCLE('ICRS', u.ra_in, u.dec_in, 0.000833)) = 1")
    out = {}
    for name, q, idcol in (("tm", q_tm, "tmass_id"), ("w", q_w, "allwise_id")):
        sel = pos[pos[idcol].notna()]
        rows = []
        for k in range(0, len(sel), chunk):
            s = sel.iloc[k:k + chunk]
            up = Table({"source_id": s["source_id"].to_numpy(np.int64),
                        "ra_in": s["ra2000"].to_numpy(), "dec_in": s["dec2000"].to_numpy()})
            part_f = cache.parent / (cache.stem + "_parts") / f"{name}_{k // chunk:04d}.parquet"
            part_f.parent.mkdir(parents=True, exist_ok=True)
            if part_f.exists():
                rows.append(pd.read_parquet(part_f))
            else:
                import time
                for attempt in range(6):        # IRSA drops connections under load: retry with backoff
                    try:
                        part = irsa.run_sync(q, uploads={"u": up}, maxrec=20 * chunk).to_table().to_pandas()
                        break
                    except Exception as e:
                        if attempt == 5:
                            raise
                        print(f"[ir] IRSA retry {attempt + 1}: {str(e)[:80]}", flush=True)
                        time.sleep(20 * (attempt + 1))
                part.to_parquet(part_f, index=False)
                rows.append(part)
            print(f"[ir] IRSA {name}: {k + len(s)}/{len(sel)}", flush=True)
        r = pd.concat(rows, ignore_index=True)
        r["designation"] = r["designation"].astype("string").str.strip()
        r = r.merge(sel[["source_id", idcol]], on="source_id")
        out[name] = r[r["designation"] == r[idcol]].drop(columns=["designation", idcol])
        out[name] = out[name].drop_duplicates("source_id")
    res = pos.merge(out["tm"], on="source_id", how="left").merge(out["w"], on="source_id", how="left")
    res.to_parquet(cache, index=False)
    return res


def rjce_aks(h_mag, w2_mag, h_w2_0: float = 0.05):
    """RJCE Ks-band extinction (Majewski+2011 Eq. 1; WISE version in Zasowski+2013 Eq. 1):
    A(Ks) = 0.918 (H - W2 - (H - W2)_0), (H - W2)_0 = 0.05 for WISE. Clipped at 0
    (a negative value is noise around zero extinction)."""
    a = 0.918 * (np.asarray(h_mag, float) - np.asarray(w2_mag, float) - h_w2_0)
    return np.clip(a, 0.0, None)


E_JK_PER_AKS = 1.5   # E(J-Ks) = 1.5 A(Ks), Zasowski+2013 Eq. 1 (from Indebetouw+2005)


def ir_cmd(df: pd.DataFrame) -> pd.DataFrame:
    """Absolute Ks and dereddened J-Ks. Needs k_m, j_m, h_m, w2mpro, parallax [mas]."""
    aks = rjce_aks(df["h_m"], df["w2mpro"])
    plx = df["parallax"].to_numpy(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        mk = np.where(plx > 0, df["k_m"].to_numpy(float) + 5 * np.log10(plx) - 10 - aks, np.nan)
    jk0 = df["j_m"].to_numpy(float) - df["k_m"].to_numpy(float) - E_JK_PER_AKS * aks
    return pd.DataFrame({"a_ks": aks, "m_ks_abs": mk, "jk0": jk0}, index=df.index)


# CMD spaces for the neighbour search: (magnitude column, colour column, colour weight).
# The colour weight sets how many magnitudes 1 mag of colour counts as. It is
# chosen by cross-validation on APOKASC-3 (see PROGRESS.md), not by hand.
SPACES = {
    "gaia": ("m_g_abs", "bp_rp0", 5.0),
    "ir": ("m_ks_abs", "jk0", 5.0),
}


def knn_mass(ref: pd.DataFrame, mag, colour, k: int = K_NEIGHBOURS, space: str = "gaia",
             colour_weight: float | None = None):
    """Median and 16/84th percentiles of the asteroseismic mass of the k nearest
    reference stars in a scaled CMD, plus the distance to the k-th neighbour
    (large = outside the calibrated region). Pure numpy, O(N_ref) per star."""
    mcol, ccol, w = SPACES[space]
    w = w if colour_weight is None else colour_weight
    X = np.column_stack([ref[mcol].to_numpy(float), w * ref[ccol].to_numpy(float)])
    M = ref["Mass"].to_numpy(float)
    good = np.isfinite(X).all(axis=1) & np.isfinite(M)
    X, M = X[good], M[good]
    Q = np.column_stack([np.asarray(mag, float), w * np.asarray(colour, float)])
    out = np.full((len(Q), 4), np.nan)
    for i, q in enumerate(Q):
        if not np.isfinite(q).all():
            continue
        d = np.hypot(*(X - q).T)
        idx = np.argpartition(d, k)[:k]
        out[i, :3] = np.percentile(M[idx], [50, 16, 84])
        out[i, 3] = d[idx].max()
    return pd.DataFrame(out, columns=["m1_cal", "m1_cal_lo", "m1_cal_hi", "knn_dist"])


def calibrated_m1(df: pd.DataFrame, ref: pd.DataFrame, k: int = K_NEIGHBOURS, space: str = "gaia",
                  colour_weight: float | None = None) -> pd.DataFrame:
    """Calibrated primary mass. Needs df columns dm_ms, m1_ms and the CMD columns of
    `space` (for "gaia", bp_rp0 is built from bp_rp - ebpminrp_gspphot if absent).
    Giants (dm_ms < GIANT_DM_MS) get the CMD-neighbour asteroseismic mass; everyone
    else keeps m1_ms unchanged."""
    out = pd.DataFrame(index=df.index)
    giant = (df["dm_ms"] < GIANT_DM_MS).to_numpy()
    out["is_giant"] = giant
    for c in ("m1_cal", "m1_cal_lo", "m1_cal_hi", "knn_dist"):
        out[c] = np.nan
    out.loc[~giant, "m1_cal"] = df.loc[~giant, "m1_ms"]
    if giant.any():
        g = df[giant]
        if space == "gaia" and "bp_rp0" not in g:
            g = g.assign(bp_rp0=g["bp_rp"] - g["ebpminrp_gspphot"].fillna(0.0))
        mcol, ccol, _ = SPACES[space]
        kn = knn_mass(ref, g[mcol], g[ccol], k=k, space=space, colour_weight=colour_weight)
        kn.index = g.index
        out.loc[giant, kn.columns] = kn
    return out


def cv_scatter(ref: pd.DataFrame, space: str, colour_weight: float | None = None,
               k: int = K_NEIGHBOURS, frac: float = 0.2, seed: int = 0) -> dict:
    """Hold out `frac` of the reference stars, predict their masses from the rest.
    Returns median ratio, robust scatter (dex) and the 16-84% coverage."""
    mcol, ccol, _ = SPACES[space]
    r = ref[np.isfinite(ref[mcol]) & np.isfinite(ref[ccol])].reset_index(drop=True)
    te = np.random.default_rng(seed).random(len(r)) < frac
    kn = knn_mass(r[~te], r.loc[te, mcol], r.loc[te, ccol], k=k, space=space, colour_weight=colour_weight)
    m = r.loc[te, "Mass"].to_numpy()
    lr = np.log10(kn["m1_cal"].to_numpy() / m)
    ok = np.isfinite(lr)
    med = np.median(lr[ok])
    return {"n_test": int(ok.sum()), "ratio": float(10 ** med),
            "scatter_dex": float(1.4826 * np.median(np.abs(lr[ok] - med))),
            "cover_16_84": float(np.mean((m >= kn["m1_cal_lo"].to_numpy()) & (m <= kn["m1_cal_hi"].to_numpy())))}


def bias_table(t: pd.DataFrame, by: str, bins=None) -> pd.DataFrame:
    """Median log10(M_method / M_seis) and robust scatter, per bin of `by`."""
    g = pd.cut(t[by], bins) if bins is not None else t[by]
    rows = []
    for key, s in t.groupby(g, observed=True):
        r = {"bin": str(key), "n": len(s)}
        for col in ("m1_ms", "mass_flame"):
            lr = np.log10(s[col] / s["Mass"]).dropna()
            r[f"n_{col}"] = len(lr)
            r[f"ratio_{col}"] = 10 ** lr.median() if len(lr) else np.nan
            r[f"sig_dex_{col}"] = 1.4826 * (lr - lr.median()).abs().median() if len(lr) > 2 else np.nan
        rows.append(r)
    return pd.DataFrame(rows)


COVERAGE_DIST = 0.44   # 99th pct of reference self-kNN distance in the IR space (k=50, w=5), 27 Nov 2026
IR_CACHE = APOKASC_DIR / "ir_photometry.parquet"
OUT_CSV = DATA_DIR.parent / "phase2" / "giant_mass_pre_dr4.csv"


def reference_ir(min_plx_snr: float = 10.0) -> pd.DataFrame:
    """APOKASC-3 Gold+Silver truth sample with the near-IR CMD columns."""
    ref = truth_sample(load_apokasc3(), pd.read_parquet(APOKASC_GAIA))
    ref = ref[ref["plx_snr"] > min_plx_snr]
    ir = pd.read_parquet(IR_CACHE)[["source_id", "j_m", "h_m", "k_m", "w2mpro"]]
    ref = ref.merge(ir, on="source_id", how="left").reset_index(drop=True)
    return pd.concat([ref, ir_cmd(ref)], axis=1)


def candidates_frozen() -> pd.DataFrame:
    """The 1,344 preregistered secondary-test candidates (same selection as
    dr4_runner.secondary), joined to the derived orbit table and IR photometry."""
    p = pd.read_csv(DATA_DIR.parent / "predictions" / "dr3_frozen.csv",
                    usecols=["source_id", "in_primary_analysis", "m2_dark", "veto_implausible", "mass_bin"])
    c = p[p.in_primary_analysis.astype(bool) & (p.m2_dark >= 1.4) & ~p.veto_implausible.astype(bool)]
    d = pd.read_parquet(DATA_DIR / "interim" / "derived.parquet").drop(columns=["m2_dark"])
    ir = pd.read_parquet(IR_CACHE)[["source_id", "j_m", "h_m", "k_m", "w2mpro"]]
    c = c.merge(d, on="source_id", how="left").merge(ir, on="source_id", how="left")
    return pd.concat([c, ir_cmd(c)], axis=1)


def run() -> pd.DataFrame:
    from gaiadc.physics import companion_mass_dark
    ref = reference_ir()
    c = candidates_frozen()
    cal = calibrated_m1(c, ref, space="ir")
    c = pd.concat([c, cal], axis=1)
    for s in ("", "_lo", "_hi"):
        c[f"m2_cal{s}"] = companion_mass_dark(c["f_m"], c[f"m1_cal{s}"] if s else c["m1_cal"])
    c.loc[~c.is_giant, ["m2_cal_lo", "m2_cal_hi"]] = np.nan
    c["giant_status"] = np.select(
        [c.dm_ms.isna(), ~c.is_giant, c.knn_dist.isna(), c.knn_dist > COVERAGE_DIST],
        ["no_dm_ms_unchanged", "dwarf_unchanged", "giant_no_ir_photometry", "giant_outside_coverage"],
        "giant_calibrated")
    cols = ["source_id", "nss_solution_type", "period", "f_m", "dm_ms", "m1_ms", "m2_dark", "mass_bin",
            "giant_status", "m_ks_abs", "jk0", "a_ks", "knn_dist",
            "m1_cal", "m1_cal_lo", "m1_cal_hi", "m2_cal", "m2_cal_lo", "m2_cal_hi"]
    # m2_dark here is the frozen value (from dr3_frozen.csv)
    out = c[cols].sort_values("source_id").reset_index(drop=True)
    out.to_csv(OUT_CSV, index=False, float_format="%.6g", lineterminator="\n")
    return out


if __name__ == "__main__":
    out = run()
    g = out[out.giant_status.str.startswith("giant")]
    print(out.giant_status.value_counts().to_string())
    for lab, s in (("all giants", g), ("calibrated", g[g.giant_status == "giant_calibrated"])):
        print(f"{lab}: n={len(s)}; m2_cal>=1.4: {(s.m2_cal >= 1.4).sum()} "
              f"(lo {(s.m2_cal_lo >= 1.4).sum()}, hi {(s.m2_cal_hi >= 1.4).sum()}); "
              f">=2: {(s.m2_cal >= 2).sum()}; >=3: {(s.m2_cal >= 3).sum()} (hi {(s.m2_cal_hi >= 3).sum()})")
    print("frozen giants: >=2:", (g.m2_dark >= 2).sum(), ">=3:", (g.m2_dark >= 3).sum())
    print("wrote", OUT_CSV)
