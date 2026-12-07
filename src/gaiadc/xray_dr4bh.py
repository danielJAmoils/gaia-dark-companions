"""X-ray constraints on the Gaia DR4 dormant black holes (gaiadr4.bh_two_body_orbit; Gaia Collaboration,
Mazeh et al. 2026, arXiv:2612.04279). EXPLORATORY, phase 2; not part of the preregistration.

Sample: all 126 rows of the DPAC table (solid / uncertain / refuted). The science sample is the 26 "solid"
BHs; uncertain and refuted rows are kept as comparison sets (refuted ones are mostly luminous or spurious
binaries, i.e. an empirical "what does an impostor look like in X-rays" control).

Steps
1. Positions and stellar parameters from gaiadr4.gaia_source (ARI mirror; columns teff, logg, ag, ebpminrp
   verified in TAP_SCHEMA on 6 Dec 2026). Distance from the ORBIT-solution parallax in the DPAC table
   (the single-star gaia_source parallax is biased for these binaries).
2. eROSITA-DE DR2 (eRASS:3, 0.2-2.3 keV): detection within 3*sqrt(pos_err^2+1") and < 20", or a 3-sigma
   upper limit (triage_erass3; same rules and band-code check as the DR3 work). Footprint l > 179.944 deg.
3. Archival detections: ROSAT 2RXS, XMM 4XMM/5XMM (xmmssc), Chandra CSC, Swift 2SXPS via HEASARC TAP
   (triage_xray_multi; same acceptance radii).
4. Wind accretion (wind_accretion.py, validated against Rodriguez+2024): predicted L_X of the BH for the
   observed star (Reimers wind for giants, solar wind for dwarfs), the critical wind speed, and the upper
   limit on the radiative efficiency of the accretion flow implied by each X-ray limit:
       eps_max(v_w) = L_X,limit / (Mdot_in(v_w) c^2),
   to be compared with hot-flow models (Xie & Yuan 2012) at Mdot/Mdot_Edd ~ 1e-12 .. 1e-6.

Assumptions to disclose: L_bol from G with the Mamajek dwarf BC (valid in Bp-Rp <= 4; ~0.1 dex for giants);
R from L and GSP-Phot Teff (cross-checked with R from logg and the DPAC M1); all L_X in 0.2-2.3 keV
(eRASS) or the catalogue band (archival) with no bolometric correction.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from gaiadc.paths import DATA_DIR

OUT_DIR = DATA_DIR / "dr4" / "xray"
BH_TABLE = DATA_DIR / "dr4" / "bh_two_body_orbit.parquet"
GS_CACHE = OUT_DIR / "bh_gaia_source_dr4.parquet"
SDB_TEFF = 20000.0        # hot subdwarfs: neither wind prescription applies -> flagged, no prediction
G_CGS = 6.674e-8
GIANT_R = 3.0             # Rsun; evolved star (Reimers wind) if R (from L, Teff) exceeds this
# Stars whose GSP-Phot parameters the DPAC paper (arXiv:2612.04279, local PDF aa62927-26) calls unreliable,
# replaced by the paper's own values (read in the PDF text, Sect. 4.2 / 4.3):
#   BH15: SED fit with Teff = 4431 K (Andrae+2023 XP), A_V = 4.2, R = 49 +/- 1 Rsun, M1 = 0.8 +/- 0.1, d = 2.76 kpc.
#   BH21: the visible star is a WD (M1 = 0.37, Teff ~8600 K, log g ~7.43): no wind -> no prediction.
OVERRIDES = {
    4144158418573343744: {"teff": 4431.0, "r_rsun": 49.0, "dist_pc": 2760.0, "override": "DPAC_Sect4.2"},
}


def fetch_gaia_source(ids) -> pd.DataFrame:
    if GS_CACHE.exists():
        return pd.read_parquet(GS_CACHE)
    import pyvo
    from astropy.table import Table
    s = pyvo.dal.TAPService("https://gaia.ari.uni-heidelberg.de/tap")
    q = ("SELECT g.source_id, g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.bp_rp, "
         "g.teff, g.logg, g.mh, g.ag, g.ebpminrp, g.distance_gspphot, g.ruwe FROM TAP_UPLOAD.ids AS u "
         "JOIN gaiadr4.gaia_source AS g ON g.source_id = u.source_id")
    r = s.run_sync(q, uploads={"ids": Table({"source_id": np.asarray(ids, np.int64)})}).to_table().to_pandas()
    r["source_id"] = r.source_id.astype("int64")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    r.to_parquet(GS_CACHE)
    return r


def stellar_inputs(t: pd.DataFrame) -> pd.DataFrame:
    """Adds lbol (erg/s), l_lsun, r_rsun (from L, Teff), r_logg (from logg and M1), giant, sdb."""
    from gaiadc.triage_erass3 import lbol_erg_s
    from gaiadc.wind_accretion import LSUN
    t = t.copy()
    t["lbol"] = lbol_erg_s(t.phot_g_mean_mag, t.plx_orbit, t.ag.fillna(0.0), t.bp_rp - t.ebpminrp.fillna(0.0))
    t["l_lsun"] = t.lbol / LSUN
    t["r_rsun"] = np.sqrt(t.l_lsun) / (t.teff / 5772.0) ** 2
    g = 10 ** t.logg
    t["r_logg"] = np.sqrt(G_CGS * t.m1 * 1.989e33 / g) / 6.957e10
    t["override"] = ""
    for sid, o in OVERRIDES.items():
        i = t.source_id == sid
        t.loc[i, ["teff", "r_rsun", "dist_pc"]] = [o["teff"], o["r_rsun"], o["dist_pc"]]
        t.loc[i, "l_lsun"] = o["r_rsun"] ** 2 * (o["teff"] / 5772.0) ** 4
        t.loc[i, "lbol"] = t.loc[i, "l_lsun"] * LSUN
        t.loc[i, "override"] = o["override"]
    t["plx_used"] = 1000.0 / t.dist_pc
    m_g = t.phot_g_mean_mag - t.ag.fillna(0) + 5 * np.log10(t.plx_used / 100.0)
    t["wd"] = ((m_g > 9) & (t.bp_rp - t.ebpminrp.fillna(0) < 1.0)) | t.notes.astype(str).str.contains("White Dwarf")
    t["sdb"] = ((t.teff > SDB_TEFF) | t.notes.astype(str).str.contains("sdB")) & ~t.wd   # DPAC notes: BH6, BH10
    t["giant"] = (t.r_rsun > GIANT_R) & ~t.sdb & ~t.wd
    return t


def sample() -> pd.DataFrame:
    from astropy.coordinates import SkyCoord  # noqa: F401  (l, b come from gaia_source)
    from gaiadc.triage_erass3 import FOOTPRINT_L_MIN
    b = pd.read_parquet(BH_TABLE)
    b["source_id"] = b.source_id.astype("int64")
    gs = fetch_gaia_source(b.source_id)
    t = b.rename(columns={"parallax": "plx_orbit"}).merge(
        gs.drop(columns=["phot_g_mean_mag"]).rename(columns={"parallax": "plx_gs"}), on="source_id", how="left")
    t["dist_pc"] = 1000.0 / t.plx_orbit
    t["covered"] = t.l > FOOTPRINT_L_MIN
    t["m2_used"] = t.m2.fillna(t.m2_lower)          # uncertain/refuted rows often give only m2_lower
    return stellar_inputs(t)


def erass(t: pd.DataFrame) -> pd.DataFrame:
    from gaiadc import triage_erass3 as te
    c = t[["source_id", "ra", "dec", "covered"]].copy()
    det = te.detections(c)
    ul = te.upper_limits(c[c.covered], band="024")
    ul = ul[["source_id"] + [x for x in ("UL_B", "Exposure", "Flag_pos") if x in ul]].rename(
        columns={"UL_B": "ul_b", "Exposure": "ul_exp_s", "Flag_pos": "ul_flag_pos"})
    out = t.merge(det, on="source_id", how="left").merge(ul, on="source_id", how="left")
    out["detected"] = out.detected.astype("boolean").fillna(False).astype(bool)
    out["lx_erass"] = np.where(out.detected, te.lx_erg_s(out.flux, out.plx_used), np.nan)
    out["lx_ul_erass"] = np.where(out.covered & ~out.detected, te.lx_erg_s(out.ul_b, out.plx_used), np.nan)
    return out


def archival(t: pd.DataFrame) -> pd.DataFrame:
    from gaiadc.triage_xray_multi import xmatch
    m = xmatch(t[["source_id", "ra", "dec"]], cache_dir=OUT_DIR)
    m = m[m.accepted]
    if m.empty:
        return pd.DataFrame(columns=["source_id", "archival"])
    m["desc"] = m.catalog + ":" + m.name.astype(str) + f"@" + m.sep_arcsec.round(1).astype(str) + "\""
    return m.groupby("source_id").agg(archival=("desc", ";".join),
                                      archival_flux_max=("flux", "max")).reset_index()


def wind(t: pd.DataFrame, v_grid=(10.0, 20.0, 50.0, 100.0)) -> pd.DataFrame:
    """BH wind-accretion predictions for each row with usable stellar inputs."""
    from gaiadc import wind_accretion as wa
    t = t.copy()
    m1, m2 = t.m1.astype(float), t.m2_used.astype(float)
    t["mdot_w"] = np.where(t.giant, wa.reimers_mdot(t.l_lsun, t.r_rsun, m1, 0.1), wa.MDOT_SUN_WIND)
    t["v_esc"] = wa.v_esc_kms(m1, t.r_rsun)
    t["a_au"] = wa.separation_au(t.period, m1 + m2)
    t["v_orb"] = np.sqrt(wa.G * (m1 + m2) * wa.MSUN / (t.a_au * wa.AU)) / wa.KM
    t["inv_d2"] = 1.0 / (t.a_au ** 2 * np.sqrt(1 - t.eccentricity.fillna(0) ** 2))
    t["l_limit"] = np.where(t.detected, t.lx_erass, t.lx_ul_erass)
    ok = ~t.sdb & ~t.wd & np.isfinite(t.r_rsun) & np.isfinite(m2)
    for v in (*v_grid, "vesc"):
        vw = t.v_esc if v == "vesc" else np.full(len(t), v)
        L = wa.luminosity("bh", m2, t.mdot_w, vw, t.inv_d2, t.v_orb)
        md = wa.bhl_mdot(m2, t.mdot_w, vw, t.inv_d2, t.v_orb)          # captured, Msun/yr
        v_rel = np.sqrt(np.asarray(vw, float) ** 2 + t.v_orb ** 2)
        r_in = 10 * 2 * wa.G * m2 * wa.MSUN / wa.C ** 2
        md_in = md * np.minimum(1.0, (r_in / wa.r_acc_cm(m2, v_rel)) ** 0.5)
        tag = v if v == "vesc" else int(v)
        t[f"L_bh_{tag}"] = np.where(ok, L, np.nan)
        t[f"mdot_in_edd_{tag}"] = np.where(ok, md_in / wa.mdot_edd_msun_yr(m2), np.nan)
        # efficiency limits: with and without the r^0.5 inflow loss (the latter = BHL rate reaches the BH)
        mdot_in_cgs = md_in * wa.MSUN / wa.YR
        mdot_bhl_cgs = md * wa.MSUN / wa.YR
        t[f"eps_max_in_{tag}"] = np.where(ok, t.l_limit / (mdot_in_cgs * wa.C ** 2), np.nan)
        t[f"eps_max_bhl_{tag}"] = np.where(ok, t.l_limit / (mdot_bhl_cgs * wa.C ** 2), np.nan)
    d_cm = t.dist_pc * 3.0857e18
    for v in ("20", "vesc"):
        t[f"F_pred_{v}"] = t[f"L_bh_{v}"] / (4 * np.pi * d_cm ** 2)       # erg/s/cm^2, 0.2-2.3 keV if f_band = 1
    t["vcrit_bh"] = np.where(ok, wa.critical_wind_speed("bh", t.l_limit, m2, t.mdot_w, t.inv_d2, t.v_orb), np.nan)
    return t


def run() -> pd.DataFrame:
    t = sample()
    t = erass(t)
    t = t.merge(archival(t), on="source_id", how="left")
    t["lx_archival_max"] = t.archival_flux_max * 4 * np.pi * (t.dist_pc * 3.0857e18) ** 2
    t = wind(t)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t.to_csv(OUT_DIR / "bh_xray.csv", index=False)
    return t


def main() -> None:
    t = run()
    pd.set_option("display.width", 250)
    for lvl, s in t.groupby("confidence_level"):
        print(f"{lvl}: n={len(s)}, eRASS:3 covered {int(s.covered.sum())}, detected {int(s.detected.sum())}, "
              f"archival matches {int(s.archival.notna().sum())}")
    solid = t[t.confidence_level == 1]          # 1 = solid, 2 = uncertain, 3 = refuted (counts 26/29/71 match the paper)
    cols = ["gaia_black_hole_name", "period", "m1", "m2_used", "dist_pc", "teff", "r_rsun", "giant", "wd", "sdb",
            "covered", "detected", "l_limit", "L_bh_20", "L_bh_vesc", "F_pred_20", "F_pred_vesc", "mdot_in_edd_20",
            "eps_max_in_20", "eps_max_bhl_20", "lx_archival_max"]
    f = lambda x: f"{x:.2g}"
    print(solid[cols].sort_values("L_bh_20", ascending=False).to_string(index=False, float_format=f))
    x = t[(t.confidence_level != 1) & (t.detected | t.archival.notna())]
    print("\nnon-solid rows with X-ray matches:")
    print(x[["source_id", "confidence_level", "period", "m1", "m2_used", "dist_pc", "teff", "r_rsun", "giant",
             "lx_erass", "lx_archival_max", "L_bh_20", "L_bh_vesc", "archival"]].to_string(index=False, float_format=f))


if __name__ == "__main__":
    main()
