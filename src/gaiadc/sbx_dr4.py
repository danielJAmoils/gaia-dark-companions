"""Task B, external truth: Gaia DR4 two-body orbits vs SBX spectroscopic orbits (Merle+2026, VizieR B/sbx), as a
function of P / T4. EXPLORATORY (phase 2; post-DR4).

Why: the DR3->DR4 calibration (longp_calib) measures DR3 behaviour and must ASSUME it transfers to DR4 at the same
P/T. SBX orbits come from ground-based RVs over years to decades, so for long periods they are close to the truth and
test DR4's own periods, eccentricities and quoted errors directly, without any transfer assumption.

Rules (the same exclusions as labels.sbx_labels, fixed for the DR3 labels before DR4):
  * SBX orbits with bibcode year >= 2022 are dropped (might use Gaia data); relative period error > 10% dropped.
  * DR3 id (SBX alias) -> DR4 id via gaiadr4.dr3_neighbourhood (score_dr4.match_dr4: closest, |dG| < 0.5).
  * all DR4 two-body solution types from the main and _supp tables (_supp supersedes main for the same source).
  * per DR4 solution, the SBX orbit of that system with the closest period; pairs whose periods differ by more
    than x3 are a different orbit of a multiple and are dropped (same factor as labels_v2).
Outputs z_P = (P4 - P_S) / sqrt(sigP4^2 + sigP_S^2), same for e, and |P4/P_S - 1|, binned in x4 = P_S / T4
(binning on the TRUTH-like period avoids regression-dilution artefacts).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from gaiadc.paths import DATA_DIR

OUT_DIR = DATA_DIR / "dr4" / "sbx"
T4_DAYS = 2008.0
COLS = ("o.solution_type, o.period, o.period_error, o.eccentricity, o.eccentricity_error, o.semi_major_axis, "
        "o.semi_major_axis_error, o.inclination, o.significance, o.gof, o.parallax, o.semi_amplitude_primary, "
        "o.semi_amplitude_primary_error")


def sbx_orbits() -> pd.DataFrame:
    from gaiadc.labels import SBX_DIR, SBX_MAX_REL_PERR, SBX_MIN_BIB_YEAR_EXCLUDED
    orb = pd.read_parquet(SBX_DIR / "orbits.parquet")
    g = pd.read_parquet(SBX_DIR / "gaia_dr3_alias.parquet").rename(columns={"source_id": "dr3_source_id"})
    m = g.merge(orb, on="Seq")
    # most bibcodes start with the year; a few non-ADS codes (e.g. 'N195...') carry it later -> first 18xx/19xx/20xx
    year = pd.to_numeric(m.BibCode.astype(str).str.extract(r"(1[89]\d\d|20\d\d)")[0], errors="coerce")
    m = m[year.notna()]                       # no recognisable year -> cannot rule out Gaia input -> dropped
    year = year[year.notna()]
    rel = m.e_Per / m.Per
    m = m[(year < SBX_MIN_BIB_YEAR_EXCLUDED) & ~(rel > SBX_MAX_REL_PERR) & (m.Per > 0)].copy()
    m["dr3_source_id"] = m.dr3_source_id.astype("int64")
    return m


def _runner(tap: str):
    """'esa' (authenticated astroquery; see esa_archive) or 'ari' (Heidelberg mirror, pyvo sync)."""
    if tap == "esa":
        from gaiadc import esa_archive
        return lambda q, up: esa_archive.run(q, upload=up)
    import pyvo
    svc = pyvo.dal.TAPService("https://gaia.ari.uni-heidelberg.de/tap")

    def run(q, up):          # async: ARI refuses sync queries when busy ("create an asynchronous query")
        job = svc.submit_job(q, uploads={"ids": up}, maxrec=20 * len(up) + 10)
        job.run()
        job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=3600)
        job.raise_if_error()
        return job.fetch_result().to_table().to_pandas()
    return run


def fetch(dr3_ids, tap: str = "ari") -> pd.DataFrame:
    from astropy.table import Table
    from gaiadc import dr4_runner as dr
    from gaiadc import score_dr4 as sc
    run = _runner(tap)
    cache = OUT_DIR / "dr4_orbits_sbx.parquet"
    if cache.exists():
        return pd.read_parquet(cache)
    ids = np.unique(np.asarray(dr3_ids, np.int64))
    up = Table({"dr3_source_id": ids})
    q = ("SELECT n.source_id, n.dr3_source_id, n.angular_distance, n.magnitude_difference FROM TAP_UPLOAD.ids AS u "
         f"JOIN {dr.NEIGH_TABLE} AS n ON n.dr3_source_id = u.dr3_source_id")
    neigh = run(q, up)
    m = sc.match_dr4(neigh).reset_index()
    m.columns = ["dr3_source_id", "source_id"] + list(m.columns[2:])
    m["dr3_source_id"] = m.dr3_source_id.astype("int64"); m["source_id"] = m.source_id.astype("int64")
    parts = []
    for tag, table in dr.ORBIT_TABLES.items():
        q = f"SELECT o.source_id, {COLS} FROM TAP_UPLOAD.ids AS u JOIN {table} AS o ON o.source_id = u.source_id"
        r = run(q, Table({"source_id": m.source_id.to_numpy(np.int64)}))
        parts.append(r.assign(orbit_table=tag))
        print(f"[sbx_dr4] {tag}: {len(r)} DR4 solutions", flush=True)
    o = pd.concat(parts, ignore_index=True)
    for c in o.select_dtypes(include=["object"]).columns:
        o[c] = o[c].map(lambda v: v.decode() if isinstance(v, bytes) else v)
    o["source_id"] = o.source_id.astype("int64")
    supp = set(o[o.orbit_table == "supp"].source_id)
    o = o[(o.orbit_table == "supp") | ~o.source_id.isin(supp)]          # _supp supersedes main (DR4 docs 11.1.3.4)
    o = o.merge(m[["source_id", "dr3_source_id"]], on="source_id", how="left")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    o.to_parquet(cache)
    return o


def pair(o: pd.DataFrame, s: pd.DataFrame) -> pd.DataFrame:
    m = o.merge(s, on="dr3_source_id", suffixes=("", "_s"))
    m["ratio"] = m.period / m.Per
    m["lr"] = np.abs(np.log(m.ratio))
    m = m.sort_values("lr").drop_duplicates(["source_id", "solution_type", "orbit_table"])   # closest SBX orbit
    m = m[m.lr < np.log(3.0)].copy()
    m["x4"] = m.Per / T4_DAYS
    m["zP"] = (m.period - m.Per) / np.hypot(m.period_error, m.e_Per)
    m["zE"] = (m.eccentricity - m.ecc) / np.hypot(m.eccentricity_error, m.e_ecc.fillna(0))
    m["dP_rel"] = m.ratio - 1
    m["sigP_rel_g"] = m.period_error / m.period
    m["sb2"] = m.K2.notna()
    m["astrometric"] = m.solution_type.str.startswith(("Orbital", "AstroSpectro"))
    m["kind"] = np.select([m.astrometric, m.solution_type.str.contains("Eclipsing")], ["astrometric", "eclipsing"],
                          "spectroscopic")
    # ONE solution per source and kind (highest significance), as score_dr4.prepare_dr4_orbits does; otherwise a
    # source with e.g. Orbital + OrbitalAlternative is counted twice against the same SBX orbit (review, 7 Dec 2026)
    m = m.sort_values("significance", ascending=False).drop_duplicates(["source_id", "kind"])
    return m


def summarise(m: pd.DataFrame, bins=(0, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 3, 30)) -> pd.DataFrame:
    from gaiadc.longp_calib import rsig
    rows = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        s = m[(m.x4 >= lo) & (m.x4 < hi)]
        if len(s) < 5:
            continue
        z = s.zP.dropna()        # SBX orbits without e_Per have no z: excluded from the z statistics only
        rows.append({"x4": f"{lo}-{hi}", "n": len(s), "n_z": len(z), "med_dP_rel": s.dP_rel.median(), "rsig_zP": rsig(z),
                     "frac_|zP|>3": float((z.abs() > 3).mean()) if len(z) else np.nan,
                     "frac_off10": float((s.dP_rel.abs() > 0.1).mean()),
                     "med_sigP_rel_gaia": s.sigP_rel_g.median(), "rsig_zE": rsig(s.zE)})
    return pd.DataFrame(rows)


def main() -> None:
    import sys
    tap = sys.argv[1] if len(sys.argv) > 1 else "ari"
    s = sbx_orbits()
    print(f"SBX orbits kept: {len(s)} for {s.dr3_source_id.nunique()} Gaia DR3 sources")
    o = fetch(s.dr3_source_id.unique(), tap=tap)
    print(f"DR4 solutions for SBX systems: {len(o)}; types {o.solution_type.value_counts().to_dict()}")
    m = pair(o, s)
    m.to_csv(OUT_DIR / "sbx_dr4_pairs.csv", index=False)
    pd.set_option("display.width", 250)
    f = lambda v: f"{v:.3g}"
    for name, sel in [("astrometric (Orbital*, AstroSpectro*)", m.astrometric),
                      ("astrometric, single-lined SBX only", m.astrometric & ~m.sb2),
                      ("spectroscopic only (SB1/SB2...)", m.kind == "spectroscopic")]:
        print(f"\n== {name}: n = {int(sel.sum())} ==")
        print(summarise(m[sel]).to_string(index=False, float_format=f))


if __name__ == "__main__":
    main()
