"""SBX external-truth test of DR4 (and DR3) periods vs P/T, using DR4 rows read from the Gaia CDN (exploratory).
DR4 side: SBX systems whose NssTwoBodyOrbit region file is cached (identical DR3/DR4 source_id assumed, as for 99.2%
of sources), plus their NssTwoBodyOrbitSupp rows (fetched; _supp supersedes main, DR4 docs 11.1.3.4).
DR3 side: the same rules on the local DR3 orbit table (all sky, and restricted to the same sky regions).
One solution per source and kind (sbx_dr4.pair). Run: PYTHONPATH=src python scripts/sbx_dr4_cdn.py"""
import numpy as np
import pandas as pd

from gaiadc import cdn_dr4 as c
from gaiadc import sbx_dr4 as s
from gaiadc.query import CACHE_FILE

COLS = ["source_id", "solution_type", "period", "period_error", "eccentricity", "eccentricity_error",
        "semi_major_axis", "semi_major_axis_error", "inclination", "significance", "gof", "parallax",
        "semi_amplitude_primary", "semi_amplitude_primary_error"]
BINS = (0, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 30)
F = lambda v: f"{v:.3g}"


def main():
    sb = s.sbx_orbits()
    man = c.manifest("Non-single_stars/NssTwoBodyOrbit")
    cached = {p.name.split("_")[1] for p in (c.CACHE / "Non-single_stars__NssTwoBodyOrbit").glob("*.parquet")}
    ids = sb.dr3_source_id.unique()
    import sys
    if "--full" in sys.argv:          # download every region file that holds an SBX system (~888 files, ~1.7 GB)
        ids_c = ids
    else:
        ids_c = ids[pd.Series(c.region_of(ids, man)).isin(cached).to_numpy()]
    main_rows = c.fetch_rows("Non-single_stars/NssTwoBodyOrbit", ids_c, COLS).assign(orbit_table="main")
    supp_rows = c.fetch_rows("Non-single_stars/NssTwoBodyOrbitSupp", ids_c, COLS).assign(orbit_table="supp")
    o = pd.concat([main_rows, supp_rows], ignore_index=True)
    supp = set(supp_rows.source_id)
    o = o[(o.orbit_table == "supp") | ~o.source_id.isin(supp)].copy()
    o["dr3_source_id"] = o.source_id
    print(f"SBX systems used: {len(ids_c)} of {len(ids)}; DR4 solutions {len(o)} "
          f"(supp rows {len(supp_rows)}, superseding {len(supp)} sources)")
    m4 = s.pair(o, sb)
    m4.to_csv(c.CACHE.parent / "sbx" / ("sbx_dr4_pairs_cdn_full.csv" if "--full" in sys.argv else "sbx_dr4_pairs_cdn.csv"), index=False)
    for kind in ("astrometric", "spectroscopic"):
        sel = m4.kind == kind
        print(f"\n== DR4 {kind} vs SBX: n = {int(sel.sum())}  (x = P_SBX / T4)")
        print(s.summarise(m4[sel], bins=BINS).to_string(index=False, float_format=F))

    d3 = pd.read_parquet(CACHE_FILE)[["source_id", "nss_solution_type", "period", "period_error", "eccentricity",
                                      "eccentricity_error", "significance"]].rename(
        columns={"nss_solution_type": "solution_type"})
    d3["dr3_source_id"] = d3.source_id
    d3["semi_amplitude_primary"] = np.nan
    d3["orbit_table"] = "dr3"
    m3 = s.pair(d3, sb)
    m3["x4"] = m3.Per / 1038.0          # here x = P_SBX / T3
    m3["in_cached"] = pd.Series(c.region_of(m3.source_id, man), index=m3.index).isin(cached)
    m3.to_csv(c.CACHE.parent / "sbx" / "sbx_dr3_pairs.csv", index=False)
    for name, sel in (("all sky", m3.kind == "astrometric"),
                      ("same regions as DR4", (m3.kind == "astrometric") & m3.in_cached)):
        print(f"\n== DR3 astrometric vs SBX, {name}: n = {int(sel.sum())}  (x = P_SBX / T3)")
        print(s.summarise(m3[sel], bins=BINS).to_string(index=False, float_format=F))


if __name__ == "__main__":
    (c.CACHE.parent / "sbx").mkdir(parents=True, exist_ok=True)
    main()
