"""DR3 acceleration solutions -> DR4 orbits: a labelled set for calibrated mass functions from accelerations.
EXPLORATORY (phase 2; idea of 6 Dec 2026, notes/IDEAS.md). Download step only (analysis to follow).

Steps (each cached under data/dr4/accel/):
  1. column names of gaiadr3.nss_acceleration_astro from TAP_SCHEMA (never assumed);
  2. the full DR3 table without corr_vec (ARI mirror, asynchronous: ARI refuses sync queries when busy);
  3. DR3 -> DR4 counterparts via gaiadr4.dr3_neighbourhood (score_dr4.match_dr4);
  4. DR4 two-body solutions (main + _supp; _supp supersedes main) for the matched sources.
Run: PYTHONPATH=src python -m gaiadc.accel_dr4
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from gaiadc.paths import DATA_DIR

OUT = DATA_DIR / "dr4" / "accel"
ARI = "https://gaia.ari.uni-heidelberg.de/tap"
DR4_COLS = ("o.solution_type, o.period, o.period_error, o.eccentricity, o.eccentricity_error, o.semi_major_axis, "
            "o.semi_major_axis_error, o.inclination, o.parallax, o.parallax_error, o.significance, o.gof, "
            "o.semi_amplitude_primary")


def _svc():
    import pyvo
    return pyvo.dal.TAPService(ARI)


def run_async(q: str, upload=None, maxrec: int = 2_000_000) -> pd.DataFrame:
    svc = _svc()
    kw = {"uploads": {"ids": upload}} if upload is not None else {}
    job = svc.submit_job(q, maxrec=maxrec, **kw)
    job.run()
    job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=7200)
    job.raise_if_error()
    t = job.fetch_result().to_table().to_pandas()
    for c in t.select_dtypes(include=["object"]).columns:
        t[c] = t[c].map(lambda v: v.decode() if isinstance(v, bytes) else v)
    return t


def dr3_columns() -> list[str]:
    f = OUT / "dr3_accel_columns.csv"
    if not f.exists():
        OUT.mkdir(parents=True, exist_ok=True)
        run_async("SELECT column_name, unit, description FROM tap_schema.columns "
                  "WHERE table_name = 'gaiadr3.nss_acceleration_astro'").to_csv(f, index=False)
    return pd.read_csv(f).column_name.tolist()


def dr3_accel() -> pd.DataFrame:
    """Read from the bulk file (Gaia CDN, Gaia/gdr3/Non-single_stars/nss_acceleration_astro/NssAccelerationAstro_1.csv.gz,
    90 MB, MD5 ca2f4a52d20f4cc367756cd2390f8ae9 verified 6 Dec 2026; 338,215 rows: Acceleration7 246,947,
    Acceleration9 91,268), saved without corr_vec as dr3_accel.parquet (corr_vec in dr3_accel_corrvec.parquet).
    Falls back to the ARI TAP download."""
    f = OUT / "dr3_accel.parquet"
    if f.exists():
        return pd.read_parquet(f)
    cols = [c for c in dr3_columns() if c not in ("corr_vec", "solution_id")]
    t = run_async(f"SELECT {', '.join(cols)} FROM gaiadr3.nss_acceleration_astro")
    t["source_id"] = t.source_id.astype("int64")
    t.to_parquet(f)
    return t


def dr4_match(ids) -> pd.DataFrame:
    from astropy.table import Table
    from gaiadc import score_dr4 as sc
    f = OUT / "dr4_neighbourhood.parquet"
    if f.exists():
        return pd.read_parquet(f)
    parts = []
    for k in range(0, len(ids), 50_000):
        up = Table({"dr3_source_id": np.asarray(ids[k:k + 50_000], np.int64)})
        parts.append(run_async("SELECT n.source_id, n.dr3_source_id, n.angular_distance, n.magnitude_difference "
                               "FROM TAP_UPLOAD.ids AS u JOIN gaiadr4.dr3_neighbourhood AS n "
                               "ON n.dr3_source_id = u.dr3_source_id", up))
        print(f"[accel] neighbourhood chunk {k // 50_000 + 1}: {len(parts[-1])}", flush=True)
    m = sc.match_dr4(pd.concat(parts, ignore_index=True)).reset_index()
    m.columns = ["dr3_source_id", "source_id"] + list(m.columns[2:])
    m["dr3_source_id"] = m.dr3_source_id.astype("int64"); m["source_id"] = m.source_id.astype("int64")
    m.to_parquet(f)
    return m


def dr4_orbits(dr4_ids) -> pd.DataFrame:
    from astropy.table import Table
    f = OUT / "dr4_orbits.parquet"
    if f.exists():
        return pd.read_parquet(f)
    parts = []
    for tag, table in {"main": "gaiadr4.nss_two_body_orbit", "supp": "gaiadr4.nss_two_body_orbit_supp"}.items():
        for k in range(0, len(dr4_ids), 50_000):
            up = Table({"source_id": np.asarray(dr4_ids[k:k + 50_000], np.int64)})
            r = run_async(f"SELECT o.source_id, {DR4_COLS} FROM TAP_UPLOAD.ids AS u JOIN {table} AS o "
                          "ON o.source_id = u.source_id", up)
            parts.append(r.assign(orbit_table=tag))
            print(f"[accel] DR4 {tag} chunk {k // 50_000 + 1}: {len(r)}", flush=True)
    o = pd.concat(parts, ignore_index=True)
    o["source_id"] = o.source_id.astype("int64")
    supp = set(o[o.orbit_table == "supp"].source_id)
    o = o[(o.orbit_table == "supp") | ~o.source_id.isin(supp)]
    o.to_parquet(f)
    return o


def main() -> None:
    a = dr3_accel()
    print(f"[accel] DR3 acceleration solutions: {len(a)}; {a.nss_solution_type.value_counts().to_dict()}", flush=True)
    # First pass by IDENTICAL source_id (99.2% of DR3 sources keep their id in DR4; 3 Dec check). The
    # dr3_neighbourhood match is run afterwards to verify and to recover the renamed ones.
    o = dr4_orbits(a.source_id.unique())
    print(f"[accel] DR4 two-body solutions: {len(o)}; {o.solution_type.value_counts().to_dict()}", flush=True)


if __name__ == "__main__":
    main()
