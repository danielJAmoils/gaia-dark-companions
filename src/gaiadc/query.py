"""Download Gaia DR3 astrometric orbital solutions joined to gaia_source.

Data source: the ARI Heidelberg TAP mirror of the Gaia DR3 archive. It holds
the same DR3 tables as ESA's archive, which was offline during DR4
preparation (Nov 2026). Every column name below was checked against the
mirror's TAP_SCHEMA on 2026-11-25.

Run:  python -m gaiadc.query          (uses cache if present)
      python -m gaiadc.query --force  (re-download)
"""
from __future__ import annotations

import argparse
import sys
import time

import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table

from gaiadc.paths import RAW_DIR, ensure_dirs

TAP_URL = "https://gaia.ari.uni-heidelberg.de/tap"
SOLUTION_TYPES = ("Orbital", "AstroSpectroSB1")
CACHE_FILE = RAW_DIR / "nss_orbital_dr3.parquet"

# Expected row counts per solution type, from a GROUP BY on the mirror
# (2026-11-25). Used as a completeness check on the download.
EXPECTED_COUNTS = {"Orbital": 134_598, "AstroSpectroSB1": 33_467}

NSS_COLUMNS = [
    "source_id", "nss_solution_type", "solution_id",
    # orbit
    "period", "period_error", "eccentricity", "eccentricity_error",
    "t_periastron", "t_periastron_error",
    # Thiele-Innes: A,B,F,G in mas (photocentre orbit); C,H in AU (spectroscopic)
    "a_thiele_innes", "a_thiele_innes_error",
    "b_thiele_innes", "b_thiele_innes_error",
    "f_thiele_innes", "f_thiele_innes_error",
    "g_thiele_innes", "g_thiele_innes_error",
    "c_thiele_innes", "c_thiele_innes_error",
    "h_thiele_innes", "h_thiele_innes_error",
    "center_of_mass_velocity", "center_of_mass_velocity_error",
    # astrometry fitted jointly with the orbit
    "parallax", "parallax_error", "pmra", "pmdec",
    # solution quality
    "goodness_of_fit", "significance", "obj_func", "efficiency", "flags",
    "astrometric_n_obs_al", "astrometric_n_good_obs_al", "astrometric_jitter",
    "rv_n_obs_primary", "rv_n_good_obs_primary",
    # which parameters were fitted. corr_vec (231 floats/row, about 150 MB for
    # the full table) is deliberately NOT fetched here: it is pulled later only
    # for a short candidate list, where we need full error propagation.
    "bit_index",
]

GS_COLUMNS = [
    "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp",
    "phot_bp_rp_excess_factor", "ag_gspphot", "ebpminrp_gspphot",
    "teff_gspphot", "mh_gspphot",
    "ruwe", "astrometric_excess_noise", "ipd_frac_multi_peak",
    "ipd_gof_harmonic_amplitude", "visibility_periods_used",
    "radial_velocity", "rv_amplitude_robust", "non_single_star", "l", "b",
]
# gaia_source.parallax is the single-star solution; keep it, renamed, only
# for comparison with the orbital-solution parallax.
GS_RENAMED = {"parallax": "gs_parallax", "parallax_error": "gs_parallax_error"}


def build_nss_adql() -> str:
    cols = ", ".join(NSS_COLUMNS)
    types = ", ".join(f"'{t}'" for t in SOLUTION_TYPES)
    return (f"SELECT {cols} FROM gaiadr3.nss_two_body_orbit "
            f"WHERE nss_solution_type IN ({types})")


def build_gs_upload_adql() -> str:
    gs = ", ".join(f"g.{c}" for c in GS_COLUMNS)
    gs_ren = ", ".join(f"g.{c} AS {new}" for c, new in GS_RENAMED.items())
    return (f"SELECT u.source_id, {gs}, {gs_ren} FROM TAP_UPLOAD.ids AS u "
            f"JOIN gaiadr3.gaia_source AS g ON g.source_id = u.source_id")


def _to_dataframe(table) -> pd.DataFrame:
    """astropy Table -> pandas, decoding any byte-string columns."""
    df = table.to_pandas()
    # VARCHAR may arrive as bytes. Check each column directly: select_dtypes(include=["str"]) raises
    # "numpy string dtypes are not allowed" in pandas 3 (found on DR4 day, 3 Dec 2026).
    for c in df.columns:
        if df[c].dtype == object or pd.api.types.is_string_dtype(df[c].dtype):
            df[c] = df[c].map(lambda x: x.decode() if isinstance(x, bytes) else x)
    return df


def validate(df: pd.DataFrame) -> list[str]:
    """Return a list of problems (empty list = passed)."""
    problems = []
    counts = df["nss_solution_type"].value_counts().to_dict()
    for t, n in EXPECTED_COUNTS.items():
        if counts.get(t, 0) != n:
            problems.append(f"{t}: got {counts.get(t, 0)} rows, expected {n}")
    if df["source_id"].duplicated().any():
        problems.append(f"{df['source_id'].duplicated().sum()} duplicate source_ids")
    if df["phot_g_mean_mag"].isna().all():
        problems.append("join to gaia_source failed (no photometry)")
    ti = ["a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes"]
    n_missing = df[ti].isna().any(axis=1).sum()
    if n_missing:
        problems.append(f"{n_missing} rows missing A/B/F/G Thiele-Innes")
    for c in ("period", "parallax"):
        if df[c].isna().any():
            problems.append(f"{df[c].isna().sum()} rows missing {c}")
    return problems


def fetch(force: bool = False, chunk: int = 5_000) -> pd.DataFrame:
    """Two-step download (much faster on this mirror than a server-side join):
    1. the orbit table alone (about 100 s);
    2. gaia_source columns for those source_ids, uploaded in chunks
       (TAP_UPLOAD join, about 4 s per 5k rows).
    Every step is cached under data/raw/parts/, so an interrupted run resumes.
    """
    ensure_dirs()
    if CACHE_FILE.exists() and not force:
        return pd.read_parquet(CACHE_FILE)
    parts_dir = RAW_DIR / "parts"
    parts_dir.mkdir(exist_ok=True)
    service = pyvo.dal.TAPService(TAP_URL)

    nss_file = parts_dir / "nss.parquet"
    if nss_file.exists() and not force:
        nss = pd.read_parquet(nss_file)
    else:
        _log("step 1: nss_two_body_orbit")
        nss = _to_dataframe(service.run_sync(build_nss_adql(), maxrec=1_000_000).to_table())
        nss.to_parquet(nss_file, index=False)
    _log(f"step 1 done: {len(nss)} rows")

    ids = np.sort(nss["source_id"].to_numpy(dtype=np.int64))
    n_chunks = -(-len(ids) // chunk)
    parts = []
    for k in range(n_chunks):
        f = parts_dir / f"gs_{k:03d}.parquet"
        if f.exists() and not force:
            parts.append(pd.read_parquet(f))
            continue
        t0 = time.time()
        up = Table({"source_id": ids[k * chunk:(k + 1) * chunk]})
        res = service.run_sync(build_gs_upload_adql(), uploads={"ids": up},
                               maxrec=chunk + 1)
        part = _to_dataframe(res.to_table())
        part.to_parquet(f, index=False)
        parts.append(part)
        _log(f"step 2: chunk {k + 1}/{n_chunks}, {len(part)} rows, {time.time() - t0:.1f} s")
    gs = pd.concat(parts, ignore_index=True)
    df = nss.merge(gs, on="source_id", how="left", validate="one_to_one")
    df.to_parquet(CACHE_FILE, index=False)
    return df


def _log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    df = fetch(force=args.force)
    print(f"{len(df)} rows, {df.shape[1]} columns -> {CACHE_FILE}")
    print(df["nss_solution_type"].value_counts().to_string())
    problems = validate(df)
    print("VALIDATION:", "passed" if not problems else problems)


if __name__ == "__main__":
    main()
