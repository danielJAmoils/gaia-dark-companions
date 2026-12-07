"""Targeted reads of Gaia DR4 bulk tables from the Gaia CDN (when the TAP archives are down or overloaded).

The bulk tables are HEALPix-partitioned parquet files: data/region=<R>/sector_001/<Table>_<R>_001_001.parquet. The
region string R is a base pixel (one character, 0-9/A/B = 12 base pixels) followed by base-4 digits of the NESTED
HEALPix subdivision (adaptive depth). Verified 6 Dec 2026 on NssTwoBodyOrbit region 0010: its source_ids give level-12
pixels 1048602-1310527 = level-3 pixel 4 = base 0, digits '010'. A Gaia source_id encodes its level-12 nested pixel as
source_id // 2^35.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from gaiadc.paths import DATA_DIR

CDN = "https://cdn.gea.esac.esa.int/Gaia/gdr4"
CACHE = DATA_DIR / "dr4" / "cdn"
BASE = {c: i for i, c in enumerate("0123456789AB")}


def manifest(table_path: str) -> pd.DataFrame:
    """table_path e.g. 'Non-single_stars/NssTwoBodyOrbit'. Returns region, file, size, level, pix (nested index)."""
    import requests
    f = CACHE / (table_path.replace("/", "__") + "_sizes.txt")
    if not f.exists():
        f.parent.mkdir(parents=True, exist_ok=True)
        r = requests.get(f"{CDN}/{table_path}/_data_file_sizes.txt", timeout=120)
        r.raise_for_status()
        f.write_text(r.text)
    rows = []
    for line in f.read_text().splitlines():
        if not line.strip():
            continue
        path, size = line.split("\t")
        reg = path.split("region=")[1].split("/")[0]
        k = len(reg) - 1
        pix = BASE[reg[0]] * 4 ** k + (int(reg[1:], 4) if k else 0)
        rows.append((reg, path.lstrip("./"), int(size), k, pix))
    return pd.DataFrame(rows, columns=["region", "file", "size", "level", "pix"])


def region_of(source_ids, man: pd.DataFrame) -> np.ndarray:
    hp12 = np.asarray(source_ids, np.int64) // 2 ** 35
    out = np.full(len(hp12), None, dtype=object)
    for lvl, g in man.groupby("level"):
        lut = dict(zip(g.pix, g.region))
        p = hp12 // 4 ** (12 - lvl)
        hit = [lut.get(int(x)) for x in p]
        out = np.where(pd.isna(out), np.array(hit, dtype=object), out)
    return out


def fetch_rows(table_path: str, source_ids, columns=None) -> pd.DataFrame:
    """All rows of the table whose source_id is in source_ids, reading only the region files that contain them.
    Every downloaded file is cached whole (later queries in the same regions are free)."""
    import requests
    man = manifest(table_path)
    reg = region_of(source_ids, man)
    need = man[man.region.isin(set(r for r in reg if r is not None))]
    print(f"[cdn] {table_path}: {len(need)} region files, {need['size'].sum() / 1e6:.0f} MB", flush=True)
    ids = set(np.asarray(source_ids, np.int64).tolist())
    parts = []
    for _, r in need.iterrows():
        local = CACHE / table_path.replace("/", "__") / Path(r.file).name
        if not local.exists():
            local.parent.mkdir(parents=True, exist_ok=True)
            for attempt in range(4):
                try:
                    resp = requests.get(f"{CDN}/{table_path}/{r.file}", timeout=300)
                    resp.raise_for_status()
                    local.write_bytes(resp.content)
                    break
                except Exception:
                    if attempt == 3:
                        raise
        t = pd.read_parquet(local, columns=columns)
        parts.append(t[t.source_id.isin(ids)])
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=columns)


def all_rows_in_cached(table_path: str, columns=None) -> pd.DataFrame:
    """Every row of the region files already cached (an unbiased-by-construction sky subset)."""
    d = CACHE / table_path.replace("/", "__")
    return pd.concat([pd.read_parquet(f, columns=columns) for f in sorted(d.glob("*.parquet"))], ignore_index=True)


def fetch_rows_remote(table_path: str, source_ids, columns) -> pd.DataFrame:
    """Like fetch_rows, but reads ONLY the requested columns of each needed region file over HTTP range requests
    (fsspec + pyarrow), without downloading whole files. Use for the huge tables (SpuriousSignal ~180 GB,
    AllSourceRvs ~27 GB). 'source_id' is always read (needed to select rows)."""
    import fsspec
    import pyarrow.parquet as pq
    man = manifest(table_path)
    reg = region_of(source_ids, man)
    need = man[man.region.isin(set(r for r in reg if r is not None))]
    ids = set(np.asarray(source_ids, np.int64).tolist())
    cols = ["source_id"] + [c for c in columns if c != "source_id"]
    parts = []
    for _, r in need.iterrows():
        with fsspec.open(f"{CDN}/{table_path}/{r.file}", "rb", block_size=2 ** 20) as f:
            t = pq.ParquetFile(f).read(columns=cols).to_pandas()
        parts.append(t[t.source_id.isin(ids)])
    print(f"[cdn-remote] {table_path}: {len(need)} files, {sum(len(p) for p in parts)} rows", flush=True)
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=cols)


def fetch_rows_rowgroups(table_path: str, source_ids, columns) -> pd.DataFrame:
    """For the very large per-transit tables (RvsEpochParametersSingle ~320 GB, EpochPhotometry ~7 TB): uses the
    parquet row-group statistics (source_id min/max) to read ONLY the row groups that can contain the targets, and
    only the requested columns, over HTTP range requests."""
    import fsspec
    import pyarrow.parquet as pq
    man = manifest(table_path)
    ids = np.asarray(source_ids, np.int64)
    reg = region_of(ids, man)
    cols = ["source_id"] + [c for c in columns if c != "source_id"]
    parts = []
    for region in sorted(set(r for r in reg if r is not None)):
        want = ids[reg == region]
        # big tables split one region into several sector files (e.g. RvsEpochParametersSingle: 2,160 files for
        # 1,788 regions; EpochPhotometry: 33,470): scan every file of the region (bug fixed 7 Dec 2026)
        for file in man.loc[man.region == region, "file"]:
            with fsspec.open(f"{CDN}/{table_path}/{file}", "rb", block_size=2 ** 20) as f:
                pf = pq.ParquetFile(f)
                k = pf.schema_arrow.names.index("source_id")
                groups = []
                for g in range(pf.metadata.num_row_groups):
                    st = pf.metadata.row_group(g).column(k).statistics
                    if st is None or not st.has_min_max or ((want >= st.min) & (want <= st.max)).any():
                        groups.append(g)
                if groups:
                    t = pf.read_row_groups(groups, columns=cols).to_pandas()
                    parts.append(t[t.source_id.isin(set(want.tolist()))])
    out = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=cols)
    print(f"[cdn-rg] {table_path}: {len(out)} rows for {out.source_id.nunique() if len(out) else 0} sources", flush=True)
    return out
