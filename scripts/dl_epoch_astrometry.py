"""Download Gaia DR4 epoch astrometry (DataLink EPOCH_ASTROMETRY) per source by plain HTTP (CSV) from the ESA data
server; the authenticated astroquery route hung and FORMAT=votable with DATA_STRUCTURE returned HTTP 500 (8 Dec 2026).
The CSV encodes per-CCD arrays as "(v1, v2, ...)"; they are parsed into fixed-width 2-D columns (NaN / False padding)
so gaiadc.epoch_fit.transits_from_table can use them. Saves data/dr4/epoch/ea_<id>.ecsv.
Usage: PYTHONPATH=src python scripts/dl_epoch_astrometry.py <source_id> [...]"""
import io
import pathlib
import sys
import time

import numpy as np
import pandas as pd
import requests
from astropy.table import Table

URL = "https://gea.esac.esa.int/data-server/data"
OUT = pathlib.Path("data/dr4/epoch")


def parse_array(s):
    s = str(s).strip()
    if not (s.startswith("(") and s.endswith(")")):
        return None
    out = []
    for x in s[1:-1].split(","):
        x = x.strip().lower()
        out.append(True if x == "true" else False if x == "false" else (np.nan if x in ("nan", "", "null") else float(x)))
    return out


def to_table(csv_text: str) -> Table:
    df = pd.read_csv(io.StringIO(csv_text), dtype=str, keep_default_na=False)
    t = Table()
    for c in df.columns:
        vals = df[c].tolist()
        arrs = [parse_array(v) for v in vals]
        if all(a is not None for a in arrs if vals) and any(a is not None for a in arrs):
            n = max(len(a) for a in arrs)
            isbool = all(isinstance(x, bool) for a in arrs for x in a)
            fill = False if isbool else np.nan
            t[c] = np.array([a + [fill] * (n - len(a)) for a in arrs], dtype=bool if isbool else float)
        else:
            num = pd.to_numeric(df[c].replace("", np.nan), errors="coerce")
            if c in ("solution_id", "source_id", "transit_id"):
                t[c] = np.array([int(v) for v in vals], dtype=np.int64)
            elif num.notna().sum() == sum(1 for v in vals if v != ""):
                t[c] = num.to_numpy(float)
            else:
                t[c] = np.array(vals)
    return t


def fetch(sid: int):
    p = {"RETRIEVAL_TYPE": "EPOCH_ASTROMETRY", "ID": str(sid), "RELEASE": "Gaia DR4", "FORMAT": "csv"}
    for k in range(6):
        try:
            r = requests.get(URL, params=p, timeout=300)
            r.raise_for_status()
            return to_table(r.text)
        except Exception as e:
            print(sid, "try", k, str(e)[:80], flush=True)
            time.sleep(30)
    return None


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for sid in map(int, sys.argv[1:]):
        f = OUT / f"ea_{sid}.ecsv"
        if f.exists():
            print("cached", sid); continue
        t = fetch(sid)
        if t is None:
            print("FAILED", sid); continue
        t.write(f, overwrite=True)
        print(sid, len(t), "transits; 2-D columns:", [c for c in t.colnames if t[c].ndim == 2], flush=True)
