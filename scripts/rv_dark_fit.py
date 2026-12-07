"""Fixed-shape epoch-RV test (K_obs vs K_dark) for a list of DR4 astrometric-orbit sources (exploratory).
Uses only VALID DR4 epoch RVs (rv_validity_flag) and a 150 km/s median clip; P, e from the astrometric orbit; phase
free (gaiadc.rv_fixed_shape). K_dark uses a parallax zero point of -0.045 mas (inferred). Ratio ~1: dark companion;
>> 1: luminous companion (photocentre orbit smaller than the primary's). Usage:
    PYTHONPATH=src python scripts/rv_dark_fit.py <input parquet with source_id> <output parquet>"""
import sys
import time

import numpy as np
import pandas as pd

from gaiadc import cdn_dr4 as c
from gaiadc import rv_fixed_shape as f

ZP = -0.045


def run(s: pd.DataFrame) -> pd.DataFrame:
    t0 = time.time()
    rv = c.fetch_rows_rowgroups("Spectroscopy/RvsEpochParametersSingle", s.source_id.to_numpy(np.int64),
                                ["obs_time_rv", "radial_velocity", "radial_velocity_error", "rv_validity_flag"])
    print(f"epoch RVs fetched in {time.time() - t0:.0f} s", flush=True)
    rows = []
    for _, r in s.iterrows():
        e = rv[(rv.source_id == r.source_id) & rv.rv_validity_flag.astype(bool)]
        e = e[(e.radial_velocity - e.radial_velocity.median()).abs() < 150]
        out = {"source_id": r.source_id, "n_valid": len(e)}
        kd = f.k_dark(r.semi_major_axis, r.parallax - ZP, r.period, r.eccentricity, r.inclination)
        out["k_dark_zp"] = kd
        if len(e) >= 8:
            k = f.fit_k(e.obs_time_rv, e.radial_velocity, e.radial_velocity_error, r.period, r.eccentricity, 360)
            out.update(k_obs=k["K"], k_err=k["K_err"], chi2r=k["chi2r"], ratio=k["K"] / kd, ratio_err=k["K_err"] / kd)
        rows.append(out)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    s = pd.read_parquet(sys.argv[1])
    run(s).merge(s.drop(columns=[k for k in ("k_dark_zp",) if k in s]), on="source_id", how="left").to_parquet(sys.argv[2])
