"""Milestones 3-4: derived physical quantities for every DR3 orbit, plus the BH1/BH2 check.

Run: python -m gaiadc.derive
Writes data/interim/derived.parquet.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from gaiadc import physics as ph
from gaiadc.known_systems import KNOWN
from gaiadc.paths import INTERIM_DIR, ensure_dirs
from gaiadc.primary_mass import primary_mass_table
from gaiadc.query import fetch

OUT_FILE = INTERIM_DIR / "derived.parquet"


def derive(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    A, B, F, G = (out[f"{c}_thiele_innes"] for c in "abfg")
    out["a0_mas"] = ph.semimajor_axis_from_ti(A, B, F, G)
    out["inclination_deg"] = ph.inclination_from_ti(A, B, F, G)
    out["a0_au"] = out["a0_mas"] / out["parallax"]
    out["f_m"] = ph.astrometric_mass_function(out["a0_mas"], out["parallax"], out["period"])
    out = out.join(primary_mass_table(out))
    out["m2_dark"] = ph.companion_mass_dark(out["f_m"], out["m1_ms"])
    out["amrf"] = (out["f_m"] / out["m1_ms"]) ** (1 / 3)
    out.loc[out["parallax"] <= 0, ["a0_au", "f_m", "m2_dark", "amrf"]] = np.nan
    return out


def report_known(d: pd.DataFrame) -> None:
    cols = ["source_id", "nss_solution_type", "period", "parallax", "a0_mas", "a0_au",
            "f_m", "m_g_abs", "dm_ms", "m1_ms", "m2_dark", "amrf",
            "significance", "goodness_of_fit"]
    n = len(d)
    for key in ["f_m", "m2_dark", "amrf"]:
        d[f"rank_{key}"] = d[key].rank(ascending=False, method="min")
    for name, info in KNOWN.items():
        row = d[d["source_id"] == info["source_id"]]
        if row.empty:
            print(f"!! {name} ({info['source_id']}) NOT FOUND in the table")
            continue
        r = row.iloc[0]
        print(f"\n== {name} ==")
        print(r[cols].to_string())
        assert r["nss_solution_type"] == info["nss_solution_type"], "solution type mismatch"
        for key in ["f_m", "m2_dark", "amrf"]:
            print(f"rank by {key:8s}: {int(r[f'rank_{key}'])} of {d[key].notna().sum()} "
                  f"(top {100 * r[f'rank_{key}'] / n:.3f}%)")


def main() -> None:
    ensure_dirs()
    d = derive(fetch())
    d.to_parquet(OUT_FILE, index=False)
    print(f"wrote {OUT_FILE} ({len(d)} rows)")
    print("m1_ms available for", d["m1_ms"].notna().sum(), "rows;",
          "parallax <= 0:", int((d["parallax"] <= 0).sum()))
    report_known(d)


if __name__ == "__main__":
    main()
