"""Screen DR4 astrometric-only (Orbital) dark-companion candidates with Gaia's own RV summary statistics (exploratory).

For each candidate (vet_dr4 output: Orbital, significance >= 10, m2_cal >= 1.2, G < 15) predict the primary's RV
semi-amplitude if the photocentre traces the primary (dark companion), K_dark = 2 pi a1 sin i / (P sqrt(1-e^2)) with
a1 = a0 / plx and the parallax corrected by a zero point of -0.045 mas (inferred, see PROGRESS 7 Dec). Compare with
AllSourceRvs.rv_amplitude_robust (peak-to-peak of the robust epoch RVs). A dark companion gives
amplitude / (2 K_dark) <~ 1 (less if the phase coverage is partial); a luminous companion makes the photocentre orbit
smaller than the primary's, so amplitude / (2 K_dark) >> 1. Survivors get the full fixed-shape epoch-RV fit
(gaiadc.rv_fixed_shape) in a second step.
Output: data/dr4/rvscreen/screen.parquet. Run: PYTHONPATH=src python scripts/rv_dark_screen.py
"""
import numpy as np
import pandas as pd

from gaiadc import cdn_dr4 as c
from gaiadc.paths import DATA_DIR
from gaiadc.rv_fixed_shape import k_dark

ZP = -0.045
OUT = DATA_DIR / "dr4" / "rvscreen"
RV_COLS = ["rv_nb_stat_transits_robust", "rv_amplitude_robust", "rv_std_dev_robust", "rv_mean_of_errors_robust",
           "rv_time_duration", "radial_velocity_single_error", "rv_template_teff", "fraction_double_lined",
           "rv_chisq_pvalue", "rv_nb_deblended_transits", "grvs_mag"]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    v = pd.read_csv(DATA_DIR / "dr4" / "vetting" / "dr4_vetted.csv", low_memory=False)
    s = v[(v.solution_type == "Orbital") & (v.significance >= 10) & (v.m2_cal >= 1.2) & (v.phot_g_mean_mag < 15)].copy()
    s["source_id"] = s.source_id.astype("int64")
    print(f"candidates: {len(s)}", flush=True)
    cache = OUT / "allsource_rvs_rows.parquet"
    if cache.exists():
        rv = pd.read_parquet(cache)
    else:
        rv = c.fetch_rows_remote("All-source/AllSourceRvs", s.source_id.to_numpy(), RV_COLS)
        rv.to_parquet(cache)
    m = s.merge(rv, on="source_id", how="left")
    m["k_dark_zp"] = k_dark(m.semi_major_axis, m.parallax - ZP, m.period, m.eccentricity, m.inclination)
    m["amp_ratio"] = m.rv_amplitude_robust / (2 * m.k_dark_zp)
    m["usable"] = (m.rv_nb_stat_transits_robust >= 10) & (m.rv_mean_of_errors_robust < m.k_dark_zp / 2)
    m.to_parquet(OUT / "screen.parquet")
    u = m[m.usable]
    print(f"with RV summary: {m.rv_amplitude_robust.notna().sum()}; usable (>= 10 robust transits, errors < K/2): {len(u)}")
    print("amp_ratio percentiles 10/25/50/75/90:", np.percentile(u.amp_ratio.dropna(), [10, 25, 50, 75, 90]).round(2))
    for lo, hi in ((0, 0.5), (0.5, 1.3), (1.3, 2), (2, 1e9)):
        print(f"  amp/2K_dark in [{lo}, {hi}): {int(((u.amp_ratio >= lo) & (u.amp_ratio < hi)).sum())}")


if __name__ == "__main__":
    main()
