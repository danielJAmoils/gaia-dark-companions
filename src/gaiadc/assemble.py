"""Assemble data/interim/features_full.parquet: model features plus frozen
hypothesis/exploratory columns from the extra data (run before freeze.py).

Run: python -m gaiadc.assemble
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from gaiadc import extra_features as xf
from gaiadc.features import build_features
from gaiadc.paths import INTERIM_DIR, RAW_DIR

DR2_PROVISIONAL_FLOOR = 0.1   # mas/yr; the DR2-DR3 check is EXPLORATORY (not calibrated)


def main() -> None:
    d = pd.read_parquet(INTERIM_DIR / "derived.parquet")
    F = build_features(d)
    F.insert(0, "source_id", d.source_id.values)
    # orbit / image-elongation alignment (H7)
    ipd = pd.read_parquet(RAW_DIR / "extra_ipd.parquet")
    m = d[["source_id", "a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes",
           "eccentricity"]].merge(ipd, on="source_id", how="left")
    pa, _ = xf.orbit_sky_ellipse(m.a_thiele_innes, m.b_thiele_innes, m.f_thiele_innes,
                                 m.g_thiele_innes, m.eccentricity)
    F["ipd_align"] = np.asarray(xf.ipd_alignment(pa, m.ipd_gof_harmonic_phase))
    # DR2-DR3 exploratory check
    gs = pd.read_parquet(RAW_DIR / "extra_gs.parquet")
    dr2 = pd.read_parquet(RAW_DIR / "extra_dr2.parquet")
    pr = pd.read_parquet(INTERIM_DIR / "dr2dr3_pred.parquet")
    j = d[["source_id", "phot_g_mean_mag"]].merge(gs, on="source_id").merge(dr2, on="source_id").merge(pr, on="source_id")
    j = j[xf.dr2_match_ok(j).values & j.dr2_pmra.notna()]
    ora, odec = j.dr2_pmra - j.pmra, j.dr2_pmdec - j.pmdec
    f2 = DR2_PROVISIONAL_FLOOR ** 2
    sra = np.sqrt(j.dr2_pmra_error**2 + j.pmra_error**2 + f2 + j.samp_sd_ra**2)
    sde = np.sqrt(j.dr2_pmdec_error**2 + j.pmdec_error**2 + f2 + j.samp_sd_dec**2)
    dchi2 = (ora / sra)**2 + (odec / sde)**2 - ((ora - j.pred_dmu_ra) / sra)**2 - ((odec - j.pred_dmu_dec) / sde)**2
    F = F.merge(pd.DataFrame({"source_id": j.source_id, "dr2_dchi2": dchi2.values}), on="source_id", how="left")
    # variability (exploratory)
    v = pd.read_parquet(RAW_DIR / "extra_vari.parquet")[["source_id", "best_class_name"]]
    F = F.merge(gs[["source_id", "phot_variable_flag"]], on="source_id", how="left").merge(v, on="source_id", how="left")
    F["is_variable"] = (F.pop("phot_variable_flag") == "VARIABLE").astype(int)
    F["is_ecl"] = (F.pop("best_class_name") == "ECL").astype(int)
    assert (F.source_id.values == d.source_id.values).all()
    F.to_parquet(INTERIM_DIR / "features_full.parquet", index=False)
    print(f"features_full: {F.shape}; ipd_align NaN {F.ipd_align.isna().mean():.3f}; "
          f"dr2_dchi2 NaN {F.dr2_dchi2.isna().mean():.3f}; variable {F.is_variable.sum()}; ECL {F.is_ecl.sum()}")


if __name__ == "__main__":
    main()
