"""Tests for the DR4-day vetting kit (gaiadc.vet_dr4), run offline on DR3 data posed as DR4."""
import numpy as np
import pandas as pd
import pytest

from gaiadc import giant_mass as gm
from gaiadc import vet_dr4 as v
from gaiadc.known_systems import KNOWN
from gaiadc.paths import DATA_DIR

HAVE = (DATA_DIR / "interim" / "derived.parquet").exists() and gm.IR_CACHE.exists() and gm.APOKASC_GAIA.exists()
needs_data = pytest.mark.skipif(not HAVE, reason="local data not available")


def test_a1sini_units():
    """K = 30 km/s, P = 1 yr, e = 0: a1 sin i = K P / (2 pi) = 1.0066 AU; times parallax 2 mas = 2.013 mas."""
    assert v.a1sini_mas(30.0, 365.25, 0.0, 1.0) == pytest.approx(30 * 365.25 * 86400 / (2 * np.pi) / 1.495978707e8)
    assert v.a1sini_mas(30.0, 365.25, 0.0, 2.0) == pytest.approx(2.0133, rel=1e-3)


def test_luminous_ratio_dark_is_one():
    df = pd.DataFrame({"semi_major_axis": [v.a1sini_mas(20, 500, 0.3, 1.5) / np.sin(np.radians(60))],
                       "semi_major_axis_error": [0.01], "inclination": [60.0], "semi_amplitude_primary": [20.0],
                       "semi_amplitude_primary_error": [0.2], "period": [500.0], "period_error": [1.0],
                       "eccentricity": [0.3], "parallax": [1.5], "parallax_error": [0.02]})
    r = v.luminous_ratio(df)
    assert r.r_a0a1.iloc[0] == pytest.approx(1.0)
    assert abs(r.z_a0a1.iloc[0]) < 1e-6


def test_query_has_mass_function_cut_and_types():
    q = v.build_query(0.3, 5.0)
    assert "POWER(o.semi_major_axis / o.parallax, 3) / POWER(o.period / 365.25, 2) >= 0.3" in q
    assert "'Orbital'" in q and "'AstroSpectroSB1'" in q and "o.gof" in q


def _as_dr4(ids):
    """DR3 orbits of the given sources, rewritten with DR4 column names (Campbell + K)."""
    d = pd.read_parquet(DATA_DIR / "interim" / "derived.parquet").set_index("source_id").loc[ids]
    k = 2 * np.pi * np.hypot(d.c_thiele_innes, d.h_thiele_innes) * 1.495978707e8 / (
        d.period * 86400 * np.sqrt(1 - d.eccentricity**2))          # km/s from C, H in AU
    t = pd.DataFrame({"source_id": d.index, "dr3_source_id": d.index, "solution_type": d.nss_solution_type.values,
                      "period": d.period.values, "period_error": d.period_error.values,
                      "eccentricity": d.eccentricity.values, "eccentricity_error": d.eccentricity_error.values,
                      "semi_major_axis": d.a0_mas.values, "semi_major_axis_error": (d.a0_mas / d.significance).values,
                      "inclination": d.inclination_deg.values, "parallax": d.parallax.values,
                      "parallax_error": d.parallax_error.values, "significance": d.significance.values,
                      "gof": d.goodness_of_fit.values, "semi_amplitude_primary": k.values,
                      "semi_amplitude_primary_error": (0.02 * k).values,
                      "phot_g_mean_mag": d.phot_g_mean_mag.values, "bp_rp": d.bp_rp.values,
                      "ag_gspphot": d.ag_gspphot.values, "ebpminrp_gspphot": d.ebpminrp_gspphot.values})
    ir = pd.read_parquet(gm.IR_CACHE)[["source_id", "j_m", "h_m", "k_m", "w2mpro"]].rename(
        columns={"source_id": "dr3_source_id"})
    return t.merge(ir, on="dr3_source_id", how="left")


@needs_data
def test_bh1_bh2_survive_vetting():
    ids = [KNOWN["Gaia BH1"]["source_id"], KNOWN["Gaia BH2"]["source_id"]]
    t = v.vet(_as_dr4(ids), gm.reference_ir()).set_index("source_id")
    for sid in ids:
        assert t.loc[sid, "simon_cut"], sid                # Simon+2026: the cut keeps BH1 and BH2
        assert not t.loc[sid, "luminous_flag"], sid
        assert t.loc[sid, "vet_pass"], sid
        assert t.loc[sid, "m2_cal"] > 5                    # black-hole masses survive
    bh2 = t.loc[KNOWN["Gaia BH2"]["source_id"]]
    assert bh2.giant and bh2.calib_status == "giant_calibrated"
    assert abs(bh2.m1_cal - 1.07) < 0.5                    # measured 1.07 +/- 0.19 (El-Badry+2023b)
    bh1 = t.loc[KNOWN["Gaia BH1"]["source_id"]]
    assert bh1.calib_status == "dwarf_unchanged" and bh1.m1_cal == pytest.approx(bh1.m1_ms)


@needs_data
def test_frozen_m2_reproduced_for_dwarfs():
    """For a dwarf, vet() with DR3 values must reproduce the frozen m2_dark (same method)."""
    d = pd.read_parquet(DATA_DIR / "interim" / "derived.parquet")
    ids = d[(d.dm_ms > -1) & d.m2_dark.notna()].sample(50, random_state=3).source_id.tolist()
    t = v.vet(_as_dr4(ids)).set_index("source_id")
    np.testing.assert_allclose(t.loc[ids, "m2_dark"], d.set_index("source_id").loc[ids, "m2_dark"], rtol=1e-6)


@needs_data
def test_known_lists_has_frozen_and_external():
    k = v.known_lists()
    assert k.dr3_source_id.is_unique
    assert k.known.str.contains("frozen_dr3_orbit").sum() == 168065
    assert k.known.str.contains("MullerHorn2026").any()
