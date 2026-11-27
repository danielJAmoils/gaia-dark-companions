"""Tests for the asteroseismic giant-mass calibration (gaiadc.giant_mass)."""
import numpy as np
import pandas as pd
import pytest

from gaiadc import giant_mass as gm
from gaiadc.known_systems import KNOWN
from gaiadc.paths import DATA_DIR
from gaiadc.physics import companion_mass_dark

HAVE_DATA = gm.APOKASC_TSV.exists() and gm.APOKASC_GAIA.exists()
needs_data = pytest.mark.skipif(not HAVE_DATA, reason="APOKASC-3 / Gaia files not downloaded")


def _toy_ref():
    """Two clumps in the CMD with known masses: a 1.0 Msun one and a 2.0 Msun one."""
    rng = np.random.default_rng(1)
    n = 200
    a = pd.DataFrame({"m_g_abs": rng.normal(1.0, 0.05, n), "bp_rp0": rng.normal(1.2, 0.01, n), "Mass": 1.0})
    b = pd.DataFrame({"m_g_abs": rng.normal(-1.0, 0.05, n), "bp_rp0": rng.normal(1.5, 0.01, n), "Mass": 2.0})
    return pd.concat([a, b], ignore_index=True)


def test_knn_recovers_local_mass():
    kn = gm.knn_mass(_toy_ref(), [1.0, -1.0], [1.2, 1.5], k=20)
    assert kn.m1_cal.tolist() == [1.0, 2.0]
    assert (kn.knn_dist < 0.3).all()


def test_knn_flags_far_away_star():
    kn = gm.knn_mass(_toy_ref(), [8.0], [3.0], k=20)
    assert kn.knn_dist.iloc[0] > 5        # outside the calibrated region -> large distance


def test_dwarfs_are_unchanged_and_giants_replaced():
    df = pd.DataFrame({"m_g_abs": [4.7, 1.0], "bp_rp": [0.82, 1.2], "ebpminrp_gspphot": [np.nan, 0.0],
                       "dm_ms": [0.0, -4.0], "m1_ms": [1.00, 2.3]})
    out = gm.calibrated_m1(df, _toy_ref(), k=20)
    assert out.m1_cal.iloc[0] == 1.00                 # dwarf: frozen m1_ms, bit for bit
    assert np.isnan(out.knn_dist.iloc[0])
    assert out.m1_cal.iloc[1] == pytest.approx(1.0)   # giant: CMD-neighbour mass


def test_giant_threshold_matches_prereg():
    assert gm.GIANT_DM_MS == -2.0


def test_lower_m1_lowers_dark_mass():
    """Units/physics: f(M) fixed, lower M1 -> lower M2 (the whole point of the correction)."""
    f = 0.5   # Msun
    assert companion_mass_dark(f, 1.0) < companion_mass_dark(f, 2.0)


@needs_data
def test_apokasc_parse_and_mass_units():
    ak = gm.load_apokasc3()
    assert len(ak) == 15808                       # VizieR table4 row count (2026-11-27)
    m = ak.loc[ak.CatTab == "Gold", "Mass"]
    assert 1.0 < m.median() < 1.6                 # Msun, typical Kepler giant
    assert ak.GaiaDR3.notna().all()


@needs_data
def test_bh2_calibrated_mass_close_to_measured():
    """Gaia BH2's giant (El-Badry+2023b: 1.07 +/- 0.19 Msun) is 2x overestimated by
    the main-sequence relation (2.02). The calibrated M1 must land near 1.07, in both
    CMD spaces. (27 Nov 2026: IR 1.18 [1.06-1.39], Gaia 1.30 [1.07-1.64].)"""
    d = pd.read_parquet(DATA_DIR / "interim" / "derived.parquet")
    bh2 = d[d.source_id == KNOWN["Gaia BH2"]["source_id"]]
    ir = pd.read_parquet(gm.IR_CACHE)[["source_id", "j_m", "h_m", "k_m", "w2mpro"]]
    bh2 = bh2.merge(ir, on="source_id")
    bh2 = pd.concat([bh2, gm.ir_cmd(bh2)], axis=1)
    ref = gm.reference_ir()
    for space in ("ir", "gaia"):
        out = gm.calibrated_m1(bh2, ref, space=space)
        assert out.is_giant.iloc[0]
        assert abs(out.m1_cal.iloc[0] - 1.07) < 2 * 0.19 + 0.1
        assert out.m1_cal_lo.iloc[0] <= 1.07 + 0.19 and out.m1_cal_hi.iloc[0] >= 1.07 - 0.19
        assert out.knn_dist.iloc[0] <= gm.COVERAGE_DIST


@needs_data
def test_run_leaves_dwarfs_unchanged_and_bh1_is_dwarf():
    out = pd.read_csv(gm.OUT_CSV) if gm.OUT_CSV.exists() else gm.run()
    assert len(out) == 1344
    dw = out[out.giant_status == "dwarf_unchanged"]
    assert (dw.dm_ms >= gm.GIANT_DM_MS).all()
    np.testing.assert_allclose(dw.m1_cal, dw.m1_ms, rtol=1e-5)
    assert ((out.giant_status == "dwarf_unchanged") == (out.dm_ms >= gm.GIANT_DM_MS)).all()
    nd = out[out.giant_status == "no_dm_ms_unchanged"]
    assert nd.dm_ms.isna().all()
    np.testing.assert_allclose(nd.m1_cal, nd.m1_ms, rtol=1e-5)


@needs_data
def test_rjce_kepler_field_extinction_is_small_and_consistent_with_gaia():
    """Kepler field: low extinction. RJCE A_Ks should be ~0.05 and about A_G/7
    (A_Ks/A_G ~ 0.14 for a standard law) where GSP-Phot gives A_G."""
    ref = gm.reference_ir()
    assert 0.02 < ref.a_ks.median() < 0.10
    r = ref.a_ks.median() / ref.ag_gspphot.median()
    assert 0.08 < r < 0.25


def test_rjce_zero_for_intrinsic_colour_and_formula():
    # Zasowski+2013 Eq. 1 (WISE): A(Ks) = 0.918 (H - W2 - 0.05)
    assert gm.rjce_aks(10.05, 10.0) == pytest.approx(0.0)
    assert gm.rjce_aks(11.05, 10.0) == pytest.approx(0.918)
    assert gm.rjce_aks(10.0, 10.0) == 0.0          # negative clipped to zero


def test_ir_cmd_units_and_dereddening():
    """10 pc star (parallax 100 mas): M_Ks = Ks - A_Ks; (J-Ks)_0 = J - Ks - 1.5 A_Ks."""
    df = pd.DataFrame({"j_m": [7.0], "h_m": [6.5 + 0.05 + 1 / 0.918 * 0.2], "k_m": [6.3],
                       "w2mpro": [6.5], "parallax": [100.0]})
    out = gm.ir_cmd(df)
    assert out.a_ks.iloc[0] == pytest.approx(0.2)
    assert out.m_ks_abs.iloc[0] == pytest.approx(6.3 - 0.2)
    assert out.jk0.iloc[0] == pytest.approx(0.7 - 0.3)
    df.loc[0, "parallax"] = -1.0
    assert np.isnan(gm.ir_cmd(df).m_ks_abs.iloc[0])
