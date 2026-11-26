import numpy as np
import pandas as pd
import pytest

from gaiadc import primary_mass as pm

pytestmark = pytest.mark.skipif(not pm.MAMAJEK_FILE.exists(),
                                reason="Mamajek table not downloaded")


@pytest.fixture(scope="module")
def ms():
    return pm.load_main_sequence()


def test_distance_modulus_units():
    # 100 pc <=> parallax 10 mas; distance modulus 5 mag.
    assert pm.absolute_g(10.0, 10.0) == pytest.approx(5.0)
    # 10 pc <=> parallax 100 mas; M = m.
    assert pm.absolute_g(4.0, 100.0) == pytest.approx(4.0)
    # Extinction makes the star intrinsically brighter (smaller M).
    assert pm.absolute_g(10.0, 10.0, a_g=0.5) == pytest.approx(4.5)
    assert np.isnan(pm.absolute_g(10.0, -1.0))


def test_sun_like_star(ms):
    # Mamajek G2V: M_G = 4.635, 1.00 Msun (the table row itself)
    assert pm.mass_from_mg(4.635, ms) == pytest.approx(1.0, abs=0.01)


def test_mass_decreases_toward_fainter_stars(ms):
    m = pm.mass_from_mg(np.array([3.0, 5.0, 8.0, 12.0]), ms)
    assert np.all(np.diff(m) < 0)


def test_no_extrapolation(ms):
    assert np.isnan(pm.mass_from_mg(-1.0, ms))   # brighter than the table (giant/B star)
    assert np.isnan(pm.mass_from_mg(20.0, ms))


def test_ms_offset_zero_on_sequence_and_negative_for_giant(ms):
    assert pm.ms_offset(4.635, 0.823, ms) == pytest.approx(0.0, abs=0.05)
    # A red-clump-like star (M_G ~ 0.5, Bp-Rp ~ 1.2) is far above the dwarf sequence.
    assert pm.ms_offset(0.5, 1.2, ms) < -4


def test_primary_mass_table_uses_orbital_parallax(ms):
    df = pd.DataFrame({"phot_g_mean_mag": [9.635], "parallax": [10.0], "gs_parallax": [999.0],
                       "bp_rp": [0.823], "ag_gspphot": [np.nan], "ebpminrp_gspphot": [np.nan]})
    out = pm.primary_mass_table(df, ms)
    assert out["m_g_abs"].iloc[0] == pytest.approx(4.635)
    assert out["m1_ms"].iloc[0] == pytest.approx(1.0, abs=0.01)
