import numpy as np
import pandas as pd
import pytest

from gaiadc import features as ft
from gaiadc.known_systems import KNOWN


def test_au_per_year_constant():
    assert ft.AU_PER_YR_KMS == pytest.approx(1.495978707e8 / (365.25 * 86400), rel=1e-5)


def test_sun_reflex_velocity_from_earth():
    """The Sun's reflex motion due to Earth is about 0.09 m/s (the well-known
    'Earth-twin' RV signal). a1 = 1 au * m_E / M_sun, P = 1 yr, i = 90, e = 0."""
    k = ft.predicted_k_kms(3.003e-6, 90.0, 365.25, 0.0)
    assert k * 1e3 == pytest.approx(0.0894, rel=0.01)   # m/s


def test_k_scales_correctly():
    k0 = ft.predicted_k_kms(1.0, 90, 365.25, 0.0)
    assert ft.predicted_k_kms(2.0, 90, 365.25, 0.0) == pytest.approx(2 * k0)   # proportional to a
    assert ft.predicted_k_kms(1.0, 90, 4 * 365.25, 0.0) == pytest.approx(k0 / 4)  # inversely to P
    assert ft.predicted_k_kms(1.0, 30, 365.25, 0.0) == pytest.approx(k0 / 2)  # sin(i)
    assert ft.predicted_k_kms(1.0, 0, 365.25, 0.0) == pytest.approx(0, abs=1e-12)  # face-on


def test_baseline_is_34_months():
    assert ft.DR3_BASELINE_DAYS == pytest.approx(1035, abs=2)


# ---- labels (need the downloaded El-Badry 2026 tables) ---------------------
labels_mod = pytest.importorskip("gaiadc.labels")


@pytest.fixture(scope="module")
def lab():
    if not (labels_mod.EB26_TABLES / "table7_astrometric_candidates.csv").exists():
        pytest.skip("El-Badry 2026 tables not downloaded")
    return labels_mod.build_labels().set_index("source_id")


def test_known_bhs_are_positive(lab):
    for v in KNOWN.values():
        assert lab.loc[v["source_id"], "orbit_ok"] == 1
        assert lab.loc[v["source_id"], "dark_ok"] == 1


def test_top_spurious_are_negative(lab):
    # The three top-5 f_M sources rejected in El-Badry+2023a App. E
    for sid in (3640889032890567040, 4467000291193143808, 6281177228434199296):
        assert lab.loc[sid, "orbit_ok"] == 0


def test_label_counts_match_paper(lab):
    eb = lab[lab.reference == "ElBadry2026"]
    assert (eb.orbit_ok == 1).sum() == 41        # Table 3: 41 reliable joint solutions
    assert len(eb) == 76                         # Table 7: 76 astrometric candidates


def test_labels_are_in_dr3_table(lab):
    from gaiadc.query import CACHE_FILE
    if not CACHE_FILE.exists():
        pytest.skip("DR3 cache not downloaded")
    ids = pd.read_parquet(CACHE_FILE, columns=["source_id"]).source_id
    assert lab.index.isin(ids).all()


# ---- model design guards ----------------------------------------------------
def test_reliability_model_has_no_mass_features():
    from gaiadc import model as M
    assert not (set(M.RELIABILITY_FEATURES) & M.MASS_FEATURES)
    assert not any("m2" in f or "f_m" in f or "amrf" in f for f in M.RELIABILITY_FEATURES)


def test_mass_veto_threshold_above_most_massive_known_bh():
    """Gaia BH3: 32.70 +/- 0.82 Msun (Panuzzo+2024), the most massive known Galactic stellar BH."""
    from gaiadc import model as M
    assert M.F_M_IMPLAUSIBLE > 32.70 + 5 * 0.82
    assert list(M.implausible([11.1, 121.5])) == [False, True]   # BH1 kept; rank-1 spurious vetoed


def test_alias_crowding_detects_injected_cluster():
    """Random sky + random periods: no crowding. Inject 6 sources with the same
    period in one small patch: they must stand out."""
    rng = np.random.default_rng(1)
    n = 20000
    l = rng.uniform(0, 360, n); b = np.degrees(np.arcsin(rng.uniform(-1, 1, n)))
    lp = rng.normal(2.5, 0.4, n)
    l[:6] = 100 + rng.normal(0, 0.5, 6); b[:6] = 20 + rng.normal(0, 0.5, 6); lp[:6] = 2.9
    c = ft.alias_crowding(lp, l, b, radius_deg=5.0)
    assert c[:6].min() > 4                       # injected cluster: P < 1e-4
    assert np.percentile(c[6:], 99) < 2.5        # background is unremarkable


def test_labels_v2_integrity():
    lm = pytest.importorskip("gaiadc.labels")
    if not (lm.SBX_DIR / "orbits.parquet").exists() or not (lm.EB26_TABLES / "table7_astrometric_candidates.csv").exists():
        pytest.skip("SBX or El-Badry tables not downloaded")
    v2 = lm.build_labels_v2().set_index("source_id")
    v1 = lm.build_labels().set_index("source_id")
    # v1 labels unchanged inside v2
    pd.testing.assert_series_equal(v2.loc[v1.index, "orbit_ok"], v1.orbit_ok, check_names=False)
    assert v2.orbit_ok.notna().sum() >= 200
    # the triple (SBX inner 0.42 d orbit vs Gaia 454 d) must not be labelled wrong
    assert np.isnan(v2.loc[1325067886936436224, "orbit_ok"])
