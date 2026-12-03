"""Test the preregistered scoring on synthetic 'fake DR4' data."""
import numpy as np
import pandas as pd
import pytest

from gaiadc import physics as ph
from gaiadc import score_dr4 as sc


def _fake(n=2000, seed=0):
    rng = np.random.default_rng(seed)
    a0 = rng.uniform(0.5, 5, n); sig = rng.uniform(5, 50, n)
    P = rng.uniform(50, 1000, n); sP = P * 0.01
    A, B, F, G = ph.campbell_to_thiele_innes(a0, rng.uniform(0.1, 3), rng.uniform(0, 6, n), rng.uniform(0, 3, n))
    dr3 = pd.DataFrame(dict(period=P, period_error=sP, a0_mas=a0, significance=sig),
                       index=pd.Index(np.arange(n), name="source_id"))
    real = rng.random(n) < 0.6
    # DR4: real orbits re-measured with smaller errors; spurious ones changed or vanished
    P4 = np.where(real, P + rng.normal(0, sP / 2), P * rng.uniform(0.5, 2, n))
    scale = np.where(real, 1 + rng.normal(0, 0.5 / sig), rng.uniform(0.3, 0.8, n))
    has4 = real | (rng.random(n) < 0.3)
    dr4 = pd.DataFrame(dict(period=P4, period_error=sP / 2, a=A * scale, b=B * scale, f=F * scale,
                            g=G * scale, significance=sig * 1.5), index=dr3.index)[has4]
    matched = pd.Series(True, index=dr3.index)
    return dr3, dr4, matched, real


def test_outcome_recovers_truth():
    dr3, dr4, matched, real = _fake()
    y = sc.orbit_outcome(dr3, dr4, matched)
    assert y.notna().all()
    acc = (y.to_numpy() == real.astype(float)).mean()
    assert acc > 0.97          # 3-sigma rule recovers the injected truth


def test_unmatched_sources_are_excluded_and_no_orbit_handling():
    dr3, dr4, matched, real = _fake()
    matched.iloc[:100] = False
    y = sc.orbit_outcome(dr3, dr4.drop(dr4.index[dr4.index < 100], errors="ignore"), matched)
    assert y.iloc[:100].isna().all()
    y_excl = sc.orbit_outcome(dr3, dr4, pd.Series(True, index=dr3.index), no_orbit_is_zero=False)
    no_orbit = ~dr3.index.isin(dr4.index)
    assert y_excl[no_orbit].isna().all()


def test_auc_and_paired_difference():
    rng = np.random.default_rng(1)
    y = rng.random(3000) < 0.5
    good = y + rng.normal(0, 0.5, 3000); bad = rng.normal(0, 1, 3000)
    auc, ci, n = sc.auc_with_ci(y, good, n_boot=300)
    assert 0.8 < auc < 1 and ci[0] < auc < ci[1] and n == 3000
    d, dci = sc.paired_auc_difference(y, good, bad, n_boot=300)
    assert dci[0] > 0.2
    frac = sc.topn_confirmed_fraction(y, good, ns=(100,))
    assert frac[100]["fraction"] > 0.9 and frac[100]["n_defined"] == 100


def test_match_dr4_closest_and_magnitude_cut():
    neigh = pd.DataFrame({
        "source_id":      [10, 11, 12, 13, 14],     # DR4 ids
        "dr3_source_id":  [1, 1, 2, 3, 4],
        "angular_distance": [5.0, 0.5, 1.0, 1.0, 0.2],
        "magnitude_difference": [0.0, 0.1, 0.9, 0.0, 0.0],   # 12 fails |dG| < 0.5
    })
    m = sc.match_dr4(neigh)
    assert m.loc[1, "dr4_source_id"] == 11          # closer of two candidates
    assert 2 not in m.index                         # magnitude mismatch -> no match
    assert set(m.index) == {1, 3, 4}


def test_match_dr4_never_reuses_a_dr4_source():
    neigh = pd.DataFrame({"source_id": [10, 10], "dr3_source_id": [1, 2],
                          "angular_distance": [0.3, 0.1], "magnitude_difference": [0.0, 0.0]})
    m = sc.match_dr4(neigh)
    assert list(m.index) == [2]                     # merged DR3 pair: closest keeps the DR4 source


def test_prepare_dr4_orbits_keeps_astrometric_and_best():
    raw = pd.DataFrame({
        "source_id": [11, 11, 13, 14], "solution_type": ["Orbital", "Orbital", "SB1", "AstroSpectroSB1"],
        "period": [100, 101, 50, 300], "period_error": [1, 1, 1, 3],
        "semi_major_axis": [1.0, 1.1, np.nan, 2.0], "semi_major_axis_error": [0.1, 0.1, np.nan, 0.2],
        "a_thiele_innes": [1, 1, np.nan, 2], "b_thiele_innes": [0, 0, np.nan, 0],
        "f_thiele_innes": [0, 0, np.nan, 0], "g_thiele_innes": [1, 1, np.nan, 2],
        "significance": [10, 20, 5, 10], "gof": [0, 0, 0, 0], "parallax": [1, 1, 1, 1]})
    match = pd.DataFrame({"dr4_source_id": [11, 13, 14]}, index=pd.Index([1, 3, 4], name="dr3_source_id"))
    o = sc.prepare_dr4_orbits(raw, match)
    assert set(o.index) == {1, 4}                   # SB1 (no Thiele-Innes) is not an astrometric orbit
    assert o.loc[1, "period"] == 101                # higher-significance duplicate kept


def test_outcome_uses_published_a0_error():
    dr3 = pd.DataFrame({"period": [100.0], "period_error": [1.0], "a0_mas": [1.0], "significance": [10.0]},
                       index=pd.Index([1], name="source_id"))
    dr4 = pd.DataFrame({"period": [100.5], "period_error": [0.5], "a0": [1.25], "a0_error": [0.05],
                        "a": [1.0], "b": [0.0], "f": [0.0], "g": [1.0], "significance": [1000.0]},
                       index=pd.Index([1], name="source_id"))
    # sigma3 = a0/sig = 0.1, sigma4 = published 0.05 -> z = 0.25 / 0.112 = 2.2 < 3 -> confirmed.
    y = sc.orbit_outcome(dr3, dr4, pd.Series(True, index=dr3.index))
    assert y.iloc[0] == 1.0
    dr4.loc[1, "a0"] = 1.5                          # z = 0.5 / 0.112 = 4.5 -> not confirmed
    assert sc.orbit_outcome(dr3, dr4, pd.Series(True, index=dr3.index)).iloc[0] == 0.0


def test_metrics_return_nan_for_single_class():
    y = np.ones(10)
    assert np.isnan(sc.auc_with_ci(y, np.arange(10), n_boot=10)[0])
    assert np.isnan(sc.paired_auc_difference(y, np.arange(10), np.arange(10)[::-1], n_boot=10)[0])


# --- Secondary outcome Y2 (dark companion survives) -------------------------
def test_dark_companion_outcome_logic():
    idx = pd.Index([1, 2, 3, 4, 5], name="source_id")
    y = pd.Series([1.0, 1.0, 0.0, np.nan, 1.0], index=idx)
    m2 = pd.Series([2.0, 1.0, 5.0, 5.0, np.nan], index=idx)
    y2 = sc.dark_companion_outcome(y, m2)
    assert y2.tolist()[:3] == [1.0, 0.0, 0.0]
    assert np.isnan(y2[4]) and np.isnan(y2[5])   # no DR4 counterpart; undefined DR4 mass


def _derived():
    from gaiadc.paths import INTERIM_DIR
    p = INTERIM_DIR / "derived.parquet"
    if not p.exists():
        pytest.skip("derived.parquet not built")
    return pd.read_parquet(p)


def test_dr4_dark_mass_identity_reproduces_dr3_masses():
    """If DR4 repeats the DR3 orbit and parallax, the DR4-implied M2 must equal the DR3 m2_dark
    (same units, same primary-mass method). Checked on BH1, BH2 and 2000 random orbits."""
    from gaiadc.known_systems import KNOWN
    d = _derived().set_index("source_id")
    ids = [v["source_id"] for v in KNOWN.values()]
    ids += list(d[d.m2_dark.notna()].sample(2000, random_state=0).index)
    d = d.loc[ids]
    dr3 = d[["phot_g_mean_mag", "a_g_used"]]
    dr4 = pd.DataFrame({"period": d.period, "a0": d.a0_mas, "a0_error": d.a0_mas / d.significance,
                        "parallax": d.parallax}, index=d.index)
    m2 = sc.dr4_dark_mass(dr3, dr4)
    np.testing.assert_allclose(m2.to_numpy(), d.m2_dark.to_numpy(), rtol=1e-6)
    for name, v in KNOWN.items():
        assert m2[v["source_id"]] > 1.4, name


def test_dr4_dark_mass_scales_with_a0_and_parallax():
    """Units/physics: f_M ∝ (a0/plx)^3. Doubling a0 at fixed parallax raises M2;
    a negative parallax gives NaN, not a number."""
    d = _derived().set_index("source_id")
    d = d[d.m2_dark.between(0.5, 5)].head(200)
    dr3 = d[["phot_g_mean_mag", "a_g_used"]]
    base = pd.DataFrame({"period": d.period, "a0": d.a0_mas, "a0_error": 1.0, "parallax": d.parallax}, index=d.index)
    big = base.assign(a0=2 * base.a0)
    m_base, m_big = sc.dr4_dark_mass(dr3, base), sc.dr4_dark_mass(dr3, big)
    assert (m_big > m_base).all()
    # f_M check: with M1 fixed, M2^3/(M1+M2)^2 must rise by exactly 8x
    from gaiadc.primary_mass import absolute_g, load_main_sequence, mass_from_mg
    m1 = mass_from_mg(absolute_g(d.phot_g_mean_mag, d.parallax, d.a_g_used.fillna(0)), load_main_sequence())
    fm = lambda m2: m2**3 / (m1 + m2) ** 2
    np.testing.assert_allclose(fm(m_big.to_numpy()) / fm(m_base.to_numpy()), 8.0, rtol=1e-6)
    neg = sc.dr4_dark_mass(dr3, base.assign(parallax=-1.0))
    assert neg.isna().all()


def test_dr4_dark_mass_given_m1_matches_frozen_method_and_lower_m1_lowers_m2():
    """Sect. 9.2 helper: with M1 = the frozen m1_ms it must reproduce dr4_dark_mass exactly;
    with a lower M1 it must give a lower M2; missing M1 or bad parallax gives NaN."""
    d = _derived().set_index("source_id")
    d = d[d.m2_dark.notna()].sample(500, random_state=1)
    dr3 = d[["phot_g_mean_mag", "a_g_used"]]
    dr4 = pd.DataFrame({"period": d.period, "a0": d.a0_mas, "a0_error": d.a0_mas / d.significance,
                        "parallax": d.parallax}, index=d.index)
    np.testing.assert_allclose(sc.dr4_dark_mass_given_m1(dr4, d.m1_ms).to_numpy(),
                               sc.dr4_dark_mass(dr3, dr4).to_numpy(), rtol=1e-9)
    assert (sc.dr4_dark_mass_given_m1(dr4, 0.5 * d.m1_ms) < sc.dr4_dark_mass_given_m1(dr4, d.m1_ms)).all()
    m1 = d.m1_ms.copy(); m1.iloc[0] = np.nan
    assert np.isnan(sc.dr4_dark_mass_given_m1(dr4, m1).iloc[0])
    assert sc.dr4_dark_mass_given_m1(dr4.assign(parallax=-1.0), d.m1_ms).isna().all()


# ---- 2 Dec 2026 independent review (before DR4): findings 1, 2, 3 and 5 -------------------------
def _toy_dr4(campbell_only=False):
    """Two DR3 sources and their DR4 orbits in DR4 column names."""
    dr3 = pd.DataFrame({"period": [500.0, 800.0], "period_error": [5.0, 8.0], "a0_mas": [1.0, 2.0],
                        "significance": [20.0, 20.0]}, index=pd.Index([1, 2], name="source_id"))
    raw = pd.DataFrame({"source_id": [11, 12], "solution_type": ["Orbital", "AstroSpectroSB1"],
                        "period": [500.0, 800.0], "period_error": [5.0, 8.0],
                        "semi_major_axis": [1.0, 2.0], "semi_major_axis_error": [0.05, 0.1],
                        "a_thiele_innes": [1.0, 2.0], "b_thiele_innes": [0.0, 0.0],
                        "f_thiele_innes": [0.0, 0.0], "g_thiele_innes": [1.0, 2.0],
                        "significance": [20.0, 20.0], "gof": [1.0, 1.0], "parallax": [2.0, 1.0]})
    if campbell_only:
        raw[["a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes"]] = np.nan
    neigh = pd.DataFrame({"source_id": [11, 12], "dr3_source_id": [1, 2], "angular_distance": [1.0, 1.0],
                          "magnitude_difference": [0.0, 0.0]})
    match = sc.match_dr4(neigh)
    return dr3, raw, match


def test_campbell_only_orbits_are_kept_and_confirmed():
    """Finding 1: DR4 Orbital rows with Campbell elements but empty Thiele-Innes still count as orbits (Sect. 9.3)."""
    dr3, raw, match = _toy_dr4(campbell_only=True)
    dr4 = sc.prepare_dr4_orbits(raw, match)
    assert len(dr4) == 2
    y = sc.orbit_outcome(dr3, dr4, pd.Series(True, index=dr3.index))
    assert y.tolist() == [1.0, 1.0]


def test_non_astrometric_type_with_a0_is_not_an_orbit():
    dr3, raw, match = _toy_dr4(campbell_only=True)
    raw.loc[0, "solution_type"] = "VIMF"
    dr4 = sc.prepare_dr4_orbits(raw, match)
    assert list(dr4.index) == [2]


def test_missing_inputs_give_nan_not_zero_and_fallbacks_apply():
    """Finding 2: a blank period_error -> excluded (NaN), counted; blank a0 -> Thiele-Innes; blank a0 error -> a0/significance."""
    dr3, raw, match = _toy_dr4()
    raw.loc[0, "period_error"] = np.nan
    raw.loc[1, "semi_major_axis"] = np.nan          # falls back to Thiele-Innes (a0 = 2)
    dr4 = sc.prepare_dr4_orbits(raw, match)
    y = sc.orbit_outcome(dr3, dr4, pd.Series(True, index=dr3.index))
    assert np.isnan(y.loc[1]) and y.loc[2] == 1.0
    assert y.attrs["n_orbit_missing_inputs"] == 1
    a0, err = sc.dr4_a0(dr4)
    assert a0.loc[2] == pytest.approx(2.0) and err.loc[2] == pytest.approx(2.0 / 20.0)


def test_dark_mass_without_thiele_innes_does_not_crash():
    """Finding 3: the old fallback read a column that did not exist in these functions."""
    dr3, raw, match = _toy_dr4(campbell_only=True)
    dr4 = sc.prepare_dr4_orbits(raw, match)
    phot = pd.DataFrame({"phot_g_mean_mag": [10.0, 11.0], "a_g_used": [0.0, 0.0]}, index=dr3.index)
    m2 = sc.dr4_dark_mass(phot, dr4)
    assert m2.notna().all()
    m2b = sc.dr4_dark_mass_given_m1(dr4, pd.Series([1.0, 1.0], index=dr3.index))
    assert m2b.notna().all()


def test_topn_rule_ties_and_missing_outcomes():
    """Finding 5: ties broken by source_id; the top N is taken BEFORE dropping missing outcomes."""
    idx = pd.Index([5, 3, 9, 1])
    score = pd.Series([1.0, 1.0, 0.5, 0.2], index=idx)          # 5 and 3 tie
    y = pd.Series([0.0, 1.0, np.nan, 1.0], index=idx)
    r = sc.topn_confirmed_fraction(y, score, ns=(2, 3))
    assert r[2]["fraction"] == 0.5 and r[2]["n_defined"] == 2   # top 2 = ids 3 and 5 (tie by id)
    assert r[3]["n_defined"] == 2 and r[3]["n_undefined"] == 1  # id 9 has no outcome; not replaced by id 1
    rank = pd.Series([2, 1, 3, 4], index=idx)
    r2 = sc.topn_confirmed_fraction(y, score, ns=(1,), rank=rank)
    assert r2[1]["fraction"] == 1.0                               # frozen rank puts id 3 first


def test_supp_table_rows_count_in_primary_but_not_in_main_only():
    """Sect. 9.4: an orbit present only in nss_two_body_orbit_supp counts as a DR4 orbit (primary);
    the main-table-only sensitivity run treats it as missing (Y = 0)."""
    from gaiadc.dr4_runner import score
    dr3, raw, match = _toy_dr4()
    raw["orbit_table"] = ["main", "supp"]
    neigh = pd.DataFrame({"source_id": [11, 12], "dr3_source_id": [1, 2], "angular_distance": [1.0, 1.0],
                          "magnitude_difference": [0.0, 0.0]})
    m = sc.prepare_dr4_orbits(raw, sc.match_dr4(neigh))
    assert sorted(m.index) == [1, 2]
    m_main = sc.prepare_dr4_orbits(raw[raw.orbit_table.ne("supp")], sc.match_dr4(neigh))
    y = sc.orbit_outcome(dr3, m_main, pd.Series(True, index=dr3.index))
    assert y.loc[1] == 1.0 and y.loc[2] == 0.0


def test_to_dataframe_decodes_bytes_and_keeps_numeric():
    """DR4-day bug (3 Dec 2026): select_dtypes(include=['str']) raised in pandas 3 on every TAP result."""
    from astropy.table import Table
    from gaiadc.query import _to_dataframe
    t = Table({"source_id": np.array([1, 2], dtype=np.int64), "x": np.array([1.0, 2.0], dtype=np.float32),
               "solution_type": np.array([b"Orbital", b"AstroSpectroSB1"])})
    df = _to_dataframe(t)
    assert df.solution_type.tolist() == ["Orbital", "AstroSpectroSB1"]
    assert df.source_id.dtype == np.int64
    num = _to_dataframe(Table({"a": np.array([1.0], dtype=np.float32)}))   # all-numeric result must not raise
    assert len(num) == 1


def test_supp_supersedes_main_for_the_same_source():
    """Sect. 9.4: a source present in both tables keeps only its _supp solution, even if the main-table
    solution has higher significance (DR4 docs 11.1.3.4: supplementary results supersede the main tables)."""
    dr3, raw, match = _toy_dr4()
    supp = raw.iloc[[0]].copy()
    supp["period"] = 520.0
    supp["significance"] = 5.0           # lower than the main-table row (20)
    raw = pd.concat([raw.assign(orbit_table="main"), supp.assign(orbit_table="supp")], ignore_index=True)
    dr4 = sc.prepare_dr4_orbits(raw, match)
    assert dr4.loc[1, "period"] == 520.0 and dr4.loc[1, "orbit_table"] == "supp"
    assert dr4.loc[2, "orbit_table"] == "main"
