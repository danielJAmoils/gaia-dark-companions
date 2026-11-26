"""Milestone 4 regression test on the real DR3 data (skipped if the cache is absent).

Reference values: El-Badry et al. 2023a (BH1, Sect. 4.3.1 and the Gaia solution
table: P = 185.77 +/- 0.31 d, a0 = 3.00 +/- 0.22 mas) and 2023b (BH2, Sect. 1:
P = 1352 +/- 46 d, f_M(ast) = 6.72 +/- 0.5 Msun).
"""
import pandas as pd
import pytest

from gaiadc.derive import derive
from gaiadc.known_systems import KNOWN
from gaiadc.query import CACHE_FILE

pytestmark = pytest.mark.skipif(not CACHE_FILE.exists(), reason="DR3 cache not downloaded")


@pytest.fixture(scope="module")
def d():
    return derive(pd.read_parquet(CACHE_FILE))


def _row(d, name):
    return d[d.source_id == KNOWN[name]["source_id"]].iloc[0]


def test_bh1_matches_published(d):
    r = _row(d, "Gaia BH1")
    assert r.nss_solution_type == "Orbital"
    assert r.period == pytest.approx(185.77, abs=0.31)
    assert r.a0_mas == pytest.approx(3.00, abs=0.22)
    assert r.dm_ms == pytest.approx(0, abs=0.5)        # main-sequence G dwarf


def test_bh2_matches_published(d):
    r = _row(d, "Gaia BH2")
    assert r.nss_solution_type == "AstroSpectroSB1"
    assert r.period == pytest.approx(1352, abs=46)
    assert r.f_m == pytest.approx(6.72, abs=0.5)
    assert r.dm_ms < -2                                 # giant: flagged off the MS


@pytest.mark.parametrize("name", list(KNOWN))
def test_known_bh_in_top_10_by_mass_function(d, name):
    rank = d.f_m.rank(ascending=False, method="min")[d.source_id == KNOWN[name]["source_id"]].iloc[0]
    assert rank <= 10
