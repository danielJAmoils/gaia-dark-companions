import numpy as np
import pandas as pd

from gaiadc import xray_dr4bh as x


def _row(**kw):
    base = dict(source_id=1, phot_g_mean_mag=12.0, plx_orbit=1.0, ag=0.0, bp_rp=0.82, ebpminrp=0.0, teff=5772.0,
                logg=4.44, m1=1.0, notes=None)
    base.update(kw)
    t = pd.DataFrame([base])
    t["dist_pc"] = 1000.0 / t.plx_orbit
    return t


def test_sun_like_dwarf_is_not_giant():
    t = x.stellar_inputs(_row(phot_g_mean_mag=4.67 + 10.0))      # M_G ~ 4.67 at 1 kpc: the Sun
    assert 0.7 < t.r_rsun.iloc[0] < 1.4
    assert not t.giant.iloc[0] and not t.wd.iloc[0] and not t.sdb.iloc[0]


def test_white_dwarf_flag_from_cmd():
    # BH21-like: G = 18.3 at 202 pc, Bp-Rp 0.32 -> M_G ~ 11.8, blue: a WD, never a giant
    t = x.stellar_inputs(_row(source_id=2, phot_g_mean_mag=18.3, plx_orbit=4.96, bp_rp=0.32, teff=6600.0, logg=1.2))
    assert t.wd.iloc[0] and not t.giant.iloc[0]


def test_bh15_override_uses_dpac_values():
    sid = 4144158418573343744
    t = x.stellar_inputs(_row(source_id=sid, phot_g_mean_mag=12.9, plx_orbit=0.318, bp_rp=2.86, ag=3.74,
                              ebpminrp=1.94, teff=5490.0, logg=1.66, m1=0.8))
    assert t.r_rsun.iloc[0] == 49.0 and t.teff.iloc[0] == 4431.0 and t.dist_pc.iloc[0] == 2760.0
    assert np.isclose(t.l_lsun.iloc[0], 49.0 ** 2 * (4431 / 5772) ** 4)
    assert t.giant.iloc[0]
