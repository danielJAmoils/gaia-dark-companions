"""Predicted X-ray luminosity of a dormant compact companion accreting the star's wind.

Physics (each formula read in the cited PDF unless marked otherwise):

1. Wind of the luminous star.
   * Giants: Reimers law, Mdot_w = 4e-13 beta_R (L/Lsun)(R/Rsun)(M/Msun)^-1 Msun/yr,
     beta_R = 0.1 for RGB stars (Rodriguez et al. 2024 [R24] Eq. 3, citing Reimers 1975, Choi+2016).
   * Dwarfs: the solar value 2e-14 Msun/yr ([R24] Sect. 3.1, citing Wang 1998).
   * Wind speed: [R24] Eq. 4 takes v_w = beta_w * v_esc, v_esc = 600 (M/Msun)^0.5 (R/Rsun)^-0.5 km/s.
     Red-giant winds are much slower than v_esc: < 10 km/s near the RGB tip, terminal
     speeds up to ~20 km/s (Pacucci & Loeb 2022, citing Yasuda+2019 and El Mellah+2020;
     those two NOT read). Because the answer scales roughly as v^-4, we do not pick one
     speed: we report the critical wind speed at which the prediction equals the limit.

2. Capture: Bondi-Hoyle-Lyttleton ([R24] Eq. 1),
     Mdot_BHL = 4 pi G^2 M^2 rho / v_rel^3,   rho = Mdot_w / (4 pi d^2 v_w).
   [R24] set v_rel = v_w. We use v_rel^2 = v_w^2 + v_orb^2 (the accretor moves through the
   wind), which matters when the wind is slow. 1/d^2 is averaged over the Keplerian orbit:
   <1/d^2> = 1 / (a^2 sqrt(1 - e^2)). Capped at Mdot_w (cannot accrete more than is lost).

3. Inflow with outflows: only a fraction reaches the inner region, Mdot(r) ~ r^s, s = 0.5
   ([R24] Eq. 6, citing Yuan et al. 2012): Mdot_in = Mdot_BHL (R_in / R_acc)^s, R_acc = G M / v_rel^2,
   R_in = 10 R_s for a BH. We apply the same reduction to NS and WD (R_in = stellar radius) as a
   variant; the default for NS/WD is NO reduction (upper bound).

4. Radiation.
   * BH: hot-accretion-flow efficiency of Xie & Yuan 2012 [XY12] Eq. 11 + Table 1,
     eps = eps0 (Mdot_net / Mdot_c)^a, Mdot_c = 1e-2 Mdot_Edd, Mdot_Edd = 10 L_Edd / c^2.
     Above the table's range we use the thin-disc 0.1.
   * NS, WD: a surface, so L = G M Mdot / R (all released energy radiated). NS R = 12 km
     (assumed). WD R from the Nauenberg (1972) relation (from memory; checked against Sirius B
     in the tests). A magnetic propeller can stop NS accretion entirely: NS values are upper limits.
   * Band: all of L is assumed to come out in the eROSITA 0.2-2.3 keV band. This is an upper
     bound (f_band <= 1), so "eROSITA cannot see it" conclusions are conservative.

Units: cgs internally; inputs in solar units, km/s, days.
"""
from __future__ import annotations

import numpy as np

G = 6.674e-8
C = 2.998e10
MSUN = 1.989e33
RSUN = 6.957e10
LSUN = 3.828e33
AU = 1.496e13
YR = 3.156e7
DAY = 86400.0
KM = 1e5
L_EDD_PER_MSUN = 1.26e38          # erg/s, hydrogen (4 pi G m_p c / sigma_T)
MDOT_SUN_WIND = 2e-14             # Msun/yr ([R24], Wang 1998)
R_NS_KM = 12.0
M_CH = 1.44

# Xie & Yuan 2012 Table 1 (alpha = 0.1): rows (upper edge of Mdot_net/Mdot_Edd, eps0, a)
XY12 = {
    0.5: [(2.9e-5, 1.58, 0.65), (3.3e-3, 0.055, 0.076), (5.3e-3, 0.17, 1.12)],
    0.1: [(9.4e-5, 0.12, 0.59), (5.0e-3, 0.026, 0.27), (6.6e-3, 0.50, 4.53)],
}


def v_esc_kms(m_msun, r_rsun):
    """[R24] Eq. 4 with beta_w = 1: 600 (M/Msun)^0.5 (R/Rsun)^-0.5 km/s
    (= sqrt(2GM/R); the exact constant is 617.7 km/s)."""
    return 600.0 * np.sqrt(np.asarray(m_msun, float) / np.asarray(r_rsun, float))


def reimers_mdot(l_lsun, r_rsun, m_msun, beta_r: float = 0.1):
    """[R24] Eq. 3, Msun/yr."""
    return 4e-13 * beta_r * np.asarray(l_lsun, float) * np.asarray(r_rsun, float) / np.asarray(m_msun, float)


def separation_au(period_d, m_tot_msun):
    """Kepler III: a^3 = G M P^2 / 4 pi^2 (relative orbit), in au."""
    p = np.asarray(period_d, float) * DAY
    return (G * np.asarray(m_tot_msun, float) * MSUN * p**2 / (4 * np.pi**2)) ** (1 / 3) / AU


def mdot_edd_msun_yr(m_msun):
    """Mdot_Edd = 10 L_Edd / c^2 ([XY12] definition), Msun/yr."""
    return 10 * L_EDD_PER_MSUN * np.asarray(m_msun, float) / C**2 * YR / MSUN


def bhl_mdot(m_acc_msun, mdot_w_msun_yr, v_w_kms, inv_d2_au2, v_orb_kms=0.0, cap: bool = True):
    """Bondi-Hoyle-Lyttleton accretion rate (Msun/yr). inv_d2_au2 = <1/d^2> in au^-2."""
    v_w = np.asarray(v_w_kms, float) * KM
    v_rel2 = v_w**2 + (np.asarray(v_orb_kms, float) * KM) ** 2
    mw = np.asarray(mdot_w_msun_yr, float)
    rho_d2 = mw * MSUN / YR / (4 * np.pi * v_w)                     # rho * d^2
    md = 4 * np.pi * G**2 * (np.asarray(m_acc_msun, float) * MSUN) ** 2 * rho_d2 * \
        np.asarray(inv_d2_au2, float) / AU**2 / v_rel2**1.5
    md = md * YR / MSUN
    return np.minimum(md, mw) if cap else md


def r_acc_cm(m_msun, v_rel_kms):
    """[R24] Eq. 6 characteristic accretion radius G M / v^2."""
    return G * np.asarray(m_msun, float) * MSUN / (np.asarray(v_rel_kms, float) * KM) ** 2


def wd_radius_rsun(m_msun):
    """Nauenberg (1972) zero-temperature WD mass-radius relation (from memory, see tests)."""
    x = np.asarray(m_msun, float) / M_CH
    with np.errstate(invalid="ignore"):
        return 0.0112 * np.sqrt(x ** (-2 / 3) - x ** (2 / 3))


def xie_yuan_eps(mdot_over_edd, delta: float = 0.5):
    """[XY12] Eq. 11 / Table 1 radiative efficiency of a hot accretion flow (alpha = 0.1)."""
    m = np.asarray(mdot_over_edd, float)
    out = np.full(m.shape, 0.1)                                      # beyond the table: thin disc
    lo = 0.0
    for hi, eps0, a in XY12[delta]:
        sel = (m > lo) & (m <= hi)
        out = np.where(sel, eps0 * (m / 1e-2) ** a, out)
        lo = hi
    return np.where(m > 0, out, np.nan)


def luminosity(kind: str, m_acc_msun, mdot_w_msun_yr, v_w_kms, inv_d2_au2, v_orb_kms,
               s_outflow: float | None = None, delta: float = 0.5):
    """Accretion luminosity (erg/s) for kind in {"bh", "ns", "wd"}.
    s_outflow: power of the r^s inflow reduction; default 0.5 for BH, 0 (none) for NS/WD."""
    m = np.asarray(m_acc_msun, float)
    v_rel = np.sqrt(np.asarray(v_w_kms, float) ** 2 + np.asarray(v_orb_kms, float) ** 2)
    md = bhl_mdot(m, mdot_w_msun_yr, v_w_kms, inv_d2_au2, v_orb_kms)
    if kind == "bh":
        s = 0.5 if s_outflow is None else s_outflow
        r_in = 10 * 2 * G * m * MSUN / C**2
    elif kind == "ns":
        s = 0.0 if s_outflow is None else s_outflow
        r_in = R_NS_KM * KM * np.ones_like(m)
    elif kind == "wd":
        s = 0.0 if s_outflow is None else s_outflow
        r_in = wd_radius_rsun(m) * RSUN
    else:
        raise ValueError(kind)
    red = np.minimum(1.0, (r_in / r_acc_cm(m, v_rel)) ** s)
    md_in = md * red                                                  # Msun/yr
    mdot_cgs = md_in * MSUN / YR
    if kind == "bh":
        eps = xie_yuan_eps(md_in / mdot_edd_msun_yr(m), delta)
        return eps * mdot_cgs * C**2
    return G * m * MSUN * mdot_cgs / r_in


def critical_wind_speed(kind: str, l_limit, m_acc_msun, mdot_w_msun_yr, inv_d2_au2, v_orb_kms,
                        v_lo: float = 1.0, v_hi: float = 3000.0, n: int = 400, **kw):
    """The fastest wind (km/s) for which the predicted luminosity still reaches l_limit, i.e.
    eROSITA would have detected accretion for this wind speed or (mostly) slower ones.
    L(v_w) is not monotonic for a BH in the capped regime, so we scan a log grid instead of
    bisecting. Returns 0 if no v in [v_lo, v_hi] reaches the limit, v_hi if v_hi still does."""
    args = [np.atleast_1d(np.asarray(x, float)) for x in (l_limit, m_acc_msun, mdot_w_msun_yr, inv_d2_au2, v_orb_kms)]
    lim, m, mw, id2, vo = np.broadcast_arrays(*args)
    grid = np.geomspace(v_lo, v_hi, n)
    ok = np.zeros((n, lim.size), bool)
    for i, v in enumerate(grid):
        ok[i] = luminosity(kind, m, mw, np.full(lim.shape, v), id2, vo, **kw) >= lim
    idx = np.where(ok.any(axis=0), n - 1 - np.argmax(ok[::-1], axis=0), -1)
    v = np.where(idx >= 0, grid[np.clip(idx, 0, n - 1)], 0.0)
    return np.where(np.isfinite(lim) & np.isfinite(m), v, np.nan)


# ---------------------------------------------------------------------------
# Application to the frozen secondary-test candidates and the eRASS:3 limits
GIANT_DM_MS = -2.0
V_SLOW_GIANT = 20.0     # km/s, upper end of red-giant wind terminal speeds (Pacucci & Loeb 2022, secondhand)


def _teff_from_colour(bp_rp0):
    """Dwarf colour-Teff from the Mamajek table (used only where GSP-Phot Teff is missing)."""
    from gaiadc.primary_mass import MAMAJEK_FILE
    lines = MAMAJEK_FILE.read_text().splitlines()
    start = next(i for i, l in enumerate(lines) if l.startswith("#SpT"))
    hdr = lines[start].lstrip("#").split()
    rows = []
    for l in lines[start + 1:]:
        if l.startswith("#"):
            break
        p = l.split()
        if len(p) == len(hdr):
            rows.append(p)
    import pandas as pd
    t = pd.DataFrame(rows, columns=hdr)
    c = pd.to_numeric(t["Bp-Rp"], errors="coerce"); T = pd.to_numeric(t["Teff"], errors="coerce")
    ok = c.notna() & T.notna()
    o = np.argsort(c[ok].to_numpy())
    return np.interp(np.asarray(bp_rp0, float), c[ok].to_numpy()[o], T[ok].to_numpy()[o], left=np.nan, right=np.nan)


def candidate_table():
    """One row per secondary-test candidate covered by eRASS:3, with every model input."""
    import pandas as pd
    from gaiadc.paths import DATA_DIR
    g = pd.read_csv(DATA_DIR.parent / "phase2" / "giant_mass_pre_dr4.csv")
    x = pd.read_csv(DATA_DIR / "interim" / "triage_erass3.csv")
    x = x[x.sets.str.contains("frozen_candidate")].drop_duplicates("source_id")
    d = pd.read_parquet(DATA_DIR / "interim" / "derived.parquet",
                        columns=["source_id", "eccentricity", "teff_gspphot", "bp_rp", "ebpminrp_gspphot"])
    t = g.merge(x[["source_id", "covered", "detected", "lx", "lx_ul", "lbol"]], on="source_id", how="left")
    t = t.merge(d, on="source_id", how="left")
    t["giant"] = t.dm_ms < GIANT_DM_MS
    t["m1"] = np.where(t.giant_status == "giant_calibrated", t.m1_cal, t.m1_ms)
    t["m2"] = np.where(t.giant_status == "giant_calibrated", t.m2_cal, t.m2_dark)
    teff_c = _teff_from_colour(t.bp_rp - t.ebpminrp_gspphot.fillna(0))
    t["teff"] = t.teff_gspphot.fillna(pd.Series(teff_c, index=t.index))
    t["teff_src"] = np.where(t.teff_gspphot.notna(), "gspphot", np.where(np.isfinite(teff_c), "colour", "none"))
    t["l_lsun"] = t.lbol / LSUN
    t["r_rsun"] = np.sqrt(t.l_lsun) / (t.teff / 5772.0) ** 2
    t["mdot_w"] = np.where(t.giant, reimers_mdot(t.l_lsun, t.r_rsun, t.m1, 0.1), MDOT_SUN_WIND)
    t["v_esc"] = v_esc_kms(t.m1, t.r_rsun)
    t["a_au"] = separation_au(t.period, t.m1 + t.m2)
    t["v_orb"] = np.sqrt(G * (t.m1 + t.m2) * MSUN / (t.a_au * AU)) / KM
    t["inv_d2"] = 1.0 / (t.a_au**2 * np.sqrt(1 - t.eccentricity.fillna(0) ** 2))
    t["l_limit"] = np.where(t.detected == True, t.lx, t.lx_ul)            # noqa: E712
    t["kind"] = np.select([t.m2 < 1.35, t.m2 < 2.5], ["wd", "ns"], "bh")
    return t


def predict(t):
    t = t.copy()
    for kind in ("wd", "ns", "bh"):
        t[f"L_{kind}_vesc"] = luminosity(kind, t.m2, t.mdot_w, t.v_esc, t.inv_d2, t.v_orb)
        t[f"vcrit_{kind}"] = critical_wind_speed(kind, t.l_limit, t.m2, t.mdot_w, t.inv_d2, t.v_orb)
    for kind in ("wd", "ns"):   # variant: the same r^0.5 inflow loss as for the BH
        t[f"vcrit_{kind}_outflow"] = critical_wind_speed(kind, t.l_limit, t.m2, t.mdot_w, t.inv_d2, t.v_orb,
                                                         s_outflow=0.5)
    t["L_bh_vesc_delta01"] = luminosity("bh", t.m2, t.mdot_w, t.v_esc, t.inv_d2, t.v_orb, delta=0.1)
    t["L_vesc_own"] = np.select([t.kind == "wd", t.kind == "ns"], [t.L_wd_vesc, t.L_ns_vesc], t.L_bh_vesc)
    t["vcrit_own"] = np.select([t.kind == "wd", t.kind == "ns"], [t.vcrit_wd, t.vcrit_ns], t.vcrit_bh)
    t["log_limit_over_pred_vesc"] = np.log10(t.l_limit / t.L_vesc_own)
    # BHL is only meaningful while the capture radius 2GM/v_rel^2 is smaller than the orbit.
    # v_bhl_valid = relative speed at which 2GM/v^2 = a; below it the rate is set by the cap.
    t["v_bhl_valid"] = np.sqrt(2 * G * t.m2 * MSUN / (t.a_au * AU)) / KM
    t["bhl_valid_at_vcrit"] = np.sqrt(t.vcrit_own**2 + t.v_orb**2) > t.v_bhl_valid
    t["L_own_v20"] = np.select([t.kind == "wd", t.kind == "ns"],
                               [luminosity("wd", t.m2, t.mdot_w, V_SLOW_GIANT, t.inv_d2, t.v_orb),
                                luminosity("ns", t.m2, t.mdot_w, V_SLOW_GIANT, t.inv_d2, t.v_orb)],
                               luminosity("bh", t.m2, t.mdot_w, V_SLOW_GIANT, t.inv_d2, t.v_orb))
    t["group"] = np.select([~t.giant, t.giant_status == "giant_calibrated"], ["dwarf", "giant_calibrated"],
                           "giant_uncalibrated")
    return t


if __name__ == "__main__":
    import pandas as pd
    from gaiadc.paths import DATA_DIR
    t = predict(candidate_table())
    out = DATA_DIR / "interim" / "wind_accretion_candidates.csv"
    t.to_csv(out, index=False)
    cols = ["source_id", "group", "kind", "nss_solution_type", "period", "eccentricity", "m1", "m2", "teff", "teff_src",
            "l_lsun", "r_rsun", "mdot_w", "v_esc", "v_orb", "a_au", "detected", "l_limit",
            "L_wd_vesc", "L_ns_vesc", "L_bh_vesc", "vcrit_wd", "vcrit_ns", "vcrit_bh",
            "vcrit_wd_outflow", "vcrit_ns_outflow", "log_limit_over_pred_vesc"]
    pub = DATA_DIR.parent / "phase2" / "wind_accretion_pre_dr4.csv"
    cov = t[t.covered == True]                                             # noqa: E712
    cov[cols].sort_values("source_id").to_csv(pub, index=False, float_format="%.5g", lineterminator="\n")
    c = t[t.covered == True]                                               # noqa: E712
    print(f"candidates {len(t)}, covered by eRASS:3 {len(c)}, usable (limit & stellar inputs) "
          f"{np.isfinite(c.log_limit_over_pred_vesc).sum()}")
    print(c.teff_src.value_counts().to_dict())
    for (grp, kind), s in c.groupby(["group", "kind"]):
        r = s.log_limit_over_pred_vesc.dropna()
        v = s.vcrit_own.dropna()
        valid = s.bhl_valid_at_vcrit[v.index]
        print(f"{grp} {kind}: n={len(s)} | v=v_esc: detectable {int((r < 0).sum())}, "
              f"median limit/pred = 10^{r.median():.1f} (16-84%: {r.quantile(.16):.1f}..{r.quantile(.84):.1f}) | "
              f"v_crit median {v.median():.0f} km/s; v_crit >= 20: {int((v >= 20).sum())} "
              f"(BHL valid there: {int(((v >= 20) & valid).sum())}); >= v_esc: {int((v >= s.v_esc[v.index]).sum())} | "
              f"v_w=20: detectable {int((s.L_own_v20 >= s.l_limit).sum())}")
    print("wrote", out)
