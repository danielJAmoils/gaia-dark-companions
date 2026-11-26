"""Model features: orbit, quality, photometry, plus two physics-motivated
consistency features.

New physics features
--------------------
1. RV consistency (`rv_ratio`). If the Gaia astrometric orbit is right, the
   visible star must move along the line of sight with semi-amplitude
       K_pred = 2 pi a1 sin(i) / (P sqrt(1 - e^2)),
   where a1 = a0 / parallax [au] for a dark companion. (A luminous companion
   makes the photocentre orbit SMALLER than the star's orbit, so K_pred is then
   a lower bound.) Gaia DR3 also measured RVs for bright stars;
   `rv_amplitude_robust` is the peak-to-peak spread of those epoch RVs, which
   for a well-sampled orbit approaches 2K. A spurious orbit with an inflated
   a0 predicts a huge K that Gaia never saw, so rv_ratio << 1. That is how
   3640889032890567040 was ruled out (El-Badry+2023a App. E).
   Caveats: (i) NaN for stars too faint for Gaia RVs (the trees handle NaN
   natively); (ii) for AstroSpectroSB1 solutions the orbit was FIT to the Gaia
   RVs, so consistency holds partly by construction; (iii) highly eccentric
   orbits can hide their RV spike between sparse epochs, giving a low ratio
   even when the orbit is real.

2. Period vs. baseline (`period_over_baseline`). DR3 astrometry spans 34 months
   (Holl+2023; Arenou+2023). Orbits longer than the data span are poorly
   constrained, since period, size and eccentricity trade off.

Failure-mode features (v2), added after reviewing why DR3 orbits fail
---------------------------------------------------------------------
3. `log_crowd_p`: scanning-law aliasing. Halbwachs+2023 report false orbits
   "concentrated in certain periods, which are likely to be produced by the
   satellite's scanning law". The sampling pattern depends on sky position,
   so aliases cluster in (sky, period). For each source we count other DR3
   orbits within CROWD_RADIUS_DEG on the sky AND within +/- CROWD_WINDOW_DEX
   in log P, then compare with the Poisson expectation from the global
   period distribution. The feature is -log10 P(N >= n). Real binaries
   have random periods, so a large value suggests an alias.
4. `dist_1yr_dex`: |log P - log(1 yr)| or the same for 1/2 yr, whichever is
   smaller. Parallax motion is yearly, so such orbits can trade off with
   parallax (Simon+2026 suggest 1-yr aliasing biased one refuted orbit).
5. `gof_resid`: goodness of fit minus the median GoF of DR3 orbits of the
   same G (0.25 mag bins). The median GoF jumps from about 0 at G > 13 to
   4-5 at G < 13, so raw GoF penalises bright stars.
6. `log_aen_over_a0`: astrometric consistency. A real photocentre orbit of
   size a0 must leave extra scatter in Gaia's single-star fit
   (astrometric_excess_noise). An inflated, spurious a0 predicts scatter
   that is not there (cf. Simon+2026: "RUWE ... substantially lower than
   should be the case for the Gaia orbital solution").
7. `plx_consistency`: (orbital parallax - single-star parallax) / combined
   sigma.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

AU_PER_YR_KMS = 4.740470  # 1 au/yr in km/s (1.495979e8 km / 3.15576e7 s)
DR3_BASELINE_DAYS = 34 * 365.25 / 12  # "34 months" (Holl+2023), about 1035 d
CROWD_RADIUS_DEG = 3.0     # sky neighbourhood for alias crowding (choice, documented)
CROWD_WINDOW_DEX = 0.005   # +/- 1.2% in period

FEATURES = [
    # orbit
    "log_period", "eccentricity", "period_over_baseline", "log_a0_mas",
    # physics
    "log_f_m", "log_m2_dark", "amrf", "m1_ms", "dm_ms",
    # solution quality
    "significance", "goodness_of_fit", "efficiency", "log_plx_snr",
    "astrometric_n_good_obs_al", "frac_good_obs",
    # single-star diagnostics from gaia_source
    "log_ruwe", "astrometric_excess_noise", "ipd_frac_multi_peak",
    "ipd_gof_harmonic_amplitude", "visibility_periods_used",
    # photometry
    "phot_g_mean_mag", "bp_rp", "m_g_abs", "phot_bp_rp_excess_factor",
    # RV consistency
    "log_rv_ratio", "has_gaia_rv",
    # solution type
    "is_astrospectro",
    # failure-mode features (v2)
    "log_crowd_p", "dist_1yr_dex", "gof_resid", "log_aen_over_a0", "plx_consistency",
]


def predicted_k_kms(a0_au, inclination_deg, period_days, ecc):
    """RV semi-amplitude of the photocentre star [km/s]."""
    p_yr = np.asarray(period_days) / 365.25
    return (2 * np.pi * np.asarray(a0_au) * np.sin(np.radians(inclination_deg))
            / (p_yr * np.sqrt(1 - np.asarray(ecc) ** 2)) * AU_PER_YR_KMS)


def alias_crowding(log_period, l_deg, b_deg, radius_deg=None, window_dex=None):
    """-log10 Poisson P(N >= n_match) for sky-and-period neighbours (see docstring item 3)."""
    from scipy.stats import poisson
    from sklearn.neighbors import BallTree
    radius_deg = CROWD_RADIUS_DEG if radius_deg is None else radius_deg
    window_dex = CROWD_WINDOW_DEX if window_dex is None else window_dex
    lp = np.asarray(log_period, float)
    X = np.radians(np.c_[np.asarray(b_deg, float), np.asarray(l_deg, float)])
    ind = BallTree(X, metric="haversine").query_radius(X, np.radians(radius_deg))
    srt = np.sort(lp)
    p_glob = (np.searchsorted(srt, lp + window_dex) - np.searchsorted(srt, lp - window_dex) - 1) / (len(lp) - 1)
    n_sky = np.array([len(i) - 1 for i in ind])
    n_match = np.array([(np.abs(lp[i] - lp[k]) < window_dex).sum() - 1 for k, i in enumerate(ind)])
    lam = np.maximum(n_sky * p_glob, 1e-9)
    return -np.log10(np.maximum(poisson.sf(n_match - 1, lam), 1e-300))


def build_features(d: pd.DataFrame) -> pd.DataFrame:
    """d is the output of gaiadc.derive.derive(). Returns a frame of FEATURES."""
    f = pd.DataFrame(index=d.index)
    f["log_period"] = np.log10(d["period"])
    f["eccentricity"] = d["eccentricity"]
    f["period_over_baseline"] = d["period"] / DR3_BASELINE_DAYS
    f["log_a0_mas"] = np.log10(d["a0_mas"])
    f["log_f_m"] = np.log10(d["f_m"])
    f["log_m2_dark"] = np.log10(d["m2_dark"])
    f["amrf"] = d["amrf"]
    f["m1_ms"] = d["m1_ms"]
    f["dm_ms"] = d["dm_ms"]
    f["significance"] = d["significance"]
    f["goodness_of_fit"] = d["goodness_of_fit"]
    f["efficiency"] = d["efficiency"]
    f["log_plx_snr"] = np.log10(d["parallax"] / d["parallax_error"])
    f["astrometric_n_good_obs_al"] = d["astrometric_n_good_obs_al"]
    f["frac_good_obs"] = d["astrometric_n_good_obs_al"] / d["astrometric_n_obs_al"]
    f["log_ruwe"] = np.log10(d["ruwe"])
    for c in ["astrometric_excess_noise", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude",
              "visibility_periods_used", "phot_g_mean_mag", "bp_rp", "m_g_abs",
              "phot_bp_rp_excess_factor"]:
        f[c] = d[c]
    k = predicted_k_kms(d["a0_au"], d["inclination_deg"], d["period"], d["eccentricity"])
    ratio = d["rv_amplitude_robust"] / (2 * k)
    f["log_rv_ratio"] = np.log10(ratio.where(ratio > 0))
    f["has_gaia_rv"] = d["rv_amplitude_robust"].notna().astype(int)
    f["is_astrospectro"] = (d["nss_solution_type"] == "AstroSpectroSB1").astype(int)
    # v2 failure-mode features
    f["log_crowd_p"] = alias_crowding(f["log_period"], d["l"], d["b"])
    f["dist_1yr_dex"] = np.minimum(abs(f["log_period"] - np.log10(365.25)),
                                   abs(f["log_period"] - np.log10(365.25 / 2)))
    gbin = (d["phot_g_mean_mag"] / 0.25).round()
    f["gof_resid"] = d["goodness_of_fit"] - d.groupby(gbin)["goodness_of_fit"].transform("median")
    f["log_aen_over_a0"] = np.log10(d["astrometric_excess_noise"].clip(lower=1e-3) / d["a0_mas"])
    f["plx_consistency"] = (d["parallax"] - d["gs_parallax"]) / np.hypot(d["parallax_error"], d["gs_parallax_error"])
    f = f.replace([np.inf, -np.inf], np.nan)
    assert list(f.columns) == FEATURES
    return f
