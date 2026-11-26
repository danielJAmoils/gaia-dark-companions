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
"""
from __future__ import annotations

import numpy as np
import pandas as pd

AU_PER_YR_KMS = 4.740470  # 1 au/yr in km/s (1.495979e8 km / 3.15576e7 s)
DR3_BASELINE_DAYS = 34 * 365.25 / 12  # "34 months" (Holl+2023), about 1035 d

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
]


def predicted_k_kms(a0_au, inclination_deg, period_days, ecc):
    """RV semi-amplitude of the photocentre star [km/s]."""
    p_yr = np.asarray(period_days) / 365.25
    return (2 * np.pi * np.asarray(a0_au) * np.sin(np.radians(inclination_deg))
            / (p_yr * np.sqrt(1 - np.asarray(ecc) ** 2)) * AU_PER_YR_KMS)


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
    f = f.replace([np.inf, -np.inf], np.nan)
    assert list(f.columns) == FEATURES
    return f
