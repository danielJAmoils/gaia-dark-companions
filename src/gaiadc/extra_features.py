"""Features from the extra per-source data (query_extra.py).

1. Orbit / image-elongation alignment (`ipd_align`, `orbit_elong`).
   Lindegren+2021 (EDR3 astrometric solution, Sect. on IPD statistics):
   "ipd_gof_harmonic_amplitude is normally small but could become large for
   sources that have elongated images, such as partially resolved binaries,
   provided that their position angles are relatively fixed. In such cases
   ipd_gof_harmonic_phase indicates the position angle of the major axis
   modulo 180." Holl+2023b attribute most spurious orbits to close pairs
   "with a fixed position angle on the sky". A blend-induced spurious orbit
   should therefore be elongated ALONG the image's elongation axis, whereas
   a genuine orbit's orientation is unrelated to it.
   ipd_align = cos(2 * (PA_orbit - ipd_gof_harmonic_phase)), in [-1, 1].

2. DR2 -> DR3 proper-motion test (`dr2_dchi2`, `dr2_chi2_orbit`); see dr2dr3.py.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def orbit_sky_ellipse(A, B, F, G, ecc):
    """Position angle (deg, east of north, in [0, 180)) of the long axis of the
    sky-projected photocentre ellipse, plus its axis ratio (>= 1).

    The track is (da*, dd) = M (X, Y) with M = [[B, G], [A, F]], X = cos E - e,
    Y = sqrt(1-e^2) sin E. Over E uniform, cov(X, Y) = diag(1/2, (1-e^2)/2), so
    the shape covariance on the sky is M D M^T (the centre offset is irrelevant).
    """
    A, B, F, G, e = (np.asarray(x, float) for x in (A, B, F, G, ecc))
    d1, d2 = 0.5, 0.5 * (1 - e**2)
    cxx = B * B * d1 + G * G * d2          # var(da*)  (east)
    cyy = A * A * d1 + F * F * d2          # var(dd)   (north)
    cxy = B * A * d1 + G * F * d2
    # major-axis angle from north towards east: PA = 0.5 * atan2(2 cxy, cyy - cxx)
    pa = np.degrees(0.5 * np.arctan2(2 * cxy, cyy - cxx)) % 180.0
    tr, det = cxx + cyy, cxx * cyy - cxy**2
    disc = np.sqrt(np.maximum(tr**2 / 4 - det, 0))
    lmax, lmin = tr / 2 + disc, np.maximum(tr / 2 - disc, 1e-30)
    return pa, np.sqrt(lmax / lmin)


def ipd_alignment(pa_orbit_deg, ipd_phase_deg):
    return np.cos(2 * np.radians(np.asarray(pa_orbit_deg) - np.asarray(ipd_phase_deg)))


# ---------------------------------------------------------------------------
# DR2 -> DR3 proper-motion test
# ---------------------------------------------------------------------------
G_BINS = [0, 11, 12, 13, 14, 15, 16, 17, 25]
CHI2_2DOF_MEDIAN = 2 * np.log(2)    # median of a chi-square with 2 degrees of freedom


def calibrate_null(singles: pd.DataFrame) -> pd.DataFrame:
    """From presumed single stars (RUWE < 1.2, non_single_star = 0), estimate per
    G bin: the median DR2-DR3 proper-motion offset (frame/calibration
    systematics) and the error floor that makes median chi2 = median of chi2_2."""
    s = singles.copy()
    s["dra"] = s.dr2_pmra - s.pmra; s["ddec"] = s.dr2_pmdec - s.pmdec
    s["era"] = np.hypot(s.dr2_pmra_error, s.pmra_error); s["edec"] = np.hypot(s.dr2_pmdec_error, s.pmdec_error)
    s["gbin"] = pd.cut(s.phot_g_mean_mag, G_BINS)
    rows = []
    for b, g in s.groupby("gbin", observed=True):
        off_ra, off_dec = g.dra.median(), g.ddec.median()
        r_ra, r_dec = g.dra - off_ra, g.ddec - off_dec
        lo, hi = 0.0, 5.0
        for _ in range(60):
            f = 0.5 * (lo + hi)
            chi2 = r_ra**2 / (g.era**2 + f**2) + r_dec**2 / (g.edec**2 + f**2)
            lo, hi = (f, hi) if np.median(chi2) > CHI2_2DOF_MEDIAN else (lo, f)
        rows.append(dict(gbin=b, n=len(g), off_ra=off_ra, off_dec=off_dec, floor=0.5 * (lo + hi)))
    return pd.DataFrame(rows)


def dr2_match_ok(m: pd.DataFrame, max_sep_mas=100.0, max_dg=0.5) -> pd.Series:
    """Verify a same-id DR2 match. `m` must hold the DR3 columns ra, dec, pmra, pmdec,
    ref_epoch, phot_g_mean_mag and the DR2 columns dr2_ra, dr2_dec, dr2_ref_epoch,
    dr2_g. We propagate the DR3 position (J2016.0) to J2015.5 with the DR3
    proper motion and require it within max_sep_mas of the DR2 position, with
    |G_DR2 - G_DR3| < max_dg."""
    dt = m.dr2_ref_epoch - m.ref_epoch                       # -0.5 yr
    cosd = np.cos(np.radians(m.dec))
    ra_p = m.ra + m.pmra * dt / 3.6e6 / cosd
    dec_p = m.dec + m.pmdec * dt / 3.6e6
    sep = np.hypot((m.dr2_ra - ra_p) * cosd, m.dr2_dec - dec_p) * 3.6e6
    return (sep < max_sep_mas) & ((m.dr2_g - m.phot_g_mean_mag).abs() < max_dg)
