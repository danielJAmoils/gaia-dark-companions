"""DR2 -> DR3 proper-motion forward model: does the DR3 orbit explain how the
star's single-star proper motion changed between Gaia DR2 and DR3?

Physics
-------
Gaia's single-star astrometric fit models each star as moving in a straight
line (plus parallax). A star on an orbit moves along a curved path, so the
best-fit linear proper motion depends on WHICH stretch of the orbit Gaia saw.
DR2 and DR3 used different windows, so a real orbit predicts a specific
difference between their fitted proper motions:
    dmu_pred = slope(orbit over DR2 window) - slope(orbit over DR3 window).
The barycentric motion is common to both and cancels. If the DR3 orbit is
spurious, its predicted dmu will generally not match the observed
    dmu_obs = mu_DR2 - mu_DR3(single-star).

Conventions (all verified in the sources):
  * Photocentre offsets: da* = B X + G Y,  dd = A X + F Y, where
    X = cos E - e and Y = sqrt(1 - e^2) sin E. The DR3 abscissa model is
    w = (B X + G Y) sin(psi) + (A X + F Y) cos(psi) (Holl+2023; Arenou+2023).
  * Reference epoch J2016.0 (Holl+2023); t_periastron is in days relative
    to it.
  * Observation windows (ESA DR2 and EDR3 pages):
      DR2: 25 July 2014 10:30 UTC - 23 May 2016 11:35 UTC (668 d)
      DR3: 25 July 2014 10:30 UTC - 28 May 2017 08:44 UTC (34 months)

Approximations (documented limitations):
  * Uniform time sampling in each window instead of the true scanning-law
    epochs, which are not public for DR3.
  * The parallax term is not refitted. Orbits with P close to 1 yr partly
    trade off with parallax, so predictions are less reliable there.
  * DR2/DR3 frame and calibration differences are absorbed in an
    empirical error floor (see `calibrate_floor`).
"""
from __future__ import annotations

import numpy as np

JD_J2016 = 2457389.0   # Julian epoch J2016.0 (Holl+2023 quote JD 2457388.5; 0.5 d is negligible)
# Window edges as JD (UTC); computed with astropy.time in tests to guard the values.
JD_START = 2456863.9375          # 2014-07-25 10:30 UTC
JD_DR2_END = 2457531.98263889    # 2016-05-23 11:35 UTC
JD_DR3_END = 2457901.86388889    # 2017-05-28 08:44 UTC
WINDOWS_DAYS = {  # relative to J2016.0
    "dr2": (JD_START - JD_J2016, JD_DR2_END - JD_J2016),
    "dr3": (JD_START - JD_J2016, JD_DR3_END - JD_J2016),
}


def solve_kepler(M, e, iters: int = 50):
    """Eccentric anomaly E from mean anomaly M (vectorised Newton; e < 1)."""
    M = np.mod(M, 2 * np.pi)
    E = np.where(e < 0.8, M, np.pi * np.ones_like(M))
    for _ in range(iters):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def photocentre_offsets(t_days, period, t_peri, ecc, A, B, F, G):
    """Offsets (da*, dd) in the units of A..G (mas) at times t_days (rel. J2016.0).
    Orbit parameters are arrays of shape (n,), times shape (m,); returns (n, m)."""
    P, T, e = (np.asarray(x, float)[:, None] for x in (period, t_peri, ecc))
    A, B, F, G = (np.asarray(x, float)[:, None] for x in (A, B, F, G))
    t = np.asarray(t_days, float)[None, :]
    E = solve_kepler(2 * np.pi * (t - T) / P, e)
    X = np.cos(E) - e
    Y = np.sqrt(1 - e**2) * np.sin(E)
    return B * X + G * Y, A * X + F * Y


def window_slope(window, period, t_peri, ecc, A, B, F, G, n_samples: int = 400):
    """Least-squares linear slope (mas/yr) of the orbit track over a window,
    i.e. the proper-motion bias a linear single-star fit would absorb."""
    t = np.linspace(window[0], window[1], n_samples)
    da, dd = photocentre_offsets(t, period, t_peri, ecc, A, B, F, G)
    tc = (t - t.mean()) / 365.25
    denom = np.sum(tc**2)
    slope = lambda y: (y - y.mean(axis=1, keepdims=True)) @ tc / denom
    return slope(da), slope(dd)


def predicted_dmu(period, t_peri, ecc, A, B, F, G, chunk: int = 5000):
    """Predicted mu_DR2 - mu_DR3 (mas/yr) in RA* and Dec from the DR3 orbit."""
    n = len(np.asarray(period))
    out = np.empty((n, 2))
    for s in range(0, n, chunk):
        sl = slice(s, s + chunk)
        args = [np.asarray(x)[sl] for x in (period, t_peri, ecc, A, B, F, G)]
        a2, d2 = window_slope(WINDOWS_DAYS["dr2"], *args)
        a3, d3 = window_slope(WINDOWS_DAYS["dr3"], *args)
        out[sl, 0], out[sl, 1] = a2 - a3, d2 - d3
    return out


def chi2_2d(res_ra, res_dec, s_ra, s_dec, rho):
    """Chi-square of a 2-D residual with covariance [[s_ra^2, r s s], [r s s, s_dec^2]]."""
    det = s_ra**2 * s_dec**2 * (1 - rho**2)
    return (res_ra**2 * s_dec**2 + res_dec**2 * s_ra**2 - 2 * rho * res_ra * res_dec * s_ra * s_dec) / det


# ---------------------------------------------------------------------------
# Sampling uncertainty: Gaia observes in ~N clumps ("visibility periods"),
# not continuously. For short periods the timing of those clumps dominates
# the fitted slope, so we Monte-Carlo random visit patterns.
# ---------------------------------------------------------------------------
def _slope_at_times(t_days, w, period, t_peri, ecc, A, B, F, G):
    """Weighted LSQ slope (mas/yr). t_days, w: (n, k); w = 1 for used visits, 0 otherwise."""
    P, T, e = (np.asarray(x, float)[:, None] for x in (period, t_peri, ecc))
    A, B, F, G = (np.asarray(x, float)[:, None] for x in (A, B, F, G))
    E = solve_kepler(2 * np.pi * (t_days - T) / P, e, iters=20)
    X = np.cos(E) - e; Y = np.sqrt(1 - e**2) * np.sin(E)
    da, dd = B * X + G * Y, A * X + F * Y
    sw = w.sum(axis=1, keepdims=True)
    tc = t_days / 365.25
    tbar = (w * tc).sum(axis=1, keepdims=True) / sw
    den = (w * (tc - tbar) ** 2).sum(axis=1)
    def sl(y):
        ybar = (w * y).sum(axis=1, keepdims=True) / sw
        return (w * (tc - tbar) * (y - ybar)).sum(axis=1) / den
    return sl(da), sl(dd)


def predicted_dmu_mc(period, t_peri, ecc, A, B, F, G, n_vis_dr3, n_mc: int = 40,
                     seed: int = 0, chunk: int = 4000):
    """Monte-Carlo predicted mu_DR2 - mu_DR3: mean and std over random visit patterns.

    Each realisation draws n_vis_dr3 visit times uniformly in the DR3 window
    (n_vis from gaia_source.visibility_periods_used). DR2 uses the subset of
    those visits inside the DR2 window, since DR2's data are a strict subset
    of DR3's in time. Realisations with < 3 DR2 visits are dropped.
    Returns (mean (n,2), std (n,2)) in mas/yr.
    """
    rng = np.random.default_rng(seed)
    n = len(np.asarray(period))
    w2, w3 = WINDOWS_DAYS["dr2"], WINDOWS_DAYS["dr3"]
    n_vis = np.clip(np.nan_to_num(np.asarray(n_vis_dr3, float), nan=15), 8, 40).astype(int)
    kmax = int(n_vis.max())
    mean = np.empty((n, 2)); std = np.empty((n, 2))
    for s in range(0, n, chunk):
        sl = slice(s, s + chunk); m_ = min(chunk, n - s)
        args = [np.repeat(np.asarray(x, float)[sl], n_mc) for x in (period, t_peri, ecc, A, B, F, G)]
        nv = np.repeat(n_vis[sl], n_mc)
        t = rng.uniform(w3[0], w3[1], (m_ * n_mc, kmax))
        w3m = (np.arange(kmax)[None, :] < nv[:, None]).astype(float)
        w2m = w3m * (t <= w2[1])
        a3, d3 = _slope_at_times(t, w3m, *args)
        with np.errstate(invalid="ignore", divide="ignore"):
            a2, d2 = _slope_at_times(t, w2m, *args)
        ok = w2m.sum(axis=1) >= 3
        da = np.where(ok, a2 - a3, np.nan).reshape(m_, n_mc)
        dd = np.where(ok, d2 - d3, np.nan).reshape(m_, n_mc)
        mean[sl] = np.c_[np.nanmean(da, 1), np.nanmean(dd, 1)]
        std[sl] = np.c_[np.nanstd(da, 1), np.nanstd(dd, 1)]
    return mean, std
