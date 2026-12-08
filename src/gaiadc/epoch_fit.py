"""Orbit fits to Gaia DR4 epoch astrometry (1-D along-scan), for independent checks of DR4 orbits.

Exploratory (phase 2, after DR4); not part of the preregistration.

Data: gaiadr4 epoch_astrometry via DataLink (retrieval type EPOCH_ASTROMETRY). Per FoV transit the table gives,
per CCD, the along-scan local-plane coordinate w = centroid_pos_al [mas] of the image centroid relative to the
reference point (ra0, dec0), its error centroid_pos_error_al, the scan position angle psi = scan_pos_angle, the
time obs_time_tcb [ns since J2010.0 TCB], and per transit parallax_factor_al and obs_time_bary_corr
(DR4 data model, Sect. 3.1). The data model states that sin(psi) and cos(psi) are dw/d(alpha*) and dw/d(delta),
and parallax_factor_al is dw/d(parallax).

Model (per transit k, all angles in mas, t in Julian years from t_ref):
    w_k = sin psi_k (da* + mu_a* t_k + B X_k + G Y_k) + cos psi_k (dd + mu_d t_k + A X_k + F Y_k) + plx f_k
with X = cos E - e, Y = sqrt(1-e^2) sin E (E from Kepler's equation with P, e, T0). This is the Thiele-Innes
convention of Halbwachs et al. 2023 (App. A): delta-alpha* = B X + G Y, delta-delta = A X + F Y. Given (P, e, T0)
the model is linear in the 9 parameters (da*, dd, plx, mu_a*, mu_d, A, B, F, G), so the fit is a linear least
squares inside a nonlinear search over (P, e, T0) ("variable projection"), followed by a joint nonlinear
least-squares refinement of all 12 parameters for the covariance.

Per-CCD measurements are averaged per transit (weighted, CCDs with used_by_agis_al only): the orbit does not
move within a ~40 s transit, and the per-transit approach is what the DR3 NSS processing and gaiamock use.
The per-transit error = the combined CCD error plus a jitter term in quadrature; the jitter is set so that the
best-fit reduced chi^2 = 1 (it absorbs attitude / calibration noise correlated within a transit, which the CCD
errors do not include). Choice made here, documented; not a DPAC prescription.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from gaiadc.physics import astrometric_mass_function, inclination_from_ti, semimajor_axis_from_ti

NS_PER_DAY = 86400e9
DAYS_PER_YEAR = 365.25
LIN_NAMES = ("da", "dd", "plx", "pma", "pmd", "A", "B", "F", "G")


# --------------------------------------------------------------------------- Kepler
def kepler_E(M, e, iters: int = 50):
    """Eccentric anomaly from mean anomaly (radians), vectorised Newton with a safe start."""
    M = np.mod(M, 2 * np.pi)
    E = np.where(e < 0.8, M, np.pi * np.ones_like(M))
    for _ in range(iters):
        f = E - e * np.sin(E) - M
        d = 1 - e * np.cos(E)
        dE = f / d
        E = E - dE
        if np.all(np.abs(dE) < 1e-12):
            break
    return E


def xy(t_days, P, e, T0):
    """Elliptical rectangular coordinates X, Y (unit semi-major axis) at times t (days); T0 = periastron time."""
    M = 2 * np.pi * (np.asarray(t_days) - T0) / P
    E = kepler_E(M, e)
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)


# --------------------------------------------------------------------------- data container
@dataclass
class EpochData:
    """One row per FoV transit. t_days: barycentric-corrected time, days from t_ref; psi: radians; w, sigma: mas."""
    t_days: np.ndarray
    psi: np.ndarray
    fw: np.ndarray
    w: np.ndarray
    sigma: np.ndarray
    t_ref_days: float = 0.0          # days since J2010.0 (TCB) of t = 0
    source_id: int | None = None
    meta: dict = field(default_factory=dict)

    def subset(self, mask) -> "EpochData":
        m = np.asarray(mask)
        return EpochData(self.t_days[m], self.psi[m], self.fw[m], self.w[m], self.sigma[m],
                         self.t_ref_days, self.source_id, dict(self.meta))

    @property
    def span(self) -> float:
        return float(self.t_days.max() - self.t_days.min())


def design(d: EpochData, P=None, e=None, T0=None) -> np.ndarray:
    """Design matrix: 5 single-star columns (+4 Thiele-Innes columns if P is given)."""
    s, c = np.sin(d.psi), np.cos(d.psi)
    ty = d.t_days / DAYS_PER_YEAR
    cols = [s, c, d.fw, s * ty, c * ty]
    if P is not None:
        X, Y = xy(d.t_days, P, e, T0)
        cols += [c * X, s * X, c * Y, s * Y]          # A, B, F, G
    return np.column_stack(cols)


def linear_solve(d: EpochData, P=None, e=None, T0=None, sigma=None):
    """Weighted linear least squares. Returns (params, chi2, covariance)."""
    sig = d.sigma if sigma is None else sigma
    M = design(d, P, e, T0) / sig[:, None]
    y = d.w / sig
    p, *_ = np.linalg.lstsq(M, y, rcond=None)
    r = y - M @ p
    try:
        cov = np.linalg.inv(M.T @ M)
    except np.linalg.LinAlgError:
        cov = np.full((M.shape[1], M.shape[1]), np.nan)
    return p, float(r @ r), cov


def chi2_grid(d: EpochData, periods, e_grid=(0.0, 0.2, 0.4, 0.6, 0.8, 0.9), n_phase: int = 12, sigma=None):
    """Minimum chi^2 over (e, T0) on a grid, for each trial period. Vectorised over the grid points."""
    sig = d.sigma if sigma is None else sigma
    base = design(d) / sig[:, None]
    s, c = np.sin(d.psi) / sig, np.cos(d.psi) / sig
    y = d.w / sig
    out = np.empty(len(periods))
    for i, P in enumerate(periods):
        best = np.inf
        for e in e_grid:
            for T0 in np.arange(n_phase) * P / n_phase:
                X, Y = xy(d.t_days, P, e, T0)
                M = np.column_stack([base, c * X, s * X, c * Y, s * Y])
                p, *_ = np.linalg.lstsq(M, y, rcond=None)
                r = y - M @ p
                best = min(best, float(r @ r))
        out[i] = best
    return out


# --------------------------------------------------------------------------- full nonlinear fit
@dataclass
class OrbitFit:
    P: float
    e: float
    T0: float
    lin: np.ndarray            # da, dd, plx, pma, pmd, A, B, F, G
    cov: np.ndarray            # 12x12 over (P, e, T0, lin...)
    chi2: float
    n: int
    jitter: float
    chi2_single: float         # 5-parameter single-star chi2 with the same errors

    @property
    def names(self):
        return ("P", "e", "T0") + LIN_NAMES

    def campbell(self, n_mc: int = 4000, seed: int = 1) -> dict:
        """a0, inclination, f_M (with the fitted parallax) and their MC uncertainties from the covariance."""
        A, B, F, G = self.lin[5:9]
        plx = self.lin[2]
        a0 = float(semimajor_axis_from_ti(A, B, F, G))
        inc = float(inclination_from_ti(A, B, F, G))
        fm = float(astrometric_mass_function(a0, plx, self.P))
        rng = np.random.default_rng(seed)
        x0 = np.concatenate([[self.P, self.e, self.T0], self.lin])
        ok = np.all(np.isfinite(self.cov))
        if ok:
            draws = rng.multivariate_normal(x0, self.cov, size=n_mc, check_valid="ignore")
            a0s = semimajor_axis_from_ti(*draws[:, 8:12].T)
            incs = inclination_from_ti(*draws[:, 8:12].T)
            fms = astrometric_mass_function(a0s, draws[:, 5], draws[:, 0])
            sd = lambda v: float(0.5 * np.subtract(*np.nanpercentile(v, [84, 16])))
            err = dict(a0_err=sd(a0s), inc_err=sd(incs), fm_err=sd(fms),
                       fm_p16=float(np.nanpercentile(fms, 16)), fm_p84=float(np.nanpercentile(fms, 84)))
        else:
            err = dict(a0_err=np.nan, inc_err=np.nan, fm_err=np.nan, fm_p16=np.nan, fm_p84=np.nan)
        se = np.sqrt(np.diag(self.cov)) if ok else np.full(12, np.nan)
        return dict(P=self.P, P_err=float(se[0]), e=self.e, e_err=float(se[1]), a0=a0, inc=inc, plx=float(plx),
                    plx_err=float(se[5]), fm=fm, **err, chi2=self.chi2, n=self.n, jitter=self.jitter,
                    dchi2=self.chi2_single - self.chi2)


def _residuals(x, d: EpochData, sig):
    P, e, T0 = x[:3]
    e = np.clip(e, 0.0, 0.995)
    return (d.w - design(d, P, e, T0) @ x[3:]) / sig


def refine(d: EpochData, P0, e0, T00, sigma=None):
    """Joint nonlinear least squares from a starting (P, e, T0); returns (x, cov, chi2)."""
    from scipy.optimize import least_squares
    sig = d.sigma if sigma is None else sigma
    lin, _, _ = linear_solve(d, P0, e0, T00, sig)
    x0 = np.concatenate([[P0, e0, T00], lin])
    lo = np.full(12, -np.inf); hi = np.full(12, np.inf)
    lo[0], hi[0] = 0.3 * P0, 3.0 * P0
    lo[1], hi[1] = 0.0, 0.99
    x0[1] = np.clip(x0[1], 1e-4, 0.98)
    r = least_squares(_residuals, x0, args=(d, sig), bounds=(lo, hi), x_scale="jac", method="trf",
                      xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=4000)
    J = r.jac
    try:
        cov = np.linalg.inv(J.T @ J)
    except np.linalg.LinAlgError:
        cov = np.full((12, 12), np.nan)
    return r.x, cov, float(2 * r.cost)


def fit_orbit(d: EpochData, P_min: float = 20.0, P_max: float | None = None, n_periods: int = 400,
              P_init: float | None = None, iterate_jitter: int = 3) -> OrbitFit:
    """Grid search over log-spaced periods (or around P_init), refine, set the jitter, repeat."""
    if P_max is None:
        P_max = 3.0 * d.span
    jitter = 0.0
    for _ in range(iterate_jitter):
        sig = np.sqrt(d.sigma ** 2 + jitter ** 2)
        if P_init is None:
            periods = np.exp(np.linspace(np.log(P_min), np.log(P_max), n_periods))
        else:
            periods = P_init * np.exp(np.linspace(-0.15, 0.15, 61))
        chi = chi2_grid(d, periods, sigma=sig)
        P0 = periods[np.argmin(chi)]
        # best (e, T0) at that period on a finer grid
        best = (np.inf, 0.0, 0.0)
        for e in np.linspace(0, 0.95, 20):
            for T0 in np.linspace(0, P0, 36, endpoint=False):
                _, c2, _ = linear_solve(d, P0, e, T0, sig)
                if c2 < best[0]:
                    best = (c2, e, T0)
        x, cov, chi2 = refine(d, P0, best[1], best[2], sig)
        n = len(d.w)
        # jitter such that chi2/dof = 1 (solve sum r^2/(s^2+j^2) = n - 12 by bisection)
        res = d.w - design(d, x[0], x[1], x[2]) @ x[3:]
        def red(j):
            return np.sum(res ** 2 / (d.sigma ** 2 + j ** 2)) / (n - 12)
        if red(0.0) <= 1:
            new_j = 0.0
        else:
            lo_, hi_ = 0.0, 10 * float(np.std(res)) + 1.0
            for _ in range(60):
                mid = 0.5 * (lo_ + hi_)
                lo_, hi_ = (mid, hi_) if red(mid) > 1 else (lo_, mid)
            new_j = 0.5 * (lo_ + hi_)
        if abs(new_j - jitter) < 1e-3 * max(1e-3, new_j):
            jitter = new_j
            break
        jitter = new_j
        P_init = x[0]
    sig = np.sqrt(d.sigma ** 2 + jitter ** 2)
    x, cov, chi2 = refine(d, x[0], x[1], x[2], sig)
    _, chi2_1, _ = linear_solve(d, sigma=sig)
    return OrbitFit(P=float(x[0]), e=float(x[1]), T0=float(x[2]), lin=x[3:], cov=cov, chi2=chi2, n=len(d.w),
                    jitter=float(jitter), chi2_single=chi2_1)


def profile_period(d: EpochData, fit: OrbitFit, rel: float = 0.3, n: int = 41):
    """Profile chi^2 over a grid of fixed periods (other parameters re-optimised), with the fit's errors.
    Returns (periods, chi2). Delta chi2 = 1 gives the 68% interval if the errors are right."""
    from scipy.optimize import least_squares
    sig = np.sqrt(d.sigma ** 2 + fit.jitter ** 2)
    periods = fit.P * np.exp(np.linspace(-rel, rel, n))
    out = []
    for P in periods:
        def r(x):
            e = np.clip(x[0], 0, 0.995)
            return (d.w - design(d, P, e, x[1]) @ x[2:]) / sig
        best = np.inf
        T0_fit = fit.T0
        for dT in (0.0, 0.25, 0.5, 0.75):
            T0s = T0_fit + dT * P
            lin, _, _ = linear_solve(d, P, fit.e, T0s, sig)
            x0 = np.concatenate([[min(max(fit.e, 1e-3), 0.98), T0s], lin])
            lo = np.full(11, -np.inf); hi = np.full(11, np.inf); lo[0], hi[0] = 0, 0.99
            rr = least_squares(r, x0, bounds=(lo, hi), x_scale="jac", max_nfev=2000)
            best = min(best, 2 * rr.cost)
        out.append(best)
    return periods, np.array(out)


# --------------------------------------------------------------------------- DR4 epoch-astrometry loading
def transits_from_table(tab, use_flag: bool = True, max_abs_w: float = 1e6) -> EpochData:
    """Convert the DataLink EPOCH_ASTROMETRY table (one row per transit, CCD arrays) to per-transit means.
    Column names are those of the DR4 data model; checked against the downloaded file before use."""
    import numpy.ma as ma
    def arr(name):
        v = tab[name]
        return np.asarray(ma.filled(ma.asarray(v, dtype=float), np.nan), dtype=float)
    w = arr("centroid_pos_al")
    sw = arr("centroid_pos_error_al")
    psi = np.radians(arr("scan_pos_angle"))
    t = arr("obs_time_tcb")
    if w.ndim == 1:
        raise ValueError("expected per-CCD arrays (one row per transit)")
    good = np.isfinite(w) & np.isfinite(sw) & (sw > 0) & np.isfinite(t) & (np.abs(w) < max_abs_w)
    if use_flag and "used_by_agis_al" in tab.colnames:
        used = np.asarray(ma.filled(ma.asarray(tab["used_by_agis_al"]), False), dtype=bool)
        good &= used
    wt = np.where(good, 1.0 / np.where(good, sw, 1.0) ** 2, 0.0)
    W = wt.sum(1)
    keep = W > 0
    num = lambda x: np.where(good, x, 0.0)
    w_m = (num(w) * wt).sum(1)[keep] / W[keep]
    # psi: average of unit vectors (no wrap problems)
    s_m = (num(np.sin(psi)) * wt).sum(1)[keep] / W[keep]
    c_m = (num(np.cos(psi)) * wt).sum(1)[keep] / W[keep]
    t_m = (num(t) * wt).sum(1)[keep] / W[keep]
    bary = np.asarray(ma.filled(ma.asarray(tab["obs_time_bary_corr"], dtype=float), 0.0))[keep]
    fw = np.asarray(ma.filled(ma.asarray(tab["parallax_factor_al"], dtype=float), np.nan))[keep]
    t_days = (t_m + bary) / NS_PER_DAY
    ok = np.isfinite(fw)
    t_ref = float(np.round(np.median(t_days[ok]), 1))
    sid = int(np.asarray(tab["source_id"])[0]) if "source_id" in tab.colnames else None
    return EpochData(t_days=t_days[ok] - t_ref, psi=np.arctan2(s_m, c_m)[ok], fw=fw[ok], w=w_m[ok],
                     sigma=1.0 / np.sqrt(W[keep][ok]), t_ref_days=t_ref, source_id=sid,
                     meta=dict(n_ccd_used=int(good.sum()), n_transit=int(ok.sum())))


def clip_outliers(d: EpochData, fit: OrbitFit, nsig: float = 5.0) -> EpochData:
    sig = np.sqrt(d.sigma ** 2 + fit.jitter ** 2)
    r = (d.w - design(d, fit.P, fit.e, fit.T0) @ fit.lin) / sig
    return d.subset(np.abs(r) < nsig)


def profile_period_fm(d: EpochData, fit: OrbitFit, P_grid) -> "pd.DataFrame":
    """Profile likelihood on an explicit grid of fixed periods: for each P re-optimise e, T0 and the 9 linear
    parameters (several T0 starts), and return chi2 together with the mass function, a0 and parallax of the best
    solution, so the range of f_M allowed by the data (not just the formal error) can be read off."""
    import pandas as pd
    from scipy.optimize import least_squares
    sig = np.sqrt(d.sigma ** 2 + fit.jitter ** 2)
    rows = []
    for P in np.asarray(P_grid, float):
        def r(x):
            e = np.clip(x[0], 0, 0.995)
            return (d.w - design(d, P, e, x[1]) @ x[2:]) / sig
        best = None
        for dT in (0.0, 0.2, 0.4, 0.6, 0.8):
            for e0 in (0.2, 0.5, max(min(fit.e, 0.95), 0.01)):
                T0s = fit.T0 + dT * P
                lin, _, _ = linear_solve(d, P, e0, T0s, sig)
                x0 = np.concatenate([[e0, T0s], lin])
                lo = np.full(11, -np.inf); hi = np.full(11, np.inf); lo[0], hi[0] = 0, 0.99
                rr = least_squares(r, x0, bounds=(lo, hi), x_scale="jac", max_nfev=3000)
                if best is None or rr.cost < best.cost:
                    best = rr
        x = best.x
        A, B, F, G = x[2 + 5:2 + 9]
        plx = x[2 + 2]
        a0 = float(semimajor_axis_from_ti(A, B, F, G))
        rows.append(dict(P=P, chi2=2 * best.cost, e=float(x[0]), a0=a0, plx=float(plx),
                         fm=float(astrometric_mass_function(a0, plx, P))))
    return pd.DataFrame(rows)
