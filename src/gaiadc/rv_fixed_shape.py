"""RV semi-amplitude from epoch RVs with the orbit SHAPE (P, e) fixed from astrometry (exploratory).

For fixed P, e and periastron time T0, the Keplerian RV curve
    v(t) = gamma + K [cos(omega + nu) + e cos omega]
is LINEAR in (gamma', A, B) with v = gamma' + A cos nu + B sin nu, A = K cos omega, B = -K sin omega
(gamma' = gamma + e K cos omega). So: grid over T0 (phase), linear least squares, K = hypot(A, B). The periastron
epoch and omega are left free on purpose (no dependence on the DR4 t_periastron reference-epoch convention).
Errors: residual-scaled covariance (jitter absorbed when reduced chi2 > 1) plus a bootstrap over epochs.
"""
from __future__ import annotations

import numpy as np

AU_KM = 1.495978707e8
DAY_S = 86400.0


def true_anomaly(t, P, e, T0):
    M = 2 * np.pi * ((t - T0) / P % 1.0)
    E = M.copy()
    for _ in range(60):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))


def fit_k(t, v, s, P, e, n_grid: int = 720):
    """Returns dict(K, K_err, gamma, chi2r, n, T0) for the best T0 on the grid."""
    t, v, s = (np.asarray(x, float) for x in (t, v, s))
    w = 1 / s ** 2
    best = None
    for T0 in np.linspace(0, P, n_grid, endpoint=False):
        nu = true_anomaly(t, P, e, T0)
        X = np.c_[np.ones_like(t), np.cos(nu), np.sin(nu)]
        Xw = X * np.sqrt(w)[:, None]
        coef, *_ = np.linalg.lstsq(Xw, v * np.sqrt(w), rcond=None)
        chi2 = float(np.sum(w * (v - X @ coef) ** 2))
        if best is None or chi2 < best[0]:
            best = (chi2, T0, coef, X)
    chi2, T0, coef, X = best
    dof = max(len(t) - 4, 1)
    chi2r = chi2 / dof
    cov = np.linalg.inv((X * w[:, None]).T @ X) * max(chi2r, 1.0)
    A, B = coef[1], coef[2]
    K = float(np.hypot(A, B))
    J = np.array([0, A / K, B / K])
    return {"K": K, "K_err": float(np.sqrt(J @ cov @ J)), "gamma": float(coef[0]), "chi2r": chi2r, "n": len(t),
            "T0": float(T0)}


def bootstrap_k(t, v, s, P, e, n_boot: int = 200, seed: int = 0, n_grid: int = 240):
    rng = np.random.default_rng(seed)
    t, v, s = (np.asarray(x, float) for x in (t, v, s))
    ks = []
    for _ in range(n_boot):
        b = rng.integers(0, len(t), len(t))
        if len(np.unique(b)) < 5:
            continue
        ks.append(fit_k(t[b], v[b], s[b], P, e, n_grid)["K"])
    return np.percentile(ks, [16, 50, 84])


def k_dark(a0_mas, plx_mas, P_d, e, inc_deg):
    """Primary's RV semi-amplitude if the photocentre traces the primary (dark companion): a1 = a0 / plx [AU]."""
    a1_km = a0_mas / plx_mas * AU_KM
    return 2 * np.pi * a1_km * np.sin(np.radians(inc_deg)) / (P_d * DAY_S * np.sqrt(1 - e ** 2))
