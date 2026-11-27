"""AstroSpectroSB1 consistency check: photocentre orbit (astrometry) vs the star's own orbit (RVs).

Physics. For an AstroSpectroSB1 solution Gaia fits the photocentre orbit (Thiele-Innes A, B, F, G,
in mas) and the primary's RV orbit (C, H, in AU; units verified, PROGRESS.md 27 Nov) together.
  a0 sin i  from A, B, F, G (photocentre, mas),
  a1 sin i = sqrt(C^2 + H^2) [AU] x parallax [mas]   (the star itself, mas).
Photocentre = light-weighted position. With a companion of mass ratio q = M2/M1 and flux fraction
beta = F2/(F1+F2), a0 = a_rel |q/(1+q) - beta| and a1 = a_rel q/(1+q), so
  r = a0 sin i / a1 sin i = |1 - beta (1+q)/q|.
  * dark companion (beta = 0): r = 1;
  * luminous companion: r < 1 (its light pulls the photocentre back);
  * r > 1 needs beta > 2q/(1+q). Since the RV star dominates the light (beta < 0.5), that means
    q < 1/3 AND a companion supplying more than 2q/(1+q) of the light: a light but hot companion
    (e.g. a hot subdwarf). Rare, so in practice r significantly > 1 flags an inconsistent fit.

Errors. Monte Carlo over the full DR3 covariance of (parallax, A, B, F, G, C, H), built from the
*_error columns and corr_vec.
corr_vec layout: upper triangle of the correlation matrix, column-major (rho01, rho02, rho12,
rho03, ...), over the N fitted parameters in a fixed order per solution type (TAP_SCHEMA
description; Holl+2023 Table note; DR4 draft data model, bit_index = N fitted bits + a leading 1).
DR3 order, inferred from the DR4 draft by analogy (DR4 uses Campbell elements instead of
Thiele-Innes):
  Orbital         : ra dec parallax pmra pmdec A B F G e P T                (12)
  AstroSpectroSB1 : ra dec parallax pmra pmdec A B F G C H gamma e P T      (15)
VERIFIED on the data: with this order, sigma(a0) from linear propagation reproduces the
published significance = a0/sigma(a0) (see tests and PROGRESS.md).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

ORDER = {
    "Orbital": ["ra", "dec", "parallax", "pmra", "pmdec", "A", "B", "F", "G", "e", "P", "T"],
    "AstroSpectroSB1": ["ra", "dec", "parallax", "pmra", "pmdec", "A", "B", "F", "G", "C", "H",
                        "gamma", "e", "P", "T"],
}
COLS = {"parallax": "parallax", "A": "a_thiele_innes", "B": "b_thiele_innes", "F": "f_thiele_innes",
        "G": "g_thiele_innes", "C": "c_thiele_innes", "H": "h_thiele_innes",
        "gamma": "center_of_mass_velocity", "e": "eccentricity", "P": "period", "T": "t_periastron"}


def corr_matrix(corr_vec, n: int) -> np.ndarray:
    """Unpack the column-major upper triangle (rho01, rho02, rho12, rho03, ...) into an n x n matrix."""
    v = np.asarray(corr_vec, float)
    m = np.eye(n)
    k = 0
    for j in range(1, n):
        for i in range(j):
            m[i, j] = m[j, i] = v[k]
            k += 1
    return m


def sub_covariance(row, params, order=None) -> np.ndarray:
    """Covariance of the named parameters (subset of the solution's ORDER) for one table row.
    row needs corr_vec, nss_solution_type and the value/_error columns in COLS."""
    order = ORDER[row["nss_solution_type"]] if order is None else order
    n = len(order)
    R = corr_matrix(row["corr_vec"], n)
    idx = [order.index(p) for p in params]
    sig = np.array([row[COLS[p] + "_error"] for p in params], float)
    return R[np.ix_(idx, idx)] * np.outer(sig, sig)


def a0_from_ti(A, B, F, G):
    u = (A**2 + B**2 + F**2 + G**2) / 2
    v = A * G - B * F
    return np.sqrt(u + np.sqrt(np.maximum(u**2 - v**2, 0)))


def a0_sini_from_ti(A, B, F, G):
    a0 = a0_from_ti(A, B, F, G)
    cosi = (A * G - B * F) / a0**2
    return a0 * np.sqrt(np.clip(1 - cosi**2, 0, None))


def ratio(plx, A, B, F, G, C, H):
    """r = a0 sin i / (sqrt(C^2 + H^2) x parallax); C, H in AU, parallax and A..G in mas."""
    return a0_sini_from_ti(A, B, F, G) / (np.hypot(C, H) * plx)


def sigma_a0_linear(row, order=None) -> float:
    """Linear propagation of sigma(a0) through the A,B,F,G covariance (for the significance check)."""
    p = np.array([row[COLS[k]] for k in "ABFG"], float)
    cov = sub_covariance(row, list("ABFG"), order)
    eps = 1e-6 * max(np.abs(p).max(), 1e-3)
    J = np.array([(a0_from_ti(*(p + eps * np.eye(4)[i])) - a0_from_ti(*(p - eps * np.eye(4)[i]))) / (2 * eps)
                  for i in range(4)])
    return float(np.sqrt(J @ cov @ J))


PLX_ZERO_POINT = -0.017   # mas; EDR3 global parallax zero point "about -17 uas" (Lindegren+2021, PDF).
# Our own fit of r vs parallax over 6,795 precise AstroSpectroSB1 orbits gives -0.0175 mas (PROGRESS.md).


def ratio_mc(row, n: int = 2000, seed: int = 0, order=None, zp_correct: bool = True) -> dict:
    """Monte Carlo r over the full (parallax, A, B, F, G, C, H) covariance. Returns the point value,
    the median and 16/84th percentiles of the draws, and z = (r - 1) / sigma_r (sigma_r from the
    side of the distribution facing 1)."""
    params = ["parallax", "A", "B", "F", "G", "C", "H"]
    mu = np.array([row[COLS[p]] for p in params], float)
    if zp_correct:
        mu[0] -= PLX_ZERO_POINT          # true parallax = published - zero point
    cov = sub_covariance(row, params, order)
    if not (np.isfinite(mu).all() and np.isfinite(cov).all()):
        nan = float("nan")
        return {"r": float(ratio(*mu)), "r_med": nan, "r_lo": nan, "r_hi": nan, "z": nan, "frac_draws_gt1": nan}
    rng = np.random.default_rng(seed)
    x = rng.multivariate_normal(mu, cov, size=n, method="eigh")
    r = ratio(*x.T)
    r = r[np.isfinite(r)]
    r0 = float(ratio(*mu))
    lo, med, hi = np.percentile(r, [16, 50, 84])
    sig = (r0 - lo) if r0 > 1 else (hi - r0)
    return {"r": r0, "r_med": float(med), "r_lo": float(lo), "r_hi": float(hi),
            "z": float((r0 - 1) / sig) if sig > 0 else np.nan,
            "frac_draws_gt1": float(np.mean(r > 1))}


def run(df: pd.DataFrame, n: int = 2000, zp_correct: bool = True) -> pd.DataFrame:
    rows = [dict(source_id=int(row["source_id"]), **ratio_mc(row, n=n, seed=i, zp_correct=zp_correct))
            for i, (_, row) in enumerate(df.iterrows())]
    return pd.DataFrame(rows)
