"""Phase-2 test of Gaia DR3 astrometric orbits against ARCHIVAL radial velocities (APOGEE, LAMOST).

POST HOC / EXPLORATORY. Reads predictions/dr3_frozen.csv only to choose sources; never writes it.

Idea: a DR3 orbit predicts the visible star's radial velocity at every date. If the companion is dark,
the photocentre IS the star, so the star's orbit is a1 = a0 / parallax [au] and
    v(t) = gamma + K [cos(nu(t) + omega1) + e cos(omega1)],   K = 2 pi a1 sin i / (P sqrt(1 - e^2)).
Archival survey RVs at known dates either follow this curve (up to the unknown gamma) or not.
Method precedent: Bashi et al. 2022 (MNRAS 517, 3888) compared single LAMOST/GALAH RVs with Gaia DR3
SB1 orbits. Here it is applied to astrometric dark-companion candidates, with multi-epoch RVs.

Conventions (verified in Halbwachs et al. 2023, Appendix A and B):
  * A..G and a0 in mas; Thiele-Innes -> Campbell via
        omega + Omega = atan2(B - F, A + G),  omega - Omega = atan2(-B - F, A - G).
  * For a purely astrometric ('Orbital') solution, omega is measured from the node with position
    angle in [0, pi). The spectroscopic omega1 "must be approximately equal to either omega, or omega + pi",
    so the RV curve is known only UP TO ITS SIGN. We therefore test both signs and keep the better one,
    which is the conservative choice.
  * For 'AstroSpectroSB1', C1 = a1 sin i sin(omega1) and H1 = a1 sin i cos(omega1), so
    omega1 = atan2(C, H) fixes the sign. This holds whatever the units of C and H.
  * t_periastron is in days relative to J2016.0 = JD 2457389.0 (same as dr2dr3.py).

Statistics: gamma is free (one offset per survey, because zero points differ). Prediction uncertainty
comes from Monte Carlo over the DR3 parameter errors, drawn INDEPENDENTLY because corr_vec is not cached.
Ignoring the strong P-T correlation inflates the phase uncertainty at epochs far from 2016, which makes
the test conservative (harder to call an orbit inconsistent).
Noise floors added in quadrature: APOGEE 0.5 km/s, LAMOST LRS 5 km/s. Both are design choices, see PROGRESS.md.

Verdicts per source (needs >= 2 epochs in at least one survey); see test_source:
  inconsistent  : the constrained joint fit (RVs + DR3 orbit as prior) has p < 1e-3
  supported     : consistent, the prediction is sharp (flat RVs would fail it), the RVs vary, and there are
                  >= 3 independent epochs (visits within 5% of P merged; rule added post hoc, see PROGRESS.md)
  uninformative : otherwise
NOTE: this tests "DR3 orbit AND dark companion" jointly. A real orbit with a LUMINOUS companion
(e.g. an SB2) fails, because the photocentre orbit understates the star's orbit; k_ratio flags it.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import chi2 as chi2_dist

from gaiadc.features import AU_PER_YR_KMS
from gaiadc.paths import INTERIM_DIR, REPO_ROOT
from gaiadc.physics import inclination_from_ti, semimajor_axis_from_ti

JD_J2016 = 2457389.0
FLOOR_KMS = {"apogee": 0.5, "lamost": 5.0}
P_INCONSISTENT = 1e-3
P_SUPPORTED_ORBIT = 0.01
GROUP_FRAC = 0.05            # visits within 5% of P count as one epoch
MIN_GROUPS_SUPPORTED = 3     # POST HOC (added after 3664684869697065984: 2 epoch groups fitted anything)
OUT = INTERIM_DIR / "rv_archival.csv"


# ---------------------------------------------------------------------------
# Orbit geometry and Keplerian RV
# ---------------------------------------------------------------------------
def ti_to_campbell(A, B, F, G):
    """Returns (a0, inc [rad], omega [rad], Omega [rad]) with Omega in [0, pi) (the astrometric convention)."""
    A, B, F, G = map(lambda x: np.asarray(x, float), (A, B, F, G))
    s = np.arctan2(B - F, A + G)            # omega + Omega
    d = np.arctan2(-B - F, A - G)           # omega - Omega
    omega, Omega = 0.5 * (s + d), 0.5 * (s - d)
    # (omega + pi, Omega + pi) gives identical A, B, F, G (every term is a product of one omega and one
    # Omega factor), so bring Omega into [0, pi) by shifting both by pi where needed.
    shift = np.floor(Omega / np.pi)
    Omega = Omega - shift * np.pi
    omega = omega - shift * np.pi
    return semimajor_axis_from_ti(A, B, F, G), np.radians(inclination_from_ti(A, B, F, G)), np.mod(omega, 2 * np.pi), Omega


def eccentric_anomaly(M, e, n_iter: int = 50):
    M = np.mod(np.asarray(M, float), 2 * np.pi)
    e = np.asarray(e, float)
    E = np.where(e < 0.8, M, np.pi * np.ones_like(M))
    for _ in range(n_iter):                       # Newton; converges for e < 1
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def rv_curve(t_days, P, e, T_peri, omega1, K):
    """v - gamma [km/s] at times t_days (days rel. J2016.0). All parameters broadcast."""
    E = eccentric_anomaly(2 * np.pi * (np.asarray(t_days) - T_peri) / P, e)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return K * (np.cos(nu + omega1) + e * np.cos(omega1))


def k_dark_kms(a0_mas, parallax_mas, inc_rad, P_days, e):
    """Semi-amplitude of the visible star if the companion is dark (photocentre = star)."""
    a1_au = np.asarray(a0_mas) / np.asarray(parallax_mas)
    return 2 * np.pi * a1_au * np.abs(np.sin(inc_rad)) / (np.asarray(P_days) / 365.25 * np.sqrt(1 - np.asarray(e) ** 2)) * AU_PER_YR_KMS


def orbit_draws(r: pd.Series, n: int = 400, seed: int = 0) -> dict:
    """Monte Carlo draws of (P, e, T, omega1, K) from the DR3 values and (independent) errors."""
    rng = np.random.default_rng(seed)
    def draw(col, lo=None, hi=None):
        v, s = float(r[col]), r.get(col + "_error", np.nan)
        s = 0.0 if not np.isfinite(s) else float(s)
        x = v + s * rng.standard_normal(n)
        return np.clip(x, lo, hi) if lo is not None else x
    P = draw("period", 1e-3); e = draw("eccentricity", 0.0, 0.95) if np.isfinite(r.eccentricity) else np.zeros(n)
    T = draw("t_periastron") if np.isfinite(r.t_periastron) else np.zeros(n)
    A, B, F, G = (draw(c + "_thiele_innes") for c in "abfg")
    plx = draw("parallax", 1e-3)
    a0, inc, omega, _ = ti_to_campbell(A, B, F, G)
    if r.nss_solution_type == "AstroSpectroSB1" and np.isfinite(r.c_thiele_innes):
        C, H = draw("c_thiele_innes"), draw("h_thiele_innes")
        omega1, signs = np.arctan2(C, H), (1,)
    else:
        omega1, signs = omega, (1, -1)        # sign of the RV curve unknown for pure astrometry
    return dict(P=P, e=e, T=T, omega1=omega1, K=k_dark_kms(a0, plx, inc, P, e), signs=signs)


def predict(r: pd.Series, t_days, n: int = 400, seed: int = 0):
    """Mean and std of the predicted v - gamma at times t_days, plus allowed signs."""
    d = orbit_draws(r, n, seed)
    v = rv_curve(np.asarray(t_days)[None, :], d["P"][:, None], d["e"][:, None], d["T"][:, None],
                 d["omega1"][:, None], d["K"][:, None])
    return v.mean(0), v.std(0), d["signs"], float(np.median(d["K"]))


# ---------------------------------------------------------------------------
# Consistency test
# ---------------------------------------------------------------------------
def _chi2_offsets(resid, var, survey):
    """chi2 after subtracting the best (weighted-mean) offset per survey, for each row of resid
    (resid: (n_draws, n_obs) or (n_obs,)). Returns chi2 array."""
    resid = np.atleast_2d(resid)
    chi = np.zeros(resid.shape[0])
    for s in np.unique(survey):
        m = survey == s
        w = 1 / var[m]
        g = (resid[:, m] * w).sum(1, keepdims=True) / w.sum()
        chi += (((resid[:, m] - g) ** 2) * w).sum(1)
    return chi


def _theta_draws(d: dict):
    """Stack draws of the RV-curve parameters (P, e, T, omega1, K); omega1 unwrapped about its circular mean."""
    om = d["omega1"]; c = np.angle(np.mean(np.exp(1j * om)))
    om = c + np.angle(np.exp(1j * (om - c)))
    return np.column_stack([d["P"], d["e"], d["T"], om, d["K"]])


def constrained_fit(t, v, sig, sv, d: dict, sign: int, n_starts: int = 6, seed: int = 0):
    """Joint fit: minimise chi2_RV(theta, offsets) + (theta - theta0)^T C^-1 (theta - theta0), where theta0
    and C (the DR3 prior) come from the Monte Carlo draws. Parameters with ~zero spread (e.g. e fixed at 0)
    are held fixed. Returns (total chi2, theta_best)."""
    from scipy.optimize import least_squares
    th = _theta_draws(d); th0 = th.mean(0); C = np.cov(th.T)
    sd = np.sqrt(np.clip(np.diag(C), 0, None)); free = sd > 1e-9 * (np.abs(th0) + 1)
    Cf = C[np.ix_(free, free)] + np.diag((1e-6 * sd[free]) ** 2)
    L = np.linalg.cholesky(np.linalg.inv(Cf))
    surveys = np.unique(sv); S = np.column_stack([(sv == x).astype(float) for x in surveys])
    def full(x):
        tht = th0.copy(); tht[free] = x[:free.sum()]; return tht, x[free.sum():]
    def resid(x):
        tht, g = full(x)
        P, e, T, om, K = tht
        m = sign * rv_curve(t, P, np.clip(e, 0, 0.95), T, om, K) + S @ g
        return np.concatenate([(v - m) / sig, L.T @ (x[:free.sum()] - th0[free])])
    rng = np.random.default_rng(seed); best = None
    starts = [th0[free]] + [th[k, free] for k in rng.choice(len(th), n_starts - 1, replace=False)]
    for x0 in starts:
        g0 = np.array([np.mean(v[sv == x]) for x in surveys])
        r = least_squares(resid, np.concatenate([x0, g0]), method="lm", max_nfev=4000)
        c2 = float(np.sum(r.fun ** 2))
        if best is None or c2 < best[0]:
            best = (c2, full(r.x)[0])
    return best


def epoch_groups(t_days, period: float, frac: float = GROUP_FRAC) -> int:
    """Number of independent epochs: visits closer than frac * P count as one."""
    t = np.sort(np.asarray(t_days, float))
    return int(1 + np.sum(np.diff(t) > frac * period)) if len(t) else 0


def test_source(r: pd.Series, obs: pd.DataFrame, n_mc: int = 400) -> dict:
    """obs: columns t_days (rel J2016), v, sigma (already with floor), survey.

    Consistency: constrained joint fit of the RVs with the DR3 orbit as a prior (constrained_fit). If the
    RVs agree with the DR3 dark-companion orbit within its errors, chi2_total ~ chi2(dof = N_rv - N_surveys).
      inconsistent  : p(chi2_total) < 1e-3 for both RV signs (Orbital) or the fixed sign (AstroSpectroSB1)
      supported     : consistent, AND the prediction is sharp (f_flat < 0.1: fewer than 10% of DR3 draws would
                      also fit perfectly flat RVs at these epochs), AND a constant RV is rejected (p < 1e-3)
      uninformative : otherwise
    K-free diagnostic (nominal DR3 P, e, T, omega; amplitude fitted): k_ratio = K_fit / K_pred.
      k_ratio >> 1: the star moves more than a dark companion allows (luminous companion pulling the photocentre
      in, or an underestimated a0); k_ratio << 1: an inflated a0, so the dark mass is overestimated."""
    t, v, sig, sv = obs.t_days.to_numpy(), obs.v.to_numpy(), obs.sigma.to_numpy(), obs.survey.to_numpy()
    n_off = len(np.unique(sv)); dof = len(v) - n_off
    d = orbit_draws(r, n_mc)
    K_pred = float(np.median(d["K"]))
    out = {"n_rv": len(v), "n_surveys": n_off, "dof": dof, "K_pred": K_pred, "rv_span": float(np.ptp(v)),
           "t_span_days": float(np.ptp(t))}
    if dof < 1:
        return {**out, "verdict": "too_few"}
    var = sig ** 2
    fits = [(constrained_fit(t, v, sig, sv, d, s_), s_) for s_ in d["signs"]]
    (chi_tot, th_best), sign = min(fits, key=lambda f: f[0][0])
    p_orbit = float(chi2_dist.sf(chi_tot, dof))
    V = rv_curve(t[None, :], d["P"][:, None], d["e"][:, None], d["T"][:, None], d["omega1"][:, None], d["K"][:, None])
    f_flat = float(np.mean(chi2_dist.sf(_chi2_offsets(-V, var, sv), dof) > 0.01))
    p_c = float(chi2_dist.sf(_chi2_offsets(v, var, sv)[0], dof))
    om_nom = (float(np.angle(np.mean(np.exp(1j * d["omega1"])))) )
    shape = rv_curve(t, float(r.period), float(np.nan_to_num(r.eccentricity)), float(np.nan_to_num(r.t_periastron)), om_nom, 1.0)
    X = np.column_stack([shape] + [(sv == s).astype(float) for s in np.unique(sv)])
    W = 1 / var
    try:
        cov = np.linalg.inv(X.T @ (X * W[:, None])); beta = cov @ (X.T @ (W * v))
        k_fit, k_err = float(beta[0]), float(np.sqrt(cov[0, 0]))
        dof_k = len(v) - X.shape[1]
        p_k = float(chi2_dist.sf(np.sum(W * (v - X @ beta) ** 2), dof_k)) if dof_k >= 1 else np.nan
    except np.linalg.LinAlgError:
        k_fit = k_err = p_k = np.nan
    if len(d["signs"]) == 2:
        k_fit = abs(k_fit)
    n_groups = epoch_groups(t, float(r.period))
    verdict = ("inconsistent" if p_orbit < P_INCONSISTENT else
               "supported" if (f_flat < 0.1 and p_c < P_INCONSISTENT and n_groups >= MIN_GROUPS_SUPPORTED)
               else "uninformative")
    return {**out, "n_epoch_groups": n_groups, "chi2_total": chi_tot, "p_orbit": p_orbit, "sign": sign, "f_flat": f_flat, "p_const": p_c,
            "P_fit": float(th_best[0]), "K_fit_joint": float(th_best[4]),
            "k_fit": k_fit, "k_fit_err": k_err, "k_ratio": k_fit / K_pred if K_pred > 0 else np.nan,
            "p_kfree": p_k, "verdict": verdict}


# ---------------------------------------------------------------------------
# Archival data
# ---------------------------------------------------------------------------
def load_rvs() -> pd.DataFrame:
    """APOGEE (SDSS DR19 mwm_apogee_allvisit: SDSS-IV DR17 + SDSS-V visits) and LAMOST DR7 LRS."""
    a = pd.read_csv(INTERIM_DIR / "apogee_dr19_visits_candidates.csv")
    a = a[a.v_rad.notna() & a.e_v_rel.notna() & (a.n_components.fillna(1) <= 1)]
    a = a.assign(t_days=a.jd - JD_J2016, v=a.v_rad, sigma=np.hypot(a.e_v_rel, FLOOR_KMS["apogee"]), survey="apogee")
    # the same visit can appear twice (reprocessed); drop repeats within 0.01 d
    a = a.sort_values(["source_id", "t_days"])
    a = a[~(a.groupby("source_id").t_days.diff().abs() < 0.01)]
    l = pd.read_csv(INTERIM_DIR / "lamost_dr7_visits_candidates.csv")
    l["RV"] = pd.to_numeric(l.RV, errors="coerce"); l["e_RV"] = pd.to_numeric(l.e_RV, errors="coerce")
    l = l[l.RV.notna() & l.e_RV.notna() & (l.e_RV > 0)].drop_duplicates(["source_id", "ObsID"])
    l = l.assign(t_days=l.MJD + 2400000.5 - JD_J2016, v=l.RV, sigma=np.hypot(l.e_RV, FLOOR_KMS["lamost"]), survey="lamost")
    cols = ["source_id", "t_days", "v", "sigma", "survey"]
    return pd.concat([a[cols], l[cols]], ignore_index=True)


def run(n_mc: int = 400) -> pd.DataFrame:
    d = pd.read_parquet(INTERIM_DIR / "derived.parquet").set_index("source_id")
    rv = load_rvs()
    rows = []
    for sid, obs in rv.groupby("source_id"):
        if sid not in d.index:
            continue
        rows.append({"source_id": sid, **test_source(d.loc[sid], obs, n_mc)})
    out = pd.DataFrame(rows)
    fz = pd.read_csv(REPO_ROOT / "predictions" / "dr3_frozen.csv",
                     usecols=["source_id", "nss_solution_type", "candidate_score", "in_primary_analysis", "subset", "m2_dark"])
    l2 = pd.read_csv(REPO_ROOT / "labels" / "labels_v2.csv")[["source_id", "orbit_ok"]]
    out = out.merge(fz, on="source_id", how="left").merge(l2, on="source_id", how="left")
    out.to_csv(OUT, index=False)
    return out


def main() -> None:
    out = run()
    print(f"wrote {OUT}: {len(out)} sources with archival RVs")
    print(out.verdict.value_counts().to_string())
    lab = out[out.orbit_ok.notna()]
    if len(lab):
        print("\nlabelled orbits (verdict x label):")
        print(pd.crosstab(lab.verdict, lab.orbit_ok).to_string())


if __name__ == "__main__":
    main()
