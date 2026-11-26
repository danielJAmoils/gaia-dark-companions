"""Minimal forward-folding X-ray spectral fit (no HEASoft): power law vs
thermal bremsstrahlung, Cash-style Poisson likelihood with a fixed scaled
background. A rough discriminator, NOT a replacement for XSPEC:
  * no line emission (coronal plasmas have a strong Fe-L complex near 1
    keV, which bremsstrahlung lacks), so the thermal model is approximate;
  * no interstellar absorption (assumed small for a source at a few hundred pc);
  * bremsstrahlung photon spectrum ~ E^-1 exp(-E/kT) / sqrt(kT) (no Gaunt factor).
Files: XMM PPS source spectrum (SRSPEC), background (BGSPEC), ARF (SRCARF),
plus the canned pn RMF from the XMM CCF extras/responses directory.
"""
from __future__ import annotations

import numpy as np
from astropy.io import fits
from scipy.optimize import minimize


def load_rmf(path):
    m = fits.open(path)["MATRIX"]; d = m.data
    nchan = fits.open(path)["EBOUNDS"].header.get("DETCHANS", 4096)
    elo, ehi = d["ENERG_LO"], d["ENERG_HI"]
    R = np.zeros((len(d), nchan))
    for i, row in enumerate(d):
        fch, nch, mat = np.atleast_1d(row["F_CHAN"]), np.atleast_1d(row["N_CHAN"]), np.asarray(row["MATRIX"])
        k = 0
        for f, n in zip(fch, nch):
            R[i, int(f):int(f) + int(n)] = mat[k:k + int(n)]; k += int(n)
    eb = fits.open(path)["EBOUNDS"].data
    return np.asarray(elo), np.asarray(ehi), R, np.asarray(eb["E_MIN"]), np.asarray(eb["E_MAX"])


def models(E):
    return {
        "powerlaw": (lambda p: p[0] * E ** (-p[1]), [1e-4, 2.0], [(1e-9, 1), (0.0, 6.0)]),
        "bremss":   (lambda p: p[0] * E ** -1.0 * np.exp(-E / p[1]) / np.sqrt(p[1]), [1e-4, 1.0], [(1e-9, 1), (0.05, 20.0)]),
    }


def fit(src, bkg, arf, rmf, emin=0.3, emax=8.0):
    s = fits.open(src)["SPECTRUM"]; b = fits.open(bkg)["SPECTRUM"]
    C = np.asarray(s.data["COUNTS"], float); B = np.asarray(b.data["COUNTS"], float)
    T = s.header["EXPOSURE"]; scale = s.header["BACKSCAL"] / b.header["BACKSCAL"]
    A = np.asarray(fits.open(arf)["SPECRESP"].data["SPECRESP"], float)
    elo, ehi, R, cmin, cmax = load_rmf(rmf)
    E = 0.5 * (elo + ehi); dE = ehi - elo
    use = (cmin >= emin) & (cmax <= emax)
    bexp = scale * B
    out = {"n_counts": int(C[use].sum()), "n_bkg_scaled": float(bexp[use].sum())}
    for name, (f, p0, bounds) in models(E).items():
        def cstat(lp):
            p = np.array([10 ** lp[0], lp[1]])
            mu = (f(p) * dE * A) @ R * T + bexp
            mu = np.clip(mu[use], 1e-12, None); c = C[use]
            return 2 * np.sum(mu - c + np.where(c > 0, c * np.log(c / mu), 0))
        best = None
        for g in ([-4, 2.0], [-3, 3.0], [-5, 1.0], [-4, 0.5]):
            r = minimize(cstat, g, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-4, "fatol": 1e-4})
            if best is None or r.fun < best.fun: best = r
        out[name] = {"cstat": float(best.fun), "param": float(best.x[1]), "log_norm": float(best.x[0]),
                     "dof": int(use.sum()) - 2}
    return out


def _prep(src, bkg, arf, rmf, emin, emax):
    s = fits.open(src)["SPECTRUM"]; b = fits.open(bkg)["SPECTRUM"]
    C = np.asarray(s.data["COUNTS"], float); B = np.asarray(b.data["COUNTS"], float)
    T = s.header["EXPOSURE"]; scale = s.header["BACKSCAL"] / b.header["BACKSCAL"]
    A = np.asarray(fits.open(arf)["SPECRESP"].data["SPECRESP"], float)
    elo, ehi, R, cmin, cmax = load_rmf(rmf)
    use = (cmin >= emin) & (cmax <= emax)
    return dict(C=C[use], bexp=(scale * B)[use], T=T, A=A, R=R[:, use], E=0.5 * (elo + ehi), dE=ehi - elo)


def fit_joint(datasets, emin=0.3, emax=8.0):
    """Joint fit: one shared shape parameter (Gamma or kT), a free
    normalisation per spectrum (absorbs cross-calibration and variability)."""
    D = [_prep(*d, emin, emax) for d in datasets]
    out = {"n_counts": int(sum(d["C"].sum() for d in D)), "n_bkg": float(sum(d["bexp"].sum() for d in D))}
    shapes = {"powerlaw": lambda E, q: E ** (-q), "bremss": lambda E, q: E ** -1.0 * np.exp(-E / q) / np.sqrt(q)}
    for name, shp in shapes.items():
        def cstat(x):
            q, lnorms = x[0], x[1:]
            if name == "bremss" and q <= 0.02: return 1e12
            tot = 0.0
            for d, ln in zip(D, lnorms):
                mu = np.clip(10 ** ln * (shp(d["E"], q) * d["dE"] * d["A"]) @ d["R"] * d["T"] + d["bexp"], 1e-12, None)
                c = d["C"]; tot += 2 * np.sum(mu - c + np.where(c > 0, c * np.log(np.where(c > 0, c, 1) / mu), 0))
            return tot
        # Profile the per-spectrum norms (1-D bounded fits) inside a 1-D search on
        # the shared shape parameter: robust, unlike a 7-D Nelder-Mead.
        from scipy.optimize import minimize_scalar
        def prof_norms(q):
            lns = []
            for d in D:
                def c1(ln, d=d):
                    mu = np.clip(10 ** ln * (shp(d["E"], q) * d["dE"] * d["A"]) @ d["R"] * d["T"] + d["bexp"], 1e-12, None)
                    c = d["C"]; return 2 * np.sum(mu - c + np.where(c > 0, c * np.log(np.where(c > 0, c, 1) / mu), 0))
                lns.append(minimize_scalar(c1, bounds=(-9, 1), method="bounded", options={"xatol": 1e-6}).x)
            return np.array(lns)
        lo, hi = (0.5, 5.0) if name == "powerlaw" else (0.1, 15.0)
        r = minimize_scalar(lambda q: cstat(np.r_[q, prof_norms(q)]), bounds=(lo, hi), method="bounded",
                            options={"xatol": 1e-4})
        class _B: pass
        best = _B(); best.x = np.r_[r.x, prof_norms(r.x)]; best.fun = cstat(best.x)
        # 1-sigma on the shape parameter from Delta C = 1 (profile over norms)
        q_best = best.x[0]; grid = np.linspace(q_best * 0.6, q_best * 1.4, 41); prof = []
        for q in grid:
            prof.append(cstat(np.r_[q, prof_norms(q)]))
        prof = np.array(prof); ok = grid[prof <= best.fun + 1.0]
        out[name] = {"cstat": float(best.fun), "param": float(q_best),
                     "param_1sig": (float(ok.min()), float(ok.max())) if len(ok) else (np.nan, np.nan),
                     "dof": int(sum(len(d["C"]) for d in D)) - 1 - len(D)}
    return out
