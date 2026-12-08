"""Showcase figure for the Gaia DR4 epoch-RV dark-companion test (exploratory).
(a) El-Badry+2026's confirmed dark NS candidate 1801110822095134848: valid DR4 epoch RVs folded on the astrometric
    period, best fixed-shape fit, and the RV curve predicted for a DARK companion from the astrometric orbit.
(b) the same for the new candidate 4600723410759259264.
(c) validation: K_obs/K_dark against the value expected from DR4's own a0/a1 for 160 AstroSpectroSB1 binaries with
    luminous companions, and the known dark companions (expected 1).
Run: PYTHONPATH=src python scripts/fig_rv_dark_showcase.py -> figures/rv_dark_showcase.{png,pdf}"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from gaiadc import rv_fixed_shape as f
from gaiadc.paths import DATA_DIR, REPO_ROOT

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
ZP = -0.045
SHOW = {1801110822095134848: "(a) known: El-Badry+2026 dark companion", 4600723410759259264: "(b) new candidate"}


def best_fit(t, v, s, P, e, n_grid=1440):
    w = 1 / s ** 2
    best = None
    for T0 in np.linspace(0, P, n_grid, endpoint=False):
        nu = f.true_anomaly(t, P, e, T0)
        X = np.c_[np.ones_like(t), np.cos(nu), np.sin(nu)]
        coef, *_ = np.linalg.lstsq(X * np.sqrt(w)[:, None], v * np.sqrt(w), rcond=None)
        chi2 = np.sum(w * (v - X @ coef) ** 2)
        if best is None or chi2 < best[0]:
            best = (chi2, T0, coef)
    return best[1], best[2]


def style(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def main():
    fit = pd.read_parquet(DATA_DIR / "dr4" / "rvscreen" / "all_fit.parquet").set_index("source_id")
    rv = pd.read_parquet(DATA_DIR / "dr4" / "rvscreen" / "showcase_epoch_rv.parquet")
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.5), constrained_layout=True)
    for ax, (sid, title) in zip(axs[:2], SHOW.items()):
        r = fit.loc[sid]
        e_ = rv[(rv.source_id == sid) & rv.rv_validity_flag.astype(bool)]
        e_ = e_[(e_.radial_velocity - e_.radial_velocity.median()).abs() < 150]
        t, v, s = (e_[c].to_numpy(float) for c in ("obs_time_rv", "radial_velocity", "radial_velocity_error"))
        T0, (g, A, B) = best_fit(t, v, s, r.period, r.eccentricity)
        K = np.hypot(A, B)
        kd = f.k_dark(r.semi_major_axis, r.parallax - ZP, r.period, r.eccentricity, r.inclination)
        ph = ((t - T0) / r.period) % 1
        grid = np.linspace(0, 1, 400)
        nu = f.true_anomaly(T0 + grid * r.period, r.period, r.eccentricity, T0)
        model = g + A * np.cos(nu) + B * np.sin(nu)
        dark = g + (kd / K) * (A * np.cos(nu) + B * np.sin(nu))
        ax.plot(grid, dark, "--", color=INK2, lw=1.4, label=f"dark companion (K = {kd:.1f} km/s)")
        ax.plot(grid, model, "-", color=BLUE, lw=2, label=f"fit to Gaia RVs (K = {K:.1f} km/s)")
        ax.errorbar(ph, v, yerr=s, fmt="o", ms=4, color=ORANGE, mec="white", mew=0.6, elinewidth=0.8, alpha=0.9,
                    label=f"Gaia DR4 epoch RVs (n = {len(t)})")
        ax.set_title(f"{title}\nGaia DR4 {sid}   P = {r.period:.0f} d", fontsize=8.5, color=INK, loc="left")
        ax.text(0.02, 0.03, f"K_obs/K_dark = {r.ratio:.2f} ± {1.5 * r.ratio_err:.2f}\n"
                            f"M2 (RV + astrometric i) = {r.m2_rv:.2f} M$_\\odot$", transform=ax.transAxes,
                fontsize=7.5, color=INK, va="bottom")
        ax.set_xlabel("orbital phase", fontsize=8.5, color=INK)
        ax.set_ylabel("radial velocity (km/s)", fontsize=8.5, color=INK)
        ax.legend(frameon=False, fontsize=6.8, loc="upper right")
        style(ax)

    ax = axs[2]
    a = pd.read_parquet(DATA_DIR / "dr4" / "rvscreen" / "asb1_validation_fit.parquet")
    a = a[a.ratio.notna()]
    ax.scatter(1 / a.r, a.ratio, s=14, color=BLUE, alpha=0.7, edgecolor="none",
               label="luminous companions (DR4 a$_0$/a$_1$; n = %d)" % len(a))
    l = pd.read_csv(REPO_ROOT / "labels" / "labels_v1.csv")
    known = fit[fit.index.isin(l[l.dark_ok == 1].source_id) & (fit.n_valid >= 15)]
    jit = np.random.default_rng(0).normal(0, 0.03, len(known))
    ax.errorbar(1 + jit, known.ratio, yerr=1.5 * known.ratio_err, fmt="D", ms=5, color=AQUA, mec="white", mew=0.6,
                elinewidth=0.8, label="known dark companions (n = %d)" % len(known))
    x = np.linspace(0.9, 3.3, 10)
    ax.plot(x, x, ":", color=INK2, lw=1)
    ax.set_xlim(0.85, 3.3); ax.set_ylim(0, 3.6)
    ax.set_xlabel("expected K$_{obs}$/K$_{dark}$  (= a$_1$/a$_0$)", fontsize=8.5, color=INK)
    ax.set_ylabel("measured K$_{obs}$/K$_{dark}$", fontsize=8.5, color=INK)
    ax.set_title("(c) validation: dark vs luminous companions", fontsize=8.5, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=6.8, loc="upper left")
    style(ax)
    fig.suptitle("Gaia DR4 per-transit RVs vs. the astrometric orbit: K$_{obs}$/K$_{dark}$ ≈ 1 for a dark companion, "
                 "> 1 for a luminous one. Exploratory.", x=0.01, ha="left", fontsize=7, color=INK2)
    out = REPO_ROOT / "figures" / "rv_dark_showcase"
    fig.savefig(f"{out}.png", dpi=200); fig.savefig(f"{out}.pdf")
    print("wrote", out)


if __name__ == "__main__":
    main()
