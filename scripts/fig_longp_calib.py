"""Figure: how Gaia orbit errors behave near the mission time span (DR3 -> DR4 calibration; exploratory).
(a) error inflation (robust sigma of the normalised DR3-DR4 difference) vs P/T3 for P, a0 and f_M
    (f_M with correlation-aware DR3 errors; the uncorrelated version is shown dashed for comparison);
(b) slope d ln a0 / d ln P of the DR3-DR4 changes, with Kepler's 2/3;
(c) fraction of |z_F| > 5 (catastrophic mass-function errors), with the Gaussian expectation.
Run: PYTHONPATH=src python scripts/fig_longp_calib.py  -> figures/longp_calib.{png,pdf}
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from gaiadc import longp_calib as lc
from gaiadc.paths import DATA_DIR, REPO_ROOT

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"     # dataviz reference palette slots 1-3 (validated)
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
BINS = (0.0, 0.3, 0.5, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 3.0)


def mid(c):
    lo = c.bin.str.split("-").str[0].astype(float); hi = c.bin.str.split("-").str[1].astype(float)
    return np.where(hi > 2, 1.8, (lo + hi) / 2)


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def main():
    t = pd.read_parquet(lc.AUDIT)
    d = lc.differences(t)
    c_all = lc.calibrate(d, bins=BINS)
    cc = pd.read_parquet(DATA_DIR / "dr4" / "longp_calib" / "corr_check.parquet")
    c_cor = lc.calibrate(cc, bins=BINS)

    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.3), constrained_layout=True)
    ax = axs[0]
    x = mid(c_all)
    ax.plot(x, c_all.infl_P, "-o", color=BLUE, lw=2, ms=6, label="period")
    ax.plot(x, c_all.infl_A, "-s", color=ORANGE, lw=2, ms=6, label="$a_0$")
    xc = mid(c_cor)
    ax.plot(xc, c_cor.infl_F, "-^", color=AQUA, lw=2, ms=7, label="$f_M$ (with correlations)")
    # like-for-like: the uncorrelated f_M inflation on the SAME rows as the correlated curve (review, 7 Dec 2026)
    c_unc = lc.calibrate(lc.differences(t.loc[cc.index]), bins=BINS)
    ax.plot(mid(c_unc), c_unc.infl_F, "--", color=AQUA, lw=1.2, alpha=0.8, label="$f_M$ (same rows, no correlations)")
    ax.axhline(1, color=INK2, lw=0.8, ls=":")
    ax.set_xlabel("P / T (DR3)", color=INK, fontsize=9)
    ax.set_ylabel("error inflation  (robust $\\sigma$ of z)", color=INK, fontsize=9)
    ax.set_title("(a) quoted errors are too small by", fontsize=9, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=7, loc="lower left")
    style(ax)

    ax = axs[1]
    rows = []
    for lo, hi in zip(BINS[:-1], BINS[1:]):
        s = d[(d.x3 >= lo) & (d.x3 < hi) & (d.dlnP.abs() > 0.05)]
        r = s.dlnA / s.dlnP
        rows.append((min((lo + hi) / 2, 1.8), r.median(), r.quantile(0.25), r.quantile(0.75), len(s)))
    r = pd.DataFrame(rows, columns=["x", "med", "q25", "q75", "n"])
    r = r[r.n >= 100]
    ax.fill_between(r.x, r.q25, r.q75, color=ORANGE, alpha=0.15, lw=0)
    ax.plot(r.x, r.med, "-s", color=ORANGE, lw=2, ms=6)
    ax.axhline(2 / 3, color=INK2, lw=1, ls="--")
    ax.text(1.95, 2 / 3 - 0.15, "Kepler: $a \\propto P^{2/3}$\nkeeps $a^3/P^2$ fixed", fontsize=7.5, color=INK2,
            ha="right", va="top")
    ax.set_xlabel("P / T (DR3)", color=INK, fontsize=9)
    ax.set_ylabel("$\\Delta\\ln a_0 \\,/\\, \\Delta\\ln P$  (median, IQR)", color=INK, fontsize=9)
    ax.set_title("(b) $a_0$ and P err together", fontsize=9, color=INK, loc="left")
    ax.set_ylim(-1.0, 2.0)
    style(ax)

    ax = axs[2]
    cc = cc.assign(zF=cc.dlnF / cc.slnF)
    rows = []
    for lo, hi in zip(BINS[:-1], BINS[1:]):
        s = cc[(cc.x3 >= lo) & (cc.x3 < hi)]
        if len(s) >= 100:
            k = int((s.zF.abs() > 5).sum())
            rows.append((min((lo + hi) / 2, 1.8), k / len(s), np.sqrt(max(k, 1)) / len(s)))
    r = pd.DataFrame(rows, columns=["x", "f", "e"])
    ax.errorbar(r.x, 100 * r.f, yerr=100 * r.e, fmt="-^", color=AQUA, lw=2, ms=7, capsize=0)
    ax.axhline(100 * 5.7e-7, color=INK2, lw=0.8, ls=":")
    ax.text(0.02, 0.06, "Gaussian: $6\\times10^{-5}$ %", fontsize=7.5, color=INK2, transform=ax.transAxes)
    ax.set_xlabel("P / T (DR3)", color=INK, fontsize=9)
    ax.set_ylabel("% with $|z_{f_M}| > 5$", color=INK, fontsize=9)
    ax.set_title("(c) catastrophic $f_M$ errors", fontsize=9, color=INK, loc="left")
    style(ax)

    for a in axs:
        a.set_xlim(0, 2.0)
    fig.suptitle("Gaia DR3 vs DR4, 160,542 orbits ($f_M$ with correlations: 34,757); exploratory",
                 x=0.995, ha="right", fontsize=7, color=INK2)
    out = REPO_ROOT / "figures" / "longp_calib"
    fig.savefig(f"{out}.png", dpi=200)
    fig.savefig(f"{out}.pdf")
    print("wrote", out)


if __name__ == "__main__":
    main()
