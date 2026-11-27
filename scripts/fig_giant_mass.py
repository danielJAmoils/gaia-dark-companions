"""Figure: giant primary masses vs asteroseismology, and what it does to the candidates.

(a) APOKASC-3 giants: median M_method / M_seis against dm_ms (offset above the main
    sequence), for the frozen main-sequence M1 and for Gaia FLAME, with 16-84% bands.
    Gaia BH2 shown as a point.
(b) The 879 giant secondary-test candidates: frozen m2_dark vs m2 with the
    calibrated M1 (phase2/giant_mass_pre_dr4.csv).

Run: PYTHONPATH=src python scripts/fig_giant_mass.py
Writes figures/giant_mass_calibration.png and .pdf.
"""
import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from gaiadc import giant_mass as gm
from gaiadc.paths import DATA_DIR

INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE, GRAY = "#257de0", "#f47230", "#9c9c9c"
OUT = DATA_DIR.parent / "figures" / "giant_mass_calibration"

BH2 = {"dm_ms": -4.66, "m1_ms": 2.02, "flame": 2.60, "m_true": 1.07, "m_cal": 1.18}  # PROGRESS.md, 27 Nov


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def binned(x, y, edges, min_n=20):
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        v = y[(x >= lo) & (x < hi) & np.isfinite(y)]
        if len(v) >= min_n:
            rows.append(((lo + hi) / 2, *np.percentile(v, [50, 16, 84]), len(v)))
    return np.array(rows)


def main():
    ref = gm.reference_ir()
    cand = pd.read_csv(gm.OUT_CSV)
    g = cand[cand.giant_status.str.startswith("giant")]

    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [1.15, 1]})
    plt.rcParams["font.size"] = 9

    edges = np.arange(-7.5, -1.99, 0.5)
    for col, colour, marker, label in (("m1_ms", BLUE, "o", "main-sequence M1 (frozen)"),
                                       ("mass_flame", ORANGE, "s", "Gaia DR3 FLAME")):
        r = binned(ref.dm_ms.to_numpy(), (ref[col] / ref.Mass).to_numpy(), edges)
        a.fill_between(r[:, 0], r[:, 2], r[:, 3], color=colour, alpha=0.15, lw=0)
        a.plot(r[:, 0], r[:, 1], color=colour, lw=2, marker=marker, ms=5)
        off = (4, 8) if col == "mass_flame" else (-10, -16)
        a.annotate(label, (r[0, 0], r[0, 1]), xytext=off, textcoords="offset points",
                   color=INK, fontsize=8)
    a.axhline(1, color=INK2, lw=1, ls="--")
    a.annotate("asteroseismic mass", (-2.2, 1), xytext=(0, -11), textcoords="offset points",
               color=INK2, fontsize=8, ha="right")
    a.plot(BH2["dm_ms"], BH2["m1_ms"] / BH2["m_true"], "o", mfc="white", mec=BLUE, mew=2, ms=8)
    a.plot(BH2["dm_ms"], BH2["flame"] / BH2["m_true"], "s", mfc="white", mec=ORANGE, mew=2, ms=8)
    a.annotate("Gaia BH2", (BH2["dm_ms"], BH2["flame"] / BH2["m_true"]), xytext=(6, 4),
               textcoords="offset points", color=INK, fontsize=8)
    a.set_yscale("log")
    a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    a.set_yticks([0.7, 1, 1.5, 2, 3, 4]); a.set_yticklabels(["0.7", "1", "1.5", "2", "3", "4"])
    a.set_ylim(0.6, 4.5); a.set_xlim(-7.7, -1.9)
    a.set_xlabel("dm_ms = M_G − M_G(main sequence)  [mag]   (← more evolved)", color=INK2, fontsize=8)
    a.set_ylabel("M1 (photometric) / M (asteroseismic)", color=INK2, fontsize=8)
    a.set_title("(a) APOKASC-3 red giants (n = %d): median and 16–84%%" % len(ref),
                loc="left", color=INK, fontsize=9)
    _style(a)

    cal = g[g.giant_status == "giant_calibrated"]
    out = g[g.giant_status == "giant_outside_coverage"]
    n_noir = int((g.giant_status == "giant_no_ir_photometry").sum())
    b.plot(cal.m2_dark, cal.m2_cal, "o", color=BLUE, ms=4, alpha=0.55, mew=0, ls="none")
    b.plot(out.m2_dark, out.m2_cal, "^", color="#4d4d4d", ms=4.5, alpha=0.9, mew=0, ls="none")
    lim = (1.3, 3.5)
    b.plot(lim, lim, color=INK2, lw=1, ls="--")
    b.annotate("no change", (2.0, 2.0), xytext=(-6, 4), textcoords="offset points", color=INK2,
               fontsize=8, ha="right", rotation=33)
    for y, t in ((1.4, "1.4 Msun"), (3.0, "3 Msun")):
        b.axhline(y, color=AXIS, lw=1)
        b.annotate(t, (lim[1], y), xytext=(-2, 3), textcoords="offset points", color=INK2,
                   fontsize=8, ha="right")
    n14 = int((cal.m2_cal >= 1.4).sum())
    b.annotate(f"calibrated (n = {len(cal)}; {n14} stay ≥ 1.4)", (0.97, 0.20), xycoords="axes fraction", ha="right",
               color=BLUE, fontsize=8, va="top")
    b.annotate(f"▲ outside calibration, extrapolated (n = {len(out)});\n   {n_noir} without IR photometry not shown",
               (0.97, 0.14), xycoords="axes fraction", ha="right",
               color=INK2, fontsize=8, va="top")
    b.set_xlim(lim); b.set_ylim(0.5, 3.5)
    b.set_xlabel("frozen m2_dark  [Msun]  (main-sequence M1)", color=INK2, fontsize=8)
    b.set_ylabel("m2 with calibrated M1  [Msun]", color=INK2, fontsize=8)
    b.set_title("(b) 879 giant secondary-test candidates", loc="left", color=INK, fontsize=9)
    _style(b)

    fig.tight_layout()
    fig.savefig(OUT.with_suffix(".png"), dpi=200)
    fig.savefig(OUT.with_suffix(".pdf"))
    print("wrote", OUT.with_suffix(".png"))


if __name__ == "__main__":
    main()
