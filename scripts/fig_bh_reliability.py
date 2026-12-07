"""Figure: DR3 -> DR4 reliability map (fraction of orbits physically wrong in bins of P/T and significance) with the
26 DPAC DR4 black holes placed at their DR4 P/T4 and significance. Exploratory; DR3-trained, so a conservative
(upper-bound) risk for DR4 (SBX full-sky test). Run: PYTHONPATH=src python scripts/fig_bh_reliability.py"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

from gaiadc.paths import DATA_DIR, REPO_ROOT

INK, INK2 = "#191919", "#666666"
SEQ = LinearSegmentedColormap.from_list("blue", ["#eef4fc", "#9cc3f1", "#257de0", "#0d3f7a"])   # one hue, light->dark
ORANGE = "#f47230"


def main():
    g = pd.read_csv(DATA_DIR / "dr4" / "longp_calib" / "reliability_grid.csv")
    b = pd.read_csv(DATA_DIR / "dr4" / "longp_calib" / "dpac_bh_risk.csv")
    fig, ax = plt.subplots(figsize=(7.2, 4.6), constrained_layout=True)
    for _, r in g.iterrows():
        if np.isnan(r.frac_wrong):
            continue
        y0, y1 = r.sig_lo, min(r.sig_hi, 2000)
        ax.fill_between([r.x_lo, r.x_hi], y0, y1, color=SEQ(min(r.frac_wrong / 0.75, 1)), lw=0)
        ax.text(min((r.x_lo + r.x_hi) / 2, 1.95), np.sqrt(y0 * y1), f"{100 * r.frac_wrong:.0f}%", ha="center", va="center",
                fontsize=7, color="white" if r.frac_wrong > 0.35 else INK)
    rv = b.rv_anchored.astype(bool)
    ax.scatter(b.x4[~rv], b.sig[~rv], s=46, marker="o", color=ORANGE, edgecolor="white", lw=1.2, zorder=3,
               label="DPAC BH (astrometric orbit)")
    ax.scatter(b.x4[rv], b.sig[rv], s=52, marker="D", facecolor="white", edgecolor=ORANGE, lw=1.6, zorder=3,
               label="DPAC BH (RV-anchored orbit)")
    for _, r in b.iterrows():
        if r.flag in ("high risk", "moderate risk") or r.gaia_black_hole_name in ("Gaia-BH3", "Gaia-BH15"):
            ax.annotate(r.gaia_black_hole_name.replace("Gaia-", ""), (r.x4, r.sig), xytext=(5, 4),
                        textcoords="offset points", fontsize=7.5, color=INK, zorder=4)
    ax.set_yscale("log")
    ax.set_xlim(0, 2.3); ax.set_ylim(5, 1500)
    ax.set_xlabel("P / T  (DR3 map: P/T$_3$;  black holes: DR4 P/T$_4$)", fontsize=9, color=INK)
    ax.set_ylabel("orbit significance  $a_0/\\sigma_{a_0}$", fontsize=9, color=INK)
    ax.set_title("Share of DR3 orbits DR4 showed physically wrong (|$\\Delta$P/P| > 10% or |$\\Delta a_0/a_0$| > 20%)",
                 fontsize=9, color=INK, loc="left")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.legend(frameon=False, fontsize=7.5, loc="upper right")
    fig.suptitle("DR3-trained (160,542 DR3->DR4 pairs): an upper bound for DR4, which the SBX test shows is better "
                 "behaved at matched P/T. Exploratory.", x=0.01, ha="left", fontsize=6.5, color=INK2)
    out = REPO_ROOT / "figures" / "bh_reliability_map"
    fig.savefig(f"{out}.png", dpi=200); fig.savefig(f"{out}.pdf")
    print("wrote", out)


if __name__ == "__main__":
    main()
