"""Empirical parallax zero point from AstroSpectroSB1 consistency (exploratory).
r = a0 sin i / (a1 sin i [AU] x parallax). A zero point zp (plx_obs = plx_true + zp) gives
r_obs = r_true x plx_true / plx_obs = r_true (1 - zp/plx_obs), so the median r is linear in 1/plx with
slope -r0*zp. Validated on DR3 (where Lindegren+2021 give about -0.017 mas) before applying to DR4.
DR4 sample: the AstroSpectroSB1 rows in the cached CDN region files (~20% of the sky)."""
import numpy as np
import pandas as pd

from gaiadc import cdn_dr4 as c
from gaiadc.a0a1 import ratio
from gaiadc.query import CACHE_FILE
from gaiadc.vet_dr4 import a1sini_mas


def fit(r, plx, nbin=20, nboot=300, label=""):
    r = np.asarray(r, float); x = 1 / np.asarray(plx, float)
    def one(rr, xx):
        q = pd.qcut(xx, nbin, labels=False, duplicates="drop")
        g = pd.DataFrame({"x": xx, "r": rr, "q": q}).groupby("q").median()
        c1, c0 = np.polyfit(g.x, g.r, 1)
        return c0, -c1 / c0
    c0, zp = one(r, x)
    rng = np.random.default_rng(0)
    zs = [one(r[b], x[b])[1] for b in (rng.integers(0, len(r), len(r)) for _ in range(nboot))]
    print(f"{label}: n={len(r)} r0={c0:.3f} zp={zp:+.4f} mas (bootstrap 16-84%: {np.percentile(zs, 16):+.4f}"
          f" .. {np.percentile(zs, 84):+.4f}); 1/plx range {x.min():.2f}-{x.max():.2f}")
    return zp


def main():
    d3 = pd.read_parquet(CACHE_FILE)
    d3 = d3[(d3.nss_solution_type == "AstroSpectroSB1") & (d3.significance > 20) & (d3.parallax > 0)]
    r3 = ratio(d3.parallax, d3.a_thiele_innes, d3.b_thiele_innes, d3.f_thiele_innes, d3.g_thiele_innes,
               d3.c_thiele_innes, d3.h_thiele_innes)
    ok = np.isfinite(r3) & (r3 > 0.2) & (r3 < 2) & (d3.parallax / d3.parallax_error > 20)
    fit(r3[ok], d3.parallax[ok], label="DR3 AstroSpectroSB1 (sig>20, plx/err>20)")
    cols = ["source_id", "solution_type", "significance", "semi_major_axis", "semi_major_axis_error", "inclination",
            "parallax", "parallax_error", "semi_amplitude_primary", "semi_amplitude_primary_error", "period",
            "eccentricity"]
    o = c.all_rows_in_cached("Non-single_stars/NssTwoBodyOrbit", cols)
    o = o[(o.solution_type == "AstroSpectroSB1") & (o.significance > 20) & (o.parallax > 0)]
    a0s = o.semi_major_axis * np.sin(np.radians(o.inclination))
    r4 = a0s / a1sini_mas(o.semi_amplitude_primary, o.period, o.eccentricity, o.parallax)
    ok = np.isfinite(r4) & (r4 > 0.2) & (r4 < 2) & (o.parallax / o.parallax_error > 20)
    fit(r4[ok].to_numpy(), o.parallax[ok].to_numpy(), label="DR4 AstroSpectroSB1 (sig>20, plx/err>20)")
    for lo, hi in ((0.2, 1.0), (1.0, 3.0), (3.0, 100)):
        s = ok & (o.parallax >= lo) & (o.parallax < hi)
        print(f"   DR4 median r at plx {lo}-{hi} mas: {np.median(r4[s]):.3f} (n={int(s.sum())})")


if __name__ == "__main__":
    main()
