"""Key test for Gaia DR3 3397077345955454080: did the 4-8 keV (hard) X-ray flux persist from 2021 to 2019?

If the hard component were a steady accretion source, the 2019 hard count rate (corrected for the different
effective area at the 2019 off-axis position) should equal the 2021 rate. We compare, using the
soft-proton-screened spectra written by `xmm_flare_split.py --clean`:
  expected_2019 = sum_cam  net_rate_2021(cam) * exposure_2019(cam) * ARF_2019(cam)/ARF_2021(cam)
against the observed 2019 counts, with a Poisson test on total (source + background) counts.

A conservative version also allows for the Poisson uncertainty of the 2021 rate (Monte Carlo over the 2021 counts).
Run on the host:  python scripts/xmm_3397_keytest.py
"""
import json
import numpy as np
from astropy.io import fits
from scipy.stats import poisson

D = "data/interim/xspec_3397_split_clean"
CAMS = ["pn", "m1", "m2"]


def arf_mean(lab, lo, hi):
    a = fits.open(f"{D}/{lab}_all_arf.fits")[1].data
    e = 0.5 * (a["ENERG_LO"] + a["ENERG_HI"])
    m = (e > lo) & (e < hi)
    return float(a["SPECRESP"][m].mean())


def main(band="4.0-8.0"):
    lo, hi = map(float, band.split("-"))
    c = json.load(open(f"{D}/split_results.json"))["counts"]
    exp_net, obs_src, bkg19 = 0.0, 0, 0.0
    rng = np.random.default_rng(1)
    mc = np.zeros(20000)
    for cam in CAMS:
        a, z = c[f"{cam}21_all"], c[f"{cam}19_all"]
        ratio = arf_mean(f"{cam}19", lo, hi) / arf_mean(f"{cam}21", lo, hi)
        scale = z["exposure"] / a["exposure"] * ratio
        b21, b19 = a["bands"][band], z["bands"][band]
        exp_net += b21["net"] * scale
        obs_src += b19["src"]
        bkg19 += b19["bkg"]
        # MC: resample 2021 source and background counts (background treated as known up to Poisson)
        mc += (rng.poisson(b21["src"], mc.size) - rng.poisson(max(b21["bkg"], 1e-9), mc.size)) * scale
        print(f"{cam}: ARF19/ARF21 = {ratio:.3f}  2021 net {b21['net']:.1f}  -> expected 2019 net "
              f"{b21['net'] * scale:.1f}; observed 2019 net {b19['net']:.1f}")
    mu = exp_net + bkg19
    print(f"\n{band} keV: expected 2019 net {exp_net:.1f} (+ bkg {bkg19:.1f} = {mu:.1f} total); observed total {obs_src}"
          f" (net {obs_src - bkg19:.1f})")
    print(f"Poisson P(N <= {obs_src} | {mu:.1f}) = {poisson.cdf(obs_src, mu):.2e}")
    p_mc = np.mean(poisson.cdf(obs_src, np.clip(mc, 0, None) + bkg19))
    print(f"Conservative (2021 rate uncertainty marginalised): P = {p_mc:.2e}; "
          f"2.5th pct of expected net = {np.percentile(mc, 2.5):.1f}")
    print(f"Hard flux drop factor (expected/observed net) = {exp_net / max(obs_src - bkg19, 1e-9):.1f}")


if __name__ == "__main__":
    main("4.0-8.0")
    print()
    main("0.3-2.0")
