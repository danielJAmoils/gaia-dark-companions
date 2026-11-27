"""XSPEC (PyXspec) test: coronal plasma vs accretion power law for
Gaia DR3 3397077345955454080 (Muller-Horn+2026 MS candidate; 5XMM J053231.0+170502).

Runs INSIDE the official HEASoft Docker image (heasoft:v6.37.1), repo mounted at /repo:
  docker run --rm -v <repo>:/repo heasoft:v6.37.1 bash -lc "python /repo/scripts/xspec_fit_3397.py"

Data: XMM PPS products. 2019 epoch = obs 0820311001 source #2 (faint);
2021 epoch = obs 0861170101 source #1 (bright). pn + MOS1 + MOS2 in each epoch.
Responses: canned RMFs from the XMM CCF (the PPS header names; for the 2019
MOS the 5 eV / 2400-channel versions to match the spectra's channel grid).

Method (decided in advance, before looking at XSPEC output):
  * Grouped to >= 1 count per bin (ftgrouppha min 1); statistic = cstat with
    background spectrum (XSPEC then uses W-stat). Band 0.3-8 keV.
  * abund wilm, xsect vern; absorption tbabs.
  * Each spectrum its own data group. constant: 1 (frozen) for pn, free for MOS.
    nH tied across ALL spectra (one sightline); abundance tied across all
    (one star); kT / Gamma / norms tied within an epoch, free between epochs.
  * Models: PL, 1T, 2T, 1T+PL. Best-of-several starting values.
  * Comparison: Delta C for nested models; AIC = C + 2k for non-nested.
    Goodness: fraction of 500 simulated spectra with statistic < observed.
Outputs: data/interim/xspec_3397/results.json (fits, errors, fluxes, plot arrays).
"""
import itertools
import json
import os
import subprocess

import numpy as np
from astropy.io import fits

REPO = "/repo"
EXT = f"{REPO}/data/external"
WORK = f"{REPO}/data/interim/xspec_3397"
P19 = f"{EXT}/xmm_0820311001/x/0820311001/pps/P0820311001"
P21 = f"{EXT}/xmm_0861170101/x/0861170101/pps/P0861170101"
SPECTRA = [  # (label, epoch, src, bkg, arf, rmf)
    ("pn19", 2019, f"{P19}PNS003SRSPEC0002.FTZ", f"{P19}PNS003BGSPEC0002.FTZ", f"{P19}PNS003SRCARF0002.FTZ",
     f"{EXT}/xmm_0820311001/x/epn_e3_ff20_sdY9_v22.0.rmf"),
    ("m119", 2019, f"{P19}M1S001SRSPEC0002.FTZ", f"{P19}M1S001BGSPEC0002.FTZ", f"{P19}M1S001SRCARF0002.FTZ",
     f"{EXT}/xmm_0820311001/x/m1_e18_im_pall_o_5eV.rmf"),
    ("m219", 2019, f"{P19}M2S002SRSPEC0002.FTZ", f"{P19}M2S002BGSPEC0002.FTZ", f"{P19}M2S002SRCARF0002.FTZ",
     f"{EXT}/xmm_0820311001/x/m2_e18_im_pall_o_5eV.rmf"),
    ("pn21", 2021, f"{P21}PNS003SRSPEC0001.FTZ", f"{P21}PNS003BGSPEC0001.FTZ", f"{P21}PNS003SRCARF0001.FTZ",
     f"{EXT}/xmm_0861170101/x/epn_e4_ff20_sdY9.rmf"),
    ("m121", 2021, f"{P21}M1S001SRSPEC0001.FTZ", f"{P21}M1S001BGSPEC0001.FTZ", f"{P21}M1S001SRCARF0001.FTZ",
     f"{EXT}/xmm_0861170101/x/m1_e19_im_pall_o.rmf"),
    ("m221", 2021, f"{P21}M2S002SRSPEC0001.FTZ", f"{P21}M2S002BGSPEC0001.FTZ", f"{P21}M2S002SRCARF0001.FTZ",
     f"{EXT}/xmm_0861170101/x/m2_e19_im_pall_o.rmf"),
]
ANCHOR = {2019: 1, 2021: 4}   # data group whose physics parameters the epoch shares
os.environ.setdefault("HEADASNOQUERY", "1")      # non-interactive container: no /dev/tty prompts
os.environ.setdefault("HEADASPROMPT", "/dev/null")


DATASET = os.environ.get("XSPEC_DATA", "pps")    # "pps" (pipeline spectra) or "clean" (soft-proton screened,
if DATASET == "clean":                            #  rebuilt from events by scripts/xmm_flare_split.py --clean)
    WORK = f"{REPO}/data/interim/xspec_3397_split_clean"


def prepare():
    os.makedirs(WORK, exist_ok=True)
    out = []
    if DATASET == "clean":
        for lab, *_ in SPECTRA:
            subprocess.run(["ftgrouppha", f"infile={WORK}/{lab}_all_src.fits", f"outfile={WORK}/{lab}.grp",
                            "grouptype=min", "groupscale=1", "clobber=yes"], check=True)
            out.append(lab)
        return out
    for lab, ep, src, bkg, arf, rmf in SPECTRA:
        for kind, f in (("src", src), ("bkg", bkg), ("arf", arf)):
            fits.open(f).writeto(f"{WORK}/{lab}_{kind}.fits", overwrite=True)
        os.system(f"cp {rmf} {WORK}/{lab}.rmf")
        with fits.open(f"{WORK}/{lab}_src.fits", mode="update") as h:
            hd = h["SPECTRUM"].header
            hd["BACKFILE"], hd["ANCRFILE"], hd["RESPFILE"] = f"{lab}_bkg.fits", f"{lab}_arf.fits", f"{lab}.rmf"
        subprocess.run(["ftgrouppha", f"infile={WORK}/{lab}_src.fits", f"outfile={WORK}/{lab}.grp",
                        "grouptype=min", "groupscale=1", "clobber=yes"], check=True)
        out.append(lab)
    return out


MODELS = {
    # name: (expression, {role: param index}, starting grids)
    "PL":    ("constant*tbabs*powerlaw", {"nH": 2, "Gamma": 3, "norm": 4}, {3: [1.5, 2.5, 3.5]}),
    "1T":    ("constant*tbabs*apec", {"nH": 2, "kT": 3, "Z": 4, "norm": 6}, {3: [0.3, 0.8, 2.0, 4.0]}),
    "2T":    ("constant*tbabs*(apec+apec)", {"nH": 2, "kT1": 3, "Z": 4, "norm1": 6, "kT2": 7, "norm2": 10},
              {3: [0.25, 0.6], 7: [1.2, 2.5]}),
    "1T+PL": ("constant*tbabs*(apec+powerlaw)", {"nH": 2, "kT": 3, "Z": 4, "norm": 6, "Gamma": 7, "plnorm": 8},
              {3: [0.4, 1.0], 7: [1.5, 2.5]}),
}
GLOBAL = {"nH", "Z"}   # tied across epochs


def setup(X, name):
    expr, roles, _ = MODELS[name]
    X.AllModels.clear()
    X.Model(expr)
    npar = X.AllModels(1).nParameters
    tied_in_2T = {8: 4} if name == "2T" else {}           # Z of 2nd apec = Z of 1st
    for g in range(1, 7):
        m = X.AllModels(g)
        ep = 2019 if g <= 3 else 2021
        a = ANCHOR[ep]
        for p in range(1, npar + 1):
            par = m(p)
            role = next((r for r, i in roles.items() if i == p), None)
            if p == 1:                                     # cross-calibration constant
                par.link = ""
                par.values = 1.0
                par.frozen = (g == a)
            elif p in tied_in_2T:
                par.link = str(tied_in_2T[p])
            elif role in GLOBAL:
                if g > 1:
                    par.link = str(p)                      # to group 1
            elif role is None:                             # redshift etc.: stays tied to group 1 (frozen 0)
                if g > 1:
                    par.link = str(p)
            else:                                          # epoch-specific physics
                if g == a:
                    par.link = ""
                elif g > a:
                    par.link = str((a - 1) * npar + p)
    m1 = X.AllModels(1)
    if "Z" in roles:
        m1(roles["Z"]).frozen = False
        m1(roles["Z"]).values = [0.3, 0.01, 0.01, 0.01, 2.0, 2.0]
    if name == "2T":
        for g in (1, 4):
            X.AllModels(g)(3).values = [0.3, 0.01, 0.08, 0.08, 1.0, 1.0]
            X.AllModels(g)(7).values = [1.5, 0.01, 0.6, 0.6, 10.0, 10.0]
    return npar


def free_params(X, npar):
    out = []
    for g in range(1, 7):
        for p in range(1, npar + 1):
            par = X.AllModels(g)(p)
            if not par.frozen and par.link == "":
                out.append(((g - 1) * npar + p, g, p, par.name))
    return out


def init(X, name, keys, combo):
    """Setup + physically sensible starting values (XSPEC defaults, norm = 1, are ~1e5 too high)."""
    npar = setup(X, name)
    _, roles, _ = MODELS[name]
    for g in range(1, 7):
        c = X.AllModels(g)(1)
        if not c.frozen:
            c.values = [1.0, 0.01, 0.5, 0.5, 2.0, 2.0]
    X.AllModels(1)(2).values = [0.05, 0.001, 0.0, 0.0, 5.0, 5.0]
    for g in (1, 4):
        m = X.AllModels(g)
        for k, v in zip(keys, combo):
            m(k).values = v
        for r, i in roles.items():
            if r.startswith("norm"):
                m(i).values = [1e-4, 1e-6, 1e-9, 1e-9, 1.0, 1.0]
            if r == "plnorm":
                m(i).values = [1e-5, 1e-7, 0.0, 0.0, 1.0, 1.0]
            if r == "Gamma":
                p = m(i); p.values = [p.values[0], 0.01, -1.0, 0.0, 6.0, 8.0]
    X.Fit.renorm()
    return npar


def fit_model(X, name):
    _, roles, grids = MODELS[name]
    keys = sorted(grids)
    best = None
    for combo in itertools.product(*[grids[k] for k in keys]):
        init(X, name, keys, combo)
        X.Fit.perform()
        print(f"   start {combo}: C = {X.Fit.statistic:.2f}", flush=True)
        if best is None or X.Fit.statistic < best[0]:
            best = (X.Fit.statistic, combo)
    npar = init(X, name, keys, best[1])
    X.Fit.perform()
    fp = free_params(X, npar)
    idx = " ".join(str(i) for i, g, p, n in fp if not n.startswith("norm") and n != "factor")
    try:
        X.Fit.error(f"maximum 50.0 1.0 {idx}")             # 1-sigma (Delta C = 1)
    except Exception as e:
        print("error() failed:", e)
    X.Fit.perform()
    stat, dof = X.Fit.statistic, X.Fit.dof
    pars = {}
    for i, g, p, n in fp:
        par = X.AllModels(g)(p)
        ep = 2019 if g <= 3 else 2021
        role = next((r for r, j in roles.items() if j == p), n)
        key = role if role in GLOBAL else f"{role}_{ep}" if p != 1 else f"const_g{g}"
        pars[key] = {"value": par.values[0], "err_lo": par.error[0], "err_hi": par.error[1],
                     "err_flag": par.error[2]}
    try:
        gof = X.Fit.goodness(500)
    except Exception as e:
        print("goodness failed:", e); gof = None
    # absorbed and unabsorbed fluxes per epoch (pn groups, constant = 1)
    flux = {}
    for band in ("0.2 2.3", "0.5 8.0", "0.3 8.0"):
        X.AllModels.calcFlux(band)
        flux[f"abs_{band}"] = {ep: X.AllData(ANCHOR[ep]).flux[0] for ep in ANCHOR}
    nh = X.AllModels(1)(2).values[0]
    X.AllModels(1)(2).values = 0.0
    for band in ("0.2 2.3", "0.5 8.0", "0.3 8.0"):
        X.AllModels.calcFlux(band)
        flux[f"unabs_{band}"] = {ep: X.AllData(ANCHOR[ep]).flux[0] for ep in ANCHOR}
    X.AllModels(1)(2).values = nh
    X.Fit.perform()
    k = len(fp)
    # plot arrays (rebinned for display only)
    X.Plot.xAxis = "keV"; X.Plot.setRebin(5, 30); X.Plot("data")
    plot = {str(g): {"x": X.Plot.x(g), "xe": X.Plot.xErr(g), "y": X.Plot.y(g), "ye": X.Plot.yErr(g),
                     "m": X.Plot.model(g)} for g in range(1, 7)}
    return {"stat": stat, "dof": dof, "k": k, "aic": stat + 2 * k, "goodness_pct": gof,
            "params": pars, "flux": flux, "plot": plot}


def main():
    import xspec as X
    labs = prepare()
    os.chdir(WORK)
    X.Xset.chatter = 5; X.Xset.abund = "wilm"; X.Xset.xsect = "vern"
    X.Fit.statMethod = "cstat"; X.Fit.query = "yes"; X.Fit.nIterations = 2000
    X.AllData.clear()
    X.AllData(" ".join(f"{g}:{g} {lab}.grp" for g, lab in enumerate(labs, 1)))
    X.AllData.ignore("bad"); X.AllData.ignore("**-0.3 8.0-**")
    counts = {lab: {"net_rate": X.AllData(g).rate[0], "exposure": X.AllData(g).exposure,
                    "n_bins": X.AllData(g).noticed[-1] if X.AllData(g).noticed else 0}
              for g, lab in enumerate(labs, 1)}
    res = {"spectra": counts, "fits": {}}
    import sys
    names = sys.argv[1:] or list(MODELS)       # one model per process avoids XSPEC state carry-over
    for name in names:
        print(f"===== {name} =====", flush=True)
        res["fits"][name] = fit_model(X, name)
        r = res["fits"][name]
        print(name, "C =", round(r["stat"], 2), "dof", r["dof"], "AIC", round(r["aic"], 2),
              "goodness", r["goodness_pct"], flush=True)
        for kk, v in r["params"].items():
            print(f"   {kk:14s} {v['value']:.4g}  [{v['err_lo']:.4g}, {v['err_hi']:.4g}] {v['err_flag']}")
    tag = "_".join(names).replace("+", "p")
    with open(f"{WORK}/results_{tag}.json", "w") as f:
        json.dump(res, f, indent=1, default=float)
    print("wrote", f"{WORK}/results_{tag}.json")


if __name__ == "__main__":
    main()
