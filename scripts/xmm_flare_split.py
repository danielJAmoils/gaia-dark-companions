"""Time-resolved XMM analysis of Gaia DR3 3397077345955454080 (4XMM J053231.0+170504).

Question: is the hard (4-8 keV) excess found in the XSPEC fit confined to the 2021
flare (=> hot flare plasma, active star) or present in quiescence too?

Steps (host Python, no SAS):
 1. Rebuild each PPS source/background spectrum from the PPS event list using the
    selection recorded in the spectrum header (CCDNR, PI 200:12000, PATTERN,
    FLAG mask, REGION extension, GTI extension of that CCD). VALIDATION: the rebuilt
    full-observation spectra must reproduce the PPS spectra counts exactly.
 2. Light curve of the source region (0.3-10 keV, pn+MOS), background-subtracted, and
    the PPS high-energy background-flaring series (FBKTSR) for soft-proton flares.
 3. Flare interval, rule fixed BEFORE looking at the light curve: astropy Bayesian
    blocks on the pn source-region event times inside GTIs (fitness='events', p0=0.01);
    "flare" = the contiguous span of blocks whose rate is > 2x the lowest block rate;
    everything else in the observation is "quiescent". 2019 is split the same way.
 4. Write flare/quiescent PHA files (PPS ARF + canned RMF reused: same region; the
    exposure is the PPS EXPOSURE scaled by the GTI time fraction inside the interval).
 5. Direct count test: net 4-8 keV and 0.3-2 keV counts in each interval.
Run: python scripts/xmm_flare_split.py
"""
import json
import os

import numpy as np
from astropy.io import fits

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXT = f"{REPO}/data/external"
OUT = f"{REPO}/data/interim/xspec_3397_split"
OBS = {
    2019: ("0820311001", "0002", "0002"),     # obsid, SRSPEC/BGSPEC suffix, ARF suffix (source #2)
    2021: ("0861170101", "0001", "0001"),     # source #1
}
CAMS = {"pn": ("PNS003", "PIEVLI"), "m1": ("M1S001", "MIEVLI"), "m2": ("M2S002", "MIEVLI")}
RMF = {(2019, "pn"): "xmm_0820311001/x/epn_e3_ff20_sdY9_v22.0.rmf",
       (2019, "m1"): "xmm_0820311001/x/m1_e18_im_pall_o_5eV.rmf",
       (2019, "m2"): "xmm_0820311001/x/m2_e18_im_pall_o_5eV.rmf",
       (2021, "pn"): "xmm_0861170101/x/epn_e4_ff20_sdY9.rmf",
       (2021, "m1"): "xmm_0861170101/x/m1_e19_im_pall_o.rmf",
       (2021, "m2"): "xmm_0861170101/x/m2_e19_im_pall_o.rmf"}


def pps(ep, cam, kind):
    o, s, _ = OBS[ep]
    return f"{EXT}/xmm_{o}/x/{o}/pps/P{o}{CAMS[cam][0]}{kind}{s}.FTZ"


def evt(ep, cam):
    o = OBS[ep][0]
    return f"{EXT}/xmm_{o}/evt/P{o}{CAMS[cam][0]}{CAMS[cam][1]}0000.FTZ"


def flag_ok(flag, spec):
    """DSS bit-string 'b...' (32 chars, MSB first): '0' => that bit must be 0."""
    s = spec[1:]
    mask = sum(1 << (len(s) - 1 - i) for i, c in enumerate(s) if c == "0")
    return (flag & mask) == 0


def selection(spec_file):
    h = fits.open(spec_file)
    sh = h["SPECTRUM"].header
    sel = {"flags": []}
    for i in range(1, 20):
        t, v = sh.get(f"DSTYP{i}"), sh.get(f"DSVAL{i}")
        if t is None:
            break
        if t == "CCDNR": sel["ccd"] = int(v)
        elif t == "PI": sel["pi"] = tuple(int(x) for x in v.split(":"))
        elif t == "PATTERN": sel["pat"] = int(v.strip(":"))
        elif t == "FLAG": sel["flags"].append(v)
    sel["region"] = [(r["SHAPE"].strip(), float(r["X"]), float(r["Y"]), float(r["R"])) for r in h["REGION"].data]
    sel["gtis"] = {x.header.get("CCDID"): np.c_[x.data["START"], x.data["STOP"]] for x in h if x.name.startswith("GTI")}
    sel["gti"] = sel["gtis"].get(sel["ccd"])
    sel["exposure"], sel["backscal"] = sh["EXPOSURE"], sh["BACKSCAL"]
    sel["counts"] = np.asarray(h["SPECTRUM"].data["COUNTS"])
    sel["channel"] = np.asarray(h["SPECTRUM"].data["CHANNEL"])
    sel["header"] = sh
    return sel


def in_region(x, y, region):
    inc = np.zeros(len(x), bool); exc = np.zeros(len(x), bool)
    for shape, cx, cy, r in region:
        d = (x - cx) ** 2 + (y - cy) ** 2 <= r ** 2
        if shape.startswith("!"): exc |= d
        else: inc |= d
    return inc & ~exc


def in_gti(t, gti):
    ok = np.zeros(len(t), bool)
    for a, b in gti:
        ok |= (t >= a) & (t < b)
    return ok


CLEAN = {"on": False}
HE_THRESH = {"pn": 0.4, "m1": 0.35, "m2": 0.35}   # standard XMM soft-proton screening (cts/s, >10 keV, PATTERN==0, full field)


def gti_and(a, b):
    out = []
    for s1, e1 in a:
        for s2, e2 in b:
            s, e = max(s1, s2), min(e1, e2)
            if e > s:
                out.append((s, e))
    return np.array(out).reshape(-1, 2)


_clean_cache = {}


def clean_gti(ep, cam, binsize=100.0):
    """Times where the full-field >10 keV single-pixel rate is below the standard threshold."""
    if (ep, cam) in _clean_cache:
        return _clean_cache[(ep, cam)]
    e = fits.open(evt(ep, cam))["EVENTS"].data
    he = (e["PATTERN"] == 0) & (e["PI"] > 10000) & (e["PI"] <= 12000)
    t = e["TIME"][he]
    edges = np.arange(e["TIME"].min(), e["TIME"].max() + binsize, binsize)
    n, _ = np.histogram(t, edges)
    good = n / binsize < HE_THRESH[cam]
    g = np.c_[edges[:-1][good], edges[1:][good]]
    _clean_cache[(ep, cam)] = g
    return g


def select_events(ep, cam, kind):
    sel = selection(pps(ep, cam, kind))
    sel["gtis_orig"] = dict(sel["gtis"])
    if CLEAN["on"]:
        cg = clean_gti(ep, cam)
        sel["gtis"] = {k: gti_and(v, cg) for k, v in sel["gtis"].items()}
        sel["exposure_full"] = sel["exposure"]
    e = fits.open(evt(ep, cam))["EVENTS"].data
    reg = in_region(e["X"].astype(float), e["Y"].astype(float), sel["region"])
    if cam == "pn":
        # The pn DSS CCDNR value (1) does not match the event CCDNR of the source chip (10 in 2021):
        # use the chip(s) the region actually falls on, each with its own GTI (validated against PPS counts).
        chips = np.unique(e["CCDNR"][reg])
    else:
        chips = np.array([sel["ccd"]])
    m = np.isin(e["CCDNR"], chips) & (e["PI"] >= sel["pi"][0]) & (e["PI"] <= sel["pi"][1]) & (e["PATTERN"] <= sel["pat"])
    for f in sel["flags"]:
        m &= (e["FLAG"] == 0) if f == "0" else flag_ok(e["FLAG"].astype(np.int64), f)
    m &= reg
    g = np.zeros(len(e), bool)
    for c in chips:
        g |= (e["CCDNR"] == c) & in_gti(e["TIME"], sel["gtis"][int(c)])
    m &= g
    # GTI used for exposure bookkeeping and light curves: the main chip of the region
    main = int(chips[np.argmax([((e["CCDNR"] == c) & reg).sum() for c in chips])])
    sel["gti"] = sel["gtis"][main]; sel["chips"] = chips.tolist()
    sel["gti_tot0"] = gti_time(sel["gtis_orig"][main])      # PPS EXPOSURE corresponds to the uncleaned GTI
    return e["TIME"][m], e["PI"][m], sel


def spectrum(pi, sel):
    """PPS channel binning: check channel width from the PPS spectrum (pn 5 eV/chan, 4096; MOS 2400 -> 5 eV)."""
    nch = len(sel["channel"])
    width = 5 if nch in (4096, 2400) else 15
    ch = np.clip(pi // width, 0, nch - 1)
    return np.bincount(ch, minlength=nch)[:nch]


def gti_time(gti, t0=-np.inf, t1=np.inf):
    return float(sum(max(0.0, min(b, t1) - max(a, t0)) for a, b in gti))


def validate():
    rows = []
    for ep in OBS:
        for cam in CAMS:
            for kind in ("SRSPEC", "BGSPEC"):
                t, pi, sel = select_events(ep, cam, kind)
                c = spectrum(pi, sel)
                rows.append((ep, cam, kind, int(sel["counts"].sum()), int(c.sum()), int(np.abs(c - sel["counts"]).sum())))
    return rows


def bayesian_flare(times, gti):
    from astropy.stats import bayesian_blocks
    edges = bayesian_blocks(np.sort(times), fitness="events", p0=0.01)
    rates = []
    for a, b in zip(edges[:-1], edges[1:]):
        n = ((times >= a) & (times < b)).sum()
        rates.append(n / max(gti_time(gti, a, b), 1.0))
    rates = np.array(rates)
    hi = np.where(rates > 2 * rates.min())[0]
    if len(hi) == 0:
        return edges, rates, None
    return edges, rates, (float(edges[hi.min()]), float(edges[hi.max() + 1]))


def write_pha(path, counts, sel, exposure, backfile=None, arf=None, rmf=None):
    h = fits.open(pps_template[sel["_kind"]])
    sp = h["SPECTRUM"]
    sp.data["COUNTS"][:] = counts
    sp.header["EXPOSURE"] = exposure
    if backfile: sp.header["BACKFILE"] = backfile
    if arf: sp.header["ANCRFILE"] = arf
    if rmf: sp.header["RESPFILE"] = rmf
    fits.HDUList([h[0], sp]).writeto(path, overwrite=True)


pps_template = {}


def main():
    import sys
    global OUT
    if "--clean" in sys.argv:
        CLEAN["on"] = True
        OUT = OUT + "_clean"
    os.makedirs(OUT, exist_ok=True)
    print("VALIDATION (PPS counts, rebuilt counts, sum |diff| over channels):")
    val = validate()
    for r in val:
        print("  ", r)
    if any(r[5] != 0 for r in val):
        print("!! rebuilt spectra do not match PPS exactly; see rows above")
    res = {"validation": val, "intervals": {}, "counts": {}}
    lc = {}
    for ep in OBS:
        t_pn, pi_pn, sel_pn = select_events(ep, "pn", "SRSPEC")
        soft = (pi_pn >= 300) & (pi_pn <= 10000)
        edges, rates, flare = bayesian_flare(t_pn[soft], sel_pn["gti"])
        res["intervals"][ep] = {"edges": edges.tolist(), "rates": rates.tolist(), "flare": flare}
        print(f"{ep}: Bayesian blocks rates (cts/s) {np.round(rates, 4).tolist()}; flare = {flare}")
        lc[ep] = (t_pn[soft], sel_pn["gti"])
        ivals = {"all": (-np.inf, np.inf)}
        if flare:
            ivals["flare"] = flare
            ivals["quiescent"] = None
        for name, iv in ivals.items():
            for cam in CAMS:
                ts, pis, ss = select_events(ep, cam, "SRSPEC")
                tb, pib, sb = select_events(ep, cam, "BGSPEC")
                if iv is None:      # quiescent = complement of the flare interval
                    ms = (ts < flare[0]) | (ts >= flare[1]); mb = (tb < flare[0]) | (tb >= flare[1])
                    fs = (gti_time(ss["gti"]) - gti_time(ss["gti"], *flare)) / ss["gti_tot0"]
                    fb = (gti_time(sb["gti"]) - gti_time(sb["gti"], *flare)) / sb["gti_tot0"]
                else:
                    ms = (ts >= iv[0]) & (ts < iv[1]); mb = (tb >= iv[0]) & (tb < iv[1])
                    fs = gti_time(ss["gti"], *iv) / ss["gti_tot0"]; fb = gti_time(sb["gti"], *iv) / sb["gti_tot0"]
                cs, cb = spectrum(pis[ms], ss), spectrum(pib[mb], sb)
                lab = f"{cam}{str(ep)[2:]}_{name}"
                pps_template["src"], pps_template["bkg"] = pps(ep, cam, "SRSPEC"), pps(ep, cam, "BGSPEC")
                ss["_kind"], sb["_kind"] = "src", "bkg"
                write_pha(f"{OUT}/{lab}_bkg.fits", cb, sb, sb["exposure"] * fb)
                arf_src = pps(ep, cam, "SRCARF")
                fits.open(arf_src).writeto(f"{OUT}/{lab}_arf.fits", overwrite=True)
                os.system(f'cp "{EXT}/{RMF[(ep, cam)]}" "{OUT}/{lab}.rmf"')
                write_pha(f"{OUT}/{lab}_src.fits", cs, ss, ss["exposure"] * fs,
                          backfile=f"{lab}_bkg.fits", arf=f"{lab}_arf.fits", rmf=f"{lab}.rmf")
                # direct band counts
                eb = fits.open(f"{OUT}/{lab}.rmf")["EBOUNDS"].data
                E = 0.5 * (eb["E_MIN"] + eb["E_MAX"])
                scale = (ss["backscal"] / sb["backscal"]) * (ss["exposure"] * fs) / (sb["exposure"] * fb)
                bands = {}
                for lo, hi in [(0.3, 2.0), (2.0, 4.0), (4.0, 8.0)]:
                    m = (E >= lo) & (E < hi)
                    S, B = int(cs[m].sum()), float(cb[m].sum() * scale)
                    bands[f"{lo}-{hi}"] = {"src": S, "bkg": B, "net": S - B,
                                           "sig": (S - B) / np.sqrt(S + scale * B) if S > 0 else 0.0}
                res["counts"][lab] = {"exposure": ss["exposure"] * fs, "bands": bands}
    # background flaring check: PPS high-energy (10-12 keV) full-field rate during each interval
    for ep in OBS:
        o = OBS[ep][0]
        f = fits.open(f"{EXT}/xmm_{o}/evt/P{o}PNS003FBKTSR0000.FTZ")
        d = f[1].data
        res.setdefault("fbktsr", {})[ep] = {"time": d["TIME"].tolist(), "rate": d["RATE"].tolist()}
    with open(f"{OUT}/split_results.json", "w") as fh:
        json.dump(res, fh, indent=1, default=float)
    # print summary
    for lab, v in res["counts"].items():
        s = " | ".join(f"{k}: {b['net']:.1f} net ({b['sig']:.1f}σ)" for k, b in v["bands"].items())
        print(f"{lab:16s} exp {v['exposure']:7.0f} s  {s}")
    # light-curve figure
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 1, figsize=(9, 6))
    for ax, ep in zip(axs, OBS):
        t, gti = lc[ep]; t0 = gti[0, 0]
        bins = np.arange(gti.min(), gti.max() + 500, 500)
        n, _ = np.histogram(t, bins)
        expo = np.array([gti_time(gti, a, b) for a, b in zip(bins[:-1], bins[1:])])
        ok = expo > 100
        mid = 0.5 * (bins[:-1] + bins[1:])
        ax.errorbar((mid[ok] - t0) / 1e3, n[ok] / expo[ok], yerr=np.sqrt(n[ok]) / expo[ok], fmt="o", ms=3, label="pn source region, 0.3-10 keV")
        iv = res["intervals"][ep]
        ax.stairs(iv["rates"], (np.array(iv["edges"]) - t0) / 1e3, color="k", label="Bayesian blocks")
        if iv["flare"]:
            ax.axvspan((iv["flare"][0] - t0) / 1e3, (iv["flare"][1] - t0) / 1e3, color="r", alpha=0.15, label="flare interval")
        fb = res["fbktsr"][ep]; tt = (np.array(fb["time"]) - t0) / 1e3
        ax2 = ax.twinx(); ax2.plot(tt, fb["rate"], color="gray", lw=0.6, alpha=0.6); ax2.set_ylabel("PPS bkg flaring rate", color="gray")
        ax.set(title=f"{ep} (obs {OBS[ep][0]})", xlabel="time since first GTI start (ks)", ylabel="cts/s")
        ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout(); fig.savefig(f"{REPO}/figures/xmm_3397_lightcurve{'_clean' if CLEAN['on'] else ''}.png", dpi=130)
    print("wrote", OUT, "and figures/xmm_3397_lightcurve.png")


if __name__ == "__main__":
    main()
