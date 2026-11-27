# Reproducing the XMM analysis of Gaia DR3 3397077345955454080

The other files in this folder (Dockerfile, Makefile, README, ChangeLog) are the unmodified official HEASARC kit
`heasoft-6.37.1docker1.05.tar` (https://heasarc.gsfc.nasa.gov/FTP/software/lheasoft/release/), copied here
so the build stays reproducible. Commands are written for Git Bash on Windows. On Linux/macOS, drop `MSYS_NO_PATHCONV=1`.

## 1. Build HEASoft (about 1 h, image 7.8 GB; it compiles from source inside ubuntu:26.04)
    cd docker/heasoft
    docker build --progress=plain --network=host --build-arg version=6.37.1 -t heasoft:v6.37.1 . > build.log 2>&1

## 2. XSPEC model data (since 6.37 it is not shipped; AtomDB apec v3.1.3, 1.3 GB)
    MSYS_NO_PATHCONV=1 docker run --rm -e HEADASNOQUERY=1 -e HEADASPROMPT=/dev/null \
      -v "$PWD/data/external/xspec_modeldata:/mdata" heasoft:v6.37.1 \
      bash -lc 'ftgetmodeldata modelname=apec modelversion=latest localdir=/mdata'

## 3. Data (all under gitignored data/external/)
Observations: 0820311001 (2019, source = PPS source #2, suffix 0002) and 0861170101 (2021, source #1, suffix 0001).
- PPS spectra (SRSPEC, BGSPEC, SRCARF) from the XMM archive (NXSA), one tar file per product, unpacked into xmm_<obs>/x/<obs>/:
  `https://nxsa.esac.esa.int/nxsa-sl/servlet/data-action-aio?obsno=<obs>&level=PPS&name=<SRSPEC|BGSPEC|SRCARF>`
- Canned RMFs (XMM CCF extras), placed in xmm_<obs>/x/:
  `http://xmm-tools.cosmos.esa.int/external/xmm_ccf/ccf/extras/responses/<PN|MOS>/<file>`
  2019: epn_e3_ff20_sdY9_v22.0.rmf, m1/m2_e18_im_pall_o_5eV.rmf; 2021: epn_e4_ff20_sdY9.rmf, m1/m2_e19_im_pall_o.rmf
- Event lists, high-energy background light curves and the region file (49 MB), placed in xmm_<obs>/evt/:
  `https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/<obs>/PPS/P<obs><X>.FTZ` with X in
  PNS003PIEVLI0000, M1S001MIEVLI0000, M2S002MIEVLI0000, PNS003FBKTSR0000, M1S001FBKTSR0000, M2S002FBKTSR0000,
  plus P<obs>EPX000REGION0000.ASC

## 4. Run, in this order
    # (a) PPS (unscreened) joint fits: one model per container, because XSPEC state leaks between models
    for M in PL 1T 2T 1T+PL; do MSYS_NO_PATHCONV=1 docker run --rm -v "$PWD:/repo" \
      -v "$PWD/data/external/xspec_modeldata:/opt/heasoft/spectral/modelData:ro" heasoft:v6.37.1 \
      bash -lc "python /repo/scripts/xspec_fit_3397.py '$M'"; done
    # (b) rebuild the spectra from the events (validation: must reproduce PPS exactly), then the flare split
    python scripts/xmm_flare_split.py            # -> data/interim/xspec_3397_split, figures/xmm_3397_lightcurve.png
    python scripts/xmm_flare_split.py --clean    # soft-proton screened -> ..._split_clean, ..._lightcurve_clean.png
    # (c) screened joint fits: as (a) with  -e XSPEC_DATA=clean  added to docker run
    # (d) key test: did the hard flux persist from 2021 to 2019?
    python scripts/xmm_3397_keytest.py

Results and their interpretation are in PROGRESS.md (2026-11-26 day sections).
