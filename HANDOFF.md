# Handoff: gaia-dark-companions (written 27 Nov 2026 for the next agent)

Read this first, then `PROGRESS.md` (newest entries at the top) and `PREREGISTRATION.md`. This file says what the project is, how the user wants to work, what exists, what is pending, and what to do next. Where this file and the code disagree, the code and `PROGRESS.md` win. Check them.

---

## 1. The project and its goals

**User:** Daniel Amoils, a Princeton physics/ECE undergraduate with an X-ray astronomy background. He wants to **learn the astrophysics and statistics** and to **publish novel research**, with an aspirational goal of **finding new dark companions** (neutron stars and black holes) in Gaia data.

**Core asset, already done and FROZEN:** a preregistered test of how well DR3-only vetting methods predict which Gaia DR3 astrometric orbits Gaia DR4 (released **2 Dec 2026**) reproduces.
- Frozen predictions: `predictions/dr3_frozen.csv`, SHA-256 `ec3c5d32ebe9400db8c958900d41bc65b13e8beaa0bba9bdf2312221d13ac26d`, freeze commit `71140c0` (26 Nov 2026), `--candidate-source tail`.
- **NEVER modify, regenerate or overwrite `predictions/dr3_frozen.csv`.** `.gitattributes` stores it byte-exact (`predictions/** -text`).
- `PREREGISTRATION.md` is binding. Later changes go **only** into its Sect. 9 (Deviations), dated, and must say whether they were made before or after DR4 data existed. Sect. 9.1 adds an exploratory giant/dwarf split plus a clarification.

**Phase 2 (exploratory, post-freeze):** multiwavelength and archival triage of the candidates. It must never alter the frozen file. Anything committed before DR4 counts as a dated pre-DR4 prediction (`phase2/`).

**Strategic framing, agreed with the user:**
- Individual real candidates will probably be found quickly by well-equipped teams on DR4 day (El-Badry, Shahaf, Simon, Andrews and others, and Gaia DPAC), because we have no telescope time.
- What cannot be scooped: the preregistered benchmark, the dated pre-DR4 predictions, and **methodological findings about what fools the vetting**.
- So frame the paper as "how well can DR3 predict DR4, and what fools the vetting". Treat candidates as case studies. If a candidate looks real and nobody else has it, the user could approach a group with telescope access.

## 2. How the user wants you to work (his rules, verbatim where quoted)

- "I can run things on a laptop only. Keep data and compute small." Large downloads need a reason. A HEASoft Docker image (7.8 GB) and AtomDB (1.3 GB) were approved and already exist.
- "Don't invent column names, source IDs, paper results or citations. Check the Gaia data model and the papers, and tell me when you couldn't verify something." Mark unverified facts as such. `papers/REFERENCES.md` records what was read and how ([PDF] vs [abs] vs search summary).
- "Write tests for the physics (units especially). Validate every calculation on known systems before running it on everything." Known systems: Gaia BH1 and BH2 (`src/gaiadc/known_systems.py`), plus the El-Badry measured orbits quoted in the tests.
- "Explain the astrophysics and statistics as we go. I want to learn this, not just have it run." Explain *why*, in plain language, with intuition before jargon.
- "Ask before any big design decision. Small ones, decide and note in PROGRESS.md."
- Be honest about uncertainty and mistakes. Correct errors in `PROGRESS.md` the same day and tell him. The user responds well to "I was wrong, here's the fix". He asked "are you sure?" once, and an audit found real errors.
- Disclose anything chosen after seeing data ("post hoc").
- Commits end with the attribution line from the system reminder. Push after committing. Work on `main` (the user's practice so far).
- **The user plans to make the GitHub repo public before 2 Dec.** That is his action, not yours. Never publish, deposit (Zenodo or OSF), or post anything externally without explicit permission.

## 3. Environment and practical gotchas

- **Platform and Python:** Windows 11. Use Git Bash or PowerShell. Python 3.14.5 with scikit-learn 1.9.0, numpy 2.4.6, pandas 3.0.5 (`requirements-lock.txt`).
- **Running code:** `PYTHONPATH=src python -m gaiadc.<module>`; tests with `PYTHONPATH=src python -m pytest -q` (71 tests, all passing as of 27 Nov). `statsmodels` is **not** installed; use scikit-learn or scipy.
- **Data:** `data/` is gitignored. Raw: `data/raw/`; derived: `data/interim/derived.parquet` (all 168,065 DR3 orbits with derived masses, `dm_ms`, etc.) and `features_full.parquet`.
- **Services:**
  - **CDS (VizieR, SIMBAD Strasbourg) was often unreachable.** Use the mirrors: VizieR `https://vizier.cfa.harvard.edu/viz-bin/asu-tsv` and SIMBAD TAP `https://simbad.cfa.harvard.edu/simbad/sim-tap`.
  - SIMBAD `ref` joins on `oidbib`, and `year` is a reserved word.
  - **Gaia TAP:** ARI mirror `https://gaia.ari.uni-heidelberg.de/tap` (supports uploads). HEASARC TAP: `https://heasarc.gsfc.nasa.gov/xamin/vo/tap` (has eRASS1 but not eRASS:3).
  - **SDSS:** DR19 SQL at `https://skyserver.sdss.org/dr19/SkyServerWS/SearchTools/SqlSearch`; `mwm_apogee_allvisit` has `gaia_dr3_source_id`.
  - **eROSITA DR2:** `https://erosita.mpe.mpg.de/erodat/` (JSON cone search; upper limits through `upperlimit/service_multi`).
  - **lightkurve:** search by `"KIC10267850"`; "KIC 10267850" with a space returned nothing.
- **Physics conventions, verified, each one a past or near bug:**
  - DR3 `t_periastron` is in days relative to J2016.0 = JD 2457389.0.
  - Thiele-Innes A, B, F, G are in **mas**. For `AstroSpectroSB1`, **C and H are in au**, not mas. Verified with BH2 (K from C, H = 27.0 vs 25.23 km/s measured) and with the population (median a0 sin i / (√(C²+H²) ϖ) = 0.98).
  - For pure `Orbital` solutions the RV curve is known **only up to its sign** (ω vs ω + π; Halbwachs+2023 App. B). For `AstroSpectroSB1`, ω₁ = atan2(C, H).
  - eROSITA upper-limit band codes (inferred, not documented): `'024'` = 0.2–2.3 keV, `'023'` = 2.3–5 keV. The wrong one weakens limits ~10×.
  - VizieR eROSITA fluxes in "mW/m2" are equal to erg s⁻¹ cm⁻².
  - Survey RVs (APOGEE, LAMOST) are **unreliable for hot stars** (Teff ≳ 7,000 K).
  - The primary mass comes from the Mamajek main-sequence relation and is **inflated ~2× for giants** (BH2 calibrator). Gaia FLAME masses are just as bad for giants (BH2: 2.60 vs 1.07 measured).
  - Lbol bolometric corrections (`triage_erass3.bc_g_table`) are valid only for Bp−Rp ≤ 4.

## 4. What exists (key files)

| Area | Files |
|---|---|
| Core pipeline | `src/gaiadc/` (query, derive, physics, primary_mass, features, labels, model) |
| Freeze and DR4 scoring | `src/gaiadc/freeze.py`, `score_dr4.py`, `dr4_runner.py` (fetch / score / rehearse). Secondary outcome Y2 implemented and tested |
| Labels | `labels/labels_v1.csv` (71, compact-object tail), `labels/labels_v2.csv` (v1 + 207 SBX; 278 orbit labels) |
| X-ray (eRASS1) | `triage_xray.py`, `triage_xray_multi.py` |
| X-ray (eRASS:3, DR2) | `triage_erass3.py`; `phase2/XRAY_HYPOTHESIS_PRE_DR4.md` + `erass3_flags_pre_dr4.csv`; test code `phase2_xray_test.py` |
| XMM case study | `scripts/xmm_flare_split.py`, `xspec_fit_3397.py`, `xmm_3397_keytest.py`; recipe in `docker/heasoft/RECIPE.md` |
| TESS rotation | `triage_tess.py` (an earlier sample-level claim was RETRACTED after confound checks; see PROGRESS) |
| Archival RVs | `rv_archival.py`; `phase2/RV_ARCHIVAL_PRE_DR4.md` (+ amendment); `rv_archival_pre_dr4.csv` and `_amended.csv` |
| Logs and references | `PROGRESS.md` (full history, all corrections), `papers/REFERENCES.md`; PDFs in `papers/` are gitignored and local only |

## 5. Key results so far (details and caveats in PROGRESS.md)

- **Pre-freeze CV:** the primary model (gradient-boosted trees, labels_v2, no mass features) reaches AUC 0.948, against 0.950 for DR3 `significance` alone. The stated expectation is |ΔAUC| < 0.03; "machine learning ≈ significance" is the expected headline.
- **Secondary-test candidates:** 1,344 unlabelled, non-vetoed sources with m2_dark ≥ 1.4 Msun. Mass bins: 1,204 at 1.4–2, 137 at 2–3, **only 3 at ≥ 3**. **65% are giants** (`dm_ms` < −2), whose companion masses are probably inflated.
- **X-ray (eRASS:3):** 49 detections among 1,088 covered sources. All have log Lx/Lbol between −5.8 and −3.4, the coronal range. No accretion signature. The limits are shallow (median Lx < 8e30 erg/s).
- **3397077345955454080 (XMM):** a flaring active star. Lesson: unscreened pipeline spectra can produce fake hard tails.
- **Archival RVs:** 139 candidates tested, 14 decisive. Every "inconsistent" verdict was a hot star (withdrawn, pre-DR4 amendment). Every "supported" verdict was a cool giant.
- **KIC 10267850 = Gaia DR3 2127900555635640832** (F3 dwarf, P = 303 d, AstroSpectroSB1, unstudied):
  - the companion mass is **unresolved, 1.05–1.45 Msun** (massive white dwarf or neutron star);
  - Gaia is internally consistent (K = 20.3 km/s), while 3 APOGEE visits prefer K = 16.4;
  - Kepler never observed it, and its TESS photometry is too weak for pulsation timing;
  - **DR4 epoch RVs should settle it.**

## 6. What to do next, in order

### DONE 27 Nov: Task 6, giant-mass calibration (see `phase2/GIANT_MASS_PRE_DR4.md` and PROGRESS.md)
APOKASC-3 shows m1_ms is x1.7 (RGB) to x2.1 (RC) too high, and FLAME too. The IR-CMD kNN calibration (`giant_mass.py`) leaves
293 of the 879 giant candidates at m2 >= 1.4 and 0 at >= 3. Open: a figure for the paper; whether to add the m1_cal Y2 variant
to prereg Sect. 9 as 9.2 (it is currently only in the phase-2 note; ask the user).

### (original plan, kept for reference) Task 6, calibrate giant masses across many stars

- **Why:** both the main-sequence and FLAME masses overestimate the BH2 giant ~2×, but that is one star. If the bias holds broadly, most DR3 "≥ 1.4 Msun dark companions" around giants are artefacts. That is a useful, publishable methodological result for anyone using DR3 or DR4 mass functions, and it decides how to read the secondary test (prereg Sect. 9.1).
- **Plan:**
  1. Find giants with independent masses, preferably asteroseismic:
     - APOKASC (Kepler field; check which release is current and public);
     - K2 and TESS asteroseismic catalogues;
     - APOGEE-derived masses (for example astroNN, or a DR19 value-added catalogue).
     **Verify every catalogue's existence, columns and mass definition before using it; do not assume names.**
  2. Cross-match with Gaia DR3 by source_id where possible. Use ALL DR3 giants with orbits (`derived.parquet`, `dm_ms` < −2), and if there are too few, any Gaia DR3 giants: the bias is about the mass method, not the orbit.
  3. Compare `m1_ms` (main-sequence relation, recomputed with `primary_mass.py`) and `mass_flame` with the independent masses. Show the bias and scatter as functions of `dm_ms`, log g, Teff and evolutionary state (RGB vs red clump, if the catalogue provides it).
  4. Build a calibrated M1 for giants (a simple empirical correction, or the independent mass where it exists). Recompute m2 for the 879 giant candidates and report how many stay ≥ 1.4 and ≥ 3 Msun. Do NOT touch the frozen file; this is exploratory.
  5. Tests: units, BH2 as a known system, and a check that the correction leaves dwarfs unchanged.
  6. If it is finished before 2 Dec, commit it as a dated pre-DR4 note, because DR4 cannot check masses but readers will want to know it came first.
- Ask the user before making a big methods choice, for example which mass catalogue is the "truth".

### DONE 27 Nov: Task 7 (see phase2/WIND_ACCRETION_PRE_DR4.md). Also done: prereg 9.2 + its code, giant-mass figure.
### DONE 27 Nov: Task 8 (phase2/A0A1_CHECK_PRE_DR4.md): r > 1 is NOT an impostor flag; r < 1 IS a luminous-companion flag.
### START HERE NOW: the 1 Dec dry run (Sect. 6 "Also pending" item 2), then draft intro/methods (ask the user first).

### (original plan, kept) Task 7, a wind-accretion model for the eROSITA limits

Predict L_X for a dormant compact object accreting the companion's wind: Bondi-Hoyle-Lyttleton with a radiatively inefficient flow, using wind mass-loss rates for dwarfs vs giants. Cite and verify the formulas from papers, and teach the physics to the user. Compare with the eRASS:3 limits in `data/interim/triage_erass3.csv`. Expect the limits to be too shallow except, perhaps, for black-hole-mass candidates around giants with strong winds. Turn "shallow" into a number. This is in the user's X-ray area, so explain carefully.

### Then: Task 8, the AstroSpectroSB1 a0-vs-a1 consistency check

Physics requires a0 sin i ≤ a1 sin i (the photocentre wobble cannot exceed the star's own orbit), with a1 sin i = √(C²+H²) [au] × ϖ [mas]. About 21% of all ASB1 orbits have a ratio > 1.1. Build proper uncertainties (propagate errors, ideally with `corr_vec` from the archive), test whether violations predict refuted labels, and use it as a post-DR4 vetting feature. It is a DR3-only impostor flag that appears unused in the literature; do a quick literature check.

### Also pending

1. **(User) Make the repo public before 2 Dec.** Remind him. Checked: no PDFs or secrets tracked; the commit email is visible in history.
2. **DR4-day dry run on 1 Dec:** fresh clone, install from the lock file, re-verify the frozen SHA-256, run `python -m gaiadc.dr4_runner rehearse`, smoke-test `phase2_xray_test`, and write a one-page checklist.
3. **On 2 Dec:**
   - `python -m gaiadc.dr4_runner fetch --tap <DR4 TAP url>`, then `score`. Check the final DR4 column names against `score_dr4.DR4_COLUMNS` (built from the June 2026 draft data model in `data/external/dr4_datamodel/`). Any change is logged in prereg Sect. 9.
   - Then run `python -m gaiadc.phase2_xray_test`; score the RV predictions per object (report the original and amended files); run the giant/dwarf split (Sect. 9.1); and check KIC 10267850 with DR4 epoch RVs.
4. **Draft the paper's introduction and methods BEFORE seeing DR4 results.** The user liked this idea, so ask first. Audience: an ApJ/AJ/MNRAS-style paper.
5. **Right after DR4:** vet the NEW DR4 high-mass-function orbits fast (frozen models + eROSITA + archival RVs + giant-mass correction) and publish a documented vetted list. That is where speed matters.
6. **Optional:** check whether 2069577481034003456 and 2259381809648968320 (RV-"inconsistent", 6,100–6,700 K) have reliable RVs; update the README for public visitors.

## 7. Things NOT to redo or claim

- Don't re-litigate the freeze or the choice of `tail`; they are done and disclosed.
- **Retracted:** "X-ray detection predicts fast rotation", from TESS, failed confound checks. Do not reintroduce it as a finding.
- The IR excess test failed validation; it is not used.
- UV/SED triage is not novel (Ganguly+2023; An & Gu 2026). **Reuse An & Gu's SED results** rather than rebuilding them.
- Novelty so far: X-ray constraints on the sample appeared open (only Sbarufatti+2024 with 6 objects). An archival-RV test of the astrometric candidates appeared open (the method precedent is Bashi+2022 for SB1 orbits). Both are based on modest searches; recheck before claiming anything in a paper.
