# Handoff: gaia-dark-companions (written 6 Dec 2026, after the Gaia DR4 release)

Read this first, then the newest entries at the top of `PROGRESS.md`, then `PREREGISTRATION.md` (especially Sect. 9). Where this file and the code disagree, the code and `PROGRESS.md` win. Check them.

---

## 0. Start here: three tasks, in this order

### Task A: second-pass vetting of NEW DR4 dark-companion candidates (time-sensitive)

**Why now:** DPAC published only a black-hole list (`gaiadr4.bh_two_body_orbit`, 126 entries, M2 ≳ 3 Msun). The neutron-star and mass-gap range (1.4–5 Msun) is mostly unclaimed, but other groups are mining DR4 now. If this is not done within days to a couple of weeks, drop it.

**What exists:** `src/gaiadc/vet_dr4.py` (run: `PYTHONPATH=src python -m gaiadc.vet_dr4 --tap esa --xray`). Outputs are in `data/dr4/vetting/` (gitignored):
- `dr4_highfm_orbits.parquet`: 181,791 DR4 Orbital + AstroSpectroSB1 orbits with f_M ≥ 0.2, from the main and `_supp` tables, matched to DR3;
- `dr4_stage1.parquet`: frozen-method masses for all of them;
- `dr4_vetted.csv`: stage 2, 51,916 rows with the asteroseismic giant M1, the Simon cut, the AstroSpectroSB1 luminous flag and eRASS:3;
- `dr4_vetted_noxray.csv`.

Every step is cached, so a rerun is fast.

**First-pass result:**
- 25,368 pass; 20,933 have m2_cal ≥ 1.4, of which 320 are at 3–5 Msun and 31 at ≥ 5 Msun.
- **Validation against DPAC:** 20 of 25 solid BHs pass. Of our 31 passes at ≥ 5 Msun, **28 are in DPAC's BH table**.
- **New, not in DPAC's table (≥ 5 Msun, all giants with the calibrated M1):** 5256805503783961472 (P 856 d, M2 6.2), 3124540677225331072 (590 d, 5.2), 3130230478098419584 (1694 d, 5.0). These are leads only.
- The 20,933 are far too many to be compact objects. Most are giants with imperfect M1 or hidden triples.

**What to add (the second pass):**
1. **DR4 reliability diagnostics.** Most of the 9 DPAC-refuted candidates that pass our kit were refuted for "bad bootstrap".
   - `bootstrap_probability`: it exists in `nss_two_body_orbit` for some solution types and is null for all `_supp` rows. Verify which types have it.
   - The `gaiadr4.spurious_signal` table (`astro_scanangle_ampl35_over_error`, `astro_circ_freq`, `astro_circ_freq_fap`, `astro_circ_scanangle_freq_offset`). The DR4 docs suggest |offset| < 1.5e-3 d⁻¹ for "unaffected" periodograms, but give no threshold for `ampl35_over_error`. Calibrate cuts on the DPAC solid vs refuted sets, and report that the cuts were chosen that way.
   - `flags` bits.
2. **Period relative to the DR4 span (~2000 d).** The central lesson from DR3 (below): orbits with P/T ≳ 0.65 had biased periods and mass functions. Flag or drop P/T4 > 0.65, or report it as a reliability tier.
3. **Hidden-triple / luminous-companion test.**
   - `gaiadr4.all_source_rvs.fraction_double_lined` > 0 suggests SB2;
   - `vbroad`;
   - for AstroSpectroSB1, a0/a1 (already in the kit as `r_a0a1`, `z_a0a1`; it uses uncorrelated errors, so add `correlations` if time allows);
   - a test that M2 > M1 while showing no second set of lines.
4. **M1 for luminous giants.** BH3, BH15 and BH17 fail because they lie outside the APOKASC-3 coverage (`giant_outside_coverage`). Consider DR4 FLAME masses. Creevey et al. 2026 (arXiv:2607.00264) report DR4 FLAME giant masses within ~7% of asteroseismology, unlike DR3 FLAME, which we found to be ~2× too high. **Test DR4 FLAME on APOKASC-3 before using it.**
5. **Output.** A short, tiered, documented candidate table (ID, P, M1, M2 range, flags, reason codes), validated against the DPAC solid, uncertain and refuted sets. Present it as candidates for follow-up, not discoveries.

**Ask the user before** publishing or posting a candidate list anywhere.

### Task B: are DR4's long-period orbits and black-hole masses more uncertain than quoted?

**Motivation, measured:**
- In the DR3→DR4 comparison of our 160,542 matched orbits, the ratio f_M(DR4)/f_M(DR3) has scatter ≈ ±15% for P/T3 < 0.6. At P/T3 ≈ 0.8–1.0 the 84th percentile reaches +30–40%, with a median shift of +5–7%.
- DR4 periods are a median 24% longer than DR3 for P3 > 0.65 T3.
- Arenou et al. 2026 (DR4 astrometric binaries, Sect. 4.2) say the DR3 and DR4 distributions of P/T have the same shape. So DR4 orbits near DR4's span (T4 ≈ 2008 d) may carry similar hidden bias.

**At stake:** 13 of DPAC's 26 BHs have P/T4 > 0.6. Gaia BH15 is the record "37.4 Msun" (±5%, P/T4 = 1.3); BH12 and BH18 are quoted at ±4%. DR4 gives BH3 31.1 Msun, against 32.7 ± 0.8 from the RV-anchored analysis of Panuzzo et al. 2024.

**Steps:**
1. Compute the **excess** scatter: normalised DR3–DR4 differences against P/T3, beyond what both releases' quoted errors predict. Separate the error inflation (≈ 1.48× in P and 1.19× in a0 overall; see below) from the bias at long periods.
2. **Anchors:** BH2 (RV orbit, El-Badry+2023b), BH3 (Panuzzo+2024), the Kepler pulsation-timing set (`phase2/kepler_pm_vs_dr3_pre_dr4.csv`), and SBX spectroscopic orbits (`labels/labels_v2.csv` plus `data/external/sbx`) as external truth for both releases.
3. **Injection-recovery** with `gaiamock` (El-Badry+2024, arXiv:2404.14127, in `papers/`; check it is installable). This tests whether DR4's ~66-month fits bias long periods the way DR3's 34-month fits did.
4. Produce corrected mass ranges for the DPAC BHs at large P/T4.

Frame this as an independent reliability check. Do not claim DPAC is wrong without strong evidence.

### Task C: loose ends

- **GALEX UV for KIC 10267850 = Gaia DR3/DR4 2127900555635640832** (RA 289.254087, Dec 47.3141).
  - My VizieR IDs `II/312/ais` and `II/335/gr6_7` returned no title, so they are wrong. Look up the correct GALEX GR6/7 catalogue ID (e.g. via the VizieR search) or use MAST/CasJobs.
  - A UV excess would favour a hot, young massive WD over an NS. An old, cool WD gives no excess, so a non-detection does not decide it.
- **ADS novelty search.** Several novelty claims rest on web searches only. The user may need to create an ADS API token; ask them to put it in `.env` as `ADS_TOKEN`. Check:
  - (i) any prospective test of DR3-only vetting against DR4 (Arenou+2026 published the bare "6.5% of DR3 orbits not confirmed", presence only);
  - (ii) whether a ~1.5× underestimation of DR3 NSS orbit errors is published (Arenou+2026 say the uncertainties "look correctly estimated", which contradicts us);
  - (iii) population-level use of the a0/a1 luminous flag (the method itself is in Arenou+2023 / DR3 `binary_masses`);
  - (iv) DR3 vs Kepler pulsation-timing orbits at sample level;
  - (v) the size of the giant-mass bias in dark-companion work;
  - (vi) sample-level eROSITA wind-accretion tests;
  - (vii) KIC 3975085 and KIC 10267850 by name.

---

## 1. The project and its status

**User:** Daniel Amoils, a Princeton physics/ECE undergraduate with an X-ray background. He wants to learn the astrophysics and statistics and to publish novel research. See the memory notes.

**Core asset:** a preregistered test of how well DR3-only vetting predicts which DR3 astrometric orbits DR4 confirms.
- Frozen 26 Nov 2026: `predictions/dr3_frozen.csv`, SHA-256 `ec3c5d32…3ac26d`. **NEVER modify it.**
- Repo made public on 1 Dec, before DR4.
- **DR4 released 2 Dec 2026.** The scoring is DONE and committed: `results/dr4_scoring.json` (SHA-256 `e693728d…bd83aa`) and `results/dr4_outcomes.csv`, commit `f1148e5`.

**Preregistered result** (3σ outcome, 167,757 sources): 15.4% of DR3 orbits not confirmed.

| Score | AUC [95% CI] |
|---|---|
| primary classifier | 0.560 [0.557, 0.564] |
| tail-trained model | 0.595 |
| Simon cut | 0.568 [0.565, 0.571] |
| significance | 0.517 [0.513, 0.521] |

- Primary − significance = +0.043; primary − Simon = −0.008.
- Y2 (dark companion survives): 797 / 425, AUC 0.60.
- With the asteroseismic giant M1 (9.2), surviving giants fall from 399 to 245.
- Hypotheses: H3 supported; H9 significant in the opposite direction; the rest not significant.

**Lessons, exploratory, all in PROGRESS** (the main scientific content of the paper):
- **Audit:** the code is correct. DR3 errors are underestimated ~1.5× (robust σ of the normalised DR3–DR4 differences: 1.48 in P, 1.19 in a0; 1.6× for AstroSpectroSB1). The failure rate is flat with significance.
- **Breakdown of the 18,646 failures that have a DR4 orbit:**

  | Cause | Share |
  |---|---|
  | long period (P3 > 0.65 T3; DR4 P a median 24% longer) | 52% |
  | would pass with errors × 1.48 | 27% |
  | tiny change still > 3σ | 10% |
  | large change at short or intermediate P | 9% |
  | aliases | 2% |

- **7,215 DR3 orbits have no DR4 astrometric orbit:** ~800 reappear in acceleration or multiple-orbit tables, and 1,840 have SB1/EB/VIMO solutions. They are concentrated at P < 300 d.
- **Loosened outcomes:** with |ΔP/P| < 10% and |Δa0/a0| < 20%, the primary AUC is **0.77** and significance 0.75. So the vetting predicts "roughly right" but not "right within the quoted errors". Presence-only gives 0.54.
- **DPAC BHs vs DR3:** only BH1 and BH2 had DR3 orbits; 23 of 26 had DR3 RUWE > 1.4 but no NSS solution, including short-period ones (BH17 22 d, BH22 104 d).
- **KIC 3975085:** the companion is luminous (DR4 a0 sin i / Kepler a1 sin i = 0.70 ± 0.01). The pre-DR4 prediction of a luminous companion was confirmed; the period prediction failed (DR4 844 d).
- **KIC 10267850:** the DR4 SB1 and astrometric orbits are consistent with a dark companion of **1.34–1.38 Msun** (WD or NS). DR4 RVS shows `fraction_double_lined` = 0 in 44 transits, with vbroad 18.5 km/s. It needs a high-resolution spectrum and a better M1 (DR4 RVS gives Teff 6360 K, log g 3.7; DR3 gave 7019 K, 4.18).
- **Novelty corrections:**
  - Arenou+2026 published the bare DR3→DR4 statistic;
  - Müller-Horn+2026 also used APOKASC-3 for giant masses;
  - the a0/a1 method is in Arenou+2023;
  - pulsation timing × DR4 was announced by Murphy's group (Dholakia+2024).

  What remains ours: the preregistered vetting test, the failure breakdown, the error-calibration finding, and the giant-mass and luminous lessons.

**Paper:** `paper/draft_intro_methods.md` (committed before scoring). It is a working draft: the user plans to rewrite it in his own words. Results sections are placeholders.

## 2. How the user wants you to work

- "Laptop only; keep data and compute small." Ask before large downloads.
- "Don't invent column names, source IDs, paper results or citations." Verify; mark anything unverified. (In this session I once used an unverified TIC ID and logged it as a mistake.)
- Write tests for the physics; validate on known systems (BH1, BH2, BH3, the DPAC BH table).
- Explain the astrophysics and statistics as you go; he wants to learn.
- Ask before big design decisions; decide small ones and note them in PROGRESS.
- Be honest about mistakes and correct them the same day.
- Disclose anything chosen after seeing data ("post hoc" / "exploratory").
- Give realistic time estimates (see the memory note); report progress as results arrive, without spamming.
- Commits end with the attribution line; push after committing; work on `main`.
- Never publish or post externally (candidate lists, Zenodo, emails) without explicit permission.
- `PREREGISTRATION.md` changes go only into Sect. 9, dated, and only with the user's approval. The permission system blocks edits to it unless he allows them.

## 3. Environment and gotchas (each one cost time)

- **Platform:** Windows 11, Git Bash or PowerShell, Python 3.14.5, pandas 3.0.5. Run code with `PYTHONPATH=src python -m gaiadc.<module>`; tests with `PYTHONPATH=src python -m pytest -q` (~111 pass).
- **ESA Gaia archive** (works best): authenticated through `gaiadc.esa_archive` (astroquery). Credentials are in the gitignored `.env` (`GAIA_USER`, `GAIA_PASS`); **never print them**.
  - Pass `--tap esa` to `dr4_runner fetch` and `vet_dr4`.
  - The module re-logs in on a 401.
  - For tables with non-ASCII text (e.g. `bh_two_body_orbit`), use `output_format='csv'`: the VOTable reader fails on them.
- **ARI mirror** (`gaia.ari.uni-heidelberg.de/tap`): very flaky after DR4 (502/503/timeouts). A query with two LEFT JOINs hung for > 20 min; use separate joins.
- **IRSA TAP** (2MASS/AllWISE photometry): use the comma-join form with `CONTAINS(POINT(...), CIRCLE(...))`. It drops connections, so `fetch_ir_photometry` now retries and caches per chunk.
- **pandas 3:** `select_dtypes(include=["str"])` raises. **Left merges with missing matches turn 19-digit IDs into float64 and corrupt them**: use `Int64`. This bug silently lost 17 of 26 BHs once.
- **Caches** that ignore their inputs: key them on the ID list (as `vet_dr4` does).
- **The laptop sleeps** and pauses long runs; ask the user to keep it awake.
- **Background shell jobs:** stopping the wrapper can leave the Python process alive; check with PowerShell `Get-CimInstance Win32_Process`.
- **Monitors:** filter for milestones only.
- **DR4 schema facts:**
  - Orbits use Campbell elements; **Thiele–Innes is empty for Orbital/AstroSpectroSB1**.
  - `gof`, `significance`, `semi_major_axis(_error)`, `semi_amplitude_primary`.
  - `nss_two_body_orbit_supp` supersedes main-table rows for the same source (DR4 docs 11.1.3.4).
  - DR3→DR4 matching: `gaiadr4.dr3_neighbourhood` (99.2% keep the same ID; still match properly).
  - DR4 spans T4 ≈ 2008 d; DR3 T3 ≈ 1038 d.
- **DR3 conventions** (still true): `t_periastron` is relative to J2016.0; AstroSpectroSB1 C, H are in **AU**; `corr_vec` is the column-major upper triangle over the fitted parameters (verified).
- **Data:** in `data/` (gitignored). DR4 pulls are in `data/dr4/`: `neighbourhood.parquet`, `orbits.parquet`, `audit_joined.parquet` (per-source DR3–DR4 z-values), `failure_categories.parquet`, `bh_two_body_orbit.parquet`, `bh_vs_dr3.parquet`, `vetting/`.
- **Papers:** in `papers/` (gitignored); notes in `papers/REFERENCES.md`. The DPAC DR4 "Astrometric binaries" PDF is `papers/DR4-DPACP-216-astrometric-binaries.pdf`; the DR4 BH paper is A&A aa62927-26 (the user has it).
- **Private ideas:** `notes/IDEAS.md` (gitignored on purpose: not published). It ranks all follow-ups.

## 4. Do not redo or claim

- Do not touch the frozen file, re-litigate the freeze, or re-score DR4 (done and committed).
- Do not claim the bare "fraction of DR3 orbits confirmed" as new (Arenou+2026).
- Retracted or failed earlier: "X-ray detection predicts fast rotation"; the IR-excess test. The pre-DR4 period prediction for KIC 3975085 failed.
- The first vetting-run numbers (9,284 / 138) are void (ID bug); only the 3 Dec final run counts.

## 5. Also pending (user actions)

- Approach a Princeton faculty collaborator; KIC 10267850's spectrum is the concrete ask. Offer to draft a one-page summary and an email.
- The user rewrites the introduction and methods; then the results, figures and tables are built from `results/`.
- Optional: freeze DR5 predictions (DR5 ~2030) using the DR3→DR4 calibration.
