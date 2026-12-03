# Preregistration: predicting which Gaia DR3 astrometric orbits Gaia DR4 will confirm

**Author:** Daniel Amoils (Princeton University)
**Status:** FROZEN on 26 November 2026, before the Gaia DR4 release (2 December 2026). Any later change to this plan is listed in Sect. 9.
**Frozen predictions:** `predictions/dr3_frozen.csv`, SHA-256 `ec3c5d32ebe9400db8c958900d41bc65b13e8beaa0bba9bdf2312221d13ac26d`, added in the freeze commit (the first commit containing that file; `git log --diff-filter=A -- predictions/dr3_frozen.csv`).

---

## 1. Question

Gaia DR3 published 168,065 astrometric two-body orbits (`gaiadr3.nss_two_body_orbit`, `nss_solution_type` in {`Orbital`, `AstroSpectroSB1`}). Spectroscopic follow-up of the high-mass-function tail has shown that many of them are wrong:
- El-Badry et al. (2026, arXiv:2608.06453) validated 41 of the 67 astrometric compact-object candidates they could test, about 60%. They note that their sample's spurious fraction "is very likely higher than in the full DR3 astrometric orbit catalog".
- Simon et al. (2026, arXiv:2603.20371) found that, apart from Gaia BH1, BH2 and NS1, the Gaia orbits of all 20 other M2 ≳ 2 Msun candidates in their sample are incorrect.

**Question:** how well do DR3-only vetting methods predict which DR3 orbits Gaia DR4 (66 months of data, versus 34) reproduces? We freeze per-source scores from several methods before DR4 exists, then score all of them in the same way.

Halbwachs et al. (2023) anticipate this test: "The periods of the false orbits should be different in the following data releases, as the precession spin has been reversed during the last 6 months of observations that will be part of the DR4".

## 2. Data used for the predictions (all public before DR4)

- **Gaia DR3** `nss_two_body_orbit` joined to `gaia_source`, retrieved 25 Nov 2026 from the ARI Heidelberg TAP mirror (the ESA archive was offline for DR4 preparation). Row counts were checked against the totals per solution type.
- **Gaia DR2** `gaia_source` proper motions, matched by identical `source_id` and verified by position and G. The official `dr2_neighbourhood` table is used for the rest.
- **Labels v1** (`labels/labels_v1.csv`, compact-object tail): 41 confirmed and 30 refuted DR3 orbits, plus 12 sources without a decisive outcome (Sect. 8).
  - Main source: El-Badry et al. 2026, machine-readable Tables 3, 4 and 7.
  - Additional labels entered by hand, each with its quote in `src/gaiadc/labels.py`: El-Badry et al. 2023a, 2024; Simon et al. 2026.
- **Labels v2** (`labels/labels_v2.csv`): v1 plus **SBX** (Merle et al. 2026, arXiv:2602.17870; VizieR B/sbx), a catalogue of independent ground-based spectroscopic orbits.
  - An orbit is labelled reliable if its period agrees within 10% and its eccentricity within 0.10 (the Merle et al. criterion).
  - Two kinds of SBX match are excluded: SBX orbits published in 2022 or later (they could have used Gaia as input), and period ratios > 3 (a different orbit in a multiple system).
  - This gives 207 SBX labels and 278 orbit labels in total (233 reliable, 45 wrong).
  - The labels were committed before any cross-validation on them.
- **Main-sequence relation:** Pecaut & Mamajek dwarf table, v2022.04.16.

## 3. Frozen scores (columns of `dr3_frozen.csv`)

| Column | Role | Definition |
|---|---|---|
| `score_primary` | **PRIMARY** | Gradient-boosted trees (scikit-learn `HistGradientBoostingClassifier`, depth 2, 150 iterations, learning rate 0.05, min leaf 5, L2 1.0, seed 0) on 22 quality, photometric and RV-consistency features (`gaiadc.model.RELIABILITY_FEATURES` minus the five v2 features). No companion-mass information: f_M, M2, AMRF, M1 and a0 are excluded (Sect. 6). Trained on labels_v2 (276 non-vetoed labels), following the rule in Sect. 3a. For labelled sources the value is out-of-fold. |
| `score_gbt_tail` | secondary | The same model trained on labels_v1 only (the tail; the primary model before Sect. 3a applied) |
| `score_gbt_v2feat` | secondary | The same model plus the five failure-mode features `gof_resid`, `log_aen_over_a0`, `log_crowd_p`, `dist_1yr_dex` and `plx_consistency`, trained on labels_v2 |
| `score_logistic_posthoc` | exploratory (post hoc) | Standardised logistic regression (scikit-learn, C = 1, mean imputation) on log10 `significance`, `gof_resid` and `log_aen_over_a0`, trained on labels_v2 and out-of-fold for labelled sources. It was chosen after the labels_v2 CV results were seen (CV AUC 0.963 ± 0.024, vs 0.950 for significance), so it is excluded from the primary comparisons. |
| `score_significance` | benchmark | DR3 `significance` (a0 / σ_a0), used as a continuous ranking with no threshold. Every orbit in the sample has significance ≥ 5 (a DR3 publication cut). |
| `score_simon_cut` | benchmark | 1 if significance ≥ 10 and goodness_of_fit ≤ 4 (Simon et al. 2026), else 0 |
| `veto_implausible` | rule | f_M > 50 Msun (2 sources). A dark companion has M2 ≥ f_M, and the most massive known Galactic stellar black hole is Gaia BH3 (32.70 ± 0.82 Msun; Panuzzo et al. 2024). All model scores of vetoed sources are set to 0. |
| `hyp_*` | hypotheses | Failure-mode features (Sect. 5) |
| `expl_*` | exploratory | Sect. 5 |
| `phot_g_mean_mag`, `a_g_used` | inputs | DR3 G and the extinction used, needed for the DR4 companion mass (Sect. 4) |
| `candidate_score`, `candidate_rank`, `candidate_rank_in_bin` | secondary test | `score_gbt_tail` (recorded in column `candidate_source`) for non-vetoed sources with DR3 m2_dark ≥ 1.4 Msun, ranked overall and within the mass bins 1.4–2, 2–3 and ≥ 3 Msun. This choice was made post hoc (Sect. 3b). |
| `subset` | named sets | `labelled` (281 sources with an orbit or dark-companion label in labels_v2; one further labelled source is also in the unresolved list and is assigned `unresolved`) and `unresolved` (24, Sect. 8) |
| `in_primary_analysis` | | False for all 307 sources listed in either label file: the models were trained on them, and the unresolved ones are reported individually instead (Sect. 8) |

**Pre-freeze validation** (AUCs; 5-fold × 50 repeats unless stated):

| Score | labels_v1 CV (n = 69) | labels_v2 CV (n = 276) | Tail subset, OOF (n = 69) | SBX subset (n = 207) |
|---|---|---|---|---|
| primary (labels_v2) | — | 0.948 ± 0.030 | 0.867 | 0.965 |
| tail model (labels_v1) | 0.90 ± 0.08 | — | 0.905 | 0.806 (out-of-sample) |
| significance | 0.88 ± 0.09 | 0.950 ± 0.032 | 0.882 | 0.971 |
| Simon cut | 0.88 ± 0.08 | 0.699 ± 0.071 | 0.880 | 0.586 |

- On independent labels, the tail model generalises worse than significance alone: 0.81 [0.69, 0.91] vs 0.97 [0.94, 0.99].
- The Simon cut fails for bright stars (median G of SBX = 8.3), whose goodness of fit is inflated for reasons unrelated to the orbit.
- **Expectation for DR4:** the primary score and significance will be within ±0.03 AUC of each other.

### 3a. Rule for choosing the primary model (fixed 26 Nov 2026, before any new labels were examined)

We are adding labels from independent spectroscopic orbit catalogues (SBX/SB9, and APOGEE binary catalogues if available). A Gaia orbit is labelled reliable if its period agrees with the spectroscopic period and wrong if it does not. The match and agreement criteria will be documented in `labels_v2`.

**Rule:** if `labels_v2` contains ≥ 200 labelled DR3 orbits, the PRIMARY model is the same GBT architecture and feature set (no mass features), retrained on `labels_v2` with no further tuning. Otherwise the primary model stays as v1. In either case the other model is frozen as a secondary score. The choice depends only on the label count, which is fixed before any cross-validation results are seen.

*Outcome:* labels_v2 used SBX only and contains 278 orbit labels, so the rule selected the labels_v2 model.

### 3b. Choice of the candidate-ranking score (26 Nov 2026, made after dry runs)

Sect. 3a fixes the primary reliability model. It does not say which score ranks the dark-companion candidates for the secondary test. We made that choice after inspecting in-memory dry runs of the freeze, so it is post hoc. We chose `score_gbt_tail` for three reasons:
- **Domain.** The secondary test covers the 1,344 unlabelled, non-vetoed sources with m2_dark ≥ 1.4 Msun. Of these, 1,204 are at 1.4–2 Msun, 137 at 2–3 Msun and only 3 at ≥ 3 Msun. The test is therefore mainly about neutron-star and massive-white-dwarf companions, which is the regime the tail model was trained on. Gaia BH1 and BH2 are labelled, so their ranks are not evidence.
- **Distinct information.** On these candidates, `score_primary` ranks sources almost like `significance` does (Spearman ρ = 0.93; 21 of the top 50 shared). `score_gbt_tail` does not (ρ = 0.61 with significance; it shares 14 of its top 50 with primary). Ranking by primary would largely repeat the significance benchmark.
- **Weak evidence either way.** The out-of-fold AUC on the tail is 0.905 for the tail model and 0.867 for primary, with n = 69. On the independent SBX labels, which are mostly bright stars from the bulk of the catalogue, the tail model is worse (0.81 vs 0.97).

Every score is frozen, so the secondary-test metrics will also be reported for `score_primary`, `score_significance` and `score_logistic_posthoc`, labelled exploratory.

## 4. DR4 outcome definitions (fixed now)

**Matching DR3 to DR4.** We use the DR4 table `gaiadr4.dr3_neighbourhood` from the draft DR4 data model (June 2026). The draft warns that users "must not simply extract the record from DR4 having the same source identifier". For each DR3 source, the counterpart is the closest DR4 source with |magnitude_difference| < 0.5 mag, the tolerance we used for the DR2 match. No DR4 source is assigned to two DR3 sources; the closest pair wins.

**Primary outcome Y (DR3 orbit confirmed),** defined for each source with a DR4 counterpart:
- **Y = 1** if DR4 has an astrometric orbit with
  |P4 − P3| / √(σP3² + σP4²) < 3 **and** |a0,4 − a0,3| / √(σa3² + σa4²) < 3.
  - Why these two quantities: together with the parallax they fix the mass function, which is what makes an orbit a compact-object candidate.
  - DR3 side: a0 is computed from the Thiele-Innes constants, with σa0 = a0 / significance, the DR3 definition of significance.
  - DR4 side: a0 and σa0 are the published `semi_major_axis` and `semi_major_axis_error`. The DR4 draft defines significance for AstroSpectroSB1 "before the uncertainties are corrected", so a0/significance is not used for DR4.
  - A DR4 astrometric orbit is any `nss_two_body_orbit` solution with Thiele-Innes constants. If a source has several, the one with the highest significance is used.
- **Y = 0** if the DR4 orbit fails either condition, or if the matched source has no DR4 astrometric orbit.
- **Excluded** if there is no DR4 counterpart.

**Secondary outcome Y2 (dark companion survives),** defined for the 1,344 `in_primary_analysis`, non-vetoed sources with DR3 m2_dark ≥ 1.4 Msun. The threshold is the Chandrasekhar mass: a dark companion heavier than 1.4 Msun cannot be a white dwarf.
- **Y2 = 1** if Y = 1 and the DR4 orbit implies m2_dark ≥ 1.4 Msun.
- **Y2 = 0** if Y = 0, or if Y = 1 but the DR4-implied m2_dark is < 1.4 Msun.
- **Excluded** if Y is excluded, or if Y = 1 but the DR4 mass is undefined (parallax ≤ 0, or M_G outside the main-sequence table).

The DR4 mass uses the same primary-mass method as the frozen DR3 masses:
- M1 is the Mamajek main-sequence mass at M_G = G + 5 log10(ϖ_DR4) − 10 − A_G. G and A_G are the frozen DR3 values, and ϖ_DR4 is the DR4 orbital parallax.
- f_M = (a0,4/ϖ_DR4)³ / P4², and M2 solves M2³/(M1+M2)² = f_M.

**Sensitivity analyses:** consistency at 2σ and at 5σ; and sources with no DR4 orbit excluded instead of counted as Y = 0.

**DR4 schema:** column names follow the draft DR4 data model: `solution_type`, `gof`, `semi_major_axis(_error)`, `a/b/f/g_thiele_innes`, `period(_error)`, `significance`, `parallax`. If the final release differs, only `score_dr4.DR4_COLUMNS` and the table names in `dr4_runner.py` change, and the change will be reported.

**Rehearsal** (DR3 posing as DR4):
- With identical orbits, Y = 1 for every source and Y2 = 1 for all 1,344 candidates. The DR4 companion masses reproduce the DR3 values of BH1, BH2 and 2,000 random sources to 10⁻⁶.
- Corrupting 30% of the periods and deleting 10% of the orbits gave 35.4% not confirmed (≈ 37% expected).

## 5. Analysis plan and hypotheses

All analyses use `in_primary_analysis == True` unless stated otherwise. The code (`src/gaiadc/score_dr4.py` and `src/gaiadc/dr4_runner.py`) is committed before DR4 and tested on synthetic data.

**Primary metric:** ROC AUC of `score_primary` for Y, with a 95% bootstrap CI (2,000 resamples).

**Primary comparisons:** paired-bootstrap AUC differences of `score_primary` minus `score_significance`, and minus `score_simon_cut`. The expectation from CV is |ΔAUC| < 0.03 against significance. We will report the result whatever its sign.

**Also reported, for every frozen score:**
- AUC per DR3 mass bin;
- the confirmed fraction among the top 50, 100, 500 and 1,000;
- AUC on the labelled subset (out-of-fold scores), reported separately.

**Secondary test:** AUC of `candidate_score` for Y2 (95% bootstrap CI), and the Y2 = 1 fraction among the top 50 of the 1,344 candidates by `candidate_score`.

**Failure-mode hypotheses.** Each has a direction stated in advance, apart from H8, which is tested two-sided. The tests are two-sided permutation tests of AUC ≠ 0.5, with Holm–Bonferroni correction across the seven listed. The numbering skips H6: the DR2–DR3 proper-motion check was demoted to exploratory because DR2's 22 months are part of DR3's own data. It is therefore mostly a self-consistency check of the DR3 fit, not independent validation.

| ID | Feature | Mechanism | Predicted direction |
|---|---|---|---|
| H2 | `hyp_log_aen_over_a0` | A real orbit leaves matching excess noise in the single-star fit (cf. Holl et al. 2023a; Simon et al. 2026) | higher → more often confirmed |
| H3 | `hyp_gof_resid` | Fit quality relative to stars of the same G (raw goodness of fit is inflated for G < 13) | higher → less often confirmed |
| H4 | `hyp_log_crowd_p` | Clustering in sky position and period caused by scanning-law aliasing (Halbwachs et al. 2023; Holl et al. 2023b) | higher → less often confirmed |
| H5 | `hyp_log_rv_ratio` | log of (Gaia RV spread / predicted 2K), bright stars only. A spurious, inflated a0 predicts a K that the RVs do not show, giving ratio ≪ 1 | higher → more often confirmed (tested as monotone) |
| H7 | `hyp_ipd_align` | An orbit caused by a blend lines up with the image elongation (Lindegren et al. 2021; Holl et al. 2023b); `hyp_ipd_align` = cos 2(PA_orbit − `ipd_gof_harmonic_phase`) | higher → less often confirmed. The direction comes from the mechanism and the population, not the labels: mean +0.014 ± 0.003 at amplitude 0.02–0.05. Only a small effect is expected, because DR3 orbit inputs were already restricted to `ipd_gof_harmonic_amplitude` < 0.1 (Arenou et al. 2023). |
| H8 | `hyp_plx_consistency` | Orbital vs single-star parallax | no predicted direction (two-sided) |
| H9 | `hyp_dist_1yr_dex` | Distance in log P from 1 yr or 0.5 yr, the periods at which the orbit and the parallax motion are hard to separate | lower → less often confirmed |

**Exploratory columns** (frozen, but outside the hypothesis set and not corrected for multiplicity):
- `expl_dr2_dchi2`: the DR2–DR3 proper-motion check. Uncalibrated, with a provisional 0.1 mas/yr floor.
- `expl_is_variable`: `phot_variable_flag` = VARIABLE (motion induced by variability).
- `expl_is_ecl`: Gaia variability class ECL. An eclipse implies a luminous companion or an inner binary, so these sources are expected to fail Y2 more often.

## 6. Design decisions and why

- **No mass in the reliability model.** The labels tie mass to the outcome through how they were selected. In labels_v1 (the extreme-M2 tail), larger M2 means more often spurious. In labels_v2, the SBX labels are mostly low-M2, luminous binaries and mostly reliable. A mass feature would learn which programme a label came from, not orbit quality. On labels_v1, adding mass features did not change the CV AUC (0.895 vs 0.901). It did lower the out-of-fold P(reliable) of Gaia BH1 from 0.69 to 0.35, and of BH2 from 0.84 to 0.59. Mass enters only through the explicit veto and the mass bins.
- **One primary model.** The architecture and features were fixed before the failure-mode features were explored, and the training set was chosen by the count rule in Sect. 3a. This avoids picking among variants after seeing DR4.

## 7. Known limitations

- DR4 includes DR3's 34 months, so DR4 is not fully independent of DR3. A persistent systematic, such as a stable blend, could "confirm" a spurious orbit.
- "Not confirmed" mixes genuinely spurious solutions with real binaries whose DR3 parameters were wrong. Simon et al. find that about 75% of their refuted candidates are real binaries.
- There are few labels: 69 non-vetoed in labels_v1, all from the extreme tail, and 276 in labels_v2, whose SBX part is mostly bright (median G = 8.3). For most of the catalogue (G ~ 12–17, low M2) the scores are extrapolations. Measuring how well they extrapolate is part of the purpose of this test.
- The secondary test has almost no power above 3 Msun (3 unlabelled candidates). Black-hole-mass conclusions will be limited to individual named sources.
- Primary masses come from the main-sequence relation and are not extrapolated outside M_G = 0.5–16.4.
  - 5,391 sources, mostly giants, therefore have no `m2_dark`. They cannot enter the candidate list or the secondary test, although their reliability scores are frozen.
  - For giants inside the table range, M1 and therefore M2 are overestimated. The `dm_ms` feature flags these.

**Software:** Python 3.14.5, scikit-learn 1.9.0, numpy 2.4.6, pandas 3.0.5 (full list in `requirements-lock.txt`). With these versions and the cached inputs the scores are deterministic: two independent builds gave identical files.

## 8. Named subset: unresolved candidates (24)

These have no decisive published follow-up:
- the 12 El-Badry et al. 2026 Table 7 sources left out of our labels (no or incomplete follow-up, conflicting notes, a possible eclipsing binary, an sdB primary, or an SB2);
- 12 El-Badry et al. 2024 neutron-star candidates not in Table 7 ("fainter than G = 15", or follow-up incomplete).

They are the rows with `subset == "unresolved"` in `dr3_frozen.csv`, and their results will be reported individually.

## 9. Deviations

Any deviation from this plan, such as a DR4 schema change or a matching problem, will be reported explicitly alongside the preregistered analysis. Analyses not listed here will be labelled exploratory.

### 9.1 Added 27 Nov 2026, after the freeze and BEFORE the DR4 release: giant stratification (exploratory)

**Why.** While checking the candidates against archival RVs (phase 2), we found that 879 of the 1,344 secondary-test candidates (65%) have `dm_ms` < −2: they lie more than 2 mag above the main sequence and are giants or subgiants. For these, the frozen main-sequence M1 (median 2.15 Msun) is inflated. With M1 = 1.0 Msun, only 109 of the 879 would keep m2_dark ≥ 1.4 Msun. Sect. 7 lists this bias, but not its scale.

**What is added.** Nothing in the preregistered analysis changes, and `dr3_frozen.csv` is untouched. In addition, and labelled exploratory, we will report:
- the secondary-test metrics (AUC of `candidate_score` for Y2, and the top-50 Y2 fraction), separately for `dm_ms` < −2 and `dm_ms` ≥ −2. `dm_ms` is the DR3-only quantity computed by `gaiadc.primary_mass` (in `data/interim/derived.parquet`);
- the primary metrics (AUC for Y) in the same two strata;
- optionally, Y2 recomputed with Gaia DR3 FLAME masses where available, clearly labelled as a different M1 method.

This note was written after the phase-2 RV results were seen, but before any DR4 data existed.

**Clarification to 9.1 (27 Nov 2026, still before DR4).** Gaia DR3 FLAME masses do not correct the giant masses.
- For the giant candidates FLAME gives a median of 2.28 Msun, close to the main-sequence value.
- For the one giant calibrator with a measured mass, the Gaia BH2 primary (1.07 ± 0.19 Msun; El-Badry et al. 2023b), the main-sequence method gives 2.02 Msun and FLAME 2.60 Msun. Both overestimate it about 2×.
- The FLAME-based Y2 variant in 9.1 is therefore dropped. The stratification by `dm_ms` stays as stated.

### 9.2 Added 27 Nov 2026, after the freeze and BEFORE the DR4 release: Y2 with an asteroseismically calibrated giant M1 (exploratory)

**Why.** Sect. 9.1 found that most secondary-test candidates are giants with an inflated main-sequence M1. We have since calibrated photometric masses against 12,114 APOKASC-3 red giants with asteroseismic masses (`phase2/GIANT_MASS_PRE_DR4.md`). The frozen M1 is too high by a median ×1.67 (RGB) to ×2.11 (red clump). With a calibrated M1, 254 of the 724 calibrated giant candidates keep m2_dark ≥ 1.4 Msun. As preregistered, Y2 uses the frozen M1 for the DR4 orbit too, so for giants it measures "the orbit and its mass function reproduce" more than "the companion is compact".

**What is added.** Nothing in the preregistered analysis changes, and `dr3_frozen.csv` is untouched. In addition, and labelled exploratory, we will report:
- **Sample:** the candidates with `giant_status == "giant_calibrated"` in `phase2/giant_mass_pre_dr4.csv` (SHA-256 `793caa6d001461d09e49f2371f353072ffe8e478335eef52bb76c9570c773752`; 724 rows, all among the 1,344 secondary-test candidates).
- **Outcome Y2_cal:** defined exactly like Y2 (Sect. 4), except that the DR4 dark-companion mass is computed with M1 fixed at that file's `m1_cal`, not at the main-sequence M1 recomputed from the DR4 parallax. The mass function f_M still comes from the DR4 orbit (a0, P, parallax).
- **Metrics:** the counts of Y2_cal = 1 and Y2_cal = 0, set beside Y2 (frozen M1) for the same stars; the AUC of `candidate_score` for Y2_cal with a bootstrap 95% CI; and the top-50 Y2_cal fraction.
- **Sensitivity:** the same counts with `m1_cal_lo` and `m1_cal_hi` (the 16% and 84% M1).
- Giants outside the calibration (`giant_outside_coverage`, `giant_no_ir_photometry`) are not included.

**Implementation.** `gaiadc.dr4_runner.exploratory_giants`, which also implements the 9.1 strata. It runs inside `score` and checks the CSV hash. The identity rehearsal (DR4 = DR3) reproduces the pre-DR4 counts.

This section was written after the asteroseismic calibration results were seen, but before any DR4 data existed.

### 9.3 Added 2 Dec 2026, after the freeze and BEFORE any DR4 data existed: clarifications from an independent code review

**Why.** On 1–2 Dec 2026 an independent reviewer (a separate agent given only this document and the code) compared the DR4 scoring code with this preregistration. It found cases where the plan, as written, would give misleading results for reasons unrelated to whether the DR3 orbits are real:
- the draft DR4 data model is inconsistent about whether Thiele–Innes constants are filled for `Orbital` and `AstroSpectroSB1` rows;
- missing DR4 values were treated as "not confirmed";
- the top-N metrics did not fix a rule for ties.

The clarifications below were approved by the author on 2 Dec 2026 at about 05:15 UTC (committed 05:23 UTC). The DR4 archive opened at about 11:00 UTC. No DR4 data had been seen.

1. **DR4 astrometric orbit (clarifies Sect. 4).** A DR4 solution counts as an astrometric orbit if it has Thiele–Innes constants, *or* a published `semi_major_axis` on an astrometric solution type (`solution_type` starting with `Orbital` or `AstroSpectro`). Variability-induced-mover types are excluded because their `semi_major_axis` is not the photocentre orbit. The DR4 a0 is the published `semi_major_axis`; where that is missing, a0 is computed row by row from the Thiele–Innes constants. Among several qualifying solutions for one source, the one with the highest significance is used, as before.
2. **Missing values.** Where the published `semi_major_axis_error` is missing, σ_a = a0 / significance is used, the rule already used for DR3. If a quantity needed for the 3σ test is still missing (e.g. `period_error`), the source is **excluded** (Y = NaN), not counted as Y = 0. The number excluded this way is reported for every variant.
3. **Top-N metrics.** The top N are taken *before* dropping sources without an outcome. The fraction is reported among those with a defined outcome, together with the number undefined. For `candidate_score` the order is the frozen `candidate_rank`; for other scores it is the score in descending order with ties broken by ascending `source_id`.
4. **Sensitivity variants (Sect. 4).** Y2 is also reported for the 2σ, 5σ and "no DR4 orbit excluded" variants, labelled as sensitivity analyses. The preregistered secondary test remains the 3σ one.
5. **Reporting.** The AUC confidence intervals per mass bin are kept. AUCs and top-50 fractions for scores other than `candidate_score` in the secondary test are labelled exploratory, as Sect. 3b already states. The Sect. 9.2 block is not computed at all if the hash of `phase2/giant_mass_pre_dr4.csv` differs from the one recorded in Sect. 9.2. A per-source table of outcomes is written alongside the results.
6. **Unchanged, noted as limitations.**
   - Matching is greedy: the closest DR3–DR4 pair wins, and the losing DR3 source is excluded rather than matched to its next neighbour.
   - There is no distance cap within the 2″ neighbourhood.
   - Choosing the highest-significance solution can prefer `AstroSpectroSB1`, whose significance is computed before error correction.
   - DR3 orbits that reappear only in other DR4 tables count as Y = 0.

The fetch now also stops if a TAP result reaches the row limit (possible silent truncation), caches each chunk, and prints, per solution type, which orbit parameters are filled. Any difference between the released DR4 schema and the draft is still recorded here, as after-DR4 changes.

### 9.4 Added 2–3 Dec 2026, AFTER the DR4 release, BEFORE any DR4 outcome was computed: schema check and `nss_two_body_orbit_supp`

**Schema check (2 Dec, ~17:40 UTC, ARI mirror).** Every table and column used by the scoring code exists in the released DR4 with the units assumed from the draft data model:
- `gaiadr4.dr3_neighbourhood`: `source_id`, `dr3_source_id`, `angular_distance` [mas], `magnitude_difference` [mag];
- `gaiadr4.nss_two_body_orbit`: `solution_type`, `period(_error)` [d], `semi_major_axis(_error)` [mas], `a/b/f/g_thiele_innes` [mas], `significance`, `gof`, `parallax` [mas], `inclination` [deg], `semi_amplitude_primary` [km/s].

No change was needed for the schema.

**New table.** The released DR4 has a table that the draft data model did not describe: `gaiadr4.nss_two_body_orbit_supp`. Its archive description reads: "supplementary sources having an orbital two-body solution, that were detected as missing from the main catalogue table". It holds about 37,600 astrometric solutions (Orbital 14,406; AstroSpectroSB1 8,778; OrbitalPoorlyConstrained 11,150; OrbitalAlternative 3,243).

**Decision (made by the author, recorded before any DR4 outcome was computed).** Sect. 4 defines a DR4 orbit as an `nss_two_body_orbit` solution. Because `_supp` contains two-body orbit solutions that belong to the DR4 orbit catalogue but were left out of the main table, the **primary analysis uses both tables**. All other rules in Sects. 4 and 9.3 apply unchanged. A **sensitivity run uses the main table only** (`sens_main_table_only`), the literal reading of Sect. 4. Both are reported. The same two tables are used by the exploratory vetting of new DR4 candidates.

This section was written after DR4 was released, but before any DR4 orbit or neighbourhood data were downloaded for the frozen sources.

**Addendum (3 Dec 2026, ~03:30 UTC; the DR4 download was in progress and no DR4 outcome had been computed).** The DR4 online documentation (Sect. 11.1.3.4, "Epoch flags issue") explains how `_supp` was made. A filter configuration error removed very bright sources and slightly changed the epoch data of others, so the NSS processing was re-run with corrected filters, and "additional results produced using the supplementary run filters (for sources that produced different results) are stored in archive tables with suffix '_supp' … Astrometric results in these supplementary tables supersede those in the main tables."

A source can therefore appear in both tables, and its `_supp` solution is the valid one. We follow that rule: **for any DR4 source with a `_supp` row, its main-table rows are dropped before the Sect. 4/9.3 selection.** The main-table-only sensitivity run is unchanged.
