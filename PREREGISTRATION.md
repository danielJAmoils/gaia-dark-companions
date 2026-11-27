# Preregistration: predicting which Gaia DR3 astrometric orbits Gaia DR4 will confirm

**Author:** Daniel Amoils (Princeton University)
**Status:** DRAFT. Becomes binding at the freeze commit, which must precede the Gaia DR4 release (2 December 2026).
**Frozen predictions:** `predictions/dr3_frozen.csv`, SHA-256 `<filled in at freeze>`, git commit `<filled in at freeze>`.

---

## 1. Question

Gaia DR3 published 168,065 astrometric two-body orbits (`gaiadr3.nss_two_body_orbit`, `nss_solution_type` in {`Orbital`, `AstroSpectroSB1`}). Spectroscopic follow-up of the high-mass-function tail showed that a large fraction are wrong. For example, El-Badry et al. (2026, arXiv:2608.06453) report that about 60% of astrometric compact-object candidates have reliable orbits. Simon et al. (2026, arXiv:2603.20371) find that every DR3 candidate with M2 > 2 Msun other than Gaia BH1, BH2 and NS1 has an incorrect orbit.

**We ask:** how well do DR3-only vetting methods predict which DR3 orbits are reproduced by Gaia DR4 (66 months of data versus 34)? We freeze per-source scores from several methods before DR4 exists, then score all of them identically.

Halbwachs et al. (2023) anticipate this test. False orbits produced by the scanning law "should be different in the following data releases, as the precession spin has been reversed during the last 6 months of observations that will be part of the DR4".

## 2. Data used for the predictions (all public before DR4)

- **Gaia DR3** `nss_two_body_orbit` joined to `gaia_source`, retrieved 25 Nov 2026 from the ARI Heidelberg TAP mirror (the ESA archive was offline for DR4 preparation). Row counts were validated against the solution-type totals.
- **Gaia DR2** `gaia_source` proper motions, matched by identical `source_id` and verified by position and G. The official `dr2_neighbourhood` table is used for the remainder.
- **Labels v1** (`labels/labels_v1.csv`, compact-object tail): 41 confirmed and 30 refuted DR3 orbits.
  - Main source: El-Badry et al. 2026 machine-readable Tables 3, 4 and 7.
  - Additional hand-entered labels, each quoted in `src/gaiadc/labels.py`: El-Badry et al. 2023a, 2024; Simon et al. 2026.
- **Labels v2** (`labels/labels_v2.csv`): v1 plus **SBX** (Merle et al. 2026, arXiv:2602.17870; VizieR B/sbx), a catalogue of independent ground-based spectroscopic orbits.
  - 224 of our DR3 orbits have an SBX orbit, giving 278 orbit labels in total (233 reliable, 45 wrong).
  - Rule: period within 10% and eccentricity within 0.10, the Merle et al. criterion.
  - SBX orbits published ≥ 2022 are excluded as possible Gaia inputs. Period ratios > 3 are treated as a different orbit of a multiple system and excluded.
  - The labels were committed before any cross-validation on them.
- **Main-sequence relation:** Pecaut & Mamajek dwarf table, v2022.04.16.

## 3. Frozen scores (columns of `dr3_frozen.csv`)

| Column | Role | Definition |
|---|---|---|
| `score_primary` | **PRIMARY** | Gradient-boosted trees (scikit-learn `HistGradientBoostingClassifier`, depth 2, 150 iterations, learning rate 0.05, min leaf 5, L2 1.0, seed 0) on 22 quality, photometric and RV-consistency features (`gaiadc.model.RELIABILITY_FEATURES` minus the v2 features). **No companion-mass information**: f_M, M2, AMRF, M1 and a0 are excluded (Sect. 6). **Trained on labels_v2 (276 non-vetoed labels)**, per the rule in Sect. 3a. For labelled sources the value is out-of-fold. |
| `score_gbt_tail` | secondary | Same model trained on labels_v1 only (the tail; the former primary) |
| `score_gbt_v2feat` | secondary | Same model plus five failure-mode features, trained on labels_v2 |
| `score_logistic_posthoc` | **exploratory (post hoc)** | Standardised logistic regression (scikit-learn, C = 1, mean imputation) on 3 features: log10 `significance`, `gof_resid`, `log_aen_over_a0`. Trained on labels_v2; out-of-fold for labelled sources. **Chosen after seeing the labels_v2 CV results** (CV AUC 0.963 ± 0.024, vs 0.950 for significance alone), so it is reported as exploratory and excluded from the primary comparisons and the Holm-corrected set. |
| `score_significance` | benchmark | DR3 `significance` (a0 / sigma_a0) |
| `score_simon_cut` | benchmark | 1 if significance >= 10 and goodness_of_fit <= 4 (Simon et al. 2026) |
| `veto_implausible` | rule | f_M > 50 Msun. M2 >= f_M for any dark companion, and the most massive known Galactic stellar black hole is Gaia BH3 (32.70 ± 0.82 Msun; Panuzzo et al. 2024). Vetoed sources have `score_primary` = 0. |
| `hyp_*` | hypotheses | Failure-mode features (Sect. 5) |
| `candidate_score`, `candidate_rank`, `candidate_rank_in_bin` | secondary test | `score_gbt_tail` (column `candidate_source` records this) for non-vetoed sources with DR3 m2_dark >= 1.4 Msun, ranked overall and within mass bins (<1.4, 1.4-2, 2-3, >=3 Msun). **Choice disclosed as post hoc**, see Sect. 3b |
| `subset` | named sets | `labelled` (71) and `unresolved` (24, Sect. 8) |
| `in_primary_analysis` | | False for every source in `labels_v1.csv` or `labels_v2.csv`, since the models were trained on them |

**Pre-freeze validation results** (all AUCs; 5-fold × 50 repeats unless stated):

| Score | labels_v1 CV (n = 69) | labels_v2 CV (n = 276) | Tail subset, OOF (n = 69) | SBX subset (n = 207) |
|---|---|---|---|---|
| primary (labels_v2) | — | 0.948 ± 0.030 | 0.867 | 0.965 |
| tail model (labels_v1) | 0.90 ± 0.08 | — | 0.905 | **0.806 (out-of-sample)** |
| significance | 0.88 ± 0.09 | 0.950 ± 0.032 | 0.882 | 0.971 |
| Simon cut | 0.88 ± 0.08 | 0.699 ± 0.071 | 0.880 | 0.586 |

- The tail-trained model generalises worse than significance alone to independent labels (0.81 [0.69, 0.91] vs 0.97 [0.94, 0.99]).
- The Simon cut fails for bright stars (median G of SBX = 8.3), whose goodness of fit is intrinsically inflated.
- **Our expectation for DR4:** the primary score and significance perform within ±0.03 AUC of each other on the bulk catalogue.

## 4. DR4 outcome definitions (fixed now)

**Matching DR3 to DR4.** Use the DR4 table `gaiadr4.dr3_neighbourhood`, which is listed in the draft DR4 data model (June 2026). The draft warns that users "must not simply extract the record from DR4 having the same source identifier". For each DR3 source, take the closest counterpart with |magnitude_difference| < 0.5 mag; no DR4 source is assigned to two DR3 sources (the closest wins).

**Primary outcome Y (DR3 orbit confirmed),** defined for each source with a DR4 counterpart:
- **Y = 1** if DR4 has a two-body orbital solution with
  |P4 − P3| / √(σP3² + σP4²) < 3 **and** |a0,4 − a0,3| / √(σa3² + σa4²) < 3.
  DR3 side: a0 is computed from the Thiele-Innes constants, with σa0 = a0 / significance (the DR3 definition of significance for astrometric orbits). DR4 side: a0 and σa0 are the published `semi_major_axis` and `semi_major_axis_error`. The DR4 draft defines significance for AstroSpectroSB1 "before the uncertainties are corrected", so a0/significance is not used for DR4. A DR4 orbit is any `nss_two_body_orbit` solution with Thiele-Innes constants (an astrometric component); if a source has several, the one with the highest significance is used.
- **Y = 0** if DR4 has an orbit failing either condition, **or** has no orbital solution for the matched source.
- **Excluded** if there is no DR4 counterpart.

**DR4 schema:** column names follow the draft DR4 data model (June 2026): `solution_type`, `gof`, `semi_major_axis(_error)`, `a/b/f/g_thiele_innes`, `period(_error)`, `significance`. If the final release differs, only `score_dr4.DR4_COLUMNS` and the table names in `dr4_runner.py` change, and the change will be reported. The full pipeline was rehearsed with DR3 posing as DR4: identical orbits gave 0 failures; corrupting 30% of periods and deleting 10% of orbits gave 35.4% not confirmed (≈37% expected).

**Secondary outcome Y2 (dark companion survives),** on `in_primary_analysis` sources that are not vetoed and have DR3 m2_dark >= 1.4 Msun (1,344 sources):
- **Y2 = 1** if Y = 1 **and** the DR4 orbit implies m2_dark >= 1.4 Msun.
- **Y2 = 0** if Y = 0, or if Y = 1 but the DR4-implied m2_dark is < 1.4 Msun.
- **Excluded** if Y is excluded, or if Y = 1 but the DR4 mass is undefined (parallax ≤ 0, or M_G outside the main-sequence table).

The implied mass uses the same frozen primary-mass method. M1 is the Mamajek main-sequence mass at M_G = G + 5 log10(ϖ_DR4) − 10 − A_G, where G and A_G are the frozen DR3 values (`phot_g_mean_mag`, `a_g_used`) and ϖ_DR4 is the DR4 orbital-solution parallax. Then f_M = (a0,4/ϖ_DR4)³ / P4², and M2 solves M2³/(M1+M2)² = f_M. Code: `score_dr4.dr4_dark_mass` and `dark_companion_outcome`, tested on DR3-as-DR4: identical orbits reproduce the DR3 m2_dark of BH1, BH2 and 2,000 random sources to 1e-6, and all 1,344 candidates give Y2 = 1.

**Sensitivity analyses:**
- consistency at 2σ and 5σ;
- sources with no DR4 orbit excluded instead of counted as Y = 0.

## 5. Analysis plan and hypotheses

All analyses use `in_primary_analysis == True` unless stated otherwise. The code is `src/gaiadc/score_dr4.py`, committed before DR4 and tested on synthetic data.

**Primary metric:** ROC AUC of `score_primary` for Y, with a 95% bootstrap CI (2000 resamples).

**Primary comparisons:** paired-bootstrap AUC differences of `score_primary` minus `score_significance`, and minus `score_simon_cut`.
- **Our stated expectation (from CV):** the difference versus significance is small (|ΔAUC| < 0.03).
- We will report the result whatever its sign.

**Also reported:**
- AUC per DR3 mass bin;
- confirmed fraction among the top 50, 100, 500 and 1000 by each score;
- the same metrics for `score_gbt_v2`;
- all metrics restricted to the labelled subset, reported separately.

**Failure-mode hypotheses** (direction stated in advance; Holm–Bonferroni across the seven listed). The numbering skips H6: the DR2–DR3 proper-motion check (`hyp_dr2_dchi2`) was demoted to **exploratory**, because DR2's 22 months are a subset of DR3's own data. It is therefore mostly a self-consistency check of the DR3 fit, overlapping with goodness of fit, and not independent validation.

| ID | Feature | Mechanism | Predicted direction |
|---|---|---|---|
| H2 | `hyp_log_aen_over_a0` | A real orbit leaves matching excess noise in the single-star fit (cf. Holl et al. 2023a; Simon et al. 2026) | higher → more often confirmed |
| H3 | `hyp_gof_resid` | Fit quality relative to stars of the same G (raw GoF is inflated for G < 13) | higher → less often confirmed |
| H4 | `hyp_log_crowd_p` | Sky-and-period clustering from scanning-law aliasing (Halbwachs et al. 2023; Holl et al. 2023b) | higher → less often confirmed |
| H5 | `hyp_log_rv_ratio` | Gaia RV spread compared with the predicted 2K (bright stars only) | closer to 0 (higher) → more often confirmed |
| H7 | `hyp_ipd_align` | A blend-induced orbit aligns with the image elongation (Lindegren et al. 2021; Holl et al. 2023b); `hyp_ipd_align` = cos 2(PA_orbit − `ipd_gof_harmonic_phase`) | higher → less often confirmed. The direction was chosen from the mechanism and the population, not the labels: mean +0.014 ± 0.003 at amplitude 0.02–0.05. A **small** effect is expected, because DR3 orbit inputs were already restricted to `ipd_gof_harmonic_amplitude` < 0.1 (Arenou et al. 2023). |
| H8 | `hyp_plx_consistency` | Orbital vs single-star parallax | exploratory, two-sided |
| H9 | `hyp_dist_1yr_dex` | Coupling with the 1-yr parallax motion | lower → less often confirmed |

**Secondary test:** AUC of `candidate_score` for Y2 (95% bootstrap CI), and the Y2 = 1 fraction among the top 50 of the 1,344 candidates by `candidate_score` (equivalently, by `candidate_rank` with labelled sources removed). Code: `dr4_runner.secondary`.

**Exploratory columns** (frozen, but not in the hypothesis set and not corrected for multiplicity):
- `expl_dr2_dchi2`: the DR2–DR3 proper-motion check. Uncalibrated, with a provisional 0.1 mas/yr floor. Not independent of DR3 (Sect. 5).
- `expl_is_variable`: `phot_variable_flag` = VARIABLE (variability-induced motion).
- `expl_is_ecl`: Gaia variability class ECL. An eclipse implies a luminous companion or an inner binary, so these are expected to fail Y2 more often.

### 3a. Pre-specified rule for choosing the primary model (fixed 26 Nov 2026, before any new labels were examined)

We are adding labels from independent spectroscopic orbit catalogues (SBX/SB9, and APOGEE binary catalogues if available). A Gaia orbit is labelled reliable if its period agrees with the spectroscopic period, and wrong if it does not. The match and agreement criteria will be documented in `labels_v2`.

**Rule:** if `labels_v2` contains **≥ 200 labelled DR3 orbits**, the PRIMARY model is the same GBT architecture and feature set (no mass features), retrained on `labels_v2`, with no further tuning. Otherwise the primary model remains v1, as above. In either case the other model is frozen as a secondary score. The choice depends only on the label count, which is fixed before cross-validation results are seen.

### 3b. Choice of the candidate-ranking score (decided 26 Nov 2026, AFTER dry runs; disclosed)

Sect. 3a fixes the primary *reliability* model. It does not say which score ranks the dark-companion candidates for the secondary test. That choice was made later, after in-memory dry runs of the freeze had been inspected, so it is **post hoc**. We chose `score_gbt_tail`, for these reasons:

- **Domain.** The secondary test covers the 1,344 unlabelled, non-vetoed sources with m2_dark ≥ 1.4 Msun: 1,204 at 1.4–2 Msun, 137 at 2–3 Msun and only 3 at ≥ 3 Msun. It is therefore effectively a test of the neutron-star / massive-white-dwarf regime, which is the regime the tail model (labels_v1) was trained on. Gaia BH1 and BH2 are labelled, so they are outside `in_primary_analysis` and their ranks are not evidence.
- **Distinct information.** On these candidates `score_primary` is close to a monotone transform of `significance`: Spearman ρ = 0.93, and they share 21 of their top 50. `score_gbt_tail` is not (ρ = 0.61 with significance; 14 of its top 50 shared with primary). Ranking by primary would largely re-test the significance benchmark.
- **Evidence is weak either way.** OOF AUC on the tail is 0.905 (tail model) vs 0.867 (primary), with n = 69. On independent SBX labels, which are mostly bright, bulk-catalogue stars, the tail model is worse (0.81 vs 0.97).

Because every score is frozen, the secondary-test metrics will **also** be reported for `score_primary`, `score_significance` and `score_logistic_posthoc`. The comparison between them is labelled exploratory.

## 6. Design decisions and why

- **No mass in the reliability model.** All labels come from the extreme-M2 tail, where larger M2 means more often spurious. Adding mass features did not change CV AUC (0.895 vs 0.901). It did lower the out-of-fold P(reliable) of Gaia BH1 from 0.69 to 0.35 and of BH2 from 0.84 to 0.59. Mass enters only through the explicit veto and the mass bins.
- **One primary model, specified before the failure-mode features were explored.** This avoids choosing among variants after seeing DR4.

## 7. Known limitations

- DR4 includes DR3's 34 months, so DR4 is not fully independent of DR3. Persistent systematics (for example a stable blend) could "confirm" a spurious orbit.
- "Not confirmed" mixes genuinely spurious solutions with real binaries whose DR3 parameters were wrong. Simon et al. find about 75% of refuted candidates are real binaries.
- The labels are few: 69 non-vetoed in labels_v1, all from the extreme tail, and 276 in labels_v2. The SBX labels are mostly bright (median G = 8.3). Most of the catalogue (G ~ 12–17, low M2) is therefore covered only by extrapolation. Measuring how well the scores extrapolate is part of the purpose of this test.
- The secondary test has almost no power above 3 Msun (3 unlabelled candidates; Sect. 3b). Black-hole-mass conclusions will be limited to the individual named sources.

- Primary masses come from the main-sequence relation and are not extrapolated beyond M_G = 0.5–16.4. About 5,400 sources, mostly giants, therefore have no `m2_dark` and cannot enter the candidate list or the secondary test, although their reliability scores are frozen. For giants that fall inside the table range, M1, and hence M2, is overestimated; `hyp_*` and `dm_ms` flag these.

**Software:** Python 3.14.5, scikit-learn 1.9.0, numpy 2.4.6, pandas 3.0.5 (full list in `requirements-lock.txt`). Scores are deterministic given these versions and the cached inputs.

## 8. Named subset: unresolved candidates (24)

These have no decisive published follow-up:
- the 12 El-Badry et al. 2026 Table 7 sources excluded from our labels (no or incomplete follow-up, conflicting notes, possible EB, sdB primary, SB2);
- 12 El-Badry et al. 2024 neutron-star candidates not in Table 7 ("fainter than G = 15" or follow-up incomplete).

Their frozen scores are rows with `subset == "unresolved"` in `dr3_frozen.csv`. Results for these will be reported individually.

## 9. Deviations

Any deviation from this plan, such as a DR4 schema change or a matching problem, will be reported explicitly alongside the preregistered analysis. Analyses not listed here will be labelled exploratory.
