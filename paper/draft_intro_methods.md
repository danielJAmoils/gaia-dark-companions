# How well can Gaia DR3 alone predict which astrometric orbits Gaia DR4 confirms? A preregistered test

*Draft of the Introduction and Methods, written on 3 December 2026 before the preregistered DR4 scoring was run. Every result that depends on that scoring is a placeholder of the form [RESULT: ...]. Citations marked [CHECK] still need to be verified against the paper.*

---

## 1. Introduction

Gaia Data Release 3 (DR3) published the first large catalogue of astrometric binary orbits: 168,065 two-body solutions of type `Orbital` (134,598) or `AstroSpectroSB1` (33,467), fitted to 34 months of epoch astrometry (Halbwachs et al. 2023; Gaia Collaboration, Arenou et al. 2023). Their most-cited application was the search for dormant compact objects. A star whose photocentre orbit implies a companion more massive than the star, yet with no light from that companion, may host a white dwarf, neutron star or black hole. The DR3 orbits produced the first two dormant black holes found through astrometry, Gaia BH1 and BH2 (El-Badry et al. 2023a,b; Chakrabarti et al. 2023; Tanikawa et al. 2023), and several candidate lists of neutron stars and black holes (e.g. Shahaf et al. 2023, 2024; El-Badry et al. 2024).

Spectroscopic follow-up then showed that the high-mass-function tail of the catalogue is heavily contaminated:
- El-Badry et al. (2026) validated about 60% of the astrometric compact-object candidates they could test.
- Simon et al. (2026) found that, apart from Gaia BH1, BH2 and NS1, the DR3 orbits of all other candidates with companion masses above about 2 Msun in their sample were incorrect.

Gaia DR4 (released 2 December 2026) is based on 66 months of data and offers a direct internal check. Halbwachs et al. (2023) anticipated this: "the periods of the false orbits should be different in the following data releases". The Gaia collaboration reports that about 158,000 DR3 `Orbital` and `AstroSpectroSB1` solutions have a DR4 counterpart solution and that about 11,000 (6.5%) are not confirmed. These are mostly short-period (< 1 yr), poorly fitting, large-parallax, large-semi-major-axis solutions (Arenou et al. 2026, Sect. 3.3). DR4 also adds 23 dormant black holes, almost all with periods too long for DR3 (Gaia Collaboration, Mazeh et al. 2026).

What these comparisons do not show is whether the failures could have been **predicted from DR3 alone**, and by which methods. This matters because the same situation will recur. DR4 orbits will be used for years before DR5 (expected around 2030) can check them, and users must decide which orbits to trust from the catalogue's own quality indicators. Several vetting approaches exist for DR3:
- cuts on `significance` and goodness of fit (Halbwachs et al. 2023; Simon et al. 2026);
- triage by the astrometric mass-ratio function (Shahaf et al. 2019, 2023);
- machine-learning classifiers of astrometric fidelity (Rybizki et al. 2022) [CHECK whether it applies to NSS orbits];
- case-by-case assessment.

None has been tested prospectively against a later data release.

We report such a test. Before DR4 was released, we scored every DR3 astrometric orbit with several DR3-only vetting methods, fixed the outcome definitions and metrics, and froze the scores in a public repository with a recorded SHA-256 hash (26 November 2026; Sect. 2.6). We then scored all methods against DR4 in the same way. Our specific questions are:
1. how well a supervised classifier trained on spectroscopically labelled orbits predicts DR4 confirmation, compared with DR3 `significance` alone and with the Simon et al. (2026) cut;
2. which preregistered failure mechanisms (scanning-law aliasing, parallax confusion near one year, blending, excess noise, inconsistency with Gaia RVs) predict non-confirmation;
3. how many DR3 dark-companion candidates with m2 ≥ 1.4 Msun keep that mass in DR4, and whether the ranking predicts which.

The preregistration was written expecting a near-null primary result: cross-validation suggested the classifier and `significance` would perform within 0.03 in AUC. We therefore also asked, before DR4, **what fools the vetting**:
- inflated primary masses of giant stars (Sect. 2.8);
- luminous companions that mimic or hide dark ones (Sect. 2.9);
- DR3 periods near the 34-month baseline;
- independent pulsation-timing orbits used as external truth (Sect. 2.10).

Each of these was committed as a dated prediction before DR4 data were examined.

[RESULT: one-paragraph summary of the main findings, written after scoring.]

---

## 2. Data and methods

### 2.1 Gaia DR3 sample

- **Source table:** all 168,065 DR3 `nss_two_body_orbit` solutions with `nss_solution_type` `Orbital` or `AstroSpectroSB1`, joined to `gaia_source`. Retrieved on 25 November 2026 from the ARI Heidelberg TAP mirror; row counts were checked against the published totals per type.
- **Derived quantities:**
  - the photocentre semi-major axis a0, from the Thiele–Innes constants (Halbwachs et al. 2023, Eq. A.2), with σ_a0 = a0 / `significance`;
  - the astrometric mass function f_M = (a0/ϖ)³ / P² (a0 and ϖ in mas, P in years);
  - for `AstroSpectroSB1`, the primary's orbit from the Thiele–Innes C and H. These are given in au, which we verified on Gaia BH2 and on the population.
- **Primary mass M1 for the frozen predictions:** read from the Pecaut & Mamajek dwarf sequence (version 2022.04.16) at the extinction-corrected absolute magnitude, without extrapolation.
- **Dark-companion mass m2_dark:** the solution of M2³/(M1 + M2)² = f_M.
- **Main-sequence offset dm_ms:** the absolute magnitude minus that of the main sequence at the star's colour.
- **Validation:** all conversions were validated on Gaia BH1 and BH2.

### 2.2 Labels

- **labels_v1:** 71 DR3 orbits in the compact-object tail (41 confirmed, 30 refuted). Taken from El-Badry et al. (2026, Tables 3, 4, 7), El-Badry et al. (2023a, 2024) and Simon et al. (2026). Each label records its source and evidence.
- **labels_v2:** v1 plus 207 orbits from the SBX catalogue of independent ground-based spectroscopic orbits (Merle et al. 2026).
  - Reliable: period agrees within 10% and eccentricity within 0.10.
  - SBX orbits published in 2022 or later were excluded, since they could use Gaia as input, as were matches with period ratios > 3.
  - In total, 278 orbit labels (233 reliable, 45 wrong). The labels were committed before any cross-validation on them.
- **Limitation:** the label sets are small and unrepresentative. The tail labels are all extreme-M2 sources, and the SBX labels are mostly bright (median G = 8.3). Predictions for the bulk of the catalogue (G ≈ 12–17) are therefore extrapolations, and measuring how well they extrapolate is one aim of the test.

### 2.3 Vetting scores

All scores are DR3-only and frozen (Table [X]).

1. **Primary classifier (`score_primary`).**
   - Model: gradient-boosted trees (scikit-learn `HistGradientBoostingClassifier`; depth 2, 150 iterations, learning rate 0.05) trained on labels_v2.
   - Features: 22 astrometric-quality, photometric and RV-consistency features.
   - **No companion-mass information.** Through how they were selected, the labels tie mass to the outcome in opposite directions in v1 and v2, so a mass feature would learn which survey a label came from rather than orbit quality.
   - The training set was chosen by a rule fixed in advance (≥ 200 labels → retrain on v2).
   - Labelled sources receive out-of-fold scores.
2. **Secondary classifiers:**
   - the same model trained on labels_v1 only (`score_gbt_tail`);
   - the same model with five additional failure-mode features (`score_gbt_v2feat`).
3. **A post hoc logistic regression** (`score_logistic_posthoc`), excluded from the primary comparisons because it was chosen after cross-validation results were seen.
4. **Benchmarks:**
   - DR3 `significance` as a continuous ranking;
   - the Simon et al. (2026) cut (significance ≥ 10 and goodness_of_fit ≤ 4).
5. **A plausibility veto:** f_M > 50 Msun (2 sources).

**Pre-DR4 cross-validation** (labels_v2; 5-fold × 50):
- AUC 0.948 ± 0.030 for the primary classifier, and 0.950 ± 0.032 for `significance`.
- On the independent SBX subset, the tail-only model generalised worse than `significance` (0.81 vs 0.97).

### 2.4 Failure-mode hypotheses

Seven DR3-only features were frozen with directions stated in advance (one two-sided). They are tested by permutation AUC with Holm–Bonferroni correction:

| ID | Feature | Mechanism |
|---|---|---|
| H2 | excess noise relative to a0 | a real orbit leaves matching excess noise |
| H3 | goodness of fit relative to stars of the same magnitude | poor fit indicates a wrong orbit |
| H4 | clustering in sky position and period | scanning-law aliasing |
| H5 | Gaia RV spread compared with the K predicted by the orbit | a spurious a0 predicts RV motion that is absent |
| H7 | alignment of the orbit with the image elongation | blends |
| H8 | orbital vs single-star parallax | two-sided |
| H9 | distance of P from 1 yr and 0.5 yr | parallax confusion |

### 2.5 Outcome definitions

**Matching.** Each DR3 source is matched to the closest DR4 source in `gaiadr4.dr3_neighbourhood` with |ΔG| < 0.5 mag. No DR4 source is assigned twice; the closest pair wins.

**Primary outcome Y.** **Y = 1** if DR4 contains an astrometric orbit for the matched source with
|P4 − P3| / √(σ²_P3 + σ²_P4) < 3 **and** |a0,4 − a0,3| / √(σ²_a3 + σ²_a4) < 3.
- These two quantities, with the parallax, fix the mass function.
- **Y = 0** if the conditions fail or the matched source has no DR4 astrometric orbit.
- **Excluded** if there is no DR4 counterpart.
- This is stricter than presence in both releases (Arenou et al. 2026): a DR4 orbit with a substantially different period or size counts as not confirmed.

**Secondary outcome Y2.** For the 1,344 non-vetoed DR3 candidates with m2_dark ≥ 1.4 Msun (the Chandrasekhar mass), **Y2 = 1** if Y = 1 and the DR4 orbit also implies m2_dark ≥ 1.4 Msun. M1 is computed with the frozen main-sequence method at the DR4 parallax.

**Clarifications made after the freeze** (preregistration Sect. 9; all dated in the public repository):
- **Before DR4 data existed.** An independent review of the scoring code against the preregistration led to the following:
  - (i) a DR4 orbit counts if it has Thiele–Innes constants *or* a published `semi_major_axis` on an astrometric solution type. DR4 publishes Campbell elements (Arenou et al. 2026), and the draft data model did not say whether Thiele–Innes would be filled;
  - (ii) when an input to the 3σ test is missing, the source is excluded and counted, not set to Y = 0;
  - (iii) a fixed tie rule for top-N metrics.
- **After the DR4 release but before any outcome was computed.** The released DR4 has a supplementary table, `nss_two_body_orbit_supp`. It holds solutions re-derived after an epoch-filter error; its results "supersede those in the main tables" (DR4 documentation, Sect. 11.1.3.4). It is included in the primary analysis, with superseded main-table rows dropped. A main-table-only run is reported as a sensitivity analysis.

The schema of the released DR4 matched the draft for every column used.

**Sensitivity analyses:**
- 2σ and 5σ thresholds;
- sources without a DR4 orbit excluded rather than counted as Y = 0;
- the main table only.

### 2.6 Freezing and reproducibility

- **The freeze.** The predictions (`predictions/dr3_frozen.csv`) were committed on 26 November 2026, with SHA-256 `ec3c5d32…3ac26d`. The repository was made public on 1 December 2026, before the release. Two independent builds produced identical files.
- **Rehearsal.** Before DR4, the full scoring code was rehearsed with DR3 posing as DR4:
  - identical orbits gave Y = 1 for every source;
  - corrupting 30% of periods and deleting 10% of orbits gave the expected non-confirmation rate (35.4% vs about 37%);
  - a stress test with Campbell-only orbits, missing errors and decoy solutions gave the intended behaviour.
- **Bugs found on the day.** Two software faults surfaced only on contact with the live archive and were fixed before any outcome was computed: a pandas type check in result parsing, and handling of the supplementary table. Both are logged.

### 2.7 Metrics

- **Primary metric:** the ROC AUC of `score_primary` for Y on all non-labelled sources, with a 2,000-resample bootstrap 95% CI.
- **Primary comparisons:** paired-bootstrap AUC differences against `significance` and against the Simon cut.
- **Also reported:**
  - AUCs per DR3 mass bin;
  - the confirmed fraction among the top 50/100/500/1,000;
  - AUCs on the labelled subset, out of fold;
  - for Y2, the AUC and the top-50 fraction by the frozen candidate ranking.
- **Named sources:** 24 candidates without decisive published follow-up are reported individually.

### 2.8 Primary masses of giants (pre-DR4 diagnostic)

- **The problem.** 65% of the 1,344 secondary-test candidates lie more than 2 mag above the main sequence. For these stars the main-sequence M1 is not valid.
- **Calibration sample.** Before DR4 we compared photometric masses with asteroseismic masses for 12,114 APOKASC-3 red giants (Pinsonneault et al. 2025):
  - the frozen main-sequence M1 is too high by a median factor of 1.67 (red-giant branch) to 2.11 (red clump);
  - Gaia DR3 `mass_flame` is too high by 2.06–2.17. [CHECK against the DR4 FLAME validation of Creevey et al. 2026, which reports DR4 giant masses within about 7% of asteroseismology.]
- **Calibrated M1.** We built an asteroseismically calibrated M1: the median asteroseismic mass of the 50 nearest APOKASC-3 stars in a dereddened near-infrared colour–magnitude diagram (2MASS Ks, J − Ks; star-by-star extinction from the RJCE method, Majewski et al. 2011; Zasowski et al. 2013).
  - Cross-validation: unbiased, with 0.087 dex scatter.
  - Gaia BH2: 1.18 (1.06–1.39) Msun, against 1.07 ± 0.19 measured.
- **Context.** Müller-Horn et al. (2026) independently used APOKASC-3 to estimate giant masses for Gaia red-giant binaries; our values agree with theirs to 3% in the median.
- **How it is used.** Y2 recomputed with this M1 for the 724 calibrated giants is a dated exploratory analysis (preregistration Sect. 9.2).

### 2.9 Luminous companions (pre-DR4 diagnostic)

- **The test.** For `AstroSpectroSB1` solutions, the photocentre orbit (a0 sin i, astrometry) can be compared with the primary's own orbit (a1 sin i, Gaia RVs). Their ratio is r = |1 − β(1 + q)/q| for flux fraction β and mass ratio q, so a dark companion gives r = 1 and a luminous one r < 1.
  - Gaia Collaboration, Arenou et al. (2023) used the same relation to derive flux ratios per system.
  - We propagated the full DR3 covariance. We decoded `corr_vec`; for `Orbital` solutions this ordering reproduces the published significance exactly.
- **Results before DR4:**
  - only 1.9% of systems have r significantly above 1, so apparent violations of the bound are mostly noise;
  - r significantly below 1 picks out labelled luminous companions (AUC 0.78; n = 24);
  - 52 of the 399 `AstroSpectroSB1` secondary-test candidates are flagged as luminous.

### 2.10 External truth from pulsation timing

- **The sample.** Murphy et al. (2018) measured orbits for about 340 Kepler δ Scuti/γ Dor binaries from pulsation timing, independently of Gaia. Twenty have DR3 `Orbital` solutions.
- **Pre-DR4 predictions.** We predicted that 19 would be confirmed by DR4 and that KIC 3975085 would not, because its DR3 period disagrees with the pulsation-timing period.
- **What this set allows.** These sources separate real binaries whose DR3 parameters were wrong from spurious orbits.

---

## 3. Results

[RESULT: Sect. 3.1 Matching and DR4 coverage (numbers from fetch diagnostics).]
[RESULT: Sect. 3.2 Primary AUC and comparisons (Table, Fig.).]
[RESULT: Sect. 3.3 Failure-mode hypotheses (Table).]
[RESULT: Sect. 3.4 Secondary test Y2; giants; luminous companions.]
[RESULT: Sect. 3.5 What fools the vetting: breakdown of Y = 0 (fake / period near the baseline / parameters off / luminous).]
[RESULT: Sect. 3.6 Case studies: KIC 3975085 (pre-DR4 prediction that the companion is luminous, confirmed: DR4 a0 sin i / Kepler a1 sin i = 0.70 ± 0.01; the period prediction failed). KIC 10267850 (DR4 RV and astrometric orbits consistent with a dark 1.3–1.4 Msun companion).]

## Acknowledgements (draft)

This work used data from the ESA mission Gaia, processed by the Gaia DPAC. Funding for DPAC has been provided by national institutions, in particular those participating in the Gaia Multilateral Agreement. [CHECK the exact required wording.] We used the ARI Heidelberg TAP mirror, APOKASC-3, 2MASS, AllWISE, APOGEE, LAMOST, eROSITA DR2, and Kepler and TESS data from MAST. Code was developed with assistance from an AI coding assistant (Anthropic Claude); [CHECK the journal's disclosure requirements].
