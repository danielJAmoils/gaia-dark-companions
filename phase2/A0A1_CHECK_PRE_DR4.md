# AstroSpectroSB1 photocentre-vs-star orbit check, written before Gaia DR4 (27 Nov 2026)

**Status:** exploratory and post-freeze; not part of the preregistered analysis. `predictions/dr3_frozen.csv` is untouched.
- Per-candidate output: `phase2/a0a1_pre_dr4.csv` (the 399 AstroSpectroSB1 secondary-test candidates), SHA-256 `bc23b1e7038344c559bc3caffb9fab93dc1c190eeaa11094201382c5a8f6c4bd`.
- Code: `src/gaiadc/a0a1.py`. Tests: `tests/test_a0a1.py`.

## Idea

An AstroSpectroSB1 solution measures the same orbit twice:
- **astrometry** gives the orbit of the *photocentre* (Thiele–Innes A, B, F, G, in mas);
- **Gaia's RVs** give the orbit of the *star itself* (C, H, in AU).

Define r = a0 sin i / (√(C² + H²) × ϖ). With mass ratio q = M2/M1 and companion flux fraction β, r = |1 − β(1 + q)/q|:
- **dark companion:** r = 1;
- **luminous companion:** r < 1, because its light pulls the photocentre back;
- **r > 1:** requires a light but hot companion (q < 1/3 and β > 2q/(1+q)), which is rare.

## Errors: full DR3 covariance, decoded and verified

- `corr_vec` holds the column-major upper triangle of the correlation matrix over the fitted parameters (TAP_SCHEMA description; Holl et al. 2023 table note).
- The DR4 draft data model gives the rule: `bit_index` has N fitted-parameter bits plus a leading 1. For DR3 this gives 12 parameters for Orbital (8191) and 15 for AstroSpectroSB1 (65535), as the data show.
- The order was inferred by analogy (DR4 uses Campbell elements): ra, dec, ϖ, μα, μδ, A, B, F, G, [C, H, γ], e, P, T.
- **Verification:**
  - **Orbital:** σ(a0) propagated through `corr_vec` reproduces the published significance = a0/σ(a0) exactly (median ratio 1.0000, 16–84%: 1.000–1.000, 400 orbits). Shifted orders, or no correlations, give ~0.45 with large scatter.
  - **AstroSpectroSB1:** the same check gives a tight 0.90 (0.84–0.96) against ~0.45 for wrong orders. So the A, B, F, G positions are right, and Gaia's AstroSpectroSB1 significance differs from our σ(a0) by ~10% for an unknown reason.
  - **C, H positions:** supported but not proven. Arenou et al. 2023 kept AstroSpectroSB1 only if S/N(√(C²+H²)) > 5. Our order gives 7% below 5, against ~18% for swapped orders or no correlations.
- **Parallax zero point:** corrected by +0.017 mas, the EDR3 value "about −17 µas" from Lindegren et al. 2021 (PDF). Our own fit of r against ϖ on 6,795 precise orbits gives −0.0175 mas. Results without the correction are also reported (`r_nozp`, `z_nozp`).
- **Monte Carlo:** 1,000 draws of (ϖ, A, B, F, G, C, H) per orbit, giving z = (r − 1)/σ_r.

## Results (33,321 AstroSpectroSB1 orbits with finite errors)

- **The apparent violations were mostly noise.** The naive "21% have r > 1.1" (handoff) drops to **642 orbits (1.9%) with r > 1 at z > 3** (745 without the zero-point correction).
- **r > 1 does NOT flag wrong orbits.** Against the labels, AUC = 0.56 (95% CI 0.34–0.78; 125 labelled orbits, 9 wrong). None of the 9 wrong orbits has z > 3.
  - The impostor-flag hypothesis of the handoff is **not supported**, although the test has little power.
- **r < 1 flags luminous companions**, as the physics predicts. Among real orbits with a dark/luminous label: AUC = 0.78 (95% CI 0.59–0.95; n = 24, 19 luminous).
  - 13 of 19 luminous companions have z < −3; 0 of 5 dark ones do.
  - All 5 dark companions (El-Badry 2026), Gaia BH2 included, have |z| < 2.2. **BH2: r = 0.90, z = −2.1.**
  - The luminous labels are double-lined binaries from the literature, whose companions are bright, so these are the easy cases.
- **Median r** is 0.970 over all AstroSpectroSB1 orbits, which fits a population of mostly MS+MS binaries with faint companions.

## The frozen candidates (399 AstroSpectroSB1 among the 1,344)

| Flag | n | Note |
|---|---|---|
| consistent with dark (\|z\| ≤ 3) | 331 | |
| **luminous companion** (z < −3) | **52** | 40 are flagged with or without the zero-point correction. Median frozen `candidate_score` 0.72, against 0.34 for consistent ones, so the model ranks them high. |
| r > 1 inconsistent (z > 3) | 16 | Median `candidate_score` 0.17; the model already distrusts them. |

- Among giants that keep m2_cal ≥ 1.4 Msun after the asteroseismic calibration (114 AstroSpectroSB1), 16 are flagged luminous and 4 r > 1.
- Of the 6 with m2_cal ≥ 2 Msun, one (**467187751983814272**, r = 0.72, z = −6.7) is flagged luminous.
- KIC 10267850 = 2127900555635640832: r = 0.99 (0.90–1.09), consistent with a dark companion. This is the same conclusion as the PROGRESS entry of 27 Nov.

**Pre-DR4 prediction (weak test):** the 52 luminous-flagged candidates have luminous, not dark, companions. Evidence would be a DR4 SB2 classification, or r < 1 again in DR4 with more data. The second is not independent of DR3, so it is a consistency check, not a test.

## Novelty

- The principle is classical. Arenou et al. 2023 used a1 − a0 for RX Cam with external RVs. Yamaguchi, El-Badry et al. 2024 (PASP 136, 084202; abstract read) fit flux ratios per object, combining AstroSpectroSB1 astrometry with new RVs.
- A DR3-only, population-wide version with full-covariance errors, used as a vetting flag for dark-companion candidates, was not found in a quick arXiv search. Recheck before claiming it.

## Limitations

- Small label sets: 9 wrong orbits, 5 dark companions.
- The ~10% difference from Gaia's AstroSpectroSB1 significance is unexplained. If Gaia's AstroSpectroSB1 errors are underestimated by that amount, z is inflated by ~10%.
- The C, H positions in `corr_vec` are well supported but not proven.
- A systematic error in Gaia's RV amplitude scale would bias r directly. None is seen in the dark-labelled systems, but n = 5.
