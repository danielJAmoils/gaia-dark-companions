# Exploratory X-ray hypothesis, written before Gaia DR4 (26 Nov 2026)

**Status:** exploratory and post-freeze. This is **not** part of the preregistration in `PREREGISTRATION.md`, and it does not alter `predictions/dr3_frozen.csv`. It is committed before the DR4 release (2 Dec 2026), so the git history dates it. It will be reported as a pre-DR4 exploratory test, not a preregistered one.

**Flags:** `phase2/erass3_flags_pre_dr4.csv`, SHA-256 `aebb5949ec052e898e63af229397d2053cc0bb347f53b6467db7470b6eb20d42`.
- Rows: the 1,401 frozen candidates (DR3 m2_dark ≥ 1.4 Msun, not vetoed).
- Columns: eROSITA-DE DR2 (eRASS:3) coverage, detection and 0.2–2.3 keV flux, or the 3σ upper limit.
- Code: `src/gaiadc/triage_erass3.py`.

## Hypothesis

Among `in_primary_analysis` frozen candidates inside the eROSITA-DE footprint (714 sources, 37 detected), an X-ray detection predicts that the DR3 orbit is **less** often confirmed by DR4 (Y = 1), after controlling for brightness, distance and orbit significance.

**Mechanism:**
- The detections have log Lx/Lbol between −5.8 and −3.4, which is coronal emission from an active star.
- Activity at this level needs fast rotation. Orbital periods of 180–2,000 d cannot spin up the star through tides, so the rotation points to youth or to a hidden close inner binary (a hierarchical triple).
- Simon et al. (2026) find that most refuted DR3 candidates are real binaries whose Gaia periods are wrong.
- Pre-DR4 hint: both labelled candidates detected here (5839182174066052224 and 6281177228434199296) are refuted orbits.

**Confound:** detection is flux-limited. Detected candidates are brighter (median G 10.2 vs 12.8), closer (median parallax 2.04 vs 0.66 mas) and more significant (median log significance 1.58 vs 1.23). All of these independently favour confirmation, so a raw comparison is not informative.

## Test (fixed now)

Logistic regression of Y on `detected` + log10(`significance`) + G + log10(parallax), fitted to the 714 sources. The outcome Y is the preregistered primary outcome (3σ), computed by `dr4_runner`.
- **Supported** if the `detected` coefficient is negative, with one-sided p < 0.05 (likelihood-ratio test).
- **Also reported:**
  - the raw confirmed fractions;
  - the same model with Y2 as the outcome;
  - the same model on detected sources with log10(Lx/Lbol) as a continuous predictor;
  - the result with the ~2–3 expected chance X-ray matches in mind.
- **Calibration and power** (simulations with the same confound, n = 714; `tests/test_triage_erass3.py`):
  - With no effect, the false-positive rate is 7% over 200 simulations, consistent with 5%.
  - With ~23 detections, power is 0.29 at odds ratio 0.61, 0.61 at odds ratio 0.37, and 0.91 at odds ratio 0.22. With 37 detections it is somewhat higher.
  - Only a strong effect will reliably show. A null result will be reported as a null, not as evidence against the mechanism.

**Not tested here:** X-ray limits as constraints on accretion onto the dark companion. The eRASS:3 limits are shallow: median L_X < 8e30 erg/s, log Lx/Lbol < −4.0. For Gaia BH2, for example, the limit is L_X < 5e30 erg/s. Whether limits like these constrain wind-fed accretion needs an accretion model, which has not been built. For now they serve as an activity screen.
