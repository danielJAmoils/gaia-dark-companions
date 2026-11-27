# Archival-RV test of the frozen candidates, written before Gaia DR4 (27 Nov 2026)

**Status:** exploratory and post-freeze. Not part of `PREREGISTRATION.md`; `predictions/dr3_frozen.csv` is untouched. Committed before the DR4 release, so the git history dates it.

**Per-object verdicts:** `phase2/rv_archival_pre_dr4.csv`, SHA-256 `bb5515e5683b355c32d5369bc4c2be68e8fbe0b70f35476dd4bd17dd8c5b06af`.
- 145 frozen candidates have archival RVs; 139 are `in_primary_analysis`.
- Code: `src/gaiadc/rv_archival.py`. Tests: `tests/test_rv_archival.py`.

## What was done

- **Data:**
  - APOGEE visits from SDSS DR19 `mwm_apogee_allvisit` (SDSS-IV DR17 plus SDSS-V, MJD 55844–60120), matched by `gaia_dr3_source_id`;
  - LAMOST DR7 low-resolution stellar spectra (VizieR V/156/dr7slrs, Harvard mirror), 3″ cones.
  - Noise floors are added in quadrature: 0.5 km/s for APOGEE, 5 km/s for LAMOST. Each survey gets its own velocity zero point.
- **Prediction:** each DR3 orbit, assuming a dark companion (photocentre = star), predicts the star's RV curve.
  - For `Orbital` solutions the sign of the curve is unknown (Halbwachs et al. 2023, App. B), so both signs are tried.
  - For `AstroSpectroSB1`, ω₁ = atan2(C, H) fixes the sign.
- **Test:** a constrained joint fit of the RVs, with the DR3 orbit as a Gaussian prior (Monte Carlo over the DR3 errors, drawn independently).
  - **inconsistent:** p < 10⁻³.
  - **supported:** consistent, the prediction is sharp (fewer than 10% of DR3 draws would also fit flat RVs), the RVs vary (constant rejected at p < 10⁻³), and there are ≥ 3 independent epochs.
  - **K-free diagnostic:** fit the amplitude with the DR3 shape fixed (k_ratio = K_fit / K_pred).
- **Validation:**
  - **Physics:** units, Kepler and Thiele-Innes round trip; injection-recovery (true orbits supported, 1.5× period inconsistent, in ≥ 90% of trials).
  - **Known systems:** BH2 predicted K = 24.9 km/s vs 25.23 measured, and ω₁ = 133.4° vs 130.9° measured (El-Badry et al. 2023b). BH1 predicted K = 85 km/s vs 66.7 measured (DR3 a0 is high, 3.00 vs 2.67 mas); its ω agrees modulo 180°.
  - **Labelled orbits:** all 6 "supported" are reliable. The single reliable orbit flagged "inconsistent" is an SB2, whose companion is luminous, so it correctly fails the dark-companion test. **No labelled wrong orbit was caught:** of 7, 3 are uninformative and 4 have too few RVs. Power to catch wrong orbits is therefore not demonstrated.
- **Disclosure:** the ≥ 3 independent-epoch rule was added after seeing one labelled wrong orbit (3664684869697065984) "supported" by two epoch groups. The rule is principled, but it is post hoc.

## Predictions (in `rv_prediction`)

| Prediction | Sources | Meaning |
|---|---|---|
| Y = 1 | 8 "supported" | DR4 will confirm the orbit |
| Y = 0 | 1367630085126769408, 3224857231923541504 (both AstroSpectroSB1) | the RVs are anti-phased with the DR3 orbit, so the orbit is wrong |
| Y2 = 0 | 2129927539681151872 | the DR3 dark-companion orbit is inconsistent with the RVs |
| "companion not dark" | 2069577481034003456, 2259381809648968320, 3369528356272086528 | the star moves 3–4× more than a dark companion allows, pointing to a luminous companion or an inner binary. **DR4 astrometry may still confirm these orbits**, because astrometry cannot tell a luminous companion from a dark one. These are impostors that DR4 alone would miss. |

**Scoring after DR4:** report the accuracy of the Y = 1 and Y = 0 predictions, per object. With 10 scorable predictions this is descriptive, not a significance test.

## Has this been done before?

Literature search on 27 Nov 2026 (two searches; not exhaustive):
- **Bashi et al. 2022** (MNRAS 517, 3888; arXiv:2207.08832) compared single LAMOST DR6 and GALAH DR3 RVs with the velocities predicted by Gaia DR3 **spectroscopic (SB1)** orbits. That is the same idea, for a different solution type.
- **Liu & Gu 2026** (arXiv:2602.05421) found 16 LAMOST stars with ≥ 20 epochs and long-term RV trends that have Gaia DR3 NSS orbits; the orbits were consistent.
- **El-Badry et al. 2024 and 2026, and Simon et al. 2026** tested compact-object candidates with **new** follow-up RVs, not archival ones.
- **Not found:** a systematic archival-RV test of the astrometric dark-companion candidates, the use of SDSS-V APOGEE epochs, or a dated pre-DR4 prediction. The method itself is not new; this application appears to be.

## Amendment, 27 Nov 2026 (still before DR4): hot-star RVs

**What was found.** After the predictions above were committed, a follow-up of 3369528356272086528 found 12 APOGEE RVs jumping by up to 71 km/s in one day.
- No circular orbit with a period of 0.3–60 d fits better than pure noise: best rms 10.4 km/s, against a median of 11.0 km/s for noise.
- The star is an A0-type star (Teff_GSP-Phot ≈ 9,800 K). In the H band such stars show mainly broad hydrogen lines, and pipeline RVs for them are unreliable, worse when the star rotates fast.
- Across all verdicts, every "inconsistent" source is hot (Teff 6,100–10,200 K) and every "supported" source is a cool giant (4,700–5,100 K). That is a measurement selection effect, not astrophysics.

**Change.** Sources with Teff_GSP-Phot > 7,000 K, or dereddened Bp−Rp < 0.45 where Teff is missing, have their predictions **withdrawn**: 1367630085126769408, 2069577481034003456, 3224857231923541504 and 3369528356272086528.
- The original verdicts stay in `rv_archival_pre_dr4.csv` and are unchanged.
- The amended file is `phase2/rv_archival_pre_dr4_amended.csv`, SHA-256 `0d3a6ed0b12f37fa412294d06a40a430f3f13d1daf1a3ed8a9f79f93c3c01fdd`.
- After DR4 both versions will be reported. The 7,000 K threshold was chosen after seeing this pattern, so it is post hoc.

**Remaining scorable predictions:**
- Y = 1 for the 8 "supported" cool stars;
- Y2 = 0 for 2129927539681151872 (6,119 K, caveat);
- "companion not dark" for 2259381809648968320 (6,671 K, caveat).
