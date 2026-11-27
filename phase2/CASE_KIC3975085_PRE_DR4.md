# Case study: Gaia DR3 2073227344255464320 = KIC 3975085 = TYC 3136-301-1 (27 Nov 2026, before DR4)

**Status:** exploratory, post-freeze; dated predictions for DR4 below. Frozen file untouched.

## Why this star

- It is one of 28 candidates left after the giant-mass calibration and the a0/a1 luminous-companion cut: m2 ≥ 2 Msun, not flagged luminous. Here m2 is m2_dark for dwarfs and m2_cal for calibrated giants.
- It is the only one of the 28 with an **independent orbit**: Kepler pulsation timing (phase modulation) by Murphy et al. 2018 (MNRAS 474, 4322; VizieR J/MNRAS/474/4322, Table 2, single-pulsator binary).
- No dedicated paper. SIMBAD lists only catalogues and surveys: δ Sct, A9V.
- Not in El-Badry 2026 or Müller-Horn 2026.

## Two orbits compared

| | Kepler timing (Murphy+2018) | Gaia DR3 (Orbital) |
|---|---|---|
| P [d] | **921.3 ± 3.3** | 793.8 ± 20.3 (6σ off) |
| e | **0.175 ± 0.008** | 0.35 ± 0.05 (3σ off) |
| a sin i | **star: 1.791 AU** (893.8 light-seconds) | **photocentre: 1.235 AU** (a0 1.053 mas, ϖ 0.814 mas, i 72.8°) |
| mass function | **f(M) = 0.903 ± 0.013 Msun** | astrometric f_M = 0.457 Msun |
| quality | | significance 27.8, RUWE 2.75 |

- f(M) = (a1 sin i)³ / P² = 1.791³ / (921.3/365.25)² = 0.903 Msun, reproducing Murphy's value.
- **Companion mass:** with M1 = 1.6–1.8 Msun and Gaia's i = 72.8°, M2 = 2.66–2.80 Msun. Even at i = 90° it is ≈ 2.6 Msun.
- **Gaia's orbit is biased.** The period and eccentricity disagree with Kepler. The true period (921 d) is close to the DR3 baseline (~1,000 d), which plausibly explains the bias; this is not tested here. The orbit is therefore not "reproduced" in the preregistered sense, although the binary is real.

## What is the companion?

Other data (catalogue values):
- LAMOST (Frasca+2016): A9V, Teff 7546 K, log g 3.85, v sin i = 190 ± 54 km/s.
- Kepler rotation period 1.14 d (Nielsen+2013). With R ≈ 3.2 Rsun (KIC) this is ~140 km/s at the equator, consistent with v sin i, so it is probably the A star's own rotation.
- 271 Kepler flare candidates (Davenport 2016). Flares are unexpected for an A star and are often attributed to cool companions or contaminating stars; the papers on that question were not read.
- The nearest Gaia neighbour is 6″ away and 8.4 mag fainter, so contamination is unlikely to dominate.

Hypotheses:
1. **Luminous inner binary (hierarchical triple):** a tight pair of cool ~1.3 Msun stars orbiting the A9 star every 921 d. It is heavy but faint (~20% of the light). That fits:
   - the DR3 ratio a0/a1 ≈ 0.69, i.e. flux fraction β ≈ 0.19 for q ≈ 1.6, although DR3's a0 is biased;
   - the flares;
   - the absence of an obvious second spectrum, which the broad lines could hide.
2. **Dark companion of ≈ 2.6–2.8 Msun:** a mass-gap compact object. This needs a0 = a1, which DR3 does not show, but DR3's orbit is unreliable here.
3. **A single luminous main-sequence companion of ≥ 2.6 Msun** is disfavoured. It would outshine the A9 star (L ≈ 50 Lsun vs ~10–30 Lsun) and make the system bluer and brighter than observed.

## Dated predictions for Gaia DR4

- **P1 (orbit; AMENDED the same day, see the update below):** DR4 finds P between ~900 and ~1,010 d. Originally written as "921 ± 10 d, e = 0.17 ± 0.05", which overstated the precision. The DR3 period (794 d) will then be classed "not reproduced" (Y = 0) in the preregistered scoring, although the binary is real. This is a **known false negative of the benchmark**, stated now.
- **P2 (nature, hypothesis 1 favoured):** DR4's photocentre a0 sin i will be clearly smaller than Kepler's a1 sin i = 1.79 AU (expected ~1.2–1.4 AU, i.e. a0/a1 ≈ 0.65–0.8).
  - If DR4 instead gives a0 sin i ≈ 1.79 AU (ratio > 0.95), the companion is dark, and at ≥ 2.6 Msun it would be a mass-gap compact object worth immediate spectroscopic follow-up.
  - This test needs only DR4 astrometry plus the published Kepler orbit.
- **P3:** if DR4 publishes epoch RVs, K1 ≈ 20.8 km/s (Murphy+2018). A second set of lines may appear.

## Caveats

- M1 for a δ Sct subgiant is uncertain (1.6–1.8 Msun assumed). M2 changes by only ~0.15 Msun across that range.
- Murphy's orbit assumes the pulsation timing traces the A star alone; if the pulsator were in the inner pair, the interpretation changes.
- The flare interpretation was not checked against the literature on A-star flares.

## Update, 27 Nov 2026 (same day, still before DR4): our own Kepler and TESS analysis

Data: Kepler long cadence (15 quarters, 2009–2013, 5.9 MB from MAST) and TESS (TIC 184471433, verified in TIC v8.2 against the Gaia ID): SPOC sectors 14, 41, 54, 55; QLP sectors 81, 82.

1. **Pulsation timing reproduced, with a period discrepancy.**
   - In 10-d segments, the two strongest δ Sct modes (10.6134 and 7.6375 c/d) give time delays that agree (correlation 0.97), so the signal is light-travel time.
   - Joint fit of both modes with per-mode phase and frequency terms: **a1 sin i/c = 898 ± 10 s** (Murphy: 893.8). The orbit size is robust: a1 sin i = 1.79 AU.
   - Our fit prefers **P = 995 ± 4 d (formal; χ²/dof = 3.2) and e = 0.03 ± 0.02**, against Murphy's 921.3 ± 3.3 d and e = 0.175. Murphy's orbit held fixed fits our delays worse (χ²/dof = 10.8).
   - Kepler covers ~1.5 orbits, so the period depends on the method (we used 2 modes and least squares; Murphy used more modes and MCMC). **Unresolved; P is somewhere in ~920–1,000 d.**
   - f(M) = 0.74–0.90 Msun across the two solutions, so M2 ≳ 2.4–2.6 Msun either way.
2. **TESS does not extend the baseline.** Both modes are detected in every sector (1.1–3.0 ppt). But relative to the Kepler solution, the two modes' delays disagree by thousands of seconds across the 6–11 yr gaps, so the phase drifts are intrinsic, not orbital. Absolute phases cannot be tracked across the gaps with two modes.
3. **The 1.14-d signal** is a coherent, pure sinusoid: frequency stable over 4 yr, no sub-harmonic at 2.28 d (≤ 0.011 ppt, at the noise level), no harmonics, equal alternating minima. **No ellipsoidal signature of a tight inner binary.** It is most likely a g-mode of the hybrid A star (it shows g-modes at 2.4–2.84 c/d) or its rotation.
4. **No eclipses** (box search: best "signal" is a residual sinusoid; no 5σ dips).
5. **Two LAMOST epochs** (2012-06-17, 2017-06-12) fall at nearly the same orbital phase (0.99 and 0.97 on Murphy's ephemeris), so they are uninformative. The observed change of about −9 to −14 km/s is within 1–2σ of the predicted ±4 km/s.
6. **Gaia DR3 extras:** vbroad 203 ± 62 km/s; ESP-HS Teff 7690 K, log g 3.73; 22 RV transits consistent with constant (p = 0.34), as expected for a fast rotator with K ≈ 20 km/s. Gaia's binary-mass table (I/360) gives M1 2.12, M2 1.97 with the flux ratio fixed at 0.

**Net effect on the hypotheses:** none of the new data supports a *tight* inner binary (no ellipsoidal variation, no eclipses), although a wider or faint non-eclipsing inner pair is not excluded. The decisive DR4 test (P2: a0 sin i against 1.79 AU) is unchanged and does not depend on the period.
