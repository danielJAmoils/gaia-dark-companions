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

- **P1 (orbit):** DR4 finds P = 921 ± 10 d and e = 0.17 ± 0.05. The DR3 period (794 d) will then be classed "not reproduced" (Y = 0) in the preregistered scoring, although the binary is real. This is a **known false negative of the benchmark**, stated now.
- **P2 (nature, hypothesis 1 favoured):** DR4's photocentre a0 sin i will be clearly smaller than Kepler's a1 sin i = 1.79 AU (expected ~1.2–1.4 AU, i.e. a0/a1 ≈ 0.65–0.8).
  - If DR4 instead gives a0 sin i ≈ 1.79 AU (ratio > 0.95), the companion is dark, and at ≥ 2.6 Msun it would be a mass-gap compact object worth immediate spectroscopic follow-up.
  - This test needs only DR4 astrometry plus the published Kepler orbit.
- **P3:** if DR4 publishes epoch RVs, K1 ≈ 20.8 km/s (Murphy+2018). A second set of lines may appear.

## Caveats

- M1 for a δ Sct subgiant is uncertain (1.6–1.8 Msun assumed). M2 changes by only ~0.15 Msun across that range.
- Murphy's orbit assumes the pulsation timing traces the A star alone; if the pulsator were in the inner pair, the interpretation changes.
- The flare interpretation was not checked against the literature on A-star flares.
