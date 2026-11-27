# Wind accretion vs the eRASS:3 limits: how deep would X-ray data need to be? (27 Nov 2026, before DR4)

**Status:** exploratory phase-2 modelling. Not a DR4 prediction; `predictions/dr3_frozen.csv` is untouched.
- Per-candidate output: `phase2/wind_accretion_pre_dr4.csv` (714 eRASS:3-covered candidates), SHA-256 `a2c619205b8c59f6fce47ce5498f20c0e9f593336868f4b40d81278dbe0301ff`.
- Code: `src/gaiadc/wind_accretion.py` (`PYTHONPATH=src python -m gaiadc.wind_accretion`). Tests: `tests/test_wind_accretion.py`.

## Question

Most secondary-test candidates have no X-ray detection in eRASS:3. Their limits (median L_X < 9 × 10³⁰ erg/s, 0.2–2.3 keV) were called "shallow". This note turns "shallow" into a number: if the dark companion were a black hole, neutron star or white dwarf feeding on the luminous star's wind, how bright would it be, and by how much would the limits have to improve?

## Model (each formula read in the cited PDF unless marked)

1. **Wind.**
   - Giants: Reimers mass loss, Ṁ_w = 4 × 10⁻¹³ β_R (L/L☉)(R/R☉)(M/M☉)⁻¹ M☉/yr, with β_R = 0.1 for the RGB (Rodriguez et al. 2024 [R24], Eq. 3).
   - Dwarfs: the solar 2 × 10⁻¹⁴ M☉/yr ([R24]).
   - Wind speed: [R24] use v_w = v_esc (their Eq. 4). Red-giant winds are much slower: < 10 km/s near the RGB tip and terminal speeds up to ~20 km/s (Pacucci & Loeb 2022, citing Yasuda+2019 and El Mellah+2020; **those two were not read**). Because the answer depends steeply on v_w, we report a **critical wind speed** rather than choosing one value.
2. **Capture**, Bondi–Hoyle–Lyttleton ([R24] Eq. 1):
   - Ṁ = 4πG²M²ρ / v_rel³, with ρ = Ṁ_w / (4π d² v_w).
   - We use v_rel² = v_w² + v_orb² (the companion moves through the wind), where [R24] use v_rel = v_w.
   - 1/d² is averaged over the eccentric orbit: ⟨1/d²⟩ = 1/(a²√(1−e²)).
   - Capped at Ṁ_w. In every constraining case below the capture radius 2GM/v_rel² is smaller than the orbit, so the BHL formula applies there.
3. **Mass lost on the way in.** In hot flows most inflowing gas is blown out again, Ṁ(r) ∝ r^0.5 ([R24] Eq. 6, citing Yuan et al. 2012). Only (10 R_s / R_acc)^0.5 reaches a black hole. Whether the same happens around a neutron star or white dwarf is not established, so we show both cases: no loss, and the same r^0.5 loss down to the stellar surface.
4. **Radiation.**
   - **Black hole:** hot-flow efficiency from Xie & Yuan 2012 [XY12], Eq. 11 and Table 1: ε = ε₀ (Ṁ/Ṁ_c)^a, Ṁ_c = 10⁻² Ṁ_Edd, Ṁ_Edd = 10 L_Edd/c². δ = 0.5 by default, δ = 0.1 also checked.
   - **Neutron star / white dwarf:** gas hits a surface, so L = GMṀ/R. We take R = 12 km for a neutron star, and for a white dwarf the Nauenberg mass–radius relation (written from memory; it reproduces Sirius B to 10%).
   - All of L is put into the eROSITA band. That is an upper bound, so the "eROSITA cannot see it" conclusions are conservative.
5. **Inputs per candidate.**
   - M1 and m2: the calibrated values (`phase2/giant_mass_pre_dr4.csv`) for calibrated giants, the frozen values otherwise.
   - L: from G with a bolometric correction (triage_erass3).
   - Teff: GSP-Phot (445 stars), else from dereddened colour (269); R from L and Teff.
   - Orbit: a from Kepler's third law, e from DR3.
   - Limit: the eRASS:3 0.2–2.3 keV upper limit, or the detected L_X for detections, since accretion cannot exceed what was seen.
   - Companion type by m2: < 1.35 M☉ white dwarf, 1.35–2.5 neutron star, > 2.5 black hole.

## Validation on Gaia BH1 and BH2

- **Agrees with [R24]:**
  - inflow reductions 0.0087 (BH1) and 0.0033 (BH2), against their 0.009 and 0.003;
  - Ṁ_Edd = 2.2 × 10⁻⁷ M☉/yr for 10 M☉, against their "≈ 2 × 10⁻⁷";
  - the [XY12] low-rate branch equals [R24] Eq. 7.
- **[R24] Eq. 5 normalisation:** exact arithmetic gives 6.1 × 10⁻¹⁹ where the paper writes 10⁻¹⁸ (checked by hand), so the paper rounds up.
- **Discrepancy found in [R24]:** their quoted horizon rates (BH1 ≈ 5 × 10⁻¹² Ṁ_Edd, BH2 ≈ 5 × 10⁻⁹) are ~10–40× higher than their own Eq. 5 implies with v_w = v_esc. Our BH2 flux (1 × 10⁻¹⁸ at v_esc, 3 × 10⁻¹⁷ at v_esc/2) lies inside their 10⁻¹⁸–10⁻¹⁶ range. BH1 (7 × 10⁻²⁴ at v_esc) is ~10× below their lower edge. We follow their equations, not their quoted intermediate numbers. Both systems are far below the Chandra limits, as observed.

## Results (714 candidates covered by eRASS:3)

"limit/pred" is how much brighter than the prediction the eRASS:3 limit is, for v_w = v_esc. "v_crit" is the fastest wind for which the system would have been detected; slower winds give more X-rays.

| Hypothesis | Group | n | limit/pred at v_esc (median) | v_crit, median | Detectable if winds ≤ 20 km/s |
|---|---|---|---|---|---|
| Black hole (any candidate; [XY12] δ = 0.5 / 0.1) | calibrated giants | 382 | 10^6.7 / 10^7.3 | 0 (none) | none; still 10^2.4 short at v_w = 20 km/s |
| Neutron star, no inflow loss | dwarfs | 247 | 10^3.8 | 50 km/s | (dwarf winds are ~400–600 km/s, so not relevant) |
| Neutron star, no inflow loss | calibrated giants | 146 | 10^0.1; **63 detectable even at v_esc** | 221 km/s | **146 of 146** |
| Neutron star, r^0.5 inflow loss | calibrated giants | 146 | 10^2.8; 0 at v_esc | 16 km/s | 54 of 146 (105 if ≤ 10 km/s) |
| White dwarf, no inflow loss | calibrated giants | 236 | 10^2.6 | 41 km/s | 225 of 236 |
| White dwarf, r^0.5 inflow loss | calibrated giants | 236 | 10^4.0 | ~0 | 3 of 236 |

**What this says, in numbers:**
1. **Black holes are invisible to eROSITA** (and to Chandra) through wind accretion. The limits are ~7 orders of magnitude too shallow at v_esc for the giants (~11 for the one dwarf case) and ~2.4 orders too shallow even for 20 km/s winds. A non-detection says nothing about a black-hole candidate.
2. **Dwarfs say nothing either.** A companion would be seen only if the dwarf's wind were slower than ~50 km/s, and dwarf winds are about ten times faster.
3. **Giants with neutron-star-mass companions are the one place where eRASS:3 bites, conditionally.**
   - If gas reaches the neutron-star surface at the Bondi–Hoyle rate, 63 of 146 should have been detected even with winds at the escape speed, and all 146 with realistic slow giant winds.
   - Six of them are detected, all at coronal L_X/L_bol (every eRASS:3 detection among these candidates, 37 in all, is in the coronal range), and the model is compared with the detected L_X. So at least one of these must be true:
     - the companions are not neutron stars (most likely ordinary stars, which fits the asteroseismic mass calibration);
     - neutron-star accretion is suppressed, by a magnetic propeller or by the hot flow losing mass on the way in;
     - giant mass-loss rates are well below Reimers.
   - With the black-hole-style inflow loss, the constraint survives only for winds ≲ 16 km/s (54 of 146 at ≤ 20 km/s).
4. **White dwarfs around giants** would be seen only for slow winds and only if gas reaches the surface at the full rate.

## Limitations

- Reimers mass loss is calibrated on luminous giants. For lower-RGB stars (log g ≈ 2.5–3) it is uncertain by a factor of several. A 5× lower Ṁ_w (β_R = 0.02) leaves 17 of 146 neutron-star cases detectable at v_esc, and all 146 at ≤ 20 km/s (no inflow loss).
- The wind speed at the companion's position, not at the stellar surface, is what matters; giant wind speeds were taken from a secondhand citation.
- The neutron-star propeller depends on the unknown spin and magnetic field and is not modelled. The neutron-star numbers are upper limits.
- The bolometric-to-band fraction is set to 1, so all predictions are upper bounds.
- Teff comes from colour for 269 stars, and the colour–Teff relation is a dwarf relation even for giants (a ~100–200 K bias, giving a 10–20% error on R).
- The 1.35 / 2.5 M☉ type boundaries are a convention.

## Has this been done before?

- [R24] did it for BH1 and BH2 individually. The other dormant-BH searches in `papers/` give no wind-accretion predictions for a sample.
- No sample-level eROSITA wind-accretion test of the Gaia astrometric candidates was found (see the eROSITA searches in `papers/REFERENCES.md`).
- Recheck before claiming novelty.
