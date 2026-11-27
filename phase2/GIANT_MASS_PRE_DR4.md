# Giant primary masses: asteroseismic calibration, written before Gaia DR4 (27 Nov 2026)

**Status:** exploratory and post-freeze. Not part of `PREREGISTRATION.md`; `predictions/dr3_frozen.csv` is untouched. Committed before the DR4 release, so the git history dates it.

**Per-candidate output:** `phase2/giant_mass_pre_dr4.csv` (1,344 rows, the preregistered secondary-test candidates), SHA-256 `793caa6d001461d09e49f2371f353072ffe8e478335eef52bb76c9570c773752`.
- Code: `src/gaiadc/giant_mass.py` (`PYTHONPATH=src python -m gaiadc.giant_mass`). Tests: `tests/test_giant_mass.py`.

## Why

The frozen primary mass `m1_ms` reads M1 off the main sequence at the star's absolute G magnitude. A giant is far brighter than a dwarf of the same mass, so its M1, and with it the dark-companion mass m2_dark, comes out too high. Gaia BH2's giant (measured 1.07 ± 0.19 Msun, El-Badry et al. 2023b) gets 2.02 from `m1_ms` and 2.60 from Gaia DR3 FLAME. 879 of the 1,344 secondary-test candidates (65%) are giants (`dm_ms` < −2), so the size of this bias decides how to read the secondary test (prereg Sect. 9.1).

## Truth sample

APOKASC-3 (Pinsonneault et al. 2025, ApJS 276, 69; VizieR J/ApJS/276/69, table 4).
- **Masses:** asteroseismic scaling-relation masses on the catalogue's base (Garstec+Mosser) scale (paper Sect. 3.3.1).
- **Sample used:** Gold and Silver stars only, where both Δν and ν_max are measured (Sect. 2.2), with Gaia parallax S/N > 10: **12,114 red giants** (6,770 RGB, 5,334 red clump).
- **Gaia match:** the table gives Gaia DR3 source_ids.
- **Independence:** the ν_max zero point is tied to Gaia radii at the few-percent level (Sect. 3.2). That cannot produce the factor-2 effects below.

## Result 1: both photometric mass methods overestimate giant masses about 2×

Median M_method / M_seis, with robust scatter (σ, dex) in brackets.

| Group | n | m1_ms (frozen) | FLAME |
|---|---|---|---|
| RGB | 6,770 | **1.67** (0.08) | **2.06** (0.18) |
| Red clump | 5,334 | **2.11** (0.12) | **2.17** (0.16) |
| log g 2.0–2.5 | 5,336 | 2.23 | 2.43 |
| log g 2.8–3.1 | 1,464 | 1.46 | 1.29 |
| log g 3.1–3.7 | 503 | 1.42 | 1.19 |
| dm_ms −5 to −4 | 1,595 | 1.54 | 1.60 |
| dm_ms −6 to −5 | 6,616 | 1.95 | 2.16 |

- The bias grows the more evolved the star is, and never falls below ~1.4× for any giant bin.
- FLAME is not a fix, and it is worse for the most luminous giants (×3 at log g < 2).
- BH2 is typical of the population, not an outlier.
- `m1_ms` is undefined (NaN) for about half the APOKASC giants, because they lie brighter than the dwarf table reaches at that M_G. The ratios above use the stars where it is defined, which are the same kind of star that gets a frozen m2_dark.

## Method: calibrated M1 for giants

For a candidate with `dm_ms` < −2, M1 is the median asteroseismic mass of its 50 nearest APOKASC-3 neighbours in a dereddened near-infrared colour–magnitude diagram (CMD). The 16th–84th percentile of those 50 masses is its uncertainty. Stars with `dm_ms` ≥ −2 keep the frozen `m1_ms` exactly.
- **CMD:** M_Ks against (J − Ks)₀, from 2MASS, with distances from the Gaia parallax (the orbital-solution parallax for candidates).
- **Extinction, star by star, using RJCE:** A(Ks) = 0.918 (H − W2 − 0.05), with E(J − Ks) = 1.5 A(Ks) (Majewski et al. 2011 Eq. 1; Zasowski et al. 2013 Eq. 1, WISE version). Negative values are clipped to 0.
- **Why infrared:** 469 of the 879 giant candidates have no GSP-Phot extinction, so their optical CMD positions are wrong. In the optical CMD, 136 such red, reddened giants fell outside the calibration; in the IR CMD, 132 of them fall inside.
- **Photometry:**
  - The identities come from Gaia's own cross-match tables (`gaiadr3.tmass_psc_xsc_best_neighbour`, `gaiadr3.allwise_best_neighbour`).
  - The photometry comes from IRSA (`fp_psc`, `allwise_p3as_psd`), by 3″ cone at J2000, keeping only rows whose designation equals Gaia's best-neighbour ID.
- **Colour weight:** chosen by cross-validation. 1 mag of (J − Ks) counts as 5 mag of M_Ks; weights from 3 to 20 change the scatter by less than 0.003 dex.
- **Coverage:** a candidate counts as "calibrated" if its 50th-neighbour distance is ≤ 0.44. That is the 99th percentile of the same distance for the reference stars themselves.

## Validation

- **Cross-validation:** 20% of APOKASC-3 held out.
  - Median predicted/true mass 1.009; scatter 0.087 dex (about 22%). In the optical CMD: 0.997 and 0.094 dex.
  - The true mass lies inside the 16–84% band 65% of the time (nominal 68%), so the quoted ranges are realistic.
- **RJCE sanity check:** in the Kepler field the median A(Ks) is 0.05, against a median GSP-Phot A_G of 0.33. The ratio of 0.15 matches a standard extinction law (~0.14). There is no trend with W2 brightness down to W2 = 6.
- **Gaia BH2:** calibrated M1 = **1.18 (1.06–1.39) Msun**, against 1.07 ± 0.19 measured; frozen 2.02. In the optical CMD it is 1.30 (1.07–1.64).
- **Gaia BH1** is a dwarf (dm_ms = −0.10) and is unchanged at 0.98.
- **Optical vs infrared:** the two calibrations agree on giant-candidate M1 to 3% in the median (scatter 0.063 dex).

## Result 2: what happens to the secondary-test candidates

| `giant_status` | n |
|---|---|
| dwarf_unchanged (dm_ms ≥ −2) | 461 |
| no_dm_ms_unchanged (colour outside the dwarf table) | 4 |
| giant_calibrated | 724 |
| giant_outside_coverage (mostly blue evolved F stars, (Bp−Rp)₀ < 0.9, which red-giant asteroseismology does not cover) | 129 |
| giant_no_ir_photometry | 26 |

Giant candidates that keep m2_dark ≥ 1.4 Msun with the calibrated M1. The range in brackets uses the 16% and 84% M1.

| | n | m2 ≥ 1.4 | m2 ≥ 2 | m2 ≥ 3 |
|---|---|---|---|---|
| Frozen (all giants) | 879 | 879 | 131 | 3 |
| Calibrated, all giants | 879 | **293** (133–465) | 21 | **0** (0 at the 84% M1) |
| Calibrated, in coverage only | 724 | **254** (117–379) | 20 | 0 |

- **About two-thirds of the giant "≥ 1.4 Msun dark companions" are explained by an inflated M1.** Their companions are consistent with ordinary stars of ≲ 1.4 Msun. Such stars are far fainter than a giant, so they do not shift the photocentre, and the astrometry cannot tell them from a dark object.
- **None of the 3 giant candidates at ≥ 3 Msun stays there.** All drop to 2.3–2.6 Msun. The frozen sample has no robust black-hole-mass companion around a giant.
- The ≥ 2 Msun giant list falls from 131 to 21. These are the giants worth following up, listed in the CSV by `m2_cal`.

## What this means for DR4 scoring (exploratory; not a change to the preregistered analysis)

- The preregistered secondary outcome Y2 uses the frozen M1 method for the DR4 orbit too. A giant with an ordinary companion can therefore count as Y2 = 1, and Y2 measures "the orbit and its mass function reproduce", not "the companion is compact".
- When reporting the Sect. 9.1 giant/dwarf split, we will also report, as exploratory, Y2 recomputed with `m1_cal` for the `giant_calibrated` stars. The rows and M1 values are fixed by the CSV above, before DR4.
- DR4 cannot test these masses directly. The note's value is that the correction was fixed before DR4 orbits were seen.

## Limitations

- **Kepler-field population:** APOKASC-3 is mostly thin disk. A candidate whose age or metallicity differs from its CMD neighbours gets a biased M1. The kNN uses no metallicity.
- **Stars outside coverage:** blue evolved stars and the 26 without IR photometry are not calibrated. Their `m1_cal` values in the CSV are extrapolations.
- **The "dwarf" bin (−2 ≤ dm_ms < 0) is not corrected.** It contains subgiants, whose M1 is also somewhat inflated, but APOKASC-3 has almost no stars there (22 at dm_ms −3 to −2).
- **13 giant candidates have W2 < 6** (possible saturation); the effect on RJCE was not tested at those magnitudes.
- **A luminous companion** adds light and makes both the frozen and the calibrated CMD positions too bright. The correction assumes all the light comes from the giant.
- **Post-hoc choices:** k = 50 (insensitive between 20 and 100); the colour weight and coverage threshold were chosen by cross-validation and from the reference distribution, as described above; the switch from the optical to the IR CMD was made after seeing the extinction problem.

## Has this been done before?

- Not checked systematically.
- It is widely known that main-sequence and isochrone masses for giants are uncertain. FLAME's documentation warns about evolved stars (not re-read for this note).
- A population calibration of the DR3 dark-companion mass function against asteroseismic masses was not found in the papers in `papers/`. Recheck before claiming it in a paper.
