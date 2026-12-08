# Progress log

Newest session at the top. Each entry records what was done, the decisions
and why, and the next steps.

---

## 2026-12-08: ESA DataLink back -> epoch-astrometry fitter VALIDATED; profile likelihood for at-risk BHs; showcase figure
- Archive status 8 Dec: ESA TAP 200, ESA data server 200 (anonymous CSV), ARI 200, ESO 307 (https redirect), CDS down.
- scripts/dl_epoch_astrometry.py: plain-HTTP CSV DataLink download (astroquery authenticated route hung; VOTable +
  DATA_STRUCTURE gave HTTP 500); CCD arrays "(v1, ...)" parsed to 2-D columns. Column names match the DR4 data model.
- VALIDATION (blind period search, gaiadc.epoch_fit) vs DPAC NSS: BH1 P 185.29 vs 185.33, a0 2.733 vs 2.696, e 0.52 vs
  0.47, i 128.9 vs 125.6; BH2 1277.7 vs 1276.9, a0 3.681 vs 3.689, e 0.518 vs 0.520, i 34.5 vs 34.6; BH3 4200 +/- 123
  vs 4143 +/- 96, a0 27.20 vs 26.89, e 0.729 vs 0.726, i 110.5 vs 110.5. All |z| < 0.9. High-risk BH6/BH23/BH5 also
  reproduced (|z| < 0.6).
- Profile likelihood in period (epoch_fit.profile_period_fm; scripts/profile_bh_epoch.py; Delta chi2 < 4 with fit
  jitter): BH6 (P/T 1.56) P 2460-3700 d, f_M 8.0-15.0 (formal 9.7 +/- 1.5: the period degeneracy allows ~50% higher
  f_M; still a BH); BH23 P 1990-2330, f_M 7.0-8.2 (its large formal error is parallax-driven); BH5 well constrained
  (coarse grid). BH3: astrometry-only best P 4200 d; at the RV-anchored 4400 d Delta chi2 = 2.3 (consistent). Along
  the profile, P +4.8% -> a0 +3.7% -> f_M +2%: d ln a0 / d ln P = 0.78, the same Kepler-like degeneracy measured
  statistically from DR3 -> DR4 (0.72-0.79).
- figures/rv_dark_showcase: (a) El-Badry's 1801110822095134848 (K 17.7 vs K_dark 17.8), (b) new 4600723410759259264
  (ratio 1.20 +/- 0.18, M2 1.78), (c) validation on 160 luminous + 15 known dark.

## 2026-12-07 (early morning): epoch-RV dark test without the summary gate (scripts/rv_dark_fit.py on 10,988 more)
- 435,095 epoch-RV rows for 10,979 sources in 1,401 s; 6,879 more with >= 8 valid RVs -> 12,114 fitted in total
  (data/dr4/rvscreen/all_fit.parquet). Ratio < 0.3: 1.4%; 0.7-1.3: 59%; > 1.3: 29% (fainter, noisier additions).
- Known dark objects now fitted: 22 (was 11); 86% within 2 sigma of ratio 1; z-spread ~1.5 -> per-star K errors are
  under-stated for few valid RVs; outliers 1581117310088807552 (3.9 +/- 0.6, 9 RVs), BH1 (-2.6 sigma).
- Candidate cut (low-mass host M1 <= 1.1, >= 15 valid RVs, |ratio-1| < 2 x 1.5 x err, M2_rv_lo >= 1.25, P < 1.5 T4):
  9 pass; 5 KNOWN recovered (Gaia BH1, El-Badry 1801110822095134848, ultramassive WD 6475655404885617920, Kadlec's
  2828547783337411200 and 3798169910636154368). Not in ADS full text or SIMBAD: 640467657778921728 (G 13.1, P 2370 d
  = 1.18 T4, e 0.64, M2_rv 2.46 [lo 2.01], ratio 1.41 +/- 0.21: luminous not excluded; P/T4 > 1 risk),
  4600723410759259264 (1.78 [1.49]), 5870509841674585472 (1.58 [1.30]), 3091265538355830144 (1.56 [1.26]).
  640467657778921728 and 4600723410759259264 had DR3 orbits CONFIRMED by DR4 in the preregistered scoring (Y = 1);
  their frozen DR3 m2_dark (1.30, 1.38) was just below the 1.4 Msun secondary-test threshold.
- Output: data/dr4/rvscreen/ns_candidates_v2.csv.

## 2026-12-07: ADS novelty search (scripts/ads_novelty.py; token in .env, never printed; output data/ads_novelty.txt)
- (i) DR3->DR4 prospective vetting test: only Arenou+2026 (known). Ours stays new.
- (ii) DR3 NSS uncertainties: Nagarajan+2024 (PASP 136, 094203) already found ORBIT-SOLUTION PARALLAX errors
  under-stated x1.3 (G > 14) to x1.7 (G 8-14) and acceleration solutions x2-3; An+2025 (ApJS 280, 61) acceleration
  terms "modestly underestimated". Our result (P, a0, f_M errors vs DR4; P/T and significance dependence; Kepler
  degeneracy) EXTENDS these; must cite both. Not a bare "errors are underestimated" claim.
- (iii) a0/a1 / flux ratio: Bailer-Jones 2026 (A&A 708, A249) component masses from astrometry + Gaia photometry
  (mass-flux relation), Seeburger+2026 APOGEE; our RV-based dark test is different but related: cite.
- (iv) pulsation timing x Gaia: no direct sample-level DR3/DR4 comparison found beyond Dholakia (known).
- (v) giant-mass bias: only object-level asteroseismic masses (Hey+2025 BH2/BH3; Valle+2025); sample-level bias
  not found.
- (vi) eROSITA x Gaia dormant binaries: nothing (Pacucci Chandra BH3 proposal only). X-ray census stays open.
- (vii) KIC 3975085 / KIC 10267850 full text: 0 hits. Candidate IDs 4600723410759259264, 5870509841674585472,
  3091265538355830144, 5256805503783961472, 4060423843624457728 full text: 0 hits.
- B1 long-period / Kepler-degeneracy f_M robustness: nothing direct. B2 DR4 parallax zero point: no dedicated paper
  (Wen+ LB-1 tentative value only). B3 Gaia epoch RVs as a dark-companion test: 0 hits (Kadlec's Zenodo notes are
  not in ADS; DPAC used epoch RVs only to verify BH candidates). B4 DR4 BH X-ray: theory papers only.
- Context: Shariat+2026 (arXiv:2610.00454) predict 300-650 Gaia NS candidates in DR4 (NS mass peak ~1.3, visible
  star ~0.85 Msun); Nelemans+2026 WD-NS candidates via an astrometric companion mass function.

## 2026-12-07: completeness check of the epoch-RV dark test against KNOWN dark companions
- Traced El-Badry+2026 dark_ok=1 labels, the 26 DPAC solid BHs, KIC 10267850 and our mass-gap lead through each stage.
  Every FITTED known dark object is dark-consistent (BH2 0.99, 1801110822095134848 0.99, 6328149636482597888 0.99,
  465093354131112960 1.03, 1028887114002082432 1.09, 2397135910639986304 0.84, KIC 10267850 1.00, BH17 0.81; low:
  BH1 0.62 +/- 0.15, 1694708646628402048 0.67 +/- 0.22); none falsely flagged luminous.
- But COMPLETENESS was poor: ~22 El-Badry dark companions (G 13-14.9) were dropped by the "usable" gate, which used
  AllSourceRvs SUMMARY statistics (already shown unreliable for faint stars); the mass-gap lead too (its manual
  valid-transit fit gave 0.87 +/- 0.16). Combined AstroSpectroSB1 solutions are excluded by design (K is in the
  solution; covered by the a0/a1 check). Most DPAC BHs are G >= 15 or have too few valid epoch RVs.
- Fix: rerun on all remaining candidates and decide usability from the VALID epoch RVs (n_valid >= 8); running.

## 2026-12-07 (late night): DR4-wide epoch-RV dark test, FULL RUN (5,450 usable; 5,318 with epoch RVs; 1,222 s)
- 5,235 unique sources fitted (duplicate main-table rows removed). K_obs/K_dark: < 0.3 2.0% (orbit / parallax wrong),
  0.3-0.7 11.6%, 0.7-1.3 79.1%, 1.3-2 6.6%, > 2 0.7%.
- INTERPRETATION LIMIT: for giant hosts (89%) a 1-2 Msun MS companion is negligible light -> ratio ~1 regardless.
  For F/A "dwarf" hosts (dm_ms ~ -1.2, M1 1.5-2.4) the 168 "dark, M2_rv_lo >= 1.3" are consistent with HIERARCHICAL
  TRIPLES (inner M/K-dwarf pair = few % of the light; median ratio 1.10), the Shahaf+2023 class III / El-Badry+2024
  contaminant. The test only has teeth for LOW-MASS hosts (M1 <= 1.1), where any stellar companion(s) of >= 1.3 Msun
  would be bright.
- Low-mass hosts: 46 fitted, 19 dark-consistent and precise (ratio 0.75-1.25, err < 0.15); 13 with M2_rv >= 1.3.
  EXTERNAL VALIDATION: 1801110822095134848 = El-Badry+2026 Table 3 confirmed dark companion (their joint M2 ~1.35):
  ours 1.39 (lo 1.31); 6475655404885617920 = ultramassive WD (Yamaguchi+2024; El-Badry M2,min 1.63): ours 1.49.
  2828547783337411200 and 3798169910636154368 = Kadlec (Zenodo 24805011, 4 Dec) targets: ALREADY CLAIMED.
- NEW (not in SIMBAD, web, El-Badry+2024 NS PDF, Shahaf+2023/2024 PDFs, our lists): 4600723410759259264 (G 12.8,
  P 1640 d, e 0.79, M2_rv 1.78, lo 1.49; had a DR3 orbit), 5870509841674585472 (G 13.3, P 137 d, i 30, 1.58 / 1.30),
  3091265538355830144 (G 13.2, P 1460 d, 1.56 / 1.26). Also 6882718253283853952 (P 8760 d = 4.4 T4: unreliable) and
  3495404982901948416 (Muller-Horn MS list; 1.23 / 1.20). NS-range dark-companion CANDIDATES around Sun-like stars;
  need spectroscopy (single-lined, M1) like El-Badry's.
- Output: data/dr4/rvscreen/full_fit_dedup.parquet, ns_candidates_lowmass_hosts.csv.

## 2026-12-07 (night): DR4-wide dark-companion test with Gaia's own epoch RVs (scripts/rv_dark_screen.py, rv_dark_fit.py)
- Idea: K_obs (fixed-shape fit to VALID DR4 epoch RVs) / K_dark (from a0, i, P, e, plx with zp -0.045): ~1 dark,
  >> 1 luminous (photocentre orbit smaller than the primary's), << 1 wrong astrometric orbit / parallax. Targets the
  NS / mass-gap range that DPAC's M2,min > 2 M1 cut discards because of luminous companions.
- Sample: vet_dr4 Orbital, significance >= 10, m2_cal >= 1.2, G < 15: 16,355; AllSourceRvs rows 16,223 (1,652 CDN
  files, column range reads); usable (>= 10 robust transits, mean error < K_dark/2): 5,450.
- SUMMARY-STATISTIC screen (rv_amplitude_robust / 2 K_dark) FAILED validation: solid BHs BH18 5.3, BH8 7.9, BH16 3.6,
  BH1 1.9 (faint stars' summaries are dominated by invalid transits). Not used.
- EPOCH-FIT validation (rv_dark_fit.py; 37 known systems in 21 s; 160 AstroSpectroSB1 in 97 s):
  * BH2 0.99 +/- 0.03; BH17 0.81 +/- 0.11; BH1 0.62 +/- 0.15 (true ~0.97: noisy RVs can bias K low);
  * all 6 testable DPAC "inconsistent with RV" refutations give 0.02-0.14 (test reproduces DPAC's refutations);
  * faint stars (G >~ 14.2: BH8, BH14, BH16, BH18, BH22) have 0-2 valid epoch RVs -> untestable; usable to G ~13.8;
  * KIC 3975085 (vbroad 203 km/s) fails (fast rotators: exclude);
  * luminous leg: 160 DR4 AstroSpectroSB1 (sig > 30, plx > 0.5) in bins of catalogue r = a0/a1: measured ratio
    2.38 / 1.61 / 1.22 / 1.04 vs expected 2.33 / 1.58 / 1.18 / 1.01; K_fit / K_catalogue = 1.000 (median); scatter
    of ratio_obs/(1/r) 2.8%. (Not independent of DPAC's K, which uses the same RVs; validates fitting + ratio logic.)
- Full run on the 5,450 usable candidates started.

## 2026-12-07 (evening, later): XP / empirical colour test for the hidden-pair impostor (5256805503783961472)
- GaiaXPy 3.0.0 installed (user approved; supports DR4). DR4 XpContinuousMeanSpectrum coefficients (CDN row-group read,
  6 s) -> calibrated spectrum 336-1020 nm (data/dr4/xray/lead856_xp_spectrum.csv).
- DR4 GSP-Phot gives the lead Teff 6793 K, A_G 4.0 (vs ~4300 K giant from IR). Among 173 similar stars in its 3.4 deg^2
  region (G 14.2-15.7, BP-RP 2.4-2.8, plx < 0.35), 90% get 3850-4700 K; only 5 get 6500-7000 K and ALL lie within
  0.3 deg of the lead -> a local Teff-extinction degeneracy, not a property of the lead.
- Empirical colour test (2MASS + AllWISE via IRSA cone, 0.3 deg; 2,509 neighbours with JHK+W2): predict BP-RP from
  (J-Ks, H-Ks) [and H-W2] for AAA-quality neighbours with similar J-Ks: robust scatter 0.091 (0.095) mag; lead residual
  -0.038 (-0.045) mag, 38th (33rd) percentile. Hidden A-star pair predicts ~ -0.11 mag -> NOT excluded (~1 sigma) and
  no blue excess seen. The lead's AllWISE W2 has a halo flag ('h'); the no-W2 version agrees.
- XP line test not attempted: diluted A-star Balmer lines would be ~0.5% dips at XP resolution. Spectroscopy needed.

## 2026-12-07 (evening): XP / colour test of the hidden-pair impostor for 5256805503783961472
- DR4 XP spectrum exists (90 BP transits; XpSummary) but no SyntheticPhotometryGspc row; coefficients not converted
  (GaiaXPy not installed). Extinction-independent light-fraction test instead (blackbodies; giant L ~340 Lsun,
  R ~35 Rsun, Teff 4200 K from M_Ks -4.2 and BC_K 2.6 ASSUMED): two 1.85 Msun A stars (8500 K) give BP/G/RP/Ks
  fractions 0.14/0.08/0.05/0.017 -> system BP-RP bluer by only 0.11 mag, below the ~0.15 mag reddening uncertainty;
  a single 3.7 Msun B star gives 0.36 mag (and is excluded by the RV test). The A-star-pair impostor would raise
  K_obs/K_dark to ~1.12 (measured 0.87 +/- 0.16, 1.6 sigma): NOT excluded. Needs a high-resolution spectrum.

## 2026-12-07 (afternoon, later): reliability map + DPAC BH risk table (gaiadc.bh_reliability; figures/bh_reliability_map)
- Map (DR3 -> DR4 pairs): fraction physically wrong (|dP/P| > 10% or |da0/a0| > 20%) by P/T3 and significance, e.g.
  P/T 0.9-1.2: 61% (sig 5-10), 50% (10-20), 26% (20-50), 7% (50-100), 0% (> 100); P/T < 0.5: 21% / 7% / 1% / 0 / 0.
  Smooth logistic model in log sig, x, x^2, log sig * x. DR3-trained -> UPPER bound for DR4 (SBX: DR4 better).
- DPAC solid BHs (x4 from the astrometric NSS solution): HIGH risk BH6 (x4 1.47, sig 8.7, P_wrong 0.74), BH23
  (1.07, 16.4, 0.41), BH5 (0.59, 7.2, 0.39); MODERATE BH24 (1.05, 44.8, 0.19), BH10 (0.91, 35.5, 0.13); BH3 (2.06)
  and BH15 (1.32, sig 14.7: 0.62 if astrometry alone) are RV-anchored in DPAC's combined fits. All others low (< 6%).
  Many DPAC quoted M2 errors already exceed the DR3-calibrated f_M scatter (they include M1); the risk is orbit
  validity, not the error bar on a correct orbit.
- Candidate 5256805503783961472: NOIRLab Astro Data Archive has no pointed observation (box +/-20"); ESO archive TAP
  returned 502 (retry). Pending proposals are never public, so "has anyone requested it" cannot be checked.

## 2026-12-07 (afternoon): FULL-SKY SBX test of DR4 periods (scripts/sbx_dr4_cdn.py --full; 888 + 885 CDN files, 1.8 GB)
- 3,841 SBX systems; 3,346 DR4 solutions (295 sources superseded by _supp). DR4 astrometric vs SBX, n = 1,583,
  one solution per source, binned on P_SBX / T4 (robust sigma of z_P / frac |z|>3 / frac off by > 10% / median dP/P):
  < 0.1 (598): 1.08 / 6.1% / 3.0% / 0;  0.1-0.25 (228): 1.06 / 4.2% / 0.9%;  0.25-0.5 (273): 1.29 / 5.8% / 2.2%;
  0.5-0.75 (175): 1.05 / 5.2% / 2.3%;  0.75-1.0 (125): 1.07 / 3.7% / 3.2% / -0.06%;
  1.0-1.5 (108): 1.21 / 7.3% / 27.8% / +0.2%;  > 1.5 (76): 1.67 / 21% / 66% / -11% (DR4 periods TOO SHORT).
- DR3 vs SBX (same rules, P_SBX/T3): 0.75-1.0: 1.37 / 16% / 3%; 1.0-1.5: 2.87 / 25% / 61%.
- Conclusions: (1) DR4 period errors are essentially right up to P ~ T4 and only mildly under-stated (x1.2) to 1.5 T4;
  (2) beyond 1.5 T4 errors are x1.7 too small and periods are biased SHORT by ~11% (median), the same sign as DR3's
  long-period bias; BH3 (P/T4 ~2.1; astrometry-only P 4143 vs RV-anchored 4400, -6%) fits this; (3) DR4 is much
  better than DR3 at matched P/T. SBX stars are bright/high-significance; the DR3->DR4 calibration says significance
  is the main modifier.

## 2026-12-07 (midday): literature / survey check and more DR4 epoch data for the mass-gap leads
- 5256805503783961472 (RA 150.3612, Dec -59.3077, Carina, G 14.93, Bp-Rp 2.60, A_Ks 0.43, M_Ks -4.2; DR3 RUWE 1.61,
  no DR3 NSS): NOT in SIMBAD (Harvard mirror; nothing within 10", Gaia DR3 id not registered), no web hits, not in
  GALAH DR4 or APOGEE (SDSS SkyServer apogeeStar DR17/DR19), not in El-Badry+2026 / Muller-Horn / our frozen file /
  DPAC bh_two_body_orbit. eRASS:3 covered, undetected. Apparently UNSTUDIED; its orbit is new in DR4.
- DR4 epoch photometry (104 G epochs, 1,965 d): constant to 3.4 mmag (robust), no significant periodicity (best LS
  FAP 0.47), no power at P_orb or P_orb/2 -> the astrometric orbit is not a variability-induced (VIM-like) artefact.
- BUG FIXED in cdn_dr4.fetch_rows_rowgroups: large tables split one region into several sector files
  (RvsEpochParametersSingle 2,160 files / 1,788 regions; EpochPhotometry 33,470 / 1,788, up to 79 per region); only
  the first file was read. This explained the "missing" epoch RVs of 3124540677225331072.
- 3124540677225331072 (P 590 d): 23 valid epoch RVs, K = 15.5 +/- 0.7 (boot 14.9-16.4) vs K_dark 21.3 (zp) / 28.2
  (raw). Parallax-free M2 (RV K + astrometric i 131.1 +/- 3.6) = 1.84 (68% 1.49-2.26; 95% 1.23-2.67). But a dark
  companion would need plx 0.251 (0.233-0.269) vs Gaia 0.139 +/- 0.011 (~0.184 zp-corrected): 4-6 sigma tension ->
  astrometric a0 or parallax suspect (blend?). Not a candidate until explained.
- 5256805503783961472: the same consistency check gives an implied parallax ~0.23 (from K 22.2 +/- 3.8) vs ~0.20
  zp-corrected: consistent within the 17% K error.
- Full-sky SBX test via the CDN (scripts/sbx_dr4_cdn.py --full) running.

## 2026-12-07 (morning, later): DR4 per-transit RVs from the CDN; RV test of the mass-gap lead
- The Gaia CDN also serves per-transit products: Spectroscopy/RvsEpochParametersSingle (~320 GB), Photometry/
  EpochPhotometry (~7 TB), XpContinuousMeanSpectrum, RvsTwoBodyOrbit, Auxiliary/CommandedScanLaw. Epoch ASTROMETRY is
  NOT there (only BrightSourceEpochAstrometry). cdn_dr4.fetch_rows_rowgroups reads only the parquet row groups whose
  source_id min/max can contain the targets: 5 targets' epoch RVs in 6 s.
- gaiadc.rv_fixed_shape: K from epoch RVs with P, e fixed from astrometry, phase and omega free (linear in
  gamma, A, B on a T0 grid; no dependence on the DR4 t_periastron reference epoch). Tests: synthetic K = 20 -> 19.96;
  KIC 10267850 (44 RVs): K = 18.99 +/- 0.68 vs DPAC DR4 SB1 19.17 +/- 0.77.
- 5256805503783961472 (DR4 giant, P 856 d): 13 valid of 39 transits (invalid reasons 512 x22, 2048 x4; codes not yet
  looked up). K_obs = 22.2 +/- 3.8 km/s vs K_dark = 25.6 (plx + 0.045 zero point) / 33.0 (raw): ratio 0.87 +/- 0.16 ->
  consistent with a DARK companion. A luminous B/A companion with ~half the light would make K_obs ~3x K_dark ->
  strongly disfavoured. Parallax-free mass (RV K + astrometric i = 65.5 +/- 2.5, M1 lognormal 1.0-1.8): M2 = 2.8
  (68% 1.5-4.4; 95% 1.0-6.5; P(>2.5) 0.56). Astrometric estimate 3.7 (2.4-6.2). Status: mass-gap / heavy-NS
  CANDIDATE consistent with a dark companion; needs more RVs (ground-based) to pin K.
- 4060423843624457728 (GC giant): 10 RVs, chi2r 63 (scatter >> errors), K inconclusive. 3130230478098419584: RVs are
  template failures. 3124540677225331072: no rows in the epoch-RV table (summary lists 23 transits) - unresolved
  (not published there, or a mapping issue for this table's 2,160-file partition).

## 2026-12-07 (morning): KIC 10267850 GALEX; radio census; mass-gap leads with full uncertainties
- KIC 10267850 (2127900555635640832) GALEX via MAST (astroquery Catalogs 'Galex'): NUV 15.342 +/- 0.003 (0.4"),
  FUV 19.97 +/- 0.14 (AIS 202 s). Blackbody F-star photosphere (G 11.80, plx 1.187, Teff 6360-7019 K,
  E(B-V) 0-0.087 SFD; R_FUV 4.89 / R_NUV 7.24 from Yuan+2013, FROM MEMORY, unverified) predicts FUV 18.3-19.6 (an
  UPPER bound: blackbodies over-predict F-star FUV) and NUV 14.9-15.9 -> NO UV excess. A 1.35 Msun WD (R 0.0033
  Rsun) gives FUV ~21.2-21.6 at 30 kK and > 23 below 20 kK: only a very hot (>~30-40 kK) young WD would be visible.
  GALEX does not discriminate WD vs NS (as expected in HANDOFF); a spectrum remains decisive.
- Radio census (HEASARC NVSS / FIRST / SUMSS; 55 DPAC solid+uncertain BHs, KIC 10267850, 3 leads): no counterpart.
  One NVSS source (131 mJy) 31" from uncertain 2068093312135791744: unrelated (NVSS error ~1" at that flux; ~1 chance
  match expected). VLASS / RACS not done (CDS VizieR unreachable). A false alarm on my side: a Cyg X-1 test returned
  nothing, which I first blamed on CONTAINS; CONTAINS works on all tables (each finds itself), Cyg X-1 is simply not
  in the NVSS catalogue within 30".
- Mass-gap leads, Monte Carlo (plx error, zero point N(-0.045, 0.015), a0/P errors, lognormal M1 from m1_cal_lo/hi),
  dark-companion M2: 5256805503783961472 median 3.7 (95% 2.4-6.2; P(>2.5) 0.96, P(>5) 0.12);
  3124540677225331072 3.1 (1.9-5.1; 0.79; 0.03); 3130230478098419584 3.7 (1.9-8.1; 0.86; 0.21).
  Only 5256805503783961472 has RVS consistent with a dark companion (86 vs ~66 km/s; 11/35 transits deblended).
  Alternative to exclude: a luminous ~3-4 Msun B/A companion (comparable brightness to the giant at ~6 kpc).
  -> keep as a follow-up target ("mass-gap candidate if dark"), not a result.

## 2026-12-07 (early): independent code review of the 6 Dec modules -> corrections; DR4 parallax offset
- Review (fresh agent, read-only checks on the data): core calibration maths, corr_vec alignment, CDN region mapping
  (all level-12 pixels tiled once; 0 of 1.04M rows mis-mapped), X-ray units and ML folds verified correct. Fixed:
  (1) sbx_dr4.pair counted a source twice when DR4 has two astrometric solutions (e.g. Orbital + OrbitalAlternative;
  121 of 456 pairs) -> one solution per source and kind (highest significance), as in score_dr4;
  (2) SBX orbits without e_Per diluted the |z|>3 fractions -> z statistics over rows with z only (n_z column);
  (3) figure panel (a) compared the correlated f_M curve (corr_vec subset) with an uncorrelated curve on ALL rows ->
  now the same rows; correlations matter only above P/T3 ~0.8 (they LOWER the inflation at short P less than shown);
  (4) supp-supersedes-main now applied in the SBX CDN run by fetching the matching _supp region files;
  (5) xray_dr4bh: sdB flag also from DPAC notes (BH6, BH10; no number changed); (6) "spectroscopic" group excludes
  eclipsing solutions. Reproducible script: scripts/sbx_dr4_cdn.py.
- CORRECTED SBX numbers (supersede the 6 Dec late-night entry): DR4 astrometric vs SBX (941 SBX systems in cached
  regions; n 389): P/T4 0.75-1.0 (n 46): rsig(z_P) 0.94, 5% |z|>3, 6.5% off by > 10%; 1.0-1.5 (n 28): 1.48, 3.7%,
  21% off; > 1.5 (n 18): 1.0, 11%, 61% off. DR3 vs SBX (all sky, n 223; P/T3): 0.75-1.0: 1.37, 16%, 3% off;
  1.0-1.5: 2.87, 25%, 61% off. Conclusion unchanged: DR4 near and beyond its span is clearly better than DR3.
- DR4 PARALLAX OFFSET: for 157,759 stars with orbits in both releases, median plx4 - plx3 = -0.032 mas (robust sigma
  0.029), flat in G (-0.028..-0.038) and solution type. With the DR3 zero point ~-0.017 (Lindegren+2021; G/colour
  dependent) this implies a DR4 orbit-parallax zero point ~-0.05 mas (INFERENCE, not an official value), consistent
  with the tentative -0.057 used by Wen+ (2612.04724). The a0/a1 trend method gave -0.034 on DR3 (literature -0.017),
  so it is NOT validated and its DR4 value (-0.062) is not used. Model-free: distant DR4 AstroSpectroSB1 (plx
  0.2-1 mas) have median r = 1.077 (unphysical) -> distant DR4 dark-companion masses are biased high if uncorrected.

## 2026-12-07 (early): second pass on the 3 new >= 5 Msun DR4 giant leads + the GC X-ray giant (CDN range reads)
- cdn_dr4.fetch_rows_remote: reads only selected columns of DR4 bulk parquet over HTTP range requests (SpuriousSignal
  ~180 GB and AllSourceRvs ~27 GB in total; ~0.3 s per file header).
- spurious_signal (definitions read in the DR4 data model: astro_circ_scanangle_freq_offset = shift of the orbit
  frequency when a K35 scan-angle term is added; small = robust): all four leads pass (offsets <= 1.5e-5 d^-1,
  circular-orbit log10 FAP -27..-34, ampl35/err 0.5-2; periodogram periods 588/863/1687/1506 d match the orbits).
- RVS (all_source_rvs): fraction_double_lined = 0 for all. 3124540677225331072: robust RV amplitude 31 km/s vs ~56
  predicted for a dark companion (K 28). 5256805503783961472: 86 vs ~66 (11/35 transits deblended).
  3130230478098419584: template Teff 7750 K for a Bp-Rp 4.1 giant -> RVs unreliable (amplitude 214 km/s).
- PARALLAX ZERO POINT KILLS ">= 5 Msun": plx 0.14-0.24 mas (S/N 7-12). M2 6.2/5.2/5.0 (raw) -> 5.0/4.1/4.4
  (ZP -0.017, DR3-like) -> 3.3/2.7/3.3 (ZP -0.057, the TENTATIVE value used by Wen+ 2612.04724; no official DR4 ZP
  verified yet). Statistical plx errors alone give +/-25-40% in M2. None is a robust >= 5 Msun candidate.
- LESSON (Task A): vet_dr4 used UNCORRECTED DR4 parallaxes; a negative zero point biases every distant candidate's
  f_M (proportional to plx^-3) UPWARD. Any candidate list must apply a DR4 zero point and propagate plx errors.
  El-Badry+2026 (DR3 follow-up) flagged the same issue for DR3.

## 2026-12-06 (late night): a0 vs RV-orbit check for the DPAC BH candidates (DR4 rows via the CDN; exploratory)
- DR4 nss_two_body_orbit(+_supp) rows for the 55 solid+uncertain candidates read from the CDN (53 region files).
  r = a0 sin i / a1 sin i, a1 sin i from K (semi_amplitude_primary), P, e and the orbit parallax (vet_dr4.luminous_ratio);
  errors WITHOUT the correlations (DR4 'correlations' column not yet decoded for Campbell elements) -> preliminary.
- Solid BHs: BH3 1.02 +/- 0.04 (P/T4 2.06), BH26 1.04 +/- 0.04, BH15 1.10 +/- 0.13, BH12 1.07 +/- 0.02 (+3.5 sigma),
  BH2 (independent Orbital + SB1) 1.07. All consistent with DARK companions, including the long-period ones.
  Possible small systematic r > 1 (median ~1.07; physically r <= 1): parallax zero point, K scale, or correlations.
- Uncertain candidates: 4156798541685865984 r = 0.74 +/- 0.07 (-3.5 sigma) -> LUMINOUS companion likely;
  6907829587034411520 r = 3.3 +/- 0.3 (unphysical) -> inconsistent / spurious solution; 2164495910384216064 1.35 (+2.8).
- Data: data/dr4/xray/bh_nss_all_k.parquet.

## 2026-12-06 (late night): significance, not brightness, controls long-period reliability (DR3 -> DR4, exploratory)
- At P/T3 0.7-1.2 (n 47,190): P off by > 10% in 53% (sig 5-10), 40% (10-20), 19% (20-50), 2.5% (> 50); ln f_M
  scatter 0.28 / 0.20 / 0.11 / 0.05. G-binned versions differ much less (off10 at 0.9-1.2: 26% G<11, 42-57% fainter).
- This reconciles the SBX test (bright, high-significance stars behave) with the 160k calibration (dominated by
  modest significance). Most DPAC solid BHs have significance 30-990 -> long-period masses look sound; at risk:
  BH6 (sig 8.7, P/T4 1.47), BH23 (16, 1.07), BH5 (7.2, 0.58); also BH22 (16.6) and BH16 (21.6) at shorter P/T.
- Plan for the paper section / short note: a reliability map in (P/T, significance), validated on SBX (DR3 and DR4),
  applied to the DPAC BHs as calibrated error bars / risk flags; Kepler degeneracy as the reason f_M survives.

## 2026-12-06 (late night): SBX external truth, first pass (CDN subset) -> DR4 better than DR3 near the span
- DR4 vs SBX (identical source_id; 117 cached CDN regions; astrometric solutions n = 393, binned on P_SBX / T4):
  P/T4 < 0.75: robust sigma(z_P) 0.8-1.4, 0-5% off by > 10%; 0.75-1.0 (n 47): 0.87, 0% |z|>3, 2% off;
  1.0-1.5 (n 22): 1.56, 9% |z|>3, 14% off; > 1.5 (n 18): 0.61 (large quoted errors), 39% off. No median bias.
- DR3 vs SBX, same rules (all sky, n 223, binned on P_SBX / T3): 0.75-1.0 (n 35): 1.37, 14% |z|>3, 3% off;
  1.0-1.5 (n 18): 2.87, 22% |z|>3, 61% off.
- Reading: for BRIGHT, well-studied binaries (SBX median G ~8) DR4 is clearly better behaved than DR3 at the same P/T;
  the "self-similar in P/T" transfer over-states DR4's problems. The large DR3 failure fractions of the 160k
  calibration (33-44% off at 0.8-1.0) are not seen for bright SBX stars -> they come from fainter / lower-significance
  orbits. DPAC BHs are mostly G ~ 15: next, a G- and significance-matched DR3->DR4 calibration (no download needed).
- Caveats: small n per bin; SBX selection (bright, long-studied); DR4 subset limited to cached sky regions (the full
  SBX run needs 888 files / 1.7 GB from the CDN, or the queued ARI job).

## 2026-12-06 (late night): acceleration idea TESTED -> weak; Gaia CDN targeted reads (gaiadc.cdn_dr4)
- gaiadc.cdn_dr4: reads only the DR4 bulk parquet files (Gaia CDN) that contain given source_ids. Region names = base
  pixel (0-9AB) + base-4 nested HEALPix digits (adaptive level 2-6); verified on region 0010 (500/500 ids map back).
  Works while ESA TAP / DataLink return 503 and ARI queues. 164 NssTwoBodyOrbit files (360 MB) cached.
- The user asked whether ranking BH26 9th means anything. It does not, by itself: ALL 8 sources ranked above BH26 by
  the M2_min bound are ORDINARY binaries in DR4 (f_M 0.01-0.21; #1 "M2_min 16" = Orbital P 446 d, e 0.91, f_M 0.05;
  the bound is fooled by orbits SHORTER than T3 with high eccentricity). Top-200: f_M > 0.5 for 3.1% vs 0.1% in a
  50,173-source control from the same sky regions (~30x enrichment), but f_M > 3 only BH26 (1/193 vs 0/50,173).
- Base rate: among 50,366 DR3 acceleration sources with DR4 orbits (cached regions, ~15% of the catalogue) exactly one
  (BH26) has a BH-like f_M -> consistent with Nagarajan+2025 (~1 per catalogue).
- ML feasibility (scripts/accel_ml_feasibility.py; HistGBR, 5-fold GroupKFold by sky region): DR3 acceleration features
  -> log f_M(DR4): R2 0.47, robust residual 0.33 dex; [q05,q95] coverage 0.88 (target 0.90). BH26 predicted log f_M
  -0.84 vs true 0.88 (rank 83 by prediction, 501 by q05) -> worse than the physics bound. Top-20 predicted: 0 with
  f_M > 0.5.
- VERDICT: acceleration-based BH discovery is not promising (rare objects + factor-2 predictions + extremes missed).
  Deprioritised. The CDN reader and the DR3-accel -> DR4 pairs remain useful (e.g. as a DR4 reliability sample).

## 2026-12-06 (night): acceleration-solution idea, step 0 (exploratory)
- Correction (checked in data/dr4/bh_vs_dr3.parquet): of the 26 solid DR4 BHs only BH26 had a DR3 ACCELERATION
  solution (Acceleration9); 23/26 had DR3 RUWE > 1.4 without any NSS solution.
- Prior art / priors: Nagarajan, El-Badry+ (PASP 2025, "Realistic predictions for Gaia BH discoveries") predict ~0
  Acceleration7 and ~1 Acceleration9 BH in DR4 under DR3-like cuts; DR4 actually has 3.3M acceleration/jerk solutions
  (Arenou+2026), so its cuts differ. 2507.12532 (low-metallicity BH spectroscopic search) plans DR4 epoch fits for 108
  acceleration sources. Cetin 2612.02630 (epoch astrometry of single stars).
- Data route that avoids the (down) ESA archive: the Gaia CDN bulk store (S3 listing at gaia-dr4.eu-1.cdn77-storage.com).
  DR3 nss_acceleration_astro = one 90 MB csv.gz, MD5 ca2f4a52d20f4cc367756cd2390f8ae9 (verified); 338,215 rows
  (Acceleration7 246,947, Acceleration9 91,268). DR4 bulk tables are HEALPix-region parquet files: NssAccelerationAstro
  1.16 GB, NssTwoBodyOrbit 2.63 GB, Dr3Neighbourhood 27.8 GB (not downloaded; DR4 matching via ARI async jobs).
- Physical lower bound: photocentre acceleration g = |acc|/plx [AU/yr^2] = 4 pi^2 M2 / r^2 (dark companion), with
  r^3 = (M1 + M2) P^2 and P >= T3 -> M2_min. Crude (M1 = 1, projection and phase ignored; luminous companions lower g).
  RESULT: BH26 ranks 9th of 338,215 by M2_min from DR3 alone (M2_min 0.63 vs true 8.1). Top-ranked
  4041697094653956736 (g 23.9, 5x the next; M2_min 16) is toward the bulge with large PM errors; n_est ~1.5 rad/yr
  (P ~ 4 yr) -> DR4 should show an orbit: check (possible spurious / blend).
- Next: DR4 two-body orbits for all 338k (ARI, by identical source_id first), then the calibration DR3 accel -> DR4 f_M.

## 2026-12-06 (later): Task B started: long-period reliability calibration; epoch-astrometry fitter (exploratory)
- gaiadc.longp_calib (DR3 -> DR4, 160,542 pairs; DR4 as reference, its P errors are ~4x smaller; bins chosen after DR4):
  * DR3 PERIOD errors under-stated x1.4 (flat) for P/T3 < 0.7, x1.7-1.9 at 0.8-1.0; 33-44% of periods off by > 10%
    at P/T3 0.8-1.0 (quoted 5-8%). a0 errors x1.05-1.4 short, x1.5-1.6 at 0.8-1.0.
  * MASS FUNCTION with correlation-aware DR3 errors (corr_vec rows: all 31,878 AstroSpectroSB1 + 2,879 Orbital):
    inflation ~x1.3-1.45 (AstroSpectroSB1) and ~x1.0-1.25 (Orbital), roughly FLAT in P/T3; median bias +0.3..+2%.
    Reason: at long P the P and a0 errors are strongly correlated (rho 0.6-0.98) along a Kepler-like degeneracy:
    d ln a0 / d ln P = 0.72-0.79 for P/T3 >= 0.7 (Kepler 2/3 keeps a0^3/P^2 fixed). Partial orbits pin the mass
    function much better than P or a0.
  * Tails: |z_F| > 5 for 1.4% at P/T3 0.9-1.2 vs 0.3% below 0.7 (Gaussian 6e-7).
  * Preliminary reading for the DPAC BHs (if self-similar in P/T): long-period masses are probably right to ~1.2-1.4x
    their quoted errors, with a ~1% per-system chance of a > 5 sigma error. NOT "BH15 is wrong". The transfer
    assumption still has to be tested (SBX truth, epoch-astrometry truncation, gaiamock).
- gaiadc.sbx_dr4 (DR4 vs SBX ground-based orbits vs P/T4, binned on the SBX period): written; not yet run because the
  ESA archive returned 503 and ARI "too busy" (retry loop running). Bibcodes without a recognisable year are dropped.
- gaiadc.epoch_fit (fork agent): 1-D along-scan model (5 astrometric + Thiele-Innes, grid in P/e/T), MC mass function,
  profile likelihood in P; 5 synthetic tests pass. NOT validated on real data: the ESA data server (DataLink epoch
  astrometry) returned 503 for ~30 min; DR4 epoch-astrometry column names in transits_from_table are from the data
  model and unverified. DPAC's own DR4 NSS solutions for the 26 solid BHs saved (data/dr4/epoch/): BH3 Orbital-only
  P 4143 +/- 96 d vs the RV-combined 4400 d (2.7 sigma; P/T4 ~2); BH15 2644 +/- 108 d vs combined 2620.7 +/- 3.5.
- Tests: 121 pass.

## 2026-12-06: X-ray census of the DPAC DR4 black holes (gaiadc.xray_dr4bh; exploratory, phase 2)
- Post-DR4 literature scan first (notes/IDEAS.md): no X-ray study of the 26 DPAC BHs yet; DPAC (Sect. 4.3) only notes
  BH10 <-> 2SXPS J195054.5+354149. Fast epoch-astrometry refitters active (Wen & Liao, LB-1 / AS 386); NS-range DR4
  candidates already posted (Kadlec, Zenodo 4 Dec).
- Sample: all 126 rows of gaiadr4.bh_two_body_orbit (confidence 1/2/3 = 26 solid / 29 uncertain / 71 refuted). DR4
  gaia_source (ARI: teff, logg, ag, ebpminrp verified in TAP_SCHEMA) + the orbit parallax. BH15 star replaced by the DPAC
  SED values (Teff 4431 K, R 49 Rsun, d 2.76 kpc; their GSP-Phot is flagged unreliable); BH21's star is a WD (no wind).
  Giant flag from R(L, Teff) > 3 Rsun (GSP-Phot logg was unreliable: BH21 had logg 1.2). triage_xray_multi.xmatch got a
  cache_dir argument (its cache is keyed by catalogue only; reusing it would have returned the DR3 matches).
- eRASS:3: 11/26 solid BHs covered, 1 "detection" (BH24, 4.4" offset, 11 cts) that is AMBIGUOUS: a G = 14.9 K star at
  560 pc sits 7.2" away inside the error region (its log Lx/Lbol would be ~-3, a normal active star). Not claimed.
- Wind accretion (validated model): the 20 dwarf-companion BHs are predicted at 1e18-1e26 erg/s vs limits ~1e30: X-rays
  cannot test them. Giants: BH2 2e29 at v_w = 20 km/s (limit 5.9e30, consistent with Rodriguez+2024), BH3 1e28,
  BH15 6e32 (20 km/s) / 5e31 (v_esc), i.e. F ~ 5e-14 .. 7e-13 erg/s/cm^2 before absorption (A_V 4.2 -> N_H ~ 1e22).
  BH15 is by far the best X-ray test among the DPAC BHs.
- Archival pointings (HEASARC master tables): CHANDRA DDT "Gaia BH15", PI Cappelluti, 20 ks, cycle 27, status
  UNOBSERVED, listed time MJD 61465 = 2027-03-01 (may be a placeholder). So the BH15 X-ray test is already claimed
  observationally; a published PREDICTION before those data is still possible. Also Chandra on BH1 (Rodriguez DDT), BH2
  (El-Badry DDT), BH3 (Pacucci DDT, 10 ks).
- Uncertain DPAC candidates with archival X-ray matches: 5876932703214903296 (hot massive star; CSC soft, Gamma ~4 /
  kT ~1 keV: wind-shock emission, dropped); 4060423843624457728 (luminous giant R ~110 Rsun, M1 5.8, d ~5 kpc near the
  Galactic centre; 2CXO J173707.2-282323 at 0.0", weak (3.4 sigma) but HARD (no soft counts; N_H,gal 6e22), variable flag;
  chance coincidence ~1e-3 from 77 CSC sources within 10'). L_X ~1e32 vs wind prediction ~6e32 (20 km/s). A LEAD.
- Tests: tests/test_xray_dr4bh.py (dwarf vs giant vs WD classification, BH15 override). Output data/dr4/xray/bh_xray.csv.

## 2026-12-03 (later): vetting of NEW DR4 candidates (gaiadc.vet_dr4; exploratory, phase 2)
- Bugs fixed during the run: DR3 source_ids corrupted to float64 in a left merge (17/26 DPAC BHs had lost their
  photometry; preregistered scoring unaffected, its ids are exact integers); giants without an asteroseismic M1 passing;
  an ESA session expiry (401); IRSA connection drops; null eRASS:3 fields. The first-run numbers are void (files kept in
  data/dr4/vetting/old_bad_ids/).
- Final run: 181,791 DR4 orbits with f_M >= 0.2 (main + supp). Stage 2 (dwarfs m2_dark >= 1.3, giants f_M >= 0.4):
  51,652. Pass (Simon cut + not luminous + calibrated M1): 25,368; m2_cal >= 1.4: 20,933 (3-5 Msun 320, >= 5 Msun 31).
  X-ray: 169 detections among 12,060 covered.
- VALIDATION against DPAC gaiadr4.bh_two_body_orbit: solid BHs 20/25 pass, all at m2_cal >= 3 (misses: BH3, BH15, BH17
  are giants outside the APOKASC coverage; BH5, BH6 have significance < 10). Uncertain 1/24 pass; refuted 9/66 pass (mostly
  "bad bootstrap" refutations, a test we lack). At m2_cal >= 5: 31 pass, 28 of them in DPAC's table.
- NEW (not in DPAC's table) >= 5 Msun, all giants with calibrated M1 (20% systematic): 5256805503783961472 (P 856 d,
  M2 6.2), 3124540677225331072 (590 d, 5.2), 3130230478098419584 (1694 d, 5.0). Plus 318 at 3-5 Msun (297 giants).
  LEADS, not discoveries.
- Needed for a publishable list (second pass): bootstrap_probability / spurious_signal; drop P near the DR4 span; a
  hidden-triple test (all_source_rvs.fraction_double_lined, a0/a1 for AstroSpectroSB1); M1 for luminous giants.

## 2026-12-03 (~13:20 UTC): FINAL PREREGISTERED DR4 RESULT committed (results/dr4_scoring.json, results/dr4_outcomes.csv)
- SHA-256: dr4_scoring.json e693728d96cf850fcf76c5b7b49f2fc38a4e40b00467e41536bbcd86bbad83aa;
  dr4_outcomes.csv e286ac1eafcafd0cba0d31f95432ecdebfb41ef18d10ab10ee636b5ffa2c99e0. n_boot = 2000.
- Point estimates are identical to the preliminary run. Primary (3 sigma): Y1 141,896, Y0 25,861 (15.4%).
  AUC primary 0.5601 [0.5565, 0.5638]; gbt_tail 0.5946 [0.5911, 0.5983]; significance 0.5169 [0.5132, 0.5206];
  Simon cut 0.5679 [0.5648, 0.5710]; v2feat 0.5549; logistic (post hoc) 0.5420.
  Primary - significance +0.0433 [0.0415, 0.0450]; primary - Simon -0.0078 [-0.0122, -0.0034].
  Y2: 797 / 425 / 122 excl; candidate_score AUC 0.5958 [0.5627, 0.6267]; top-50 0.755 (49 defined).
  Sensitivity runs consistent (5 sigma: primary 0.600; main table only: 0.560). Hypotheses: H3 supported (p_Holm 0.014),
  H9 opposite direction (p_Holm 0.014), the rest n.s. 9.2: Y2 with m1_cal 245 (148-314) vs 399 with the frozen M1.
- A first full run crashed at the end (results/ dir not created before writing the outcomes file); fixed (f2bbf7b), rerun.
- Vetting of new DR4 candidates (exploratory) stage 1: 181,474 DR4 orbits with f_M >= 0.2; 18,890 with frozen-method
  m2_dark >= 1.3 and 20,580 giants beyond the MS table -> 39,470 to stage 2 (IR / giant calibration / flags / X-ray).

## 2026-12-03: KIC 10267850 (2127900555635640832): other data
- DR4 all_source_rvs: 44 RV transits, fraction_double_lined = 0.0 (no second set of lines in any transit),
  fraction_emission_lines 0; vbroad 18.5 +/- 2.5 km/s (slow rotator); RV range -10.0 to +36.7 km/s (consistent with
  K ~19); RVS atmospheric parameters Teff 6360 K, logg 3.70, [Fe/H] -0.36 (vs DR3 GSP-Spec 7019 K, logg 4.18: the M1
  systematic); 5 transits deblended (a neighbour in the RVS window). Supports a dark (or very faint) companion.
- No detection in 4XMM-DR13, 2SXPS, CSC 2.1 or 2RXS (detection catalogues only; observation coverage not checked).
  Not in eROSITA-DE (l ~ 79 deg). Not in LAMOST MRS DR11 or SB9; APOGEE DR17 allStar row present. GALEX not checked
  (the VizieR table IDs tried were wrong).
- Missing: a high-resolution optical spectrum (single-lined confirmation, M1).

## 2026-12-03 (~05:00-06:30 UTC): DR4 scored (preliminary, n_boot=100; full run in progress); audit; failure breakdown
- FETCH (ESA archive, authenticated): 168,064/168,065 frozen sources matched; 160,832 with a DR4 astrometric orbit
  (main+supp; 160,274 main only). Thiele-Innes EMPTY for all DR4 Orbital/AstroSpectroSB1 rows (only OrbitalAlternative
  has them): the 9.3 fix was essential.
- PRELIMINARY PREREGISTERED RESULT (3 sigma, primary sample): Y0 = 15.4%. AUC: primary 0.560, gbt_tail 0.595, Simon cut 0.568,
  significance 0.517. Primary - significance = +0.043 (outside the stated |dAUC| < 0.03 expectation); primary - Simon = -0.008.
  Top-50 confirmed: primary 0.96, significance 0.90 (base 0.85). Y2: 797 survive / 425 not (122 excl), candidate_score
  AUC 0.60; 9.2: calibrated giants surviving 399 (frozen M1) -> 245 (m1_cal; 148-314). H3 supported (p_Holm 0.014);
  H9 significant in the OPPOSITE direction; others n.s. 2-3 Msun bin: all scores AUC < 0.5. Final numbers = the full run.
- AUDIT: DR3 a0 and P inputs reproduce raw DR3 to 5e-6; median DR4/DR3 P 1.0003, a0 0.997 (sig > 20, P < 800 d); 12
  random failures inspected: genuine changes. Normalised DR3-DR4 differences: robust sigma 1.48 (P), 1.19 (a0) ->
  DR3 errors underestimated ~1.5x (AstroSpectroSB1 1.6x). This CONTRADICTS Arenou+2026 ("uncertainties look correctly
  estimated") and agrees with our Kepler-PM hint (sqrt(2)). The failure rate is flat (11-13%) across significance deciles.
- FAILURE BREAKDOWN (exploratory, categories defined post hoc), 18,646 failures with a DR4 orbit: long period (P3 > 0.65 x
  1038 d; DR4 periods a median 24% longer) 52%; passes with DR3 errors x1.48 27%; small change (<2% P, <5% a0) 10%;
  large change at short/intermediate P 9%; aliases (yearly/precession/x2) 2%.
  7,215 with no DR4 astrometric orbit: 811 reappear in nss_acceleration_astro / nss_multiple_orbits (incl. _supp);
  1,840 have DR4 SB1/EB/VIMO solutions. Vanish rate by P3: 9% (<100 d), 11% (100-300 d), 6% (300-430 d), 2.5-3% (>430 d).
- LOOSENED OUTCOMES (exploratory): errors x1.48/x1.19 -> primary AUC 0.59; 5 sigma 0.60; relative |dP/P|<10%,
  |da0/a0|<20% -> primary 0.77, significance 0.75, Simon 0.62; presence only (DPAC-like) -> 0.54. The vetting predicts
  "roughly right" orbits fairly well; not error-bar-level agreement, and not disappearance. P3 > 730 d: only 65% agree within 10%/20%.
- DR4 BLACK HOLES vs DR3 (gaiadr4.bh_two_body_orbit, 126 rows; 26 solid / 29 uncertain / 71 refuted; all matched to DR3):
  of the 26 solid BHs only BH1 and BH2 had DR3 orbits and 1 (BH26) a DR3 Acceleration9 solution; but 23/26 had DR3
  RUWE > 1.4 (median 2.64) -> DR3 "saw" the wobble but published no NSS solution. Includes short periods (BH17 21.7 d,
  BH22 104 d, BH11 164 d, BH21 173 d), so not only long-period. Solid BHs: median G ~15, fainter than typical DR3 orbits.
  One refuted DR4 candidate is in our frozen file: DR3 P = 262 d vs DR4 39.7 d, refuted for "bad bootstrap"; its frozen
  score_primary was 0.81.

## 2026-12-03: FIRST DR4 RESULTS (spot checks via the ESA archive, authenticated; data/dr4_spot_checks.csv)
- ESA archive login via gaiadc.esa_archive (credentials in the gitignored .env; never printed). DR4 kept the DR3 source_id
  for all 4 checked stars (dr3_neighbourhood dG ~0.01-0.02, sep 0.3-2.7 mas).
- Sanity: BH1 DR4 P = 185.33 +/- 0.14 d (lit. ~185.6); BH2 DR4 Orbital P = 1276.9 d (El-Badry+2023b 1276.7) and
  DR4 SB1 K = 25.3 +/- 1.7 km/s (measured 25.23).
- KIC 3975085 (phase2/CASE_KIC3975085_PRE_DR4.md):
  * P2 (decisive, a0 sin i < 1.79 AU expected ~1.2-1.4) CONFIRMED: DR4 a0 sin i = 1.248 +/- 0.018 AU, a0/a1 = 0.697 +/- 0.010.
    The photocentre moves 30% less than the pulsating star -> the companion is LUMINOUS, not a dark mass-gap object.
  * P1 (amended to P ~900-1010 d) FAILED: DR4 P = 843.9 +/- 2.1 d, e = 0.127. Neither Murphy (921) nor our re-fit (995)
    matches; DR3 gave 794 +/- 20. Possible causes to check: a hierarchical triple (timing and photocentre tracing different
    motions), or bias in the DR4 or Kepler period. Unresolved.
- KIC 10267850 (2127900555635640832; PROGRESS 27 Nov "DR4 epoch RVs should settle it"):
  * DR4 SB1 K = 19.17 +/- 0.77 km/s: 1.5 sigma from Gaia DR3 (20.3), 3.6 sigma from the 3-visit APOGEE value (16.4).
  * Independent DR4 astrometric orbit (Orbital, P 302.5 d) vs the DR4 SB1 orbit: a0 sin i / a1 sin i = 1.02 +/- 0.04, so
    CONSISTENT WITH A DARK COMPANION.
  * M2 (dark, from the RV orbit + DR4 inclination 63.2 deg) = 1.34 [1.26, 1.42] (M1 1.5) to 1.38 [1.30, 1.46] (M1 1.6) Msun:
    a massive white dwarf or a neutron star. Remains a strong candidate; M1 is the main systematic.

## 2026-12-03: READ Arenou+2026 "Gaia DR4: Astrometric Binary Processing" (DR4-DPACP-216; PDF from the user, papers/)
- Sect. 3.3 "Astrometric binaries, from Gaia DR3 to Gaia DR4" PUBLISHES the bare DR3->DR4 statistic (expected, see review):
  ~158,000 DR3 Orbital+AstroSpectroSB1 orbits are in common with DR4; "about 11 000 i.e. 6.5% of the Gaia DR3 orbits appear
  not having been confirmed". The missing ones "preferentially have periods of less than one year and exhibit poor fit
  quality, large parallax and semi-major axis" (interpretation: parallax / scan-angle confusion in 34 months). Their Fig. 6
  shows the rates vs DR4 P, gof, parallax and a0.
- Differences from our test: they count presence of an orbit in both releases (not a 3-sigma P and a0 consistency);
  descriptive, after the fact; no prospective test of DR3-only vetting scores; no per-source table. Our preregistered
  AUC/benchmark of vetting methods and the hypothesis tests remain unpublished, but the headline fraction and the qualitative
  "which DR3 orbits failed" description are now theirs. Cite them and compare with our numbers.
- Common orbits: "both uncertainties look correctly estimated" (normalised differences ~1). This conflicts mildly with our
  Kepler-PM hint (DR3 period errors ~sqrt(2) too small, n = 19). Revisit with the DR4 data.
- DR3 accelerations: Acceleration9 92% and Acceleration7 67% become DR4 orbits.
- Simon+2026's 11 DR3 high-f(M) orbits: 5 Orbital + 2 AstroSpectroSB1 remain in DR4, several with changed periods
  (e.g. 3640889032890567040, which is in our labels as refuted). NS candidate 2995961897685517312 (El-Badry+2024a) is
  filtered out in DR4 (short P + SA_ASTRO_3PSI > 5).
- DR4 publication cut parallax_over_error > max(7, 700/P^(2/3)) is equivalent to a cap f(M) < (s/k)^3, k ~ 11 Msun^-1/3:
  low-significance high-f(M) orbits are excluded by construction. Relevant for interpreting Y2.

## 2026-12-03 (~03:30 UTC): DR4 docs (agent) -> _supp SUPERSEDES main; prereg 9.4 addendum; idea prior art
- Verified in the saved DR4 docs (Sect. 11.1.3.4): _supp = rerun "for sources that produced different results";
  "Astrometric results in these supplementary tables supersede those in the main tables". Our earlier "highest significance
  across both tables" could keep a superseded main-table solution. FIXED: a source with a _supp row keeps only its _supp
  rows (score_dr4.prepare_dr4_orbits; test added). Prereg 9.4 addendum. Done before any DR4 outcome was computed.
- DR4 docs: no per-source DR3->DR4 orbit comparison found (11.2.5 compares distributions only). DR4 publication cuts
  (parallax_over_error > max(7, 700/P^(2/3)), P > 10 d, etc.) differ from DR3, so some real DR3 orbits may be absent from DR4.
  This is a known contributor to Y=0, for the failure breakdown.
- New DR4 vetting resources: the spurious_signal table (astro_scanangle_*, astro_circ_freq*), bootstrap_probability, flags bits.
- Niche ideas (agent, abstracts): (1) PM x Gaia: a timing a1 + Gaia a0 flux-ratio solution was not found, but Dholakia+2024
  propose extending it to DR4. (2) X-ray/propeller: Afonina & Popov 2024-25 (arXiv:2409.00714, 2501.15918, 2512.10666)
  do propeller theory for Gaia NS binaries (Sun-like companions); the giant-wind + eROSITA case appears open.
  (3) Self-lensing: Masuda & Hotokezaka 2019 = arXiv:1808.10856 (TESS BH forecast); Yamaguchi, El-Badry+2024
  (arXiv:2410.13939) already did a focused DR3-NSS edge-on search for WD self-lensing in TESS. An NS/BH DR4 version looks open.

## 2026-12-03 (~03:00 UTC): literature novelty check (agent; arXiv IDs below read by the agent, abstract/HTML as stated)
- Claim 1 (DR3->DR4 benchmark): no published DR3->DR4 recovery fraction, and no test of which DR3 metrics predict it, in
  Fabricius+2026 "DR4 Catalogue validation" (arXiv:2612.02792, mostly read) or Sahlmann+2026 (arXiv:2612.02820, only the
  4 retracted DR3 planets). NOT yet read: Arenou+ "DR4 Astrometric binaries" (SharePoint only), the main remaining overlap
  risk. Precedent for "preregistered before DR4": Cetin 2026 (arXiv:2612.02630; partial-orbit mass limits, not a DR3->DR4 test).
- CORRECTION (a0/a1 flag novelty): Gaia DR3 binary_masses already gives per-object, Gaia-only flux ratios for ~17,578
  AstroSpectroSB1+M1 systems from the same a0-vs-a1 comparison (Arenou+2023 Sect. 5.1, main-sequence M1 only). Our
  novelty is at most the error-propagated population analysis and its use as a vetting flag. Sandave & Garani 2026
  (arXiv:2609.24321) fix the flux ratio and list testing it as future work.
- CORRECTION (niche idea 1): Dholakia, Murphy+2024 (arXiv:2410.19729, TESS PM catalogue) did a joint pulsation-timing +
  Hipparcos fit and explicitly propose extending it to the Murphy 2018 Kepler sample with DR4. Holl+2023 compared one PM
  binary (KIC 7917485) with DR3. So pulsation timing x DR4 is ANNOUNCED by the main PM group: not unclaimed.
- QUALIFICATION (FLAME): Creevey+2026 DR4 FLAME (arXiv:2607.00264) report DR4 FLAME giant masses ~-7% vs APOKASC-2 (not
  verified by me). Re-checked our DR3 result: for 6,068 APOKASC-3 giants, DR3 radius_flame/R_seis = 0.978 (cross-match
  and luminosities fine) but mass_flame/M_seis = 2.11 with corr 0.13. So the claim is "DR3 published mass_flame is ~2x
  too high for giants"; DR4 FLAME may fix it. To test on APOKASC with DR4 data.
- Claims 3-5: sample-level DR3-vs-PM comparison, MS-relation giant bias in the dark-companion context, and a sample-level
  eROSITA wind-accretion test were not found (closest: Cappelluti+2024 BH3 wind accretion, arXiv:2406.07602). KIC 3975085:
  nothing found, but SIMBAD/ADS were unavailable to the agent.

## 2026-12-02/03: DR4 checklist steps 1-2 on ARI; nss_two_body_orbit_supp decision (prereg 9.4)
- Frozen hash re-verified (ec3c5d32...). ARI serves 58 gaiadr4 tables (bh_two_body_orbit not yet there).
- Schema check: every column/table used exists with the assumed units; no schema deviation.
- nss_two_body_orbit_supp ("supplementary sources ... detected as missing from the main catalogue table"), ~37,600
  astrometric solutions. User decision: the primary analysis uses main + _supp; main-only is the sensitivity run
  `sens_main_table_only`. Recorded in prereg 9.4 BEFORE any DR4 outcome was computed (no DR4 data for frozen sources yet).
- DR4-day bug: query._to_dataframe used select_dtypes(include=["str"]), which raises in pandas 3 on every TAP result
  ("numpy string dtypes are not allowed"). The rehearsal never runs the real fetch (review finding 12), so it was missed.
  Fixed (per-column dtype check) with a test, before any DR4 data were saved. Not used in building the frozen file.
- Code: fetch queries both tables (orbit_table tag); score() adds the sensitivity variant; vet_dr4 queries both. Test added;
  rehearsal passes; full suite passes.

## 2026-12-02 (~15:00-15:30 UTC, DR4 released): first post-DR4 information (the DPAC BH paper only; no DR4 archive data yet)
- ESA archive live but anonymous TAP queue full (HTTP 429); ARI mid-reload (gaiadr3 tables temporarily unlisted).
- Gaia Collaboration, Mazeh et al. 2026 (A&A, "Gaia DR4: Dormant black holes discovered in binaries"; PDF supplied by the user):
  26 solid BH binaries (BH1-26; 23 new), Table 1 gives the DR4 source_ids. Full 126-entry list with confidence levels in
  gaiadr4.bh_two_body_orbit.
- CHECK against our frozen file: of the 26 solid BHs only BH1 and BH2 (both labelled, not in the primary analysis) had a DR3
  Orbital/AstroSpectroSB1 solution. The other 24, and all 20 uncertain/refuted/verification sources named in the paper, had
  NO DR3 astrometric orbit. (DR4 ids assumed equal to DR3 ids, true for BH1 and BH2; not checked for the others.) So DR3
  orbit-based vetting could not have found the new DR4 BHs: long periods (~600-3,000 d) and fainter sources.
- The paper says the DR3-era RGB+BH catalogues (Andrew+2022, Muller-Horn+2026) share no new solid candidate, and that
  "many of their candidates are now present in the DR4 nss_two_body_orbit table ... but none has a high mass function".
  Qualitatively consistent with our pre-DR4 giant-mass note (giant "BH" masses inflated); to be quantified on our sample.
- Pipeline-relevant facts from the paper:
  * DR4 has BOTH nss_two_body_orbit AND nss_two_body_orbit_supp. Our fetch and the prereg definition use only the main table.
    A DR3 orbit whose DR4 solution sits only in _supp would score Y=0. To be understood from the DR4 docs BEFORE scoring;
    any change is an AFTER-DR4 deviation (Sect. 9).
  * Confirms the column names significance and gof (the paper quotes "gof=2.8"), solution_type, Orbital / SB1 / AstroSpectroSB1,
    OrbitalPoorlyConstrained, OrbitalAlternative.
  * BH2 in DR4 is Orbital + SB1 (no AstroSpectroSB1); our rule picks the Orbital solution.
  * DR4 vetting features worth using in vet_dr4 and the failure breakdown: spurious_signal.astro_scanangle_ampl35_over_error,
    gaia_source.tentative_parallax_bias, nss_masses, epoch astrometry and RV bootstrap (their App. A).
- KIC 3975085 is not in their list (expected: M2 ~2.5-2.8, below their 5 Msun cut).

## 2026-12-02 (~05:00-06:00 UTC, before DR4): independent review of the DR4 scoring code; fixes; prereg 9.3
- A fresh agent compared PREREGISTRATION.md with score_dr4.py / dr4_runner.py and the DR4 draft data model.
  Critical findings, all reproduced by its probes:
  (1) the draft is inconsistent on whether Thiele-Innes is filled for Orbital/AstroSpectroSB1; the code (and the prereg
      wording) would then score EVERY source Y=0 and still report success;
  (2) a missing DR4 value (e.g. period_error) silently became Y=0;
  (3) the Thiele-Innes fallback crashed in both DR4 dark-mass functions (column significance_4 absent there);
  (4) TAP truncation was only a warning, so truncated orbit chunks would become false Y=0;
  (5) top-N depended on tie order (287 duplicate candidate_score values; frozen candidate_rank ignored).
  Plus minor items: labels, mass-bin CIs, hash not enforced, NaN in the JSON, rehearsal coverage gaps.
- The user decided (~05:15 UTC, recommended options; committed 05:23 UTC): orbit = Thiele-Innes OR semi_major_axis on Orbital*/AstroSpectro*
  types; missing a0 error -> a0/significance, other missing inputs -> excluded and counted; top-N from the frozen rank /
  source_id ties, taken before dropping NaN. Recorded in PREREGISTRATION.md Sect. 9.3 (the edit was first blocked by the
  permission system and then explicitly allowed by the user).
- Code: row-by-row dr4_a0, prepare_dr4_orbits, a NaN-safe orbit_outcome (counts), a new top-N rule; fetch with an overflow
  error, chunk cache, retries and a per-type diagnostics table; Y2 in every variant; mass-bin CIs; a per-source outcomes
  CSV; strict JSON; the 9.2 hash enforced.
- Tests: 5 new tests, one per finding. Rehearsal extended with a schema stress scenario (Campbell-only orbits, blanked
  errors, VIM decoys, many-to-one neighbours): passes (Y0 = 0; exactly the 8,443 blanked sources excluded). 108 tests pass.
- The review's design notes (greedy matching, no distance cap, AstroSpectroSB1 significance) are kept and listed as
  limitations in 9.3.

## 2026-12-01 (night): DR4-day vetting kit `gaiadc.vet_dr4` (phase 2)
- Queries NEW DR4 orbits server side (Orbital + AstroSpectroSB1, f_M >= 0.2, significance >= 5), maps them to DR3 via
  dr3_neighbourhood, and takes photometry, extinction and 2MASS/WISE from DR3 (ARI; DR4 moved extinction to
  astrophysical_parameters). It computes the frozen-method m2, the asteroseismic giant M1, the Simon+2026 cut, the K-based
  AstroSpectroSB1 luminous ratio (uncorrelated errors, approximate), optional eRASS:3, and known-list membership.
- ASSUMED: DR4 `gof` is on DR3's goodness_of_fit (F2) scale ("Hipparcos sense" in the draft model). Check on the day.
- Offline test (BH1/BH2 posed as DR4): both pass; BH2 m1_cal 1.18, m2_cal 8.68 vs measured 8.94 +/- 0.34 (frozen 9.78).
- Two bugs caught by the rehearsal: the IR cache ignored the ID list (now keyed by a hash of the IDs); the X-ray step
  crashed when nothing was detected.

## 2026-12-01 (evening): repo PUBLIC (user, before DR4); Simon+2026 quality cut applied to the shortlist
- The user made the repo public on 1 Dec, before the DR4 release (gh: PUBLIC; anonymous HTTP 200).
- Simon+2026 (ApJ 1007, 160; PDF, already in papers/): all DR3 dark companions > 2 Msun except BH1/BH2/NS1 had wrong orbits.
  Their suggested cut (significance >= 10 and goodness_of_fit <= 4) keeps 6 of our 28 m2 >= 2 shortlist:
  493120661435228544, 1002740757557931264, 2222168013975025664, 4097602897229964544, 4189020799389583616,
  5541388898616068224. KIC 3975085 fails it (gof 8.2), consistent with its wrong DR3 period (real, massive binary).
  None of our candidates is in Simon's sample. Post hoc, exploratory; not a prereg change.
- Novelty of the Kepler-PM vs DR3 comparison: one web search found none (Beck+2023 used solar-like oscillators,
  a different method). A proper ADS search is still needed before claiming it.

## 2026-12-01: DR4-eve dry run (DR4_DAY_CHECKLIST.md)
- ESA DR4 page (checked today): release 2 Dec 2026 ~12:00 CET (06:00 ET); data model still the June 2026 draft we built on.
- Fresh clone from GitHub: frozen SHA-256 ec3c5d32...3ac26d reproduced.
- BUG FOUND: `pip install -r requirements-lock.txt` failed on line 1 ("python 3.14.5" is not a requirement). Fixed by
  making it a comment; also pinned the phase-2 extras astroquery 0.4.11 and matplotlib 3.11.1 (installed versions).
  This changes no package used by the preregistered pipeline. After the fix: clean venv install OK; 67 passed, 30 skipped
  (the skips need the gitignored data/).
- `dr4_runner rehearse` passed (identity: 9.1 strata and 9.2 counts 254/117/379, CSV hash ok; corrupted: 0.354 vs ~0.370).
- `phase2_xray_test` smoke-tested end to end on fake DR4 inputs (DR3 posed as DR4, 30% corrupted), outputs to scratchpad.
- The repo is still PRIVATE. The user needs to make it public before the release.

## 2026-11-27 (late night): Kepler pulsation-timing orbits vs DR3 (phase2/KEPLER_PM_VS_DR3_PRE_DR4.md)
- Murphy+2018 (339 PM binaries) -> Gaia via TIC v8.2 cones (the ARI positional upload sat QUEUED for 30 min; abandoned).
  Two parsing bugs fixed on the way (itertuples renames _RA; VizieR TSV dashes line).
- 20 have DR3 Orbital solutions, all unlabelled and in the primary analysis. Periods agree for 19/20; DR3 period errors look
  ~sqrt(2) too small (mean z^2 1.95 without the outlier). Median a0 sin i / a1 sin i = 0.97.
- KIC 6939291 (2102706109980360448): f(M) 0.40 but DR3 m2_dark 0.86 -> a luminous companion makes DR3 UNDERestimate M2.
- Dated pred_Y for the 20 (19 x Y=1, KIC 3975085 Y=0): an external truth set for separating "wrong parameters" from "fake binary".

## 2026-11-27 (late night): KIC 3975085 deeper look; CORRECTION to its P1 prediction
- Kepler LC (15 quarters) + TESS (TIC 184471433, verified via TIC v8.2; SPOC 14/41/54/55, QLP 81/82).
- Our 2-mode pulsation timing: a1 sin i/c = 898 +/- 10 s (Murphy 894: robust), but P = 995 +/- 4 d (formal) vs Murphy
  921 +/- 3. Unresolved method dependence (1.5 orbits of Kepler). CORRECTION: the same-day prediction "DR4 P = 921 +/- 10 d"
  was overconfident; amended to ~900-1010 d. The decisive a0-vs-a1 prediction is unaffected.
- TESS cannot extend the timing baseline: the two modes' phases drift intrinsically across multi-year gaps.
- 1.14-d signal: coherent pure sinusoid, no subharmonic/harmonics/unequal minima -> no ellipsoidal inner binary. No eclipses.
- LAMOST 2 epochs at nearly the same orbital phase (uninformative). Gaia vbroad 203 km/s; RVs uninformative.
- I first launched a TESS search with a TIC number I had not looked up (120570418); it returned nothing and was replaced
  by the verified TIC 184471433. Noted because the user's rule is never to invent IDs.

## 2026-11-27 (night): shortlist literature check; CORRECTION on novelty; KIC 3975085 case study
- Shortlist: 28 candidates with m2 >= 2 Msun after the giant calibration (9 dwarfs, 19 calibrated giants), excluding
  a0/a1 luminous flags. None in El-Badry 2026 tables; none has a dedicated SIMBAD paper (catalogues + Gaia DR3 overview).
  5 are in the Muller-Horn 2026 RGB+BH list (1594082579405063168, 2024006087019202688, 3447366499550224256,
  6026372005837171072, 6719933563947862784).
- CORRECTION (novelty of Task 6): Muller-Horn et al. 2026 ALSO derived giant masses from APOKASC-3 (gradient boosting
  trained on APOKASC-3; their Sect. 3 / appendix, read in PDF). For 274 shared calibrated giants our m1_cal/their mass =
  0.967 (scatter 0.062 dex); m1_ms/their mass = 1.71. This is agreement between two implementations of the SAME calibration,
  not independent validation, and APOKASC-calibrated giant masses for Gaia binary candidates are NOT new. What remains ours:
  quantifying the m1_ms and FLAME bias, and applying the correction to the preregistered sample (prereg 9.2).
- KIC 3975085 = 2073227344255464320 (phase2/CASE_KIC3975085_PRE_DR4.md): independent Kepler pulsation-timing orbit
  (Murphy+2018): P 921.3 d, e 0.175, a1 sin i 1.79 AU, f(M) 0.903 -> M2 >= ~2.6 Msun. Gaia DR3: P 794 +/- 20 (6 sigma off),
  e 0.35, a0 sin i 1.24 AU. Dated predictions: DR4 P ~921 d (so the DR3 orbit scores Y = 0: a known benchmark false negative);
  a0 sin i < a1 sin i (luminous inner binary / triple favoured); a0 sin i ~ 1.79 AU would mean a dark mass-gap companion.
  Flares (Davenport 2016, 271) and 1.14 d rotation (Nielsen 2013) noted; nearest Gaia neighbour 6" and 8.4 mag fainter.
- Timing: the user pointed out Task 8 took ~20 min, not the 1.5 h I reported; I do not measure wall-clock time precisely.

## 2026-11-27 (evening): Task 8, AstroSpectroSB1 a0-vs-a1 check (phase2/A0A1_CHECK_PRE_DR4.md)
- r = a0 sin i / (sqrt(C^2+H^2) plx); dark companion r = 1, luminous r < 1, r > 1 needs a light hot companion.
- corr_vec decoded: column-major upper triangle over the fitted parameters; bit_index = N fitted bits + leading 1
  (DR4 draft data model PDF). DR3 order inferred by analogy, then VERIFIED: for Orbital, sigma(a0) through corr_vec
  reproduces the published significance exactly (median 1.0000, 16-84% 1.000-1.000); wrong orders ~0.45.
  AstroSpectroSB1 gives 0.90 (unexplained 10%); C,H positions supported by the S/N > 5 cut (7% vs 18% below), not proven.
- Parallax zero point: our fit of r vs parallax gives -0.0175 mas, matching Lindegren+2021 "about -17 uas" (PDF).
  Applied as default; no-ZP results kept.
- Data: corr_vec for all 33,467 AstroSpectroSB1 + 3,000 Orbital (data/raw/nss_corr_vec_asb1_plus_orbital_sample.parquet).
- RESULTS: the handoff's "21% have ratio > 1.1" was mostly noise: 1.9% have r > 1 at z > 3. r > 1 does NOT predict
  wrong orbits (AUC 0.56, CI 0.34-0.78, 9 wrong). r < 1 DOES flag luminous companions (AUC 0.78, CI 0.59-0.95, n = 24;
  all 5 dark incl. BH2 at |z| < 2.2). Hypothesis "impostor flag" not supported; "luminous-companion flag" supported (small n).
- Candidates: 52 of 399 AstroSpectroSB1 flagged luminous (40 robust to ZP); these have high candidate_score (0.72 median).
  Among the 6 giants with m2_cal >= 2: 467187751983814272 flagged luminous. KIC 10267850: r = 0.99, consistent.
- Prior art: Arenou+2023 (RX Cam, a1 - a0), Yamaguchi+2024 (flux ratios from joint fits). Population DR3-only flag not found.
- Bug fixed: the first full run crashed silently on rows with NaN parameters (exit code hidden by a pipe); ratio_mc now
  returns NaN for them.

## 2026-11-27 (later): prereg 9.2, giant-mass figure, wind-accretion model (Task 7)
- PREREG 9.2 (before DR4): exploratory Y2_cal for the 724 `giant_calibrated` candidates, M1 fixed at m1_cal from
  phase2/giant_mass_pre_dr4.csv (hash checked at run time), plus m1_cal_lo/hi sensitivity.
  - Implemented in dr4_runner.exploratory_giants together with the 9.1 dm_ms strata (9.1 had not been coded yet).
  - score_dr4.dr4_dark_mass_given_m1, tested to reproduce dr4_dark_mass exactly when M1 = m1_ms.
  - Identity rehearsal reproduces the pre-DR4 counts exactly (254 / 117 / 379), now asserted. Rehearsal passes.
- FIGURE: figures/giant_mass_calibration.png/.pdf (scripts/fig_giant_mass.py). (a) M1/M_seis vs dm_ms for m1_ms and FLAME;
  (b) frozen m2 vs calibrated m2 for the 879 giant candidates.
- TASK 7, wind accretion (src/gaiadc/wind_accretion.py; phase2/WIND_ACCRETION_PRE_DR4.md + csv, sha256 a2c61920...):
  - Formulas read in PDFs: Rodriguez+2024 (BHL Eq. 1, Reimers Eq. 3, v_esc Eq. 4, r^0.5 inflow loss Eq. 6), Xie & Yuan 2012
    (Eq. 11 + Table 1). Giant wind speeds (<10-20 km/s) only via Pacucci & Loeb 2022 (secondhand). Nauenberg WD radius from
    memory (Sirius B check). Choices: v_rel includes v_orb; orbit-averaged 1/d^2; cap at Mdot_w; band fraction 1 (upper bound).
  - VALIDATION: reduction factors 0.0087/0.0033 vs R24 0.009/0.003; Mdot_Edd ok; R24 Eq. 5 normalisation is 6.1e-19
    by exact arithmetic (paper writes 1e-18). DISCREPANCY in R24: their quoted Mdot/Mdot_Edd (5e-12, 5e-9) are 10-40x above
    their own Eq. 5; our BH2 flux is inside their range, BH1 ~10x below it. We follow their equations.
  - RESULTS (714 covered): BH hypothesis ~10^7 too faint (calibrated giants) even at v_esc; still 10^2.4 at 20 km/s winds.
    Dwarfs uninformative (need winds < 50 km/s). Giants with NS-mass companions (146): if accretion reaches the NS
    surface at the BHL rate, 63 should be detected even at v_esc and all 146 for slow giant winds; none are (6 detected,
    all coronal). With the BH-style r^0.5 inflow loss: 0 at v_esc, 54 for winds <= 20 km/s. So the NS constraint is
    CONDITIONAL on the inflow physics. WD: detectable only for slow winds without inflow loss.
  - Sensitivity: beta_R = 0.02 -> 17/146 at v_esc. delta = 0.1 vs 0.5 changes the BH gap 10^6.7 -> 10^7.3.
  - Corrected before commit: BH gap first written as 10^8 (it is 10^6.7 for delta = 0.5); detections among these
    candidates are 37, not 49 (49 was all triaged sets).
- 92 tests pass. Frozen file untouched.

## 2026-11-27: giant-mass calibration against APOKASC-3 asteroseismology (Task 6; pre-DR4 note)
- Truth: APOKASC-3 (Pinsonneault+2025, VizieR J/ApJS/276/69 table4; mass definition and Gold/Silver read in the PDF,
  arXiv:2410.00102). 12,114 Gold+Silver giants with parallax S/N > 10; the table gives Gaia DR3 source_ids.
- RESULT 1: the frozen main-sequence M1 overestimates giant masses by a median x1.67 (RGB) and x2.11 (red clump);
  FLAME by x2.06 / x2.17 (x3 at log g < 2). BH2's 2x is typical. Neither method is usable for giants.
- METHOD: calibrated M1 = median seismic mass of the 50 nearest APOKASC-3 stars in the near-IR CMD M_Ks vs (J-Ks)_0,
  dereddened with RJCE (A_Ks = 0.918 (H - W2 - 0.05), E(J-Ks) = 1.5 A_Ks; Majewski+2011, Zasowski+2013, read in PDFs).
  - First version used the Gaia CMD (G, Bp-Rp). User asked to extend coverage; diagnosis showed that 469/879 giant
    candidates have NO GSP-Phot extinction, which put the reddened ones outside the calibration. Switched to IR (user
    approved; Bayestar considered and not needed). POST HOC, disclosed.
  - 2MASS/AllWISE: IDs from Gaia's best-neighbour tables (ARI), photometry from IRSA by cone + designation check.
    A single ARI query with two LEFT OUTER JOINs hung for > 20 min; separate joins take ~1 s.
  - Colour weight 5 by cross-validation; coverage = kNN distance <= 0.44 (99th pct of reference self-distance).
- VALIDATION: CV scatter 0.087 dex, unbiased (1.009), 16-84% band covers 65%. BH2 1.18 (1.06-1.39) vs 1.07 +/- 0.19.
  BH1 (dwarf) unchanged. RJCE A_Ks/A_G in the Kepler field 0.15 (law ~0.14). Optical and IR calibrations agree to 3%.
- RESULT 2 (879 giant candidates): m2 >= 1.4 for 293 (133-465 over the M1 range); 254 of the 724 in coverage.
  >= 2 Msun: 131 -> 21. >= 3 Msun: 3 -> 0 (they become 2.3-2.6). 129 outside coverage (mostly blue evolved F stars).
- Bug caught by a test: 4 candidates with dm_ms = NaN were labelled dwarfs; now `no_dm_ms_unchanged`.
- Committed as phase2/GIANT_MASS_PRE_DR4.md + giant_mass_pre_dr4.csv (sha256 793caa6d...2773752). Prereg not changed;
  the note commits, as exploratory, to also reporting Y2 recomputed with m1_cal for giant_calibrated stars.
- Small decision: .gitattributes now has `phase2/*.csv -text`, so quoted hashes survive a Windows checkout.
- 82 tests pass. Frozen file untouched.

## 2026-11-27: giant masses with FLAME; 72 km/s star; hot-star RV amendment
- FLAME (Gaia DR3 astrophysical_parameters): 803 of 1,344 candidates have mass_flame (data/interim/flame_candidates.parquet).
  - Giants: FLAME median 2.28 vs main-sequence 2.24 Msun, so FLAME does NOT lower the giant masses.
  - With FLAME, 331 of 410 giants keep m2 >= 1.4; dwarfs 299 of 393.
- CALIBRATION: the Gaia BH2 giant (measured 1.07 +/- 0.19 Msun, El-Badry+2023b, read in the PDF) gets 2.02 (main-sequence)
  and 2.60 (FLAME, flag '10'). Both are ~2x too high. Gaia BH1 (dwarf): 0.98 and 0.91, fine.
  - So the giant inflation is real for the one calibrator, and FLAME is not a fix. Prereg 9.1 clarified (FLAME variant dropped).
  - A real fix needs asteroseismic or spectroscopic masses (e.g. APOKASC/APOGEE), which is phase-2 work. A giant's mass
    from L and Teff alone is degenerate (RGB vs red clump).
  - The meaning of flags_flame was not verified.
- 3369528356272086528 (A0 star, Teff ~9,800 K): 12 APOGEE RVs jump up to 71 km/s in 1 day. No circular orbit with P = 0.3-60 d
  beats noise (rms 10.4 vs 11.0 km/s for noise), so this is measurement failure for a hot star, not a hidden binary.
- Pattern: ALL RV-"inconsistent" verdicts are hot stars (6,100-10,200 K); all "supported" are cool giants.
  Pre-DR4 amendment: hot-star (> 7000 K) predictions withdrawn (phase2/RV_ARCHIVAL_PRE_DR4.md, amended csv). Threshold post hoc.

## 2026-11-27: follow-up of 2127900555635640832 (= KIC 10267850, F3V, SIMBAD SB*)
- The only RV-"supported" frozen candidate that is not a giant (dm_ms -0.88).
  - Gaia GSP-Spec: Teff 7019 K, logg 4.18, [M/H] -0.16, so a slightly evolved F star with M1 ~1.5-1.6 (frozen 1.78).
  - AstroSpectroSB1: P 303.4 d, e 0.15, significance 41. APOGEE single-lined (n_components = 1); 3 APOGEE visits + 1 LAMOST.
- Literature: SIMBAD lists only survey catalogues and the Gaia DR3 multiplicity paper. It is not in El-Badry 2024/2026,
  Shahaf 2023/2024 or Simon 2026 (local PDFs searched), and a web search for "KIC 10267850" found nothing.
- RESULT (CORRECTED the same day): the mass is UNDETERMINED, between ~1.05 and ~1.45 Msun.
  - Units: Gaia's C and H are in AU, not mas. The first version of this entry assumed mas and wrongly called
    a0 > a1 "unphysical". Units now verified: BH2's C,H give K = 27.0 km/s vs 25.23 measured, and the median
    a0 sin i / (sqrt(C^2+H^2) * parallax) over all 33,467 AstroSpectroSB1 orbits is 0.98.
  - Gaia DR3 is internally consistent: K from C,H = 20.3 km/s, equal to the dark-companion K predicted from a0 (20.3).
    The astrometric and Gaia-RV parts agree, so Gaia's own data support a dark companion, M2 ~1.40-1.45 for M1 1.5-1.6.
  - APOGEE (3 visits) with the Gaia orbit shape held fixed prefers K = 16.4 +/- 0.4 km/s, giving M2 ~1.02-1.13.
    That error assumes the Gaia shape is exact. The constrained joint fit, which allows the DR3 parameter
    uncertainties, finds APOGEE and Gaia consistent (p = 0.69). Three epochs cannot settle K.
  - So the companion is a massive white dwarf or a neutron star near the boundary. The candidate remains OPEN.
- Pulsation-timing check (27 Nov): NOT POSSIBLE.
  - No Kepler data: the star is in the KIC but was never a Kepler target. MAST has only TESS (12 sectors, 2019-2024,
    in data/external/tess_kic10267850, 5.6 MB).
  - No delta Scuti pulsations above ~0.3 ppt. The best signal, 5.70 c/d, has per-sector timing errors of 220-2100 s,
    against an expected orbital delay of 226-280 s (the two K values differ by 54 s).
  - Its amplitude is ~3x higher in QLP (wide aperture) than in SPOC (0.03-0.11 ppt), so it is probably a blended neighbour.
- Decisive next data: DR4 epoch RVs (DR4 is expected to publish per-epoch RVs), or new RV follow-up.
- Possible DR3-only feature: a0 sin i vs Gaia a1 sin i (C,H in AU) for AstroSpectroSB1; 21% of all ASB1 have
  ratio > 1.1. Needs errors before use. Not in the frozen scores.

## 2026-11-27: IMPORTANT, giants dominate the secondary-test candidates (found via the RV check)
- 879 of the 1,344 in-analysis candidates (65%) have dm_ms < -2, i.e. they are giants. Their frozen M1, from the
  main-sequence relation, has median 2.15 Msun, which is inflated.
- With a realistic giant mass the companion masses fall:
    M1 = 1.0: median m2 1.13 Msun; only 109 of 879 stay >= 1.4.
    M1 = 1.5: median m2 1.39 Msun; 420 of 879 stay >= 1.4.
- So most "dark companions >= 1.4 Msun" in the secondary test are probably ordinary companions of giants.
  The prereg lists giant M1 overestimation as a limitation but not its scale.
- The frozen file and the preregistered analysis cannot change. Options (user decision): a dated pre-DR4 note adding an
  EXPLORATORY dm_ms-stratified secondary analysis; better giant masses (Gaia DR3 FLAME / APOGEE) for phase 2.
- Related: 7 of the 8 RV-"supported" orbits are giants (APOGEE targets giants), so they are real orbits whose
  dark-companion masses are inflated.

## 2026-11-27: phase 2, archival-RV test of the candidates (`rv_archival.py`; post hoc)
- Data:
  - APOGEE: SDSS DR19 mwm_apogee_allvisit, which includes SDSS-V (DR17 alone was too thin);
  - LAMOST: DR7 LRS stellar (V/156/dr7slrs) at the Harvard VizieR mirror.
  - Raw pulls in data/interim/apogee_dr19_visits_candidates.csv, lamost_dr7_visits_candidates.csv and lamost_cache/.
- PHYSICS NOTE (verified in Halbwachs+2023 App. B): an Orbital solution predicts the RV curve only up to its sign
  (omega vs omega + pi). AstroSpectroSB1 fixes the sign via omega1 = atan2(C, H).
- Method changes while building, each prompted by a test:
  (1) Averaging Monte Carlo draws washed out the amplitude when the phase is uncertain, so each draw is now scored.
  (2) Per-draw scoring wrongly penalised data MORE precise than DR3, and the injection test failed. Replaced by a
      constrained joint fit with the DR3 orbit as prior.
  (3) A labelled wrong orbit was "supported" by 2 epoch groups, so "supported" now needs >= 3 independent epochs.
      Change (3) is POST HOC and disclosed.
- Design choices (small): noise floors 0.5 km/s (APOGEE) and 5 km/s (LAMOST); p < 1e-3 for "inconsistent";
  flat-RV sharpness criterion f_flat < 0.1.
- Validation:
  - BH2: K 24.9 vs 25.23 km/s and omega1 133.4 vs 130.9 deg. BH1: K 85 vs 66.7 (DR3 a0 high); omega ok mod 180.
  - Labels: 6/6 "supported" are reliable; the one "inconsistent" reliable orbit is an SB2 (luminous companion, correct).
  - No labelled wrong orbit caught, so the power to catch wrong orbits is NOT demonstrated.
- Results, frozen candidates (139 in_primary): 8 supported, 6 inconsistent, 125 uninformative or too few RVs.
  - Two inconsistent AstroSpectroSB1 orbits have anti-phased RVs, so the orbit is wrong.
  - Three move 3-4x more than a dark companion allows (luminous companion or inner binary); DR4 astrometry cannot catch these.
- Pre-DR4 per-object predictions: phase2/RV_ARCHIVAL_PRE_DR4.md and phase2/rv_archival_pre_dr4.csv (sha256 bb5515e5...06af).
- Novelty: the method has a precedent (Bashi+2022 for SB1 orbits with LAMOST/GALAH); applying it to the astrometric
  dark-companion candidates with SDSS-V epochs, as a pre-DR4 prediction, was not found in the literature.

## 2026-11-26 night: phase 2, eROSITA DR2 (eRASS:3) triage (`triage_erass3.py`; post hoc)
- Data access without the 1.4 GB catalogue: the official eRODat JSON cone search (DR2_Main) and the multi-position
  upper-limit API. HEASARC has no eRASS:3; CDS was down; the Harvard VizieR mirror has J/A+A/712/A171 (used to check columns).
- Sample: 1,401 frozen candidates + 668 Muller-Horn + BH3 = 2,070 sources; 1,088 in eROSITA-DE (l > 179.944).
- BUG CAUGHT BEFORE USE: in the upper-limit API, band '024' is 0.2-2.3 keV and '023' is 2.3-5 keV. This is inferred
  from depth and not stated on the DR2 page. Using '023' would have weakened every limit ~10x.
- Validation:
  - all 6 eRASS1 detections recovered (flux ratios 0.69-1.33); BH2 still undetected; BH1 and BH3 outside the footprint;
  - 0 optical-loading flags, 0 extended; ~2-3 chance matches expected (1,088 x 0.23%).
  - L_bol tests: our route reproduces Mamajek's own logL to <= 0.05 dex for Bp-Rp <= 4. It is NOT valid for later M
    types (up to 0.3 dex off), so no L_bol is given there.
- RESULTS: 49 detected (39 frozen candidates, of which 37 are in_primary_analysis; 10 Muller-Horn).
  - ALL have log Lx/Lbol between -5.8 and -3.4, so none is above coronal saturation. This is consistent with eRASS1.
  - Both detected labelled candidates are refuted orbits (5839182174066052224, 6281177228434199296).
  - Non-detections: median L_X < 7.7e30 erg/s, log Lx/Lbol < -4.0, too shallow to constrain accretion without a model.
- PRE-DR4 EXPLORATORY HYPOTHESIS, committed before DR4: phase2/XRAY_HYPOTHESIS_PRE_DR4.md and
  phase2/erass3_flags_pre_dr4.csv (sha256 aebb5949...0d42).
  - Claim: X-ray detection -> less often confirmed, controlling for significance, G and parallax.
  - The confound is strong: detected median G 10.2 vs 12.8, parallax 2.04 vs 0.66 mas.
  - Test: `python -m gaiadc.phase2_xray_test` after the DR4 fetch.
  - Calibration: 7% false positives over 200 nulls; power ~0.6-0.9 only for a strong effect.
- 66 tests pass. The frozen file is untouched.

## FROZEN 2026-11-26 22:22 (user: "ok go ahead and freeze")
- `python -m gaiadc.freeze --candidate-source tail` wrote predictions/dr3_frozen.csv (168,065 rows, 36 columns, 44 MB).
  SHA-256 ec3c5d32ebe9400db8c958900d41bc65b13e8beaa0bba9bdf2312221d13ac26d, freeze commit 71140c0, pushed.
  A fresh clone gives the same hash.
- Checks: 61 tests passed; BH1 score_primary 0.70 (rank 2 in its bin), BH2 0.86 (rank 1);
  1,344 candidates in the analysis; 2 vetoed.
- Last-minute prereg correction: labelled subset 281, not 282 (one labelled source is assigned `unresolved`).
- NEVER MODIFY predictions/dr3_frozen.csv.
- STILL TO DO (user): the repo is PRIVATE, so there is no public timestamp yet. Before 2 Dec: Zenodo/OSF deposit, or make the
  repo public, or publish the hash. On DR4 day: `python -m gaiadc.dr4_runner fetch --tap <url>`, then `score`.

## (superseded) STATUS AT END OF AUTONOMOUS WORK (2026-11-26 ~06:30): what needs the USER
1. FREEZE: review PREREGISTRATION.md; choose --candidate-source (Claude
   suggests `tail`, disclosed as post hoc); run
   `python -m gaiadc.freeze --candidate-source tail`; paste the SHA-256 into
   PREREGISTRATION.md; commit and PUSH BEFORE 2 Dec; make the repo public
   and/or deposit on Zenodo. Deliberately NOT done by Claude: irreversible
   and binding in the user's name.
2. XMM spectral fit of 3397077345955454080 (obs 0820311001 / 0861170101):
   needs HEASoft/XSPEC (multi-GB install, which conflicts with the
   laptop-only rule), so the user must OK it or do it. Catalogue hardness
   already suggests a coronal spectrum.
3. Confound checks (origin/stage/distance) for the TESS result WERE run and
   led to the retraction (ee1067d).

## 2026-11-26 (~04:00-05:00, autonomous, user goal: items 1, 2, 4, 6 + start 3)

### 1. Freeze is one command (done)
- `python -m gaiadc.freeze --candidate-source {primary|tail}` (required
  flag; `--no-logistic` optional). Adds `score_logistic_posthoc`
  (log significance + gof_resid + log_aen_over_a0, labels_v2; disclosed
  post hoc) and a `candidate_source` column. Dry runs: tail -> BH2, BH1 are
  #1/#2 in the >= 3 Msun bin; primary -> two refuted sources first.

### 2. DR4-day readiness (done)
- DRAFT DR4 DATA MODEL obtained (ESA anonftp, June 2026; in
  data/external/dr4_datamodel). Key differences from DR3: `solution_type`,
  `gof`, `semi_major_axis(_error)` published; significance for ASB1 is
  "before the uncertainties are corrected", so sigma(a0, DR4) must come from
  semi_major_axis_error, not a0/significance (fixed in score_dr4 and the
  prereg). DR4 has `dr3_neighbourhood` (source_id, dr3_source_id,
  angular_distance, magnitude_difference) and warns not to match by
  identical id. DR4 nss_two_body_orbit has 5,901,111 rows (all types).
- `score_dr4`: match_dr4 (closest, |dG| < 0.5, no reuse), prepare_dr4_orbits
  (astrometric = has Thiele-Innes; highest significance if duplicated).
- `dr4_runner.py`: fetch (gaiadr4.* tables, chunked upload) / score (all
  prereg analyses, Holm-corrected H2-H9, mass bins, top-N, named subsets,
  JSON to results/) / rehearse.
- REHEARSAL PASSED (DR3 posing as DR4): identity gives 0 not confirmed;
  30% periods x1.5 + 10% removed gives 35.4% not confirmed (expected ~37%);
  random-corruption AUC 0.47. Found and fixed a single-class crash.

### 4. Novelty of multiwavelength triage (agent; key quotes verified)
- UV/SED triage NOT novel: Ganguly+2023 (GALEX + SED for 187 candidates;
  "five ... wrongly identified as neutron stars"); Shahaf+2024; An & Gu
  2026 (arXiv:2601.22490) did SED + UV + kinematics on the Muller-Horn
  candidates (182 priority, 19 BH).
- X-ray at sample level appears OPEN: only Sbarufatti+2024 (Swift, 6
  objects; "upper limits of the order of 1e-13 erg cm-2 s-1"). No eROSITA
  study of DR3 astrometric candidates found.
- Muller-Horn+2026 tables are public: Zenodo doi:10.5281/zenodo.17271785.

### 6. Has anyone looked at the shortlist? (done, SIMBAD Harvard mirror)
- Shortlist (69): 35 not in SIMBAD; 44 with 0 refs. The only papers are the
  Gaia DR3 multiplicity paper (20) and survey releases (RAVE, GALAH, APOGEE
  -> archival spectra exist for some). NONE in targeted follow-up (not even
  Shahaf+2023 triage I). Caveat: SIMBAD may not index all catalogue papers
  (e.g. Shahaf+2024).
- Unresolved (24): 14 in Shahaf+2023, 4 in Ganguly+2023, 3 in
  Sbarufatti+2024 (Swift X-ray).

### 3. Triage started: X-ray step (`triage_xray.py`)
- eRASS1 via HEASARC TAP (`erass1main`). Footprint MEASURED: all 930,203
  sources at l = 179.94-359.94 deg. Match: < 3*sqrt(err^2 + 1") and < 20".
- Covered: shortlist 34/69, unresolved 13/24, labelled tail 31/71; BH3 and
  BH1 not covered; BH2 covered and NOT detected (consistent with
  Rodriguez+2024).
- Detections: shortlist 5226674761983825792 (1eRASS J115035.8-734806,
  3.3", DET_LIKE 7.5, L_X 4.8e29 erg/s); refuted 6281177228434199296
  (L_X 3.5e29) and refuted 5839182174066052224 (L_X 1.6e30).
- Labelled: refuted 2/14 detected vs reliable 0/17 (Fisher p ~ 0.2,
  suggestive only). L_X of 1e29-1e30 is typical of coronally active stars,
  so detection is a red flag for a luminous/active companion.
- SHORTLIST DEPENDS ON THE MODEL: the pre-cut pool (M2 >= 1.4, AMRF > 0.6,
  not vetoed, unstudied) has 329 sources; the top 69 by tail / primary /
  logistic / v2feat / significance overlap only 38-48 with the original
  list. 35 are in ALL lists (robust core: data/interim/shortlist_robust_core.csv);
  102 are in ANY. Triage the union of 102, and treat the core as highest
  confidence.
- Lessons from the X-ray-detected sources (log Lx/Lbol via the Mamajek BC):
  - refuted 6281177228434199296: -4.25, gof_resid +2.6, log_rv_ratio -0.92
    (Simon+2026 RV orbit: 273 d, not Gaia's 154 d);
  - refuted 5839182174066052224: -3.50, e = 0.90, gof_resid +2.2;
  - shortlist 5226674761983825792: -4.77 but a CLEAN fit (gof_resid -3.8)
    and an RV-consistent orbit (log_rv_ratio -0.03), dm_ms -1.0
    (overluminous: subgiant or luminous companion). WORTH A CLOSER LOOK.
  - Physics: high Lx/Lbol needs fast rotation (P_rot of days), but these
    orbits (150-530 d) cannot tidally spin the star up, which hints at a
    hidden tight inner binary (hierarchical triple, a known impostor).
    Heuristic rule (to be tested): active + long period + poor fit ->
    likely triple; active + clean RV-consistent orbit -> inspect.
- Muller-Horn X-ray (eRASS1): 349/668 covered, 3 detected; none in the
  An & Gu 2026 PDF text:
  - 5954979508893805056 (RGB, R = 4.4 Rsun, M2_fit 4.7, P_fit 182 d):
    L_X 1.2e31, log Lx/Lbol -3.4 (near saturation), Gaia RV spread
    86 km/s. Locked rotation at 182 d would be only ~1.2 km/s, so it is
    either an active giant spun up by something else, or accretion.
    MOST INTERESTING OBJECT SO FAR.
  - 5859795474474555264 (MS, P_fit 35 d, M2_fit 4.1): L_X 1.5e30, -3.8.
  - 6631448888216229760 (MS, P_fit 85 d, M2_fit 8.2): 12.3" separation
    (loose), -4.2.
- MULTI-CATALOGUE X-RAY (`triage_xray_multi.py`; 2RXS, 5XMM-DR15, CSC 2.2,
  2SXPS via HEASARC upload cross-match; acceptance radius per catalogue):
  12 extra matches (shortlist union 2, Muller-Horn 10; labelled tail 0;
  BH3 0). Combined with eRASS1: 18 unique X-ray-detected candidates
  (data/interim/xray_combined.csv).
  - ALL have log Lx/Lbol between -3.06 and -4.85, the active-star range.
    None exceed the ~1e-3 coronal saturation level (standard result,
    e.g. Wright+2011; to verify), which accretion would not respect. The
    most active sit AT saturation, yet orbital periods of 34-1600 d cannot
    spin them up, so the population is consistent with active stars spun
    up by something else (hidden inner binaries / triples, or youth).
  - Objects worth a closer look: 5954979508893805056 (MH giant, eRASS,
    1.2e31, -3.4, 182 d); 4149900446250582912 (MH MS, XMM 2.9", 1.2e31,
    -3.1, archival XMM data exist); 6125227275168177792 (our shortlist,
    XMM 1.2", 3.9e30, -3.8, P 800 d, archival XMM); 4201219395570443392
    (shortlist, ROSAT 26" loose, 8.8e31, -3.1); 5226674761983825792
    (shortlist, eRASS, -4.5).
  - Lbol here uses the Mamajek dwarf BC with NO extinction, which is
    approximate (a few tenths of a dex).
  - Implementation notes: HEASARC prefixes returned columns with the table
    alias (u_sid, r_ra); pyvo has no timeout by default (a run hung 30+
    min), so a timeout session + retries + per-catalogue cache were added.
- TESS ROTATION TEST (`triage_tess.py`; lightkurve 2.6 installed; coordinate
  search, since CDS was down; Lomb-Scargle 0.2-13 d per sector; FAP < 1e-3;
  periods must agree within 10% across sectors; ~13.7 d / 1 d flagged):
  - X-ray detected: 5/18 fast (<10 d) vs G-matched X-ray-undetected
    Muller-Horn controls 3/30. Fisher one-sided p = 0.12: SUGGESTIVE,
    not significant.
  - 5954979508893805056 (MH giant, the "most interesting"): P = 6.12 d in
    4 sectors (20 ppt). R = 4.4 Rsun gives ~36 km/s, which points to an
    RS CVn-type binary with a ~6-d companion; the 182 d / 4.7 Msun
    inference was likely fooled by RV scatter. DOWNGRADED.
  - 5226674761983825792 (our shortlist): 0.24 d in 4 sectors (3.9 ppt),
    likely a W UMa contact binary (P ~ 0.48 d, LS at half period). That
    explains the X-rays and the 1-mag overluminosity: LIKELY HIERARCHICAL
    TRIPLE.
  - Refuted 5839182174066052224: 0.62 d; refuted 6281177228434199296:
    5.15 d. Both spun up, consistent with their refutations.
  - Caveat: 21" TESS pixels, so neighbours may contribute; check
    contamination.
  - CONTAMINATION CHECK (Gaia neighbours within 42"; needed neighbour
    amplitude = A_obs * (1 + r) / r). Detected group: 1321226124589490944
    (97%), 5226674761983825792 (46%), 6281177228434199296 (40%) are
    probably intrinsic; 5954979508893805056 (20%) is likely intrinsic;
    5839182174066052224 (neighbour 0.8 mag fainter at 12", 4.7%) is
    AMBIGUOUS. All 3 control fast rotators need only 2-5% (plausible
    blends). Secure cases: ~4/18 vs 0/30, but that cut was chosen post
    hoc, so no p-value is claimed; the full control run decides.
    `contamination()` was added to triage_tess.py (plausible if < 10%).
  - FULL CONTROL RUN DONE (340 X-ray-undetected MH candidates in the
    eRASS1 footprint, G 9-15, all with TESS data):
      fast (< 10 d, consistent): detected 5/18 (28%) vs controls 26/340
        (8%), Fisher one-sided p = 0.013  <- the cleaner test (designed
        before the full control results)
      fast & not a plausible blend: 4/18 (22%) vs 6/340 (2%), p = 0.0008
        (supporting only: the 10% blend threshold was set after seeing the
        first 48 stars)
    CONFOUND CHECKS: RESULT RETRACTED.
      Muller-Horn only (same origin): 2/14 vs 26/340, p = 0.31.
      MH main sequence: 1/10 vs 17/128 (p = 0.77). MH RGB: 1/4 vs 9/212 (p = 0.17).
      MH with matched parallax range: 2/14 vs 25/301 (p = 0.34).
      Distance confound: detected parallax median 1.54 vs controls 0.71 mas
      (Mann-Whitney p = 0.002; flux-limited X-ray selection).
    The p = 0.013 was driven by the 3 non-MH detected sources (2 refuted
    labelled orbits + 1 shortlist), which were selected by different
    routes. Only the post-hoc blend-filtered version stays marginal
    (p ~ 0.04). CONCLUSION: "X-ray detection flags spun-up impostors" is
    plausible but NOT demonstrated. What stands is object-level: MH giant
    5954979508893805056 (6.1 d rotation, likely RS CVn) and shortlist
    5226674761983825792 (likely contact-binary triple).
    Original caveat (now addressed): mixed origin of the detected
    group (MH/shortlist/labelled) vs MH-only controls; distance and
    evolutionary-state matching; X-ray flux-limit selection.
    Output: data/interim/triage_tess_compare.csv.
  - (superseded) To firm up: run all ~340 X-ray-undetected MH candidates in the
    footprint plus our candidates (~2-3 h); contamination check.
- GALAH DR4 (Data Central TAP, galah_dr4.mainstartable; CDS-independent):
  only 53/1090 candidates and labels are covered. The SB2 test
  (rv_comp_2) can't be validated (the one known SB2 is not flagged).
  vsini supports the spin-up picture at object level:
  5839182174066052224 39.7 +/- 2.0 km/s (TESS 0.62 d);
  5329937870413476352 (MH giant, CSC) 16.2 km/s; TESS-fast controls
  21.6 and 37.8 km/s; refuted vs confirmed-dark medians 22 vs 3 km/s
  (n = 2 each). Several spectra have nonzero flag_sp (64/96), so these
  are indicative. Output: data/interim/galah_dr4_candidates.csv.
- 5XMM HARDNESS (catalogue ep_hr1..4) for 3397077345955454080 (~1900
  counts; serendipitous in XMM obs 0820311001 / 0861170101, targets HD
  36408 / HR1847 ~4' away): HR1 +0.69, HR2 -0.13, HR3 -0.65 +/- 0.05.
  Peaked in the middle bands with a steep high-energy fall-off: a soft
  thermal/coronal spectrum, not an accretion power law. Consistent with
  log Lx/Lbol -3.8, so an ACTIVE STAR. Exact 5XMM band energies not
  verified here; a quantitative XSPEC fit remains for the user.
- XMM SPECTRAL FIT WITHOUT HEASOFT (`xmm_fit.py`: forward folding with PPS
  SRSPEC/BGSPEC/SRCARF + canned RMFs from the XMM CCF extras/responses
  directory; Poisson/Cash likelihood with scaled background; power law vs
  bremsstrahlung; no lines, no absorption). VALIDATED on simulated
  spectra: parameters recovered; the model choice is usually correct.
  3397077345955454080 = source #2 in obs 0820311001 and #1 in obs
  0861170101 (1.5-1.8"):
    faint epoch, pn (241 cts): PL Gamma 1.61 preferred (dC 15.6)
    BRIGHT epoch, pn+MOS (1454 cts): bremss kT 1.97 +/- 0.08 keV preferred
      (dC 21.5)
    both epochs jointly (1839 cts): PL 1.87 preferred (dC 10.8).
  UPDATE: the joint fit was rewritten to profile the per-spectrum norms
  (1-D bounded fits) inside a 1-D search on the shape parameter, so it is
  robust. Results are unchanged; the zero-width PL interval is a
  profile-grid resolution artefact (sigma < grid step).
    faint epoch, 3 cameras (385 cts): PL Gamma 1.76 +/- 0.07 preferred
      (dC 23.5; bremss kT 3.0)
    bright epoch, 3 cameras (1454 cts): bremss kT 1.97 +/- 0.08 preferred
      (dC 21.5; PL 1.90)
  The spectral shape CHANGES between epochs, oddly: the bright state is
  cooler/thermal and the faint state harder (flares usually get hotter).
  Neither single-component model fits both, so the source is NOT cleanly
  explained. A multi-T APEC + absorption analysis in XSPEC is needed
  (user project).
  The source varied ~5x between epochs (flare-like). The bright-epoch ~2 keV
  plasma, the variability and log Lx/Lbol -3.8 all point to a FLARING
  ACTIVE STAR. Not definitive: needs a multi-T APEC + absorption fit in
  XSPEC.
  CORRECTION: the earlier "HR3 -0.65 means soft coronal" reading was naive.
  Catalogue hardness ratios are in counts, and the EPIC effective area
  falls steeply above ~2 keV, so hard spectra also give negative HR3.
- ARCHIVAL X-RAY SPECTRA AVAILABLE (data/interim/xray_archival_observations.csv):
  - 3397077345955454080 (MH MS, P_fit 82 d, M2_fit 3.0): ~1900 EPIC
    counts (5XMM J053231.0+170502, 27 ks). Enough for an XSPEC test of
    tbabs*apec (coronal) vs tbabs*powerlaw (accretion) with Cash
    statistics. FOR THE USER (HEASoft/XSPEC not installed here).
  - 4054409682448019456: ~295 counts (crude spectrum). Others 14-112
    counts: hardness ratios only. Our shortlist 6125227275168177792: ~40.
  - The xmmssc `obsid` column came back empty: find the observations by
    position in the XMM archive. CSC: 1-3 ACIS observations each for
    1321226124589490944, 6004748219827974784, 5329937870413476352.
- Remaining next steps:
  archival XMM/Chandra spectra for the ~12 with pointed data (XSPEC);
  GALAH/RAVE spectra for activity lines; DR4 epoch RVs on 2 Dec.
- IR hidden-light test (`triage_ir.py`, G-Ks excess vs the Mamajek dwarf
  locus, 2MASS from the ARI `twomass` table): VALIDATION FAILED. AUC 0.48
  for luminous SBX SB2 vs El-Badry confirmed-dark (n = 66). BH1 (no
  luminous companion) shows a +0.49 "excess" from reddening (E(B-V) =
  0.335; only E(BP-RP) was removed). Near-twin SB2s don't change colour.
  NOT used for triage. A proper version needs SED fitting with extinction
  and 2-component models (as in Ganguly+2023 / An & Gu 2026).
- Next: eRASS1 upper limits for non-detections (MPE upper-limit products);
  run on the full candidate list and the Muller-Horn catalogue; IR/SED
  hidden-light check; archival RVs (RAVE/GALAH/APOGEE).

---

## 2026-11-26 (03:00-04:00, autonomous while the user slept): labels_v2 from SBX

### Done
- SBX (Merle+2026, arXiv:2602.17870, MNRAS 547; VizieR B/sbx, fetched from
  the CfA mirror because CDS was down). Verified in the paper: 4,003 SB9
  systems, 3,976 with Gaia DR3 ids; 827 overlap Gaia NSS, 655 reliable by
  a 10% P/e criterion.
- 231 of OUR DR3 orbits have an SBX orbit. The labelling rule (Merle
  criterion; orbits published >= 2022 excluded as possible Gaia input;
  P ratio > 3 = different orbit of a multiple) was fixed and the labels
  were COMMITTED (2a5c05e) before any CV.
- One rule change, made before CV after inspecting the disagreements: a
  triple with Gaia P = 454 d vs an SBX inner orbit of 0.42 d is excluded,
  not labelled wrong.
- labels_v2: 278 orbit labels (233 reliable, 45 wrong) >= 200, so under
  the pre-specified rule the PRIMARY model = the same GBT/v1 features
  retrained on labels_v2.

### Results
- Out-of-sample: the v1 (tail-trained) model on the 207 SBX labels scores
  AUC 0.81 [0.69, 0.91] vs SIGNIFICANCE 0.97 [0.94, 0.99]. The tail model
  generalises worse than raw significance (selection bias confirmed on
  independent data).
- The Simon+2026 cut scores AUC 0.59 on SBX (median G = 8.3). GoF <= 4
  penalises bright stars, as predicted from the gof_resid analysis.
- CV on labels_v2: GBT 0.948 +/- 0.030 vs significance 0.950 +/- 0.032.
  A genuine tie, now with tight error bars.
- By label subset (tail n=69 / SBX n=207):
  primary 0.867/0.965; tail model 0.905/0.806; v2feat 0.874/0.967;
  significance 0.882/0.971; Simon 0.880/0.586.
- In the >= 3 Msun bin, the new primary ranks two REFUTED high-significance
  sources (3509370326763016704, sig 76; 6281177228434199296, sig 24) above
  BH2 and BH1. The tail model ranks BH2/BH1 above them.

### Overfitting / model-type check (labels_v2 CV, 5x30)
- significance 0.950; primary GBT 0.949; monotone GBT 0.948; heavily
  regularised GBT 0.938; logistic(log sig) 0.950; logistic(+gof_resid)
  0.958; logistic(+gof_resid+log_aen_over_a0) 0.963 +/- 0.024.
- Primary permutation importance: significance 0.167, next 0.010, so
  the primary is essentially significance and its extra splits fit noise.
- The 3-feature logistic was chosen post hoc (after CV), so it can't be
  primary; proposed as a disclosed post-hoc secondary score.
- Simon+2026 scope (quoted): cut intended "for objects selected from the
  extreme tails ... (or perhaps more generally if one prefers to
  prioritize sample purity over completeness)". In the tail it is
  fine (0.88); the "more generally" extension fails for bright stars
  (0.59 on SBX) because GoF is inflated at G < 13.

### Hidden companions like BH3 (discussed 26 Nov)
- BH3 (Gaia DR3 4318465066420528000; 32.70 +/- 0.82 Msun, P = 11.6 yr,
  590 pc) has NO DR3 orbit (checked: not in our table; DR3 RUWE 3.41,
  non_single_star = 0).
- CORRECTION: Claude first said it was missing because P > baseline.
  Muller-Horn+2026 state BH3 "did not meet the S/N criteria for
  inclusion" (strict parallax S/N cut). The long period plausibly
  contributes, but the documented reason is the quality cut.
- The idea of predicting hidden companions from DR3 summary statistics is
  ALREADY DONE: Muller-Horn, Rix, El-Badry+2026 (arXiv:2510.05982, A&A)
  forward-model RUWE + RV scatter for 3M giants, giving 389 giant
  candidates with M2 > 3 Msun (+279 main-sequence candidates). Do not
  duplicate.
- Plan: use their catalogue as a second INPUT to the phase-2 triage
  pipeline (SED/IR, GALEX, eROSITA/X-ray, archival RVs); check whether
  anyone has done multiwavelength triage of it. Acceleration solutions
  (nss_acceleration_astro) are a less-crowded avenue (Simon+2026).

### DECISION NEEDED (user)
- Add the 3-feature logistic as a post-hoc secondary score? (Claude: yes.)
- Which score drives `candidate_score` (secondary test, compact-object
  tail)? Options: (a) keep the primary (rule-consistent); (b) tail model
  (domain-matched; must be disclosed as chosen after seeing the in-bin
  ranks); (c) freeze both and designate one. Claude's suggestion: (c) with
  (a) designated, to stay strictly rule-consistent, and report (b) as
  secondary.
- The validate_frozen BH in-bin rank assertion was replaced by a printout
  (rank depends on this decision).

---

## 2026-11-26 (night): Session 1 continued: freeze ready

### Done
- Extra data downloaded (`query_extra.py`): positions/proper motions/scan
  statistics for all 168,065; DR2 counterparts for 164,300 by same-id
  (100% verified by position and G) plus 3,754 via dr2_neighbourhood;
  ipd_gof_harmonic_phase; variability classes (11,338).
- Image-alignment test (H7): ipd_gof_harmonic_amplitude is < 0.1 for ALL
  orbits (DR3 input cut, Arenou+2023), so strong blends were pre-removed.
  The population shows only a tiny alignment excess (+0.014 +/- 0.003);
  label AUC 0.59. Kept as hypothesis H7, small effect expected.
- Variability: 11,807 VARIABLE, 476 ECL (18 among the M2 >= 1.4
  candidates). Frozen as exploratory (expl_*).
- `assemble.py` -> features_full.parquet; freeze dry run OK (31 columns,
  36 MB). BH2 #1 and BH1 #2 within the >= 3 Msun candidate bin.
- Skipped the single-star calibration query (heavy on the mirror; only
  needed for the now-exploratory DR2 check). A provisional floor of
  0.1 mas/yr is documented.

### Decisions (user)
- DR2-DR3 check demoted to exploratory (not independent of DR3).
- Faculty outreach postponed. First check what EXISTING archival data
  covers the candidates.

### Pre-freeze hardening (done)
- freeze.py validates before writing; requirements-lock.txt; README
  reproduction steps; prereg notes software versions and the giant-mass
  limitation.
- NOTE: the GitHub repo is PRIVATE, so its timestamps are not publicly
  verifiable. Before 2 Dec: make it public and/or deposit on Zenodo/OSF
  (user's decision).
- CDS (SIMBAD/VizieR/XMatch) was unreachable at ~03:00 on 26 Nov; retry
  the SIMBAD check of the 69-source shortlist (data/interim/shortlist_dr3.csv)
  later. None of the 69 appear in our downloaded papers.

### Decision (user, 26 Nov ~03:15): Option A, expand the labels before freezing
- Source: independent spectroscopic orbits (SBX, which superseded SB9 in
  June 2025, per sb9.astro.ulb.ac.be; APOGEE binary catalogues if CDS is
  back). Label a DR3 orbit reliable or wrong by period agreement.
- PRE-SPECIFIED RULE (in PREREGISTRATION.md): if labels_v2 has >= 200
  labels, the primary model is the same GBT retrained on labels_v2;
  otherwise v1. The other model is frozen as secondary.
- Timeline: label work 27-28 Nov; retrain/CV 29 Nov; FREEZE 30 Nov. Hard
  fallback: if labels_v2 is not clean by the evening of 29 Nov, freeze v1
  on 30 Nov.
- Reason: 69 tail-only labels give CV errors of ~+/-0.08 AUC, which cannot
  detect real improvements, and they don't represent the bulk catalogue
  that the primary DR4 test is scored on.

### Next
1. User reviews PREREGISTRATION.md, then: python -m gaiadc.freeze; put
   the SHA-256 in PREREGISTRATION.md; commit and push BEFORE 2 Dec.
   Make the repo public and/or deposit on Zenodo/OSF.
2. Phase 2: archival-coverage survey of the ~70 shortlisted candidates
   plus the 24 unresolved (RV surveys, GALEX, eROSITA, Chandra/XMM,
   TESS/ZTF); cross-check against Shahaf+2023/2024 catalogues.
3. Make the pipeline DR4-ready.

---

## 2026-11-25: Session 1: skeleton, data-access recon

### Done
- Milestone 1: repo skeleton (`data/` gitignored, `src/gaiadc/`, `tests/`,
  `notebooks/`, `predictions/`, README, this log). `pytest` configured via
  `pyproject.toml` (`pythonpath = src`).
- Verified from ESA that the DR4 release date is **2 Dec 2026**.
  That is 7 days from today.
- Found that the **ESA Gaia archive (gea.esac.esa.int) is offline** ("temporarily
  unavailable due to preparations for DR4"). `astroquery.gaia` points there.
- Found that the **ARI Heidelberg TAP mirror** (`https://gaia.ari.uni-heidelberg.de/tap`)
  serves `gaiadr3.nss_two_body_orbit` and `gaiadr3.gaia_source`. Pulled the real
  column list from its `TAP_SCHEMA` (not from memory).
- Solution-type counts on the mirror: Orbital 134,598; AstroSpectroSB1 33,467
  (together 168,065 rows). Others exist: OrbitalTargetedSearch(Validated),
  OrbitalAlternative(Validated), SB1, SB2 and so on.

### Decisions (small, decided here)
- Added a `tests/` directory (the rules require physics tests).
- Python package lives at `src/gaiadc/`. Paths are centralised in `paths.py`.
- Gradient boosting will use scikit-learn's `HistGradientBoostingClassifier`,
  which avoids an extra dependency (xgboost or lightgbm).

### Later in session 1
- User approved: pyvo plus the ARI mirror (same DR3 data, different host); the
  compressed 7-day plan; dropping gaiamock simulations for now. Skeleton
  committed and pushed (61e36d9).
- Milestone 2 download. A server-side join was too slow (about 80 min
  projected), so it was replaced by a two-step method: the orbit table alone
  (99 s), then a `TAP_UPLOAD` join of the source_ids to `gaia_source` in
  5k-row chunks. Each chunk is cached under `data/raw/parts/` and the run
  resumes if interrupted.
- `corr_vec` (231 floats per row) is deliberately left out of the bulk
  query. It will be fetched later only for the short list, for error
  propagation.
- Literature review: 16 arXiv PDFs in `papers/` (gitignored), with summaries in
  `papers/REFERENCES.md`. Checked by hand against the PDF text:
  - Gaia BH1 = DR3 4373465352415301632, nss_solution_type Orbital
    (El-Badry et al. 2023a).
  - Gaia BH2 = DR3 5870569352746779008, AstroSpectroSB1 (El-Badry et al. 2023b).
  - Both IDs agree with Tanikawa 2023 and Chakrabarti 2023 (checked by the agent).
  - El-Badry et al. 2026 (arXiv:2608.06453): 76 astrometric candidates,
    16 shown spurious early on, 51 many-epoch orbits; about 60% reliable.
    Main label source. The 41 confirmed / 10 refuted split still needs
    checking against its Table 7.
  - Simon et al. 2026 (arXiv:2603.20371): every DR3 candidate above 2 Msun
    except BH1, BH2 and NS1 has an incorrect Gaia orbit.
  - Prior art: Sahlmann & Gomez 2025 (gradient-boosted trees on DR3 orbits,
    planet/BD end); Shahaf AMRF triage; gaiamock.
  - No preregistered per-source DR4 test was found.

- **Scoring target (user decision):** option 3. PRIMARY test = DR3 orbit
  reliability (does DR4 contain a consistent orbit?). SECONDARY test = the
  dark companion survives (DR4 mass function and implied M2 stay above a
  threshold). The exact rules for matching, consistency and missing sources
  must be fixed in PREREGISTRATION.md before the freeze.
- **Milestone 2 done.** 168,065 rows (Orbital 134,598; AstroSpectroSB1 33,467),
  59 columns, 49 MB, cached at `data/raw/nss_orbital_dr3.parquet`. All
  validation checks passed.
- **Milestone 3 done.** `physics.py` (Halbwachs+2023 App. A and Eq. 13),
  `primary_mass.py` (Pecaut & Mamajek dwarf table v2022.04.16, M1 from M_G,
  plus `dm_ms` = CMD offset from the main sequence), `derive.py`, which writes
  `data/interim/derived.parquet`. 22 tests pass: synthetic Thiele-Innes round
  trip, a Kepler-built binary, Sun-Earth, distance-modulus units, published
  BH1/BH2 numbers.
  - Small decisions: the main-sequence mass uses A_G = ag_gspphot (0 if
    missing), no extrapolation outside M_G 0.5-16.4 (giants get NaN M1,
    5,391 rows), the orbital-solution parallax is used everywhere, and
    Julian year 365.25 d.
  - Known limitation: the Mamajek table has ~0.05 Msun mass wiggles among
    A stars (from the table itself), which is negligible here.
- **Milestone 4 PASSED.** By f_M, BH1 ranks 3 and BH2 ranks 5 of 168,065.
  BH1 a0 = 2.98 mas (published 3.00 +/- 0.22); BH2 f_M = 6.72 (published
  6.72 +/- 0.5). BH2's M1 is overestimated (2.0 vs ~1 Msun) because it is a
  giant, which is correctly flagged by dm_ms = -4.7.
  - Ranks 1, 2 and 4 (3640889032890567040, 4467000291193143808,
    6281177228434199296) were all rejected in El-Badry+2023a Appendix E,
    so a mass-function ranking alone is not enough.
  - Distribution: median f_M = 0.046 Msun; 1,403 sources have implied
    M2 > 1.4 Msun, and 11 have M2 > 3.

- **Milestone 5: labels v1 (`labels/labels_v1.csv`, committed).**
  - Primary source: El-Badry+2026 machine-readable Tables 3, 4 and 7, pulled
    from the 3.2 GB CaltechDATA zip with HTTP range requests (about 300 kB
    downloaded; `remote_zip.py`). The PDF text was NOT used for labels,
    because the multi-column layout scrambles the Notes column.
  - Supplementary hand-entered labels (each quoted in `labels.py`):
    El-Badry+2023a App. E (1), El-Badry+2024 NS Table 3 (2), Simon+2026 (4).
  - orbit_ok: 41 reliable / 30 refuted / 12 excluded. dark_ok: 41 / 31 / 11.
  - Excluded (NaN): no or incomplete follow-up, possible EB, sdB primary, and
    2 sources whose Table 4 membership contradicts their Table 7 note.
  - Small decision: no label for "fainter than G = 15" sources; no guesses.
- **Features (`features.py`).** 27 features covering orbit, physics, solution
  quality, gaia_source diagnostics and photometry, plus two new physics
  features: `log_rv_ratio` (Gaia RV peak-to-peak / predicted 2K) and
  `period_over_baseline` (DR3 = 34 months, Holl+2023). 30 tests pass.
- **Single-feature AUCs on the 71 labelled sources:**
  - log_rv_ratio 0.975, but only 13 labelled sources have Gaia RVs. True
    orbits sit at log ratio 0.00 +/- 0.10 (the predicted K matches); refuted
    ones at -0.75.
  - significance 0.89; goodness_of_fit 0.80.
  - log_m2_dark 0.87, with HIGHER M2 meaning MORE likely spurious, which is
    a selection effect (see open question).

- **Design decisions (with the user):**
  - The reliability model sees NO mass features (f_M, M2, AMRF, M1, a0).
  - **Physics veto (user's idea):** f_M > 50 Msun is implausible. M2 >= f_M
    for any dark companion, and the most massive known Galactic stellar BH
    is Gaia BH3 at 32.70 +/- 0.82 Msun (Panuzzo+2024). This vetoes 2 DR3
    sources (ranks 1-2, both already refuted).
  - Panuzzo+2024 also reports that among 1.5M preliminary DR4-pipeline
    orbits, "no other solution has a mass function larger than 20 Msun"
    besides BH3. This is public prior knowledge that the f ~ 120 DR3
    solutions did not survive.
  - Mass bins (<1.4, 1.4-2, 2-3, >=3) are used for stratified reporting and
    an explicit final ranking, not as features.
  - The ~23 unresolved candidates (12 from El-Badry+2026 plus 11 faint NS
    candidates from El-Badry+2024) are to be named in PREREGISTRATION.md.
    Archival follow-up (LAMOST/APOGEE/GALAH RVs, GALEX, eROSITA, SED)
    happens after the freeze, and archival data used for labels must
    never also be used as features.
- **Milestone 6 baseline (`model.py`).** HistGradientBoosting (depth 2, 150
  iterations, lr 0.05, min leaf 5) on 22 quality features. Repeated
  stratified 5-fold x 50 on 69 labels (41 reliable / 28 refuted, after the
  veto):
  - GBT AUC 0.901 +/- 0.076 (OOF bootstrap 95% CI 0.82-0.97); Brier 0.140
    vs 0.241 for the base rate.
  - Significance alone 0.882 +/- 0.091 (CI 0.80-0.96).
  - Simon+2026 cut (significance >= 10, GoF <= 4) 0.880 +/- 0.083; this cut
    was tuned on overlapping sources, so it is optimistic.
  - => The GBT does NOT significantly beat significance alone. Permutation
    importance shows the model is essentially significance + GoF, i.e. it
    rediscovers the literature cut. log_rv_ratio goes unused (only 13
    labelled sources have Gaia RVs).
  - Mass-bias check: adding mass features gives no AUC gain (0.895) but
    lowers out-of-fold P(reliable) for BH1 from 0.69 to 0.35 and for BH2
    from 0.84 to 0.59. This confirms the bias empirically.
  - Per bin (OOF accuracy): <1.4 0.94; 1.4-2 0.76; 2-3 0.80; >=3 0.67.

- **Grounding the DR4 consistency thresholds (empirical, from El-Badry+2026):**
  - RELIABLE orbits (Table 3 joint fits vs DR3): period |diff| max 2.7
    sigma_DR3 (median 0.6), max 6.4%; a0 ratio 0.82-1.05; K / K_pred
    0.45-1.17. Caveat: joint fits include the Gaia astrometry, so the
    agreement is partly by construction.
  - REFUTED orbits (Table 4 RV-only fits vs DR3): period |diff| median
    2.5 sigma, max 29 sigma; median 9%. K / K_pred median 0.53.
  - => The earlier ad hoc "10% / factor 1.5" is replaced by a proposed 3-sigma
    combined-error rule on P and a0 (sigma_a0 = a0 / significance), with
    sensitivity checks at 2 and 5 sigma. Awaiting user approval.
  - Halbwachs+2023 explicitly predicts the DR4 test: false orbits from
    scanning-law periodicities "should be different in the following data
    releases, as the precession spin has been reversed during the last 6
    months of observations that will be part of the DR4".

- **User approved:** 3-sigma combined-error consistency on P and a0;
  sensitivity checks at 2 and 5 sigma; "no DR4 orbit" = not confirmed,
  with a sensitivity check that excludes those sources.
- **Failure-mode features (v2), added in `features.py`:**
  - Global period pile-ups: none (max 4.4 sigma over 1,405 bins, consistent
    with look-elsewhere). DR3 post-processing already removed them, as
    Halbwachs+2023 describe.
  - LOCAL sky-period crowding IS present, e.g. 4 sources at (l,b) ~
    (296, +12) all with P ~ 981-993 d, and 2 at (7, -30) with P ~ 891 d.
    `log_crowd_p` = -log10 Poisson P(N >= n) within 3 deg and +/- 0.005 dex.
    91 sources have > 4 and 11 have > 6. An injection test passes. The
    labels can't test it (AUC 0.49; no labelled source is crowded), but
    DR4 can.
  - log_aen_over_a0 (astrometric consistency): AUC 0.82 on the labels and
    available for every source. Reliable ~0.44, refuted ~0.28.
  - gof_resid: GoF minus the median GoF at the same G. The median GoF is
    ~4-5 for G < 13 vs ~0 for G > 13, so the Simon+2026 "GoF <= 4" cut
    penalises bright stars. AUC 0.75.
  - plx_consistency AUC 0.65; dist_1yr_dex AUC 0.56 (weak).
  - CV: v2 GBT 0.903 +/- 0.075 vs v1 0.901 (no difference; n = 69 cannot
    distinguish them). v2 lowers BH1/BH2 OOF scores (0.57 / 0.60 vs
    0.69 / 0.84).

- **User decision:** the PRIMARY frozen model is v1 GBT (quality only).
  Secondary, also frozen: v2 GBT, significance alone, the Simon+2026 cut.
  Each failure-mode feature becomes a named, direction-stated hypothesis.
- Quick checks:
  - periastron / R1 (radius from Stefan-Boltzmann, calibrated on the
    Mamajek table; BH1 0.99 Rsun, BH2 6.6 Rsun): only 10 sources < 2 R1.
    Kept as a sanity veto at most.
  - cos i distribution: strongly non-uniform, but ALREADY KNOWN (Arenou+2023
    Sect. 4.1, "strong modulation in cos i", attributed to Thiele-Innes
    noise bias plus the significance cut). Not used as a feature.
- **Novelty check (agent; quotes in papers/REFERENCES.md, key ones verified
  by hand):**
  - Orbit orientation vs scan direction: NOT FOUND in the literature.
    Holl+2023b attributes spurious orbits to close pairs "with a fixed
    position angle on the sky" but never compares the orbit angle with
    scan_direction_mean_k*. This is the most clearly new idea.
  - Per-source DR2 vs DR3 forward model of the orbit's proper-motion
    shift: not found (related: Arenou+2023 PMa completeness check;
    An+2025; Thompson+2026 G23H).
  - Sky-period crowding and AEN-vs-a0: per-source versions look new, but
    they extend Holl+2023a/b and gaiamock, which must be cited.
  - Periastron/Roche: partially done (Beck+2023, seismic subsample).
  - The agent reported 4 ESA "known issue" false orbits; none of the IDs
    are in our Orbital/ASB1 table, so they are not used (unverified).
- External data options were discussed (DR2, variability/VIM, survey
  RVs, HGCA, SED/UV/X-ray). The proposal is DR2-DR3 + scan direction +
  variability before the freeze, if done by 28 Nov; otherwise drop them.
  Awaiting user go-ahead.

- **Query etiquette (lesson learned, 25 Nov).** The ARI mirror is shared,
  and this week it is busier because the ESA archive is offline. A sync
  query joined through `gaiadr3.dr2_neighbourhood` (~240 s per 5k ids,
  likely unindexed for dr3_source_id lookups) kept running server-side
  after the client was killed. Rules from now on:
  (1) run one query at a time;
  (2) use ASYNC jobs (cancellable server-side) for anything that may be
      slow;
  (3) time on a small sample first;
  (4) prefer indexed source_id lookups. 97.4% of DR3 orbit sources keep
      their DR2 source_id, so look up gaiadr2.gaia_source by id, verify
      by position and G, and use dr2_neighbourhood only for the rest.

- **DR2->DR3 forward model (26 Nov), demoted to EXPLORATORY.**
  - Works: BH2 dchi2 = +39.9; the test is informative for 26% of orbits
    (88% of P > 1000 d, 0% of P < 500 d); among informative orbits, 96.6%
    show the predicted shift.
  - BUT DR2's 22 months are a subset of DR3's own data, so this is mostly
    a self-consistency check of the DR3 fit (overlaps with GoF), not
    independent validation. Label AUC 0.69 on 23 testable sources; refuted
    orbits often pass (real binaries, wrong parameters).
  - User agreed to drop it from the preregistered hypotheses. The code is
    reusable for an independent Hipparcos-Gaia version (phase 2).
  - Retracted claim: "independent confirmation of 96.6% of long-period
    orbits".

### Next
- Milestone 7. Define the DR4 scoring rules precisely (cross-match,
  "consistent orbit", missing sources, primary/secondary metrics), then
  write predictions/dr3_frozen.csv and PREREGISTRATION.md. Target freeze
  ~29-30 Nov.
- Write the exact DR4 scoring rules (primary and secondary) early, since
  they constrain which features and outputs we freeze.
- Phase 2 (after the freeze): multiwavelength follow-up (X-ray, UV, SED,
  archival RVs).

## 2026-11-26 (day): XSPEC setup + prior-work check on 3397077345955454080
- The user approved full HEASoft via Docker. Correction: HEASARC publishes no prebuilt image. The official
  route (heasoft-6.37.1docker1.05.tar) compiles HEASoft 6.37.1 from source inside an ubuntu:26.04 container,
  downloading 0.96 GB of source. Built locally as heasoft:v6.37.1.
- scripts/xspec_fit_3397.py: PyXspec, W-stat, pn+MOS1+MOS2 in both epochs. nH and Z are tied across epochs;
  kT, Gamma and norms are free per epoch. Models: PL, 1T, 2T, 1T+PL. Design fixed before seeing any XSPEC output.
- PRIOR WORK FOUND: Quintin+2024 (STONKS, A&A 687 A250, Sect. 3.3.3) already flagged this source as "a typical
  stellar flare". The 5-6x variability is a ~2 ks flare during the 2021 observation. So the variability is
  NOT new. What is new: no published spectral fit, and nobody has connected it to a Gaia dark-companion
  candidate (Muller-Horn MS, M2_fit 3.0, P_fit 82 d).
  Implication: the 2021 time-averaged spectrum mixes flare and quiescence. A clean test splits the flare from
  quiescence, which needs the event files (ODF/PPS EVLI), not just the PPS spectra. Prior for "active star" is now very high.

### XSPEC results, 3397077345955454080 (scripts/xspec_fit_3397.py; logs data/interim/xspec_3397_run_*.log)
- Setup notes: HEASoft 6.37 no longer ships the model data. AtomDB apec v3.1.3 was fetched with
  `ftgetmodeldata modelname=apec modelversion=latest` into data/external/xspec_modeldata (1.3 GB, gitignored)
  and mounted read-only at /opt/heasoft/spectral/modelData. Each model runs in its own container process
  (XSPEC state carried over between models and broke the fits). Image: 7.8 GB on disk.
- Results (W-stat, 6 spectra, 0.3-8 keV):
    PL      C 1077.8/1181  AIC 1095.8  Gamma 3.45 (2019) / 3.07 (2021), nH 3.1e21: too soft for accretion
    1T      C 1097.0/1180  AIC 1117.0  kT 0.90 -> 1.27 keV (heats in the flare), Z 0.08
    2T      C 1044.2/1176  AIC 1072.2  kT1 0.77 / 0.98 keV; kT2 pegged at the 10 keV upper bound
    1T+PL   C 1040.6/1176  AIC 1068.6  kT 0.81 / 0.99 keV + hard PL, Gamma ~0 (2019, pegged) / 0.88 +0.56 -0.64 (2021)
  nH ~1e21 in the thermal fits; abundance Z ~0.07-0.10 solar (low, like active-star coronae).
  L_X(0.5-8, unabsorbed, d = 270 pc) = 5e29 (2019) and 2.9e30 erg/s (2021); log Lx/Lbol ~ -3.9 / -3.1
  (L_bol ~ 1 Lsun assumed from M_G ~ 4.3).
- The HARD EXCESS IS REAL, not background: net 4-8 keV counts (scaled background subtracted) are
  2021 pn/M1/M2 = 25/15/18 (3.2-3.7 sigma each); 2019 pn 17 (2.7 sigma), MOS ~1 sigma.
  1T -> 1T+PL: Delta C = 56 for 4 extra parameters.
- The XSPEC goodness value (0% for all models) is the fraction of 500 simulations with statistic < data:
  the data fit better than every simulation, a known effect of 1-count grouping with W-stat.
  It does not discriminate between models; model choice uses Delta C / AIC.
- Interpretation: a ~0.8-1 keV coronal plasma plus a hard component (very hot, >5 keV, OR a flat PL).
  The soft part, low Z, heating during the flare, Lx/Lbol and the STONKS flare all fit an active star.
  The hard tail is most simply hot flare plasma (big stellar flares reach 5-10 keV). A Gamma < 1 PL is
  NOT typical of quiescent BH accretion (Gamma ~2). It is unexplained in the quieter 2019 epoch (marginal, 2.7 sigma).
  Discriminating tests: (1) time-resolved spectra from event lists: is the hard tail confined to the
  2021 flare? (2) Fe XXV 6.7 keV line: not testable with ~60 net counts at 4-8 keV.
- Bug noted in the earlier no-HEASoft fitter (xmm_fit.py): its background scaling used the BACKSCAL ratio
  only, without the EXPOSURE ratio. Those earlier numbers are superseded by XSPEC.
- Figure: figures/xspec_3397_pn.png.

### Flare split / background screening, 3397077345955454080 (scripts/xmm_flare_split.py)
- PPS event lists (PIEVLI/MIEVLI) + FBKTSR fetched from the HEASARC mirror (49 MB, data/external/xmm_*/evt).
- VALIDATION: all 12 PPS source/background spectra rebuilt from the events with the selection recorded in their
  headers reproduce the PPS spectra EXACTLY (0 count difference in every channel). The pn DSS CCDNR value (1) is
  not the event chip number (the source is on pn CCD 10). The chip is taken from the region, with its own GTI.
- Flare rule fixed before looking: Bayesian blocks (events, p0 = 0.01) on pn source events; flare = blocks with
  rate > 2x the lowest block.
- CORRECTION: the 2019 "hard excess" was SOFT-PROTON BACKGROUND, not the star. The PPS spectra are not
  flare-screened, and the 2019 FBKTSR rises strongly in the last ~6 ks. After standard screening (full-field
  PATTERN==0, 10-12 keV, 100 s bins; pn < 0.4, MOS < 0.35 cts/s), 2019 pn 4-8 keV net drops 16.8 -> 2.1 (0.9 sigma).
  Clean exposure: 2019 pn 5.3 ks (of 14), MOS ~15.8 ks; 2021 pn 6.7 ks, MOS ~11.4 ks.
- Screened XSPEC (XSPEC_DATA=clean): PL C 905.5/1004; 1T 917.9/1003; 2T 877.6/999; 1T+PL 876.3/999.
  1T -> 1T+PL Delta C = 41.6 (4 extra parameters), all from 2021: Gamma_2021 = 1.24 (0.59-1.69), or 2T kT2 > 5 keV
  (pegged at 10). 2019 hard component unconstrained. kT ~0.8 (2019) / 1.0 (2021) keV, Z ~0.09-0.11, nH ~0.9e21.
- 2021 hard fraction (4-8 / 0.3-2 keV net) ~5% both in the flare interval (0-3.2 ks) and after it. But the whole
  2021 observation is an elevated state: its lowest block, 0.045 cts/s, is still ~5x the 2019 level of ~0.008.
- KEY TEST: had the 2021 4-8 keV rate persisted, 2019 (ARF ratio 0.85-0.88) would contain ~53 net counts; 7 are observed
  (~64 vs 18 total counts with background, Poisson p ~1e-12). The hard flux fell by >~5-7x, like the soft
  flux (7.9x). The HARD EMISSION TRACKS CORONAL ACTIVITY, so hot (>5 keV) flare/active-state plasma is favoured over a
  steady accretion component. Any steady hard component is below ~1/7 of the 2021 level.
- CONCLUSION: consistent with a flaring active star (as STONKS said); no X-ray evidence for an accreting compact
  object. Remaining caveat: a variable accretor cannot be strictly excluded, but nothing requires one.
- Figures: figures/xmm_3397_lightcurve.png (unscreened, shows the 2019 proton flare), figures/xmm_3397_lightcurve_clean.png.

### Pre-freeze prereg fixes (2026-11-26 evening; user: "yes do all of these")
- PREREGISTRATION.md:
  - added the `score_logistic_posthoc` row (exploratory, post hoc);
  - candidate ranking = `score_gbt_tail`, with new Sect. 3b disclosing that it was chosen after dry runs, and why;
  - limitations updated (label counts; almost no power above 3 Msun);
  - fixed the logistic imputation wording (mean, the sklearn default).
- FOUND AND FIXED A GAP: the secondary test (Y2) was defined in the prereg but NOT implemented in the runner.
  - Added `score_dr4.dr4_dark_mass` / `dark_companion_outcome` and `dr4_runner.secondary`.
  - The frozen file now also carries the DR3 `phot_g_mean_mag` and `a_g_used`, needed for the DR4 M1.
  - Y2 rules are spelled out in the prereg Sect. 4.
  - Tests: identity reproduces the DR3 m2_dark (BH1, BH2, 2000 random) to 1e-6; f_M rises 8x when a0 doubles; parallax <= 0 gives NaN.
  - Rehearsal: 1344 candidates, all Y2 = 1 under identity.
  - 61 tests pass.
- Dry run: the freeze is deterministic (two builds give the same hash). Primary vs significance Spearman 0.93 on the
  candidates; tail vs significance 0.61.

### Status of the X-ray candidates + new data found (2026-11-26, evening)
- Object status (18 X-ray-detected; xray_combined.csv + triage_tess_compare.csv):
  - Explained:
    - 5954979508893805056: TESS 6.12 d, likely RS CVn.
    - 5226674761983825792: 0.24 d, likely contact-binary triple.
    - 3397077345955454080: flaring active star; TESS sectors disagree, so no secure rotation period.
    - 5839182174066052224 and 6281177228434199296: refuted labels.
  - Not examined individually (12): only the population argument applies (all log Lx/Lbol <= -3.06, the coronal range).
  - Most worth a look: 4149900446250582912 (MH MS, 5XMM, L_X 1.2e31, log Lx/Lbol -3.06 = AT saturation, TESS 24 ppt
    but sectors disagree) and 4201219395570443392 (2RXS, 26" match, so the association is uncertain).
- NEW DATA (verified on erosita.mpe.mpg.de/dr2): eROSITA-DE DR2, released 31 Jul 2026 (Ramos-Ceja+ 2026,
  arXiv:2607.27772, A&A 712, 171). It is a cumulative eRASS:3 catalogue (1,911,744 point sources, 0.2-2.3 keV), about 2x deeper
  than eRASS1, over the same western-hemisphere footprint, plus an updated upper-flux-limit server (HEALPix 3-sigma limits,
  0.2-2.3 and 2.3-5 keV). Our triage used eRASS1 only, so it should be rerun on DR2.
  Not yet checked: the upper-limit server interface, and whether HEASARC/TAP serves DR2.

### Audit of the 3397 X-ray claims (2026-11-26, after the user asked "are you sure?")
- Reproducibility: the key test was first computed inline. It is now scripts/xmm_3397_keytest.py (per-camera
  ARF ratio from the ARF files). The full recipe (build, data URLs, run order) is in docker/heasoft/RECIPE.md,
  and the official HEASoft kit is copied there unmodified.
- Validation re-checked: the unscreened run has 0 channel difference in all 12 spectra. (In the --clean run the pn
  "validation" rows differ by design, because screening removes time. MOS loses no time in either epoch under
  the 0.35 cts/s cut: 2019 MOS exposure 15.8 ks before and after.)
- CORRECTIONS to the numbers above:
  * Poisson P(N <= 18 | 63.8) = 1.3e-11 (not ~1e-12). That treats the 2021 rate as exact. When the Poisson
    uncertainty of the 2021 counts is marginalised (MC), P = 2e-5 (~4 sigma), and the 2.5th percentile of the
    expected 2019 net is 33 counts (vs 7 observed). This conservative number is the one to quote.
  * Drop factors, ARF-corrected and screened: hard 4-8 keV 7.3x, soft 0.3-2 keV 6.3x (the "7.9x" soft
    number above was not like-for-like). Hard and soft fall by comparable factors, so the conclusion is unchanged.
- Minor caveat: in the screened run the 2019 pn "flare" block (last ~2.8 ks, 2.7x the lowest block) coincides
  with the end of the soft-proton episode, so it may be residual background. It is not used in any conclusion.
- SCOPE (important): this tests for an ACCRETION signature only. A dark companion in an 82 d detached orbit is
  expected to accrete very little and be X-ray faint either way, so finding coronal emission neither confirms
  nor refutes a dark companion. It shows that the X-ray source is the active star. The high activity
  (log Lx/Lbol ~ -3 in 2021) is itself an open question for the astrometric solution (youth or fast rotation?).
  Not investigated.
- Value: modest. STONKS already called this a stellar flare. New: the spectral fit, the screening lesson
  (unscreened PPS spectra produced a spurious 2019 hard tail), the persistence test, and the Gaia link. It is
  about one paragraph in the paper and not needed for the DR4 freeze.
