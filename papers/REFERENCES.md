# References: Gaia DR3 astrometric dark-companion vetting (compiled 2026-11-25)

How this was checked: every arXiv ID below was confirmed against the arXiv abstract page or the arXiv API. Facts marked **[PDF]** were taken from text extracted (`pdftotext -layout`) from the PDF in this folder. Facts marked **[abs]** come only from the arXiv abstract page. Anything marked **UNVERIFIED** was not confirmed.
Page numbers are journal/preprint page numbers where the extracted text showed them. Two-column layout sometimes scrambles table columns, so check numbers in the original tables before using them.

PDFs in this folder (16): ElBadry2023_GaiaBH1, ElBadry2023_GaiaBH2, Chakrabarti2023_GaiaBH1, Tanikawa2023_GaiaBH2, Panuzzo2024_GaiaBH3, Arenou2023_DR3multiplicity, Halbwachs2023_astrometricbinaries, Holl2023_orbitMCMC, Shahaf2023_triageI, Shahaf2024_triageII, ElBadry2024_NScandidates, ElBadry2024_gaiamock, Simon2026_RVfollowup, ElBadry2026_DR3followup, MullerHorn2026_dormantBH, Rybizki2022_spurious.

---

## A. Gaia DR3 NSS processing and validation (DPAC)

### Gaia Collaboration, Arenou F. et al. 2023, A&A 674, A34. "Gaia Data Release 3: Stellar multiplicity, a teaser for the hidden treasure"
arXiv:2206.05595 (https://arxiv.org/abs/2206.05595). PDF: Arenou2023_DR3multiplicity.pdf
- The overview paper for the DR3 NSS catalogue. It describes the solution types, the post-processing cuts, and the known contamination. It is the source of the 735-object "compact companion" list that Shahaf et al. 2023 later re-triaged.
- [PDF, p.6] "The processing of orbital solutions starts by a period search. Unfortunately, this may lead to the detection of periods related to the scan law, rather than due to some true periodic motion: partially resolved objects..."
- [PDF, p.6] OrbitalAlternative solutions: "A few percent of spurious solutions still likely contaminates this sample."
- [PDF] The paper also discusses spurious SB1 solutions at periods near the 62.97 d precession period, and SB1-like orbits produced by pulsating LPVs.

### Halbwachs J.-L. et al. 2023, A&A 674, A9. "Gaia Data Release 3. Astrometric binary star processing"
arXiv:2206.05726 (https://arxiv.org/abs/2206.05726). PDF: Halbwachs2023_astrometricbinaries.pdf
- Describes the pipeline that produced the `Orbital` solutions, the significance and goodness-of-fit (F2) cuts, and the parallax-significance filter.
- [PDF, Sect. on period-mass function] Names "two kinds of false solutions": (i) fM > 0.3 Msun, and (ii) "Solutions with particular periods, which probably depend on the 63-day precession period of the satellite." The filter parallax/sigma_parallax > 20000/P[d] (their Eq. 16) removed most of these, leaving 179,234 orbits before post-processing.
- Relevance: the DR3 cuts themselves (significance > ~5 depending on type, F2 < 25, the parallax filter, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude) are what a model "sees". Any classifier is trained on a population that has already been truncated by these cuts.

### Holl B. et al. 2023, A&A 674, A10. "Gaia DR3 astrometric orbit determination with MCMC and Genetic Algorithms. Systems with stellar, substellar, and planetary mass companions"
arXiv:2206.05439 (https://arxiv.org/abs/2206.05439). PDF: Holl2023_orbitMCMC.pdf
- Covers the `OrbitalAlternative` and `OrbitalTargetedSearch` solution types: 1,162 solutions, of which 198 are "validated" [PDF abstract].
- [PDF abstract] "we estimate the level of spurious/incorrect solutions in our sample to be of the order of ~5% and ~10% in the 'OrbitalAlternative' and 'OrbitalTargetedSearch' candidate sample". Note that these solution types are NOT in our Orbital + AstroSpectroSB1 sample.

### Rybizki J. et al. 2022, MNRAS 510, 2597. "A classifier for spurious astrometric solutions in Gaia EDR3"
arXiv:2101.11641 (https://arxiv.org/abs/2101.11641). PDF: Rybizki2022_spurious.pdf. (Journal volume/page from memory: **UNVERIFIED**.)
- A neural network on 17 Gaia catalogue quantities plus information on neighbouring sources gives an "astrometric fidelity" parameter for single-star 5/6-parameter solutions [PDF abstract].
- Context: this is the direct methodological template. gaiamock (below) explicitly proposes building the same kind of classifier for binary solutions.

---

## B. Gaia BH1 / BH2 / BH3 discoveries

### El-Badry K. et al. 2023a, MNRAS 518, 1057. "A Sun-like star orbiting a black hole" (Gaia BH1)
arXiv:2209.06833 (https://arxiv.org/abs/2209.06833); DOI 10.1093/mnras/stac3140. PDF: ElBadry2023_GaiaBH1.pdf. (Volume/page: **UNVERIFIED**; arXiv gives only the DOI.)
- **Source ID [PDF, p.2]:** "One candidate emerged as very promising, Gaia DR3 4373465352415301632. We colloquially refer to the source as Gaia BH1."
- **Solution type [PDF, p.2 and Table E1]:** Orbital. The search used "all 168,065 sources in the gaiadr3.nss_two_body_orbit catalog with purely astrometric (nss_solution_type = Orbital) or joint astrometric/spectroscopic (nss_solution_type = AstroSpectroSB1) solutions". The BH2 paper confirms: "Unlike Gaia BH1, which has a purely astrometric solution (nss_solution_type = Orbital)".
- **Labels [PDF, p.2 and Appendix E, Table E1]:** six candidates were selected by photocentre-ellipse size (a0/parallax-based cut). "In four of the six sources, the astrometric solutions are spurious." Per-object verdicts:
  - 3640889032890567040: ruled out by low rv_amplitude_robust
  - 4467000291193143808: implausible (P = 1647 d, poor GoF)
  - 4373465352415301632: BH1
  - 6281177228434199296: ruled out by RV follow-up
  - 5870569352746779008: "most plausible candidate beside Gaia BH1", later Gaia BH2
  - 3664684869697065984: "Ruled out by APOGEE RVs"
- [PDF, App. E] Gaia goodness_of_fit has a discontinuity at G = 13. For bright sources the distribution peaks at ~3.5, and 13% have GoF > 10. **Any GoF feature must therefore be conditioned on magnitude.**
- [PDF, Sect. 9] Gaia DR3 5136025521527939072 (an NS candidate from Gaia Collab.) is re-interpreted as a WD (M2 = 1.23 ± 0.06) once the primary is recognised as metal-poor. Metal-poor, slightly evolved primaries inflate the photometric M1 and therefore M2.

### Chakrabarti S. et al. 2023, AJ 166, 6. "A non-interacting Galactic black hole candidate in a binary system with a main-sequence star"
arXiv:2210.05003 (https://arxiv.org/abs/2210.05003). PDF: Chakrabarti2023_GaiaBH1.pdf. (Journal ref from memory: **UNVERIFIED**.)
- An independent RV follow-up of the same object. [PDF] "Gaia DR3 4373465352415301632 has the highest sec[ondary mass]..." The source ID appears throughout the text and in its Table 1.

### El-Badry K. et al. 2023b, MNRAS 521, 4323. "A red giant orbiting a black hole" (Gaia BH2)
arXiv:2302.07880 (https://arxiv.org/abs/2302.07880); DOI 10.1093/mnras/stad799. PDF: ElBadry2023_GaiaBH2.pdf. (Volume/page: **UNVERIFIED**.)
- **Source ID [PDF, p.2]:** "An orbital solution with a best-fit period of 1352 days ... was published in Gaia DR3 (Gaia Collaboration et al. 2022a) with source id 5870569352746779008."
- **Solution type [PDF, p.2-3]:** "Gaia BH2 has a joint astrometric + single-lined spectroscopic solution (nss_solution_type = AstroSpectroSB1)."
- The DR3 period (1352 d) is longer than the ~1000 d DR3 baseline, yet the solution was correct. A naive "P > baseline means unreliable" feature would mislabel it.

### Tanikawa A. et al. 2023, ApJ 946, 79. "Search for a Black Hole Binary in Gaia DR3 Astrometric Binary Stars with Spectroscopic Data"
arXiv:2209.05632 (https://arxiv.org/abs/2209.05632). PDF: Tanikawa2023_GaiaBH2.pdf. (Journal ref from memory: **UNVERIFIED**.)
- [PDF abstract] "The primary (visible) star in this system, Gaia DR3 5870569352746779008, is a red giant". The selection compares the astrometric and spectroscopic mass functions for AstroSpectroSB1 and Orbital stars, and gives the ADQL in the paper.

### Gaia Collaboration, Panuzzo P. et al. 2024, A&A 686, L2. "Discovery of a dormant 33 solar-mass black hole in pre-release Gaia astrometry" (Gaia BH3)
arXiv:2404.10486 (https://arxiv.org/abs/2404.10486); DOI 10.1051/0004-6361/202449763. PDF: Panuzzo2024_GaiaBH3.pdf. (Volume/page: **UNVERIFIED**.)
- **Source ID [PDF, Sect. 2.1]:** "Gaia DR3 4318465066420528000 (also known as LS II +14 13 and 2MASS J19391872+1455542), hereafter denoted as Gaia BH3".
- Found in DR4 pre-release data: "identified while validating the preliminary Gaia astrometric binary solutions produced in preparation for DR4" (NSS 4.1 run), with P = 11.6 yr and M_BH = 32.70 ± 0.82 Msun.
- **DR3 NSS status:** the paper's Table 1 lists only DR3 gaia_source quantities. The paper does NOT explicitly say whether a DR3 NSS solution exists. My recollection is that it had none, but this is **UNVERIFIED**. An attempt to query the ESA archive failed because the archive is closed from 25 Nov 2026 12:00 CET until DR4 (see ESA news below), and the VizieR query also returned nothing. **Re-check with a mirror or after DR4.**
- Relevance: BH3 shows that the most massive dormant BH was not catchable by a DR3 NSS ranking. It also tells us DR4's pipeline adds filters for partially resolved sources (Appendix).

---

## C. Triage and vetting of DR3 astrometric binaries

### Shahaf S. et al. 2023, MNRAS 518, 2991. "Triage of the Gaia DR3 astrometric orbits. I. A sample of binaries with probable compact companions"
arXiv:2209.00828 (https://arxiv.org/abs/2209.00828); DOI 10.1093/mnras/stac3290. PDF: Shahaf2023_triageI.pdf. (Volume/page: **UNVERIFIED**.)
- Uses the AMRF (astrometric mass-ratio function; Shahaf et al. 2019) with class I/II/III limits. Class III means the companion cannot be a single MS star or an MS close binary.
- [abs/PDF] Re-triages the 735 DR3-flagged candidates and yields 177 highly probable class-III systems, including 8 BH candidates with M2 > 2.4 Msun. Their Table 2 gives the per-object class-III probability.
- This is the standard physics-based vetting baseline. Our "astrometric mass function + photometric M1" step re-implements it.

### Shahaf S. et al. 2024, MNRAS (accepted). "Triage of the Gaia DR3 astrometric orbits. II. A census of white dwarfs"
arXiv:2309.15143 (https://arxiv.org/abs/2309.15143). PDF: Shahaf2024_triageII.pdf. (Journal volume: **UNVERIFIED**.)
- [abs] About 3,200 binaries at ~1 au with probable WD companions; more than 110 show UV excess. This is the main massive-WD and WD candidate sample, but it is not spectroscopically labelled.

### Andrew S., Penoyre Z., Belokurov V., Evans N.W., Oh S. 2022. "Binary parameters from astrometric and spectroscopic errors: candidate hierarchical triples and massive dark companions in Gaia DR3"
arXiv:2206.04392 (https://arxiv.org/abs/2206.04392). No PDF downloaded. Journal ref **UNVERIFIED**.
- [abs] Works from RUWE-like astrometric and RV errors, not from NSS orbits. It gives 4,641 candidates and a 45-object gold sample.
- **Do not confuse** this with "Andrews et al. (2022)" (J. J. Andrews et al.), the NS/BH candidate list from DR3 orbits that is cited by El-Badry 2024/2026 and Simon 2026. That paper's arXiv ID was **not verified** here.

### El-Badry K. et al. 2024, OJAp. "A 1.9 Msun neutron star candidate in a 2-year orbit" (Gaia NS1)
arXiv:2402.06722 (https://arxiv.org/abs/2402.06722); DOI 10.33232/001c.116675. No PDF downloaded. [abs] P = 731 d, M2 = 1.90 ± 0.04 Msun.

### El-Badry K. et al. 2024, OJAp. "A population of neutron star candidates in wide orbits from Gaia astrometry"
arXiv:2405.00089 (https://arxiv.org/abs/2405.00089). PDF: ElBadry2024_NScandidates.pdf. (Journal volume: **UNVERIFIED**.)
- [PDF abstract] 21 astrometric binaries with dark companions near 1.4 Msun (NS or ultramassive WD), with RVs over ~700 d.
- [PDF, Sect. 2.1] "About a quarter of candidates with good astrometric quality flags turned out to be spurious." Footnote: the global spurious fraction is lower, because "Spurious solutions are overrepresented in regions of parameter space where genuine binaries are rare."
- [PDF, App. A, Table 3] Gives the follow-up status of **all** NS candidates from Shahaf et al. (2023b) and Andrews et al. (2022): confirmed, ruled out, or incomplete. Example refutations: 6593763230249162112 (GoF 1.67, flagged as high quality by two groups, yet "the astrometric solution is seriously in error") and 3869650535947137920. RVs are in a machine-readable table (Table 5).

### Simon J. D. et al. 2026, ApJ 1007, 160. "Radial Velocity Orbital Solutions for Candidate Black Hole and Neutron Star Binary Systems in the Gaia Data Release 3 Catalog"
arXiv:2603.20371 (https://arxiv.org/abs/2603.20371). PDF: Simon2026_RVfollowup.pdf.
- Sample [PDF, Table 1]: 31 stars, of which 20 are Orbital/AstroSpectroSB1/SB1 candidates with M2 > ~2 Msun (plus BH1, BH2 and NS1) and 11 are Accel7/Accel9 sources.
- [PDF, Sect. 5] "Apart from the previously identified objects Gaia BH1, Gaia BH2, and Gaia NS1, we found no new neutron stars or black holes. The Gaia orbits for the other 20 stars in the sample are incorrect." 75% of those 20 are real binaries, but their periods and K differ from the Gaia solutions. One accelerating source has M2,min = 1.16 ± 0.01 Msun.
- **Labels:** 3 confirmed and ~20 refuted orbits, i.e. a near-complete census of the DR3 M2 > 2 Msun tail. RVs are in Table 2 (machine-readable status **UNVERIFIED**). The extracted Table 1 columns are scrambled; take the solution type per row from the journal table.

### El-Badry K. et al. 2026, OJAp (accepted). "Spectroscopic follow-up of compact object binary candidates from Gaia DR3: White dwarfs, neutron stars, black holes, and the parallax zeropoint"
arXiv:2608.06453 (https://arxiv.org/abs/2608.06453), v2 8 Oct 2026; DOI 10.33232/001c.172274. PDF: ElBadry2026_DR3followup.pdf. Data: https://doi.org/10.22002/0jxb3-ny611 (CaltechDATA; link from the arXiv page, contents **not inspected**).
- **This is the main label source.**
- Astrometric sample [PDF, Sect. 2.1]: union of four reproducible selections, 76 unique sources (Table 7). Characterised 70; for 16, RVs showed the Gaia solution spurious before a full orbit was obtained; one secure EB triple; many-epoch orbits for 51.
- [PDF, Sect. 5.1 and Summary] "Among 51 astrometric binaries for which we obtained many-epoch follow-up, the RVs validate the astrometric solutions for 41 sources (Figure 5) and are inconsistent with their predictions for 10 sources (Figure 6)." The criterion is sigma_jit/K_Gaia < 0.025.
- Table 3 (41 joint solutions), Table 4 (10 RV-only), Table 5 (zeropoint-corrected) and Table 1 (1,292 RVs) are all "available in machine-readable form".
- Rough astrometric label count: ~41 reliable vs ~10 + 16 = ~26 refuted. Check against Table 7 before use.
- SB1 sample [PDF, Sect. 2.2]: 151 sources (Table 8). Only 28 of the 54 testable SB1 orbits are reliable. These are mostly not astrometric, so they are out of our scope except AstroSpectroSB1 overlaps.
- Quality metrics [PDF, Sect. 5.1.1]: "it is not possible to clearly separate reliable and spurious orbits based on Gaia quality metrics alone. However, a majority of spurious solutions can be discarded with a cut in the significance versus F2 plane." Most spurious orbits had F2 > 6 at G < 13 or F2 > 4 at G > 13, and significance > 20 is mostly reliable.
- Selection bias: "the fraction of spurious orbits in our astrometric sample is very likely higher than in the full DR3 astrometric orbit catalog."
- [PDF, Summary] The failures are mostly binaries with periods comparable to the Gaia periods: "the primary contaminants are not marginally resolved binaries with spurious astrometry". This is a different failure mode from the gaiamock one (see below).
- Overlap with Simon 2026 [PDF, Sect. 2.3.1]: 11 of Simon's 20 are in this sample. The nine absent were excluded by quality cuts.

### Müller-Horn J. et al. 2026, A&A 709, A62. "Dormant black hole candidates from Gaia DR3 summary diagnostics"
arXiv:2510.05982 (https://arxiv.org/abs/2510.05982). PDF: MullerHorn2026_dormantBH.pdf. Data: Zenodo 10.5281/zenodo.17271785 [PDF].
- Forward-models RUWE and RV scatter rather than NSS orbits. It gives 389 RGB+BH candidates and 279 MS candidates in an appendix.
- **Published DR4 forecast [PDF, Sect. 5.2]:** using gaiamock, "about 63% of our candidates could then receive astrometric binary orbits" in DR4, versus 19.8% expected to have orbits in DR3. This is a concrete, dated pre-DR4 prediction, though not for NSS-orbit sources.

### Li Y.-J. et al. 2026, ApJ (accepted). "Gaia DR3 Compact Binary Candidates Constrained by Radial Velocity Measurements"
arXiv:2610.34715 (https://arxiv.org/abs/2610.34715), 26 Oct 2026. No PDF downloaded. [abs only]
- Joint fits of Gaia astrometry with survey RVs for 1,835 astrometric binaries. 171 candidates come from 518 sources with at least 3 RV epochs; 1,317 more are "potential". There are no confirmations; the authors frame these as targets for follow-up and DR4. Table machine-readability **UNVERIFIED**.

---

## D. Forward models and selection function

### El-Badry K. et al. 2024, OJAp 7. "A generative model for Gaia astrometric orbit catalogs: selection functions for binary stars, giant planets, and compact object companions" (gaiamock)
arXiv:2411.00088 (https://arxiv.org/abs/2411.00088). PDF: ElBadry2024_gaiamock.pdf. Code: https://github.com/kareemelbadry/gaiamock (verified via the GitHub API: public, MIT licence, last push 2026-11-21).
- Simulates 1D along-scan epoch astrometry from the scanning law, fits the DR3 model cascade (5-param, then 7/9-param acceleration, then 12-param orbit) and applies the DR3 post-processing cuts. The resulting mock catalogue resembles DR3 [PDF abstract].
- Spurious orbits [PDF abstract]: "mainly the result of scan angle-dependent astrometric biases in marginally resolved wide binaries."
- [PDF, Sect. 5.2] "Most of the spurious solutions have true periods of decades to millenia and angular separations of 50-200 mas". "Almost all of the spurious solutions have inferred periods of a year or less", and these are measured *before* post-processing cuts, most of which removes them.
- **Key prior-art sentence [PDF, Sect. 5.2]:** "a classifier could be devised to distinguish between good and bad solutions with higher purity and completeness than the cuts used in DR3 ... It would be straightforward to train a similar classifier for binary solutions, and astrometry from a mock catalog may form a useful component of the training set."
- Predicts DR4 will yield ~1 million astrometric orbits, mostly G < 15 and P > 1000 d [abs].

### Lam C. Y., El-Badry K., Simon J. D. 2024. "A Fast, Analytic Empirical Model of the Gaia DR3 Astrometric Orbit Catalog Selection Function"
arXiv:2411.00654 (https://arxiv.org/abs/2411.00654). No PDF. Verified by title and authors only.

### Nagarajan P., El-Badry K., Chawla C. 2025. "Realistic predictions for Gaia black hole discoveries"
arXiv:2502.03527 (https://arxiv.org/abs/2502.03527). [abs] Forward-models BH binary populations with the DR3 cascade. The search snippet "~30 BH binaries in DR4" was **not verified** from the paper text.

---

## E. Machine learning on Gaia NSS solutions (prior art)

### Sahlmann J. & Gómez P. 2025, MNRAS. "Machine learning-based identification of Gaia astrometric exoplanet orbits"
arXiv:2404.09350 (https://arxiv.org/abs/2404.09350); DOI 10.1093/mnras/staf018. Code: github.com/esa/gaia-astrometric-exoplanet-orbit-ml (repo not opened). No PDF downloaded; facts are from the arXiv HTML v2.
- Semi-supervised anomaly detection with XGBoost and random forest on DR3 `nss_two_body_orbit` + `gaia_source` features (period, eccentricity, goodness_of_fit, significance, a0, angles, mass function, ruwe, bp_rp, astrometric_excess_noise, ...). Parallax, proper motion, G and solution type were excluded as confounders.
- Labels: 24 literature substellar companions are positives; everything else is a weakly labelled inlier.
- Number of top candidates: the abstract says "20 best candidates", but the Results, Conclusions and Table 4 list 22. The paper is internally inconsistent; both numbers are verified as stated.
- Three of the candidates are false positives (longer-period binaries fitted with biased shorter-period orbits). The paper says the method "could be adapted ... to search for black holes".
- **This is the closest prior art: gradient-boosted trees on DR3 NSS orbits, but at the low-mass end.**

### Abreu A. et al. 2026. "ExoDNN: Boosting exoplanet detection with artificial intelligence. Application to Gaia DR3"
arXiv:2602.02910 (https://arxiv.org/abs/2602.02910). [abs] A DNN on single-star fit-quality statistics flags unresolved companions (7,414 candidates). It does not use NSS orbits.

### Not found
No paper was found that trains an ML classifier on DR3 Orbital/AstroSpectroSB1 solutions to separate real from spurious orbits, or dark from luminous companions, using spectroscopic follow-up labels. This is an absence-of-evidence statement from about 6 searches.

---

## F. X-ray and radio (for a phase-2 novelty check)

- Rodriguez A. C., Cendes Y., El-Badry K. et al. 2024, PASP 136, 024203. "No X-Rays or Radio from the Nearest Black Holes and Implications for Future Searches". arXiv:2311.05685. [abs] Chandra non-detections of BH1 and BH2, plus VLA (BH1) and MeerKAT (BH2): L_X < 10^29.4 and < 10^30.1 erg/s in the arXiv abstract. The ADS/PASP version quotes different limits, so check which version you cite.
- Cappelluti N., Pacucci F., Hasinger G. 2024. "Constraining Wind-Driven Accretion Onto Gaia BH3 With Chandra". arXiv:2406.07602. [abs] Chandra upper limit for BH3. eROSITA non-detection per the search snippet only (**UNVERIFIED**).
- No systematic eROSITA cross-match of DR3 NSS dark-companion candidates was found (**absence not proven**).

---

## G. Gaia DR4 content and date

- ESA DR4 content page (https://www.cosmos.esa.int/web/gaia/dr4, last updated 14 Sep 2026):
  - DR4 covers 66 months (25 Jul 2014 to 20 Jan 2020).
  - `gaia_source` gives "a binary-star model instead of the default single-star model as was the case in Gaia DR3".
  - `nss_two_body_orbit` covers astrometric, spectroscopic and eclipsing binaries and combinations. There are also `nss_multiple_orbits`, `nss_resolved_pair`, `nss_multiplicity` and `nss_epoch_flags`.
  - Epoch astrometry (`epoch_astrometry`, ~129.6 billion records) and per-transit RVS RVs (`rvs_epoch_parameters_single`/`_double`) are included.
- ESA news 2026 (https://www.cosmos.esa.int/web/gaia/news-2026): the archive closes 25 Nov 2026 12:00 CET and "will re-open on Wednesday 2 December 2026 at 12:00 CET, featuring the new Gaia DR4 release." **The ESA archive is unavailable today.** Use a mirror for DR3 queries.
- A DR4 "pre-release" page exists (search snippet: epoch astrometry of 12 sources, June 2026). Not opened: **UNVERIFIED**.

## H. Other leads found but not checked in depth
- Marcussen M. L. et al. 2026, arXiv:2609.08590: RV follow-up of 20 DR3 substellar candidates; 13 turned out to be near-twin stellar binaries. This is a refuted-label source at the low-mass end.
- Lam C. Y., Simon J. D., El-Badry K. 2025, arXiv:2510.17746: metal-poor BH search, ~900 candidates, single-epoch RVs.
- Kinnion A., Andrews J. J., Kasdagli E. 2026, arXiv:2611.05536: compact-object candidates from Accel9 solutions. [abs only]
- Shariat C. et al. 2026, arXiv:2610.00454: 27 Gaia NS candidates; forecasts ~300-650 in DR4. [abs only]
