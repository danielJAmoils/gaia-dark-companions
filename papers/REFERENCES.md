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


---

## Novelty check: orbit-vetting ideas (2026-11-25)

The same rules apply as above: **[PDF]** means the fact was read in text extracted from the PDF, and **[abs]** means it was read on the arXiv abstract page only. Three new PDFs were added: Holl2023_scanangle_spurious, An2025_NSSvalidation and Beck2023_seismicTBO. Arenou2023, Holl2023_orbitMCMC, Halbwachs2023 and ElBadry2024_gaiamock (already in this folder) were re-read for the quotes below.

### Holl B., Fabricius C., Portell J., Lindegren L., et al. 2023, A&A 674, A25. "Gaia Data Release 3: Gaia scan-angle-dependent signals and spurious periods"
arXiv:2212.11971 (https://arxiv.org/abs/2212.11971). PDF: Holl2023_scanangle_spurious.pdf. (The journal reference is taken from the gaiamock reference list.)
- This is the DPAC paper on why spurious periods arise. Biases in the image parameters of partially resolved pairs and galaxy cores depend on scan angle. The scanning law turns those biases into specific spurious periods, centred on 365.25/P = m*5.8 + n.
- It shows the **sky distributions** of the spurious period peaks, both observed and simulated, using an *unpublished* all-sky stochastic sample of 1.8 million orbits (Sect. 5.4, App. C). Irregular scan sampling at |beta| < 45 deg (ecliptic latitude) is what concentrates them. This is the closest prior art for idea 3, the sky/period crowding check.
- [PDF, abstract] "These biases are a function of the time-dependent scan direction of the instrument and thus can introduce scan-angle-dependent signals". [PDF, Sect. 5.4.2] "the vast majority of observed astrometric spurious orbital periods is due to close pairs with a fixed position angle on the sky." [PDF, Sect. 6] Diagnostics for astrometric time series "will be used in Gaia DR4 processing".
- What the paper does **not** do: it does not compare an orbit's fitted orientation (Omega, or the photocentre-ellipse position angle) with the `scan_direction_mean_k*` fields of `gaia_source`. Its orientation diagnostic is `ipd_gof_harmonic_phase` compared with the position angle of the pair.

### Gaia Collaboration, Arenou F. et al. 2023 (already listed in Section A): new quotes on orbit vetting
- **Sect. 4.1, cos i / omega / Omega (idea 6, done):** [PDF] "Under the assumption that the orbits of binary systems are randomly oriented, we can infer the expected distributions in the geometric elements ... we expect to recover uniform distributions in cos i, omega, and Omega." For Orbital solutions, "there is a strong modulation in cos i", and also "a smooth modulation of the omega distribution with a single minimum at omega = 90 and a bimodal modulation of the Omega distribution with minima at Omega = 90 and 270". The paper attributes these features to noise bias in the Thiele-Innes fit and to the a0-significance threshold (App. D). It does not attribute them to spurious solutions. Within 200 pc the observed distribution follows the detection-efficiency model. This is a population-level test only; no per-source score is built from it.
- **Sect. 4.2, Hipparcos-Gaia PMa versus NSS (idea 1, related):** the NSS catalogue was cross-matched with the PMa catalogue of Kervella et al. (2022): "5 416 stars with Orbital, AstroSpectroSB1 or OrbitalTargetedSearch* orbital solutions". About two-thirds of Orbital (62.8%) and AstroSpectroSB1 (66.5%) Hipparcos stars have PMa S/N > 3 (Fig. 14). Fig. 15 compares Hip-DR2 with Hip-EDR3 PMa S/N and notes "the stronger time smearing of the astrometric signal by the integration window in the Gaia DR3 compared to that of the DR2". This is a check of completeness and detection rates. **No per-orbit forward prediction of the PMa or of the DR2-DR3 proper-motion difference was made.**
- [PDF, Sect. 2] "Short periods with large ruwe (e.g. > 1.4) are frequently suspect" (this sentence is about SB1 solutions).

### Holl B. et al. 2023 (already listed in Section A): AGIS excess noise versus orbit
- [PDF, Sect. 6.2.3] "A crude, but generally effective indicator of improved modelling is to compare the excess noise level between the 5-parameter AGIS solution and Keplerian orbit solution". It also finds "typically the semi-major axis is about half the AGIS excess noise". This was done only for the OrbitalAlternative/exoplanet-pipeline sample (Fig. 17), as a verification plot rather than a per-source veto. **This is partial prior art for idea 4.**
- [PDF, Sect. 6.2.4] The period-eccentricity diagram shows period aliases at 1 yr, 6 months, 63 d and their harmonics.

### Halbwachs J.-L. et al. 2023 (already listed in Section A): eccentricity-period envelope
- [PDF, Sect. 5] After post-processing, "very few orbits have eccentricities beyond the 10-day circularisation limit, calculated according to Halbwachs, Mayor & Udry (2005)". The caption of Fig. 3e says "the black curve is the maximum eccentricity assuming that the periods shorter than 10 days are circularized". This was used as a validation plot for the catalogue as a whole, not as a per-source flag. **It is partial prior art for idea 5.**
- [PDF, Discussion] "if VIMFs receive an orbital solution, the inclination of the solution must be 90 degrees, and the distribution of inclinations does not show an excess for this value". This is a population-level inclination diagnostic for one specific contaminant (variability-induced movers).

### El-Badry K. et al. 2024, gaiamock (already listed in Section D): RUWE versus a0
- [PDF, Fig. 8 caption] It compares "Photocenter semi-major axis, a0, and RUWE ... for the DR3 astrometric binary catalog (blue) and the mock catalog (violet)". "The scatter in RUWE at fixed a0 is driven primarily by scatter in eccentricity and inclination." This validates the noise model **at the population level**; it is not a per-source consistency test. [PDF, Sect. 5.2] It also notes the approach "advocated by Holl et al. (2023b)" of filtering solutions whose AL displacements are well fit by a sinusoid in scan angle, which needs epoch data.

### An Q., Brandt T. D., Brandt G. M., Venner A. 2025, ApJS (accepted). "Orbits and Masses for 156 Companions from Combined Astrometry and Radial Velocities, and A Validation of Gaia Non-Single Star Solutions"
arXiv:2508.08374 (https://arxiv.org/abs/2508.08374). PDF: An2025_NSSvalidation.pdf.
- The authors fit RV + Hipparcos-Gaia (HGCA) orbits with orvara and use them to predict the DR3 Acceleration7/9 terms. The median offset is 1.85 sigma. Three systems have DR3 two-body orbits, and [abs] "all three Gaia solutions are spurious". [PDF, Sect. 4] "We caution researchers to critically assess Gaia DR3 orbital solutions, particularly for binaries with long periods". This is per-object validation for a few Hipparcos stars using external RVs. It is **not** a DR2-DR3 proper-motion test.

### An Q., Brandt T. D. 2026. "Validating Gaia DR3 Astrometric Accelerations with Close Visual Binaries"
arXiv:2611.28969 (https://arxiv.org/abs/2611.28969), 21 Nov 2026. No PDF. [abs] The authors cross-match DR3 *acceleration* solutions with WDS. 11 of 13 testable systems are consistent, and 77% of accelerations point within 45 deg of the companion axis. This covers acceleration solutions, not orbits.

### Thompson W. et al. 2026 (submitted to AJ). "Detecting and Characterizing Companions with a Calibrated Gaia DR2, DR3, and Hipparcos Catalog (G23H)"
arXiv:2602.00235 (https://arxiv.org/abs/2602.00235). No PDF. [abs] The authors calibrate DR2 proper motions and DR3-DR2 scaled position differences onto the DR3 frame, then model them jointly in Octofitter, marginalising over unpublished epochs. **This is the closest infrastructure for idea 1.** The abstract describes validation against orb6 and exoplanet-archive orbits; it does **not** say that DR3 NSS orbits were tested (not found in the abstract; full text not read).

### Nagarajan P., El-Badry K. 2024, PASP. "Validation of Gaia DR3 orbital and acceleration solutions with hierarchical triples"
arXiv:2407.16760 (https://arxiv.org/abs/2407.16760); DOI 10.1088/1538-3873/ad7981. No PDF. [abs] The sample is 14,791 wide pairs in which one component has an NSS orbital or acceleration solution. The tertiary's parallax is used to calibrate the parallax errors of the NSS solutions: "parallax uncertainties of orbital solutions are typically underestimated by a factor of 1.3". This is an external astrometric-consistency test, and it is relevant to the parallax half of idea 1.

### Beck P. G. et al., A&A (accepted; year/volume/page **UNVERIFIED**; arXiv v3 Nov 2023). "Constraining stellar and orbital co-evolution through ensemble seismology of solar-like oscillators in binary systems"
arXiv:2307.10812 (https://arxiv.org/abs/2307.10812). PDF: Beck2023_seismicTBO.pdf.
- The authors cross-match the DR3 two-body-orbit catalogue (all types) with Kepler/TESS oscillators and use asteroseismic radii. [PDF, Sect. 3.3] "A few systems fall below the Roche-lobe limit ... they would have an orbital trajectory inside or very close to the giant. While these systems, on average, have a lower ruwe value, this parameter is insufficient to identify these problematic systems ... we list these systems in the paper but flag them as unreliable". [PDF, Sect. 4] Eccentric systems above the critical circularisation function "are very likely unphysical and originate from significantly underestimated orbital periods in the TBO".
- **This is prior art for idea 5 (Roche limit and tidal circularisation used to flag unphysical DR3 orbits)**, but only for about 950 oscillating stars with seismic R, and with no distinction by solution type.

### Shahaf S. et al. 2024 (already listed in Section C)
- [PDF, Fig. 8] It shows "an upper envelope that corresponds to periastron distance of 100 R" (R = solar radii) in the period-eccentricity plane. This is used to interpret WD binary evolution, not to veto orbits.

### ESA known issue (2024-05-27 update): "NSS: False-positive astrometric binary solutions"
https://cosmos.esa.int/web/gaia/home/-/asset_publisher/wEXKCCPdRxv0/content/2024-05-27-update-to-gaia-dr3-known-issue-nss-false-positive-astrometric-binary-solutions-
- A software bug was found during DR4 validation. It produced false-positive orbits for four sources: 4698424845771339520, 5765846127180770432, 522135261462534528 and 1712614124767394816. These are additional refuted labels.

### Searches with no direct hit
- **Idea 1:** no paper was found that forward-models a DR3 orbit over the DR2 and DR3 windows to predict delta-mu(DR2-DR3) and test the orbit. Searches run: "Gaia DR2 DR3 proper motion difference validate astrometric orbit non-single star"; "Hipparcos-Gaia proper motion anomaly confirm Gaia DR3 astrometric orbital solutions"; "Gaia DR2 EDR3 proper motion change binaries orbital motion predicted photocentre"; "Gaia DR3 orbit predicts DR2 proper motion offset test".
- **Idea 2:** no paper was found that compares orbit orientation with `scan_direction_mean_k*`/`scan_direction_strength_k*`. Searches run: "spurious Gaia orbital solutions scan direction alignment scanning law orientation photocentre orbit"; "scan_direction_mean Gaia orbit spurious"; "position angle of ascending node aligned with scan direction spurious orbits ipd_gof_harmonic_phase". I also grepped the full text of Holl 2023b, Arenou 2023, Halbwachs 2023, Holl 2023a and gaiamock.
- **Idea 3:** no per-source "local same-period crowding" feature on the published catalogue was found. Searches run: "Gaia DR3 astrometric orbits spurious periods sky distribution clustering same period neighbouring sources".
- **Idea 4:** no per-source RUWE/AEN-expected-from-(a0, P, e, i) consistency veto for NSS orbits was found. Searches run: "Gaia DR3 astrometric orbit RUWE predicted from orbit consistency test spurious solutions Penoyre"; "Penoyre Belokurov Binary deviations from single object astrometry"; an arXiv API author query for Penoyre.

---

## Novelty check: multiwavelength triage (2026-11-26)

The same rules apply as above: **[PDF]** means the fact was read in text extracted from the PDF, and **[abs]** means it was read on the arXiv abstract page only. Three new PDFs were added: An2026_SEDkinematicsDormantBH, Sbarufatti2024_SwiftGaiaNS and Ganguly2023_GALEXwhitedwarfs. Shahaf2024_triageII, ElBadry2024_NScandidates, ElBadry2026_DR3followup and MullerHorn2026_dormantBH were re-read for the quotes below.

### An Q.-Y. & Gu W.-M. 2026, ApJL (accepted). "SED and Galactic kinematic diagnostics for dormant BH/NS binary candidates"
arXiv:2601.22490 (https://arxiv.org/abs/2601.22490), v3 23 Apr 2026. PDF: An2026_SEDkinematicsDormantBH.pdf. (Semantic Scholar lists the published title as "Spectral Energy Distribution and Galactic Kinematic Diagnostics for Dormant Black Hole-Neutron Star Binary Candidates", dated 2026-05-21; the volume was not checked.)
- **This is direct prior art for the UV/SED half of the planned triage, applied to the Müller-Horn candidates.**
- [PDF, Sect. 2] "Our initial sample comprises 3,773 sources with fit companion mass >= 1.4 Msun and flag quality == True from J. Müller-Horn et al. (2025)." The intro cites "556 RGB + BH candidates" from "21,028 red-giant branch (RGB) stars". **So they used the v1 (RGB) catalogue.** The v2 catalogue has 389 RGB + 279 MS candidates, and the MS file does not appear to have been analysed.
- [PDF] GALEX GR6/7 plus MCAT give 1,548 sources with UV; the parallax and parameter cuts leave 1,328. The SED uses Gaia, APASS, 2MASS and WISE W1/W2 (BT-Settl, emcee); GALEX is excluded from the fit. The excess statistic is R_NUV = F_obs/F_mod; 1.2 < R <= 3 is tested against a MS companion model. 810 sources pass the SED test, and V_pec >= 100 km/s (a kick indicator) selects 227. [PDF abstract] "we identify 182 sources as the highest-priority candidates for follow-up observations, in which 19 are black hole candidates with fit companion mass >= 3 Msun."
- No X-ray, radio or multi-epoch survey RVs are used; X-rays appear only in the intro. Table 1 lists the 19 BH candidates; the full table is "available in its entirety in machine-readable form in the online article."

### Ganguly A., Nayak P. K., Chatterjee S. 2023, ApJ 954, 4 (vol. from search snippet; page **UNVERIFIED**). "White Dwarfs Revealed in Gaia's Candidate Compact Object Binaries"
arXiv:2212.06855 (https://arxiv.org/abs/2212.06855); DOI 10.3847/1538-4357/ace42f. PDF: Ganguly2023_GALEXwhitedwarfs.pdf.
- [PDF abstract] "187 candidates have been identified from Gaia's non-single star catalog ... We identify UV counterparts for 49 of these sources in the archival GALEX data." "Fifteen sources exhibit significant NUV excess and 4 show excess both in FUV and NUV ... five of these sources had been wrongly identified as neutron stars in literature."
- [PDF, Sect. 2.1] The input is the Andrews et al. 2022 + Shahaf et al. 2023 candidates; the GALEX match radius is 3"; the SED fitting uses VOSA.

### Shahaf S. et al. 2024 (already listed in Section C): UV method
- [PDF, Sect. 3.2] The GALEX AIS cross-match propagates the proper motion to the AIS epoch with a 3" cone: "We have identified 3 673 matches". [PDF] "Around 8 per cent of the NCE sample, 117 targets, show significant excess UV emission ... we somewhat arbitrarily defined excess UV as a system brighter than expected MS single-star curve by more than 1 sigma". The match table is Table A2. Also [PDF, Sect. 3.2]: "A similar analysis of the class-III binaries from Paper I was recently done by Ganguly et al. (2023)." No X-ray data are used (grep: no "X-ray"/"eROSITA").

### El-Badry K. et al. 2024 NS candidates and 2026 DR3 follow-up (already listed in Section C): UV usage
- 2405.00089 [PDF, Sect. 3]: they "retrieved UV photometry from GALEX ... but we did not include it in our SED fits"; it is plotted only as a check.
- 2608.06453 [PDF, Sect. 4]: "To diagnose the presence of possible UV excess due to a hot companion, we did not include FUV data in the fits". One astrometric source, 2919995917769953408, "shows an obvious UV excess due to a companion that is either a single ultramassive WD or a tight WD+WD binary."

### Sbarufatti B. et al. 2024, A&A 686, A299. "Swift X-Ray and UV Observations of six Gaia Binaries supposedly containing a Neutron Star"
arXiv:2404.16170 (https://arxiv.org/abs/2404.16170); DOI 10.1051/0004-6361/202449266. PDF: Sbarufatti2024_SwiftGaiaNS.pdf.
- **This is the only sample-level X-ray study of Gaia astrometric NS candidates that was found.** It uses 4 wide candidates from Andrews et al. 2022 (d < 250 pc) plus 2 short-period LAMOST systems; there are Swift ToO observations. [PDF abstract] Only 2MASS J15274848+3536572 (a short-period, non-astrometric system) was detected; "For the other targets we derived X-ray flux upper limits of the order of 10^-13 erg cm^-2 s^-1." The upper limits come from the LSXPS server.

### Müller-Horn et al. 2026 catalogue availability and citations
- Zenodo record https://doi.org/10.5281/zenodo.17271785 (v2, 26 Feb 2026, CC BY 4.0): `MS+BH_candidates_from_GaiaDR3_summary_diagnostics.csv` (9.1 MB) and `RGB+BH_candidates_from_GaiaDR3_summary_diagnostics.csv` (10.0 MB). The record notes that v2 changed the RGB count from 556 to 389. The arXiv page has no ancillary files, and no VizieR entry was found (CDS was not queried).
- Semantic Scholar citations (queried 2026-11-26; 7 found): An & Gu 2026 (above); Liu & Gu 2026 arXiv:2602.05421 (LAMOST LRS+MRS SB1s; whether it uses the Müller-Horn candidates was **not checked**); Simon et al. 2026; Chawla et al. arXiv:2508.21805; Essick arXiv:2605.06636; Schiebelbein-Zwack arXiv:2606.18419; Jin arXiv:2608.11940. Apart from An & Gu, none was found to be dedicated follow-up (judged from titles only).

### Searches with no direct hit
- **eROSITA cross-match of NSS, Shahaf, El-Badry or Müller-Horn candidates:** not found. Searches run: web "eROSITA cross-match Gaia DR3 astrometric binaries compact object candidates X-ray"; "eROSITA eRASS1 Gaia DR3 non-single star astrometric orbits dark companions X-ray upper limits sample"; "Gaia DR3 astrometric binaries white dwarf companions eROSITA ..."; and an arXiv API query on abs:eROSITA AND Gaia AND binar* AND "compact object" (5 hits, none on NSS candidates: 2601.02287, 2510.23814, 2510.12982, 2505.10478, 2401.09537). The query eROSITA AND Gaia AND ("dark companion" OR "astrometric binar" OR dormant) returned 0 hits.
- **Radio sample of Gaia astrometric candidates:** not found beyond BH1/BH2 (Rodriguez 2024).
- Related tools for later use: eROSITA upper-limit server, Tubín-Arenas et al. arXiv:2401.17305 (not read).

## Prior study of XMM source 3397077345955454080 (checked 2026-11-26)
- **Quintin et al. 2024, A&A 687, A250, "STONKS: Quasi-real time XMM-Newton transient detection system"** (arXiv:2405.13630; the only SIMBAD reference for TYC 1301-1536-1 = Gaia DR3 3397077345955454080 = 4XMM J053231.0+170504). Section 3.3.3, "a typical stellar flare": the source varies by a factor of ~6 between the two XMM observations (0820311001 in 2019, 0861170101 in 2021). The variation comes from a short flare (amplitude ~5, timescale ~2 ks) inside the 2021 observation (light curve in their Fig. 25). They give no spectral fit and do not mention Gaia astrometry or a dark companion. The observations targeted HR 1847 = HD 36408 (PIs Nazé and Kajava); our source is serendipitous, about 4' away. Papers on the target itself were not checked.


### Bashi D. et al. 2022, MNRAS 517, 3888. "Gaia spectroscopic orbits validated with LAMOST and GALAH radial velocities"
arXiv:2207.08832. [search summary, not the PDF] This paper compares single LAMOST DR6 and GALAH DR3 RVs with the velocities
predicted by Gaia DR3 SB1 orbits. Only 3 LAMOST stars had enough RVs for independent orbits. It is the method precedent for rv_archival.py.

### Liu & Gu 2026, arXiv:2602.05421 [search summary only]
LAMOST LRS+MRS multi-epoch stars with >= 20 epochs and long-term RV trends. 16 have Gaia DR3 NSS orbits, all reported as
consistent with LAMOST.

### Ramos-Ceja M. E. et al. 2026, A&A 712, A171 (arXiv:2607.27772). eROSITA-DE DR2 (eRASS:3)
[DR2 web pages read; arXiv abstract read] Cumulative eRASS:3 catalogue: 1,911,744 point sources in 0.2-2.3 keV, ~2x deeper
than eRASS1, with an upper-limit server (Tubin-Arenas et al. 2024 method). Used by triage_erass3.py.

## Giant-mass calibration (added 2026-11-27)

### Pinsonneault M. H. et al. 2025, ApJS 276, 69. "APOKASC-3: The Third Joint Spectroscopic and Asteroseismic catalog for Evolved Stars in the Kepler Fields"
arXiv:2410.00102 (v1 PDF read: pinsonneault2025_apokasc3.pdf). VizieR J/ApJS/276/69 (Harvard mirror; the CDS ReadMe could not be fetched, so the column notes come from the PDF).
- [PDF Sect. 2.2] Gold sample: 5 or more valid measurements of both Δν and ν_max. Silver: both detected, larger uncertainties. Detections: ν_max only.
- [PDF Sect. 3.3.1] "we choose to use the Garstec+Mosser corrected mass scale as our base case, and provide the alternative options in Table 5." So `Mass` in table 4 is the base-case scaling-relation mass.
- [PDF Sect. 3.2] The ν_max zero point is set using Gaia radii (from L and Teff).
- [PDF Sect. 3.3.1] Compared with Yu et al. 2018, median fractional mass offsets are +0.016 (RC), −0.023 (lower RGB) and +0.022 (upper RGB).

### Majewski S. R., Zasowski G. & Nidever D. L. 2011, ApJ 739, 25. "Lifting the dusty veil with near- and mid-infrared photometry. I. ... the Rayleigh-Jeans Color Excess method"
arXiv:1106.2542 (PDF read: majewski2011_rjce.pdf; the PDF says "Accepted to ApJ", the volume and page ApJ 739, 25 are from memory: **UNVERIFIED**). [PDF Eq. 1] A(Ks) = 0.918 (H − [4.5µ] − 0.08) for IRAC.

### Zasowski G. et al. 2013, AJ 146, 81. "Target selection for the APOGEE survey"
arXiv:1308.0351 (PDF read: zasowski2013_apogee_targeting.pdf). [PDF Eq. 1] A(Ks) = 0.918 (H − [4.5µ] − (H − [4.5µ])₀) and E(J − Ks) = 1.5 A(Ks) (the latter from Indebetouw et al. 2005, not read). (H − [4.5µ])₀ = 0.05 for WISE data. The journal reference (AJ 146, 81) is from memory: **UNVERIFIED**.

## Wind accretion (added 2026-11-27)

### Rodriguez A. C. et al. 2024, PASP 136, 024203 (arXiv:2311.05685) — now read in the PDF (Rodriguez2024_BH12_xray_radio.pdf)
- [PDF Sect. 3.1] Eq. 1 BHL rate, Eq. 2 flux, Eq. 3 Reimers with beta_R = 0.1 (citing Reimers 1975, Choi+2016), Eq. 4
  v_wind = 600 beta_w (M/Msun)^0.5 (R/Rsun)^-0.5 km/s, Eq. 5 scaling (normalisation "1e-18"; exact arithmetic gives 6.1e-19).
- [PDF Sect. 3.2] Eq. 6 Mdot_horizon = Mdot_BHL (10 R_s/R_acc)^0.5 = sqrt(20) (v/c) Mdot_BHL; Eq. 7 = Xie & Yuan low branch.
  Their quoted Mdot/Mdot_Edd (BH1 5e-12, BH2 5e-9) are 10-40x larger than their Eq. 5 implies (our check; see PROGRESS).
- [PDF Table 1] Chandra 3-sigma limits: BH1 < 1.1e-14 erg/s/cm2 (L < 2.8e29), BH2 < 7.8e-15 (L < 1.2e30), 0.5-7 keV.
  These differ from the arXiv abstract values noted above; the table values are the ones in this PDF version.

### Xie F.-G. & Yuan F. 2012, MNRAS 427, 1580 (arXiv:1207.3113v2; PDF XieYuan2012_hotflow_efficiency.pdf)
- [PDF Eq. 11, Table 1] eps = eps0 (Mdot_net/Mdot_c)^a, Mdot_c = 1e-2 Mdot_Edd = 0.1 L_Edd/c^2 (so Mdot_Edd = 10 L_Edd/c^2),
  alpha = 0.1; coefficients for delta = 0.5, 0.1, 1e-2, 1e-3. The journal reference is from memory: **UNVERIFIED**.

### Pacucci F. & Loeb A. 2022 (arXiv:2211.00019v1; PDF PacucciLoeb2022_LeoI_RGBwinds.pdf)
- [PDF] RGB tip wind speeds "generally lower than 10 km/s (Yasuda et al. 2019)", terminal up to 20 km/s (El Mellah et al. 2020);
  RGB mass-loss 1e-9 to 1e-8 Msun/yr (luminous RGB). Yasuda 2019 and El Mellah 2020 were NOT read. Journal reference not checked.

### Suzuki T. K. 2007 (arXiv:0801.0050; IAU Symp. 247 proceedings) — downloaded, skimmed, not used.

## a0-vs-a1 check (added 2026-11-27)
- **Gaia DR4 pre-release draft data model** (data/external/dr4_datamodel, PDF): bit_index has N+1 bits, MSB always 1, the
  other N flag fitted parameters in a fixed per-solution_type order; corr_vec indexes follow. DR4 AstroSpectroSB1 uses
  Campbell elements (semi_major_axis, arg_periastron, pos_ascending_node, inclination, semi_amplitude_primary), not Thiele-Innes.
- **Holl et al. 2023** [PDF, table note]: corr_vec = "vector form of the upper triangle of the correlation matrix
  (column-major ordered)".
- **Arenou et al. 2023** [PDF]: RX Cam, a1 - a0 = 0.04 +/- 0.12 au used to exclude companion flux; AstroSpectroSB1 kept only if
  S/N of sqrt(C^2+H^2) and of a1 exceed 5.
- **Lindegren et al. 2021** [PDF]: "The global parallax zero point of EDR3 is about -17 uas".
- **Yamaguchi N., El-Badry K. et al. 2024, PASP 136, 084202** (arXiv:2405.06020) [abs]: 31 WD+MS AstroSpectroSB1 with new RVs;
  joint fits constrain the flux ratio S <~ 0.02. Per-object prior art for using the astrometry/RV comparison.

## KIC 3975085 case study (added 2026-11-27)
- **Murphy S. J. et al. 2018, MNRAS 474, 4322** (arXiv:1712.00022, PDF Murphy2018_PMbinaries_V.pdf): phase-modulation orbits of
  341 Kepler A/F binaries. KIC 3975085 appears only in Table 2 (VizieR orbits1): P 921.3 d, a1 sin i/c 893.8 s, e 0.1748,
  f(M) 0.903 Msun, K1 20.83 km/s. Not discussed in the text (searched). Not in paper VI (arXiv:2003.02282, searched).
- **Muller-Horn et al. 2026** [PDF]: giant masses from a gradient-boosting model trained on APOKASC-3 (Sect. 3 and appendix).
- Catalogue values only (VizieR, not the papers): Davenport 2016 ApJ 829, 23 (Kepler flares; KIC 3975085: 271 flare
  candidates); Nielsen et al. 2013 A&A 557, L10 (Prot 1.14 d); Frasca et al. 2016 A&A 594, A39 (LAMOST: A9V, Teff 7546 K,
  log g 3.85, vsini 190 +/- 54 km/s).

## Gaia DR4 (added 2026-12-03)
### Arenou F. et al. 2026, "Gaia DR4: Astrometric Binary Processing" (A&A proofs, DR4-DPACP-216; PDF supplied by the user)
- [PDF Sect. 3.3] ~158,000 DR3 orbits (Orbital+AstroSpectroSB1) in common with DR4; ~11,000 (6.5%) of DR3 orbits "appear not
  having been confirmed", preferentially P < 1 yr, poor gof, large parallax and a0. Uncertainties of common orbits look
  correctly estimated. Fig. 6: DR3-only / DR4-only / common fractions vs DR4 P, gof, parallax, a0.
- [PDF Sect. 2.6] DR4 orbit filters: SA_ASTRO_3PSI / SA_PHOTO_2PSI cuts; parallax_over_error > max(7, 700/P^(2/3)).
- [PDF Sect. 4.2] ~22x more orbits than DR3, mostly from the changed filtering.
### Gaia Collaboration, Mazeh T. et al. 2026, "Gaia DR4: Dormant black holes discovered in binaries" (A&A, aa62927-26; read in chat, not saved)
### Fabricius C. et al. 2026, "Gaia DR4: Catalogue validation", arXiv:2612.02792 [agent read; NSS section has no DR3->DR4 recovery stats]
