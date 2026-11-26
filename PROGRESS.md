# Progress log

Newest session at the top. Each entry records what was done, the decisions
and why, and the next steps.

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

### Open question for the user
- Mass features in the orbit-reliability model. All labels sit in the
  extreme-M2 tail, where higher M2 means more likely spurious. A model given
  M2 would learn to penalise massive companions, which pushes real black
  holes down.

### Next
- Milestone 6 baseline, once the mass-feature question is settled.
- Write the exact DR4 scoring rules (primary and secondary) early, since
  they constrain which features and outputs we freeze.
- Phase 2 (after the freeze): multiwavelength follow-up (X-ray, UV, SED,
  archival RVs).
