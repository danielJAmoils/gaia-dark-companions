# DR4 day checklist (2 Dec 2026)

Release: Gaia DR4 on **2 Dec 2026 at ~12:00 CET = 06:00 US Eastern** (ESA DR4 page, checked 1 Dec). ESA livestream 14:45–16:30 CET.

## Before the release (by the evening of 1 Dec)
- [ ] **Make the GitHub repo public** (user). This makes every pre-DR4 commit date publicly verifiable. Latest pre-DR4 commit: see `git log -1`.
- [x] Dry run, 1 Dec:
  - a fresh clone reproduces the frozen SHA-256 `ec3c5d32…3ac26d`;
  - the lock-file install works (after fixing line 1, see PROGRESS);
  - the tests pass;
  - `dr4_runner rehearse` passes;
  - `phase2_xray_test` smoke-tested on fake DR4 inputs.

## On release
1. **Check the frozen file:** `sha256sum predictions/dr3_frozen.csv` must give `ec3c5d32ebe9400db8c958900d41bc65b13e8beaa0bba9bdf2312221d13ac26d`.
2. **Confirm the schema** against the live archive before fetching. Run `SELECT TOP 1 * FROM gaiadr4.nss_two_body_orbit` and the same for `gaiadr4.dr3_neighbourhood`.
   - Compare the column names with `score_dr4.DR4_COLUMNS` and the table names with `dr4_runner.NEIGH_TABLE` / `ORBIT_TABLE` (built from the June 2026 draft).
   - **Any change is logged in PREREGISTRATION.md Sect. 9, dated, "after DR4 data existed".**
   - The ESA archive will be busy. Partner centres (e.g. ARI Heidelberg) may lag by days; use the one that has DR4 first.
3. **Fetch:** `PYTHONPATH=src python -m gaiadc.dr4_runner fetch --tap <TAP url>`
4. **Score:** `PYTHONPATH=src python -m gaiadc.dr4_runner score`. This includes the secondary test, 9.1 and 9.2. The 9.2 CSV hash is checked automatically.
5. **X-ray test:** `PYTHONPATH=src python -m gaiadc.phase2_xray_test`
6. **Score the dated phase-2 predictions**, per object:
   - archival RVs: `phase2/rv_archival_pre_dr4.csv` and `_amended.csv`, reporting both;
   - Kepler pulsation-timing set: `phase2/kepler_pm_vs_dr3_pre_dr4.csv` (19 × Y = 1, KIC 3975085 Y = 0);
   - luminous-companion flags: `phase2/a0a1_pre_dr4.csv`.
7. **KIC 3975085 = Gaia DR3 2073227344255464320** (`phase2/CASE_KIC3975085_PRE_DR4.md`):
   - P in ~900–1,010 d?
   - Compare DR4 a0 sin i = semi_major_axis × sin(inclination) / parallax [AU] with Kepler's **1.79 AU**. About 1.79 means a dark companion of ≳ 2.6 Msun; about 1.2–1.4 means luminous.
   - Check the epoch RVs if published: K1 ≈ 20.8 km/s?
8. **KIC 10267850 = 2127900555635640832:** DR4 epoch RVs, K ≈ 20.3 (Gaia DR3) vs 16.4 km/s (APOGEE)?

## Notes for DR4 (from the draft data model)
- DR4 orbits use **Campbell elements** (semi_major_axis, inclination, arg_periastron, pos_ascending_node), not Thiele–Innes.
- For AstroSpectroSB1 the RV part is `semi_amplitude_primary` (K), not C and H. The star's orbit is then a1 sin i = K P √(1 − e²) / (2π).
- `bit_index` has N fitted-parameter bits plus a leading 1. `corr_vec` is the column-major upper triangle over the fitted parameters.

## Then (speed matters)
- Vet the NEW DR4 orbits with high mass functions using the giant-mass correction, the a0/a1 luminous flag, eROSITA limits and archival RVs, and publish a documented list.
