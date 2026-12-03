# gaia-dark-companions

A preregistered test of how well Gaia DR3 data alone can predict which DR3
astrometric binary orbits are confirmed by Gaia DR4.

Gaia DR3 published 168,065 astrometric orbits (`Orbital` and
`AstroSpectroSB1`). Follow-up spectroscopy has shown that many of the orbits
implying massive dark companions are wrong. We scored every DR3 orbit with
several vetting methods and froze the scores before DR4 was released on
2 December 2026. DR4 has twice the time baseline (66 months), so it can tell
which DR3 orbits were real. The plan, outcomes and metrics are fixed in
[PREREGISTRATION.md](PREREGISTRATION.md).

## Status (2 December 2026)

- Predictions frozen on 26 November 2026 in commit `71140c0`.
  `predictions/dr3_frozen.csv` has SHA-256
  `ec3c5d32ebe9400db8c958900d41bc65b13e8beaa0bba9bdf2312221d13ac26d`
  and has not been modified since.
- Changes made after the freeze are listed, with dates, in Sect. 9 of the
  preregistration. Sects. 9.1 and 9.2 add exploratory analyses for giant stars.
- Scored against DR4 on 3 December 2026 (`results/dr4_scoring.json`, SHA-256 `e693728d…bd83aa`; per-source outcomes in `results/dr4_outcomes.csv`). Primary result (3σ outcome, 167,757 sources): 15.4% of DR3 orbits not confirmed; AUC of the primary classifier 0.560 [0.557, 0.564], of DR3 `significance` 0.517 [0.513, 0.521], of the Simon et al. cut 0.568 [0.565, 0.571]. Interpretation and exploratory analyses are in `PROGRESS.md`.

## Pre-DR4 notes

Exploratory work done after the freeze but before DR4, in `phase2/`. Each note
comes with a CSV whose hash is quoted in the note. None of it changes the
preregistered analysis.

| Note | Summary |
|---|---|
| [GIANT_MASS_PRE_DR4](phase2/GIANT_MASS_PRE_DR4.md) | Main-sequence and Gaia FLAME masses overestimate giant masses by about 2x, measured against 12,000 asteroseismic masses (APOKASC-3). Most "massive dark companions" around giants are explained by this. |
| [A0A1_CHECK_PRE_DR4](phase2/A0A1_CHECK_PRE_DR4.md) | For `AstroSpectroSB1` orbits, compares the photocentre orbit with the star's own orbit from Gaia RVs. A photocentre that moves less than the star indicates a luminous companion. |
| [WIND_ACCRETION_PRE_DR4](phase2/WIND_ACCRETION_PRE_DR4.md) | Predicted X-ray luminosity from wind accretion compared with eROSITA (eRASS:3) limits. The limits are about seven orders of magnitude too shallow to test black-hole candidates. |
| [KEPLER_PM_VS_DR3_PRE_DR4](phase2/KEPLER_PM_VS_DR3_PRE_DR4.md) | 20 DR3 orbits compared with independent orbits from Kepler pulsation timing. |
| [CASE_KIC3975085_PRE_DR4](phase2/CASE_KIC3975085_PRE_DR4.md) | A δ Scuti star whose companion is at least ~2.5 Msun from Kepler pulsation timing. The note gives a DR4 test of whether the companion is dark. |
| [RV_ARCHIVAL_PRE_DR4](phase2/RV_ARCHIVAL_PRE_DR4.md), [XRAY_HYPOTHESIS_PRE_DR4](phase2/XRAY_HYPOTHESIS_PRE_DR4.md) | Archival radial velocities (APOGEE, LAMOST) and eROSITA detections as predictors of DR4 confirmation. |

## Layout

| Path | Contents |
|---|---|
| `src/gaiadc/` | Pipeline code |
| `tests/` | Unit tests, including checks on Gaia BH1 and BH2 |
| `labels/` | Orbit labels from the literature, each with a reference |
| `predictions/dr3_frozen.csv` | The frozen scores |
| `phase2/` | Pre-DR4 exploratory notes and tables |
| `figures/` | Figures |
| `papers/REFERENCES.md` | Literature notes (PDFs are not tracked) |
| `PROGRESS.md` | Working log, including corrections |
| `DR4_DAY_CHECKLIST.md` | Steps for scoring once DR4 is available |
| `data/` | Local cache, not tracked; rebuilt by the commands below |

## Reproducing

Python 3.14.5. Exact package versions are in `requirements-lock.txt`.

```
pip install -r requirements-lock.txt
python -m pytest
```

Tests that need the cached data are skipped until the data are downloaded.

Building the DR3 inputs and the frozen file (commands run from the repository
root):

```
export PYTHONPATH=src
python -m gaiadc.query         # DR3 orbits and gaia_source columns (ARI TAP mirror)
python -m gaiadc.derive        # a0, mass function, primary and companion masses
python -m gaiadc.labels        # labels from El-Badry et al. 2026
python -m gaiadc.query_extra   # DR2, image and variability columns (slow)
python -m gaiadc.assemble      # feature table
python -m gaiadc.freeze        # writes predictions/dr3_frozen.csv; refuses to overwrite
```

Scoring against DR4:

```
python -m gaiadc.dr4_runner rehearse              # end-to-end test using DR3 as a stand-in
python -m gaiadc.dr4_runner fetch --tap <DR4 TAP url>
python -m gaiadc.dr4_runner score
python -m gaiadc.phase2_xray_test
python -m gaiadc.vet_dr4 --tap <DR4 TAP url> --xray   # new DR4 candidates (exploratory)
```

DR4 table and column names follow the June 2026 draft data model. Any
difference in the released schema will be recorded in Sect. 9 of the
preregistration.

## Data sources

Gaia DR3 and DR4 (ESA/Gaia/DPAC). Also APOKASC-3, 2MASS, AllWISE, APOGEE,
LAMOST, eROSITA DR2, Kepler and TESS (MAST), and published orbit catalogues.
`papers/REFERENCES.md` lists them, with what was checked in each.
