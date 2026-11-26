# gaia-dark-companions

A preregistered, out-of-sample test of how well DR3-only vetting predicts
which Gaia astrometric orbits Gaia DR4 will confirm, plus a ranked list of
dark-companion candidates.

**Idea.** Gaia DR3 published 168,065 astrometric binary orbits
(`nss_solution_type` in `Orbital`, `AstroSpectroSB1`). Spectroscopic
follow-up showed that many high-mass-function solutions are wrong. We score
every DR3 orbit with several vetting methods, **freeze the scores before
Gaia DR4 (2 Dec 2026)**, and then score them all against the DR4 orbits
(66 months of data instead of 34). See [PREREGISTRATION.md](PREREGISTRATION.md).

## Layout

| Path | Contents |
|---|---|
| `src/gaiadc/` | Pipeline code (see below) |
| `tests/` | Unit tests: physics, units, scoring, geometry, label integrity |
| `labels/labels_v1.csv` | Training labels with a citation and evidence for each |
| `predictions/dr3_frozen.csv` | Frozen scores. **Never edited after the freeze commit.** |
| `papers/REFERENCES.md` | Verified literature notes (PDFs are gitignored) |
| `data/` | Local cache (gitignored; regenerate with the steps below) |
| `PROGRESS.md` | Session log: what was done, decisions and why |

## Reproduce

```
pip install -r requirements.txt   # exact versions used: requirements-lock.txt
python -m pytest                  # some tests skip until the data are cached

python -m gaiadc.query            # DR3 orbits + gaia_source (ARI TAP mirror)
python -m gaiadc.derive           # a0, f_M, M1, M2; BH1/BH2 check
python -m gaiadc.labels           # labels from El-Badry+2026 (range-read from CaltechDATA)
python -m gaiadc.query_extra      # DR2, image angles, variability (slow: ~2 h on the mirror)
# DR2->DR3 predictions (exploratory): see gaiadc.dr2dr3.predicted_dmu_mc
python -m gaiadc.assemble         # features_full.parquet
python -m gaiadc.freeze           # writes predictions/dr3_frozen.csv (refuses to overwrite)
```

After DR4: `gaiadc.score_dr4` implements the preregistered outcome
definitions and metrics.

The Mamajek main-sequence table is downloaded to `data/external/`; its URL
is given in `src/gaiadc/primary_mass.py`.
