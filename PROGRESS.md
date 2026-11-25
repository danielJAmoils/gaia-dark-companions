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

### Open questions for the user
- Scope, given that DR4 is 7 days away (see the end-of-session note).
- Whether to use pyvo against the ARI mirror instead of `astroquery.gaia`.

### Next
- Milestone 2 plan, pending approval.
