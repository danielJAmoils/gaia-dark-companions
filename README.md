# gaia-dark-companions

A preregistered, out-of-sample test of a dark-companion classifier.

**Idea.** Gaia DR3 published ~170k astrometric binary orbits (`nss_solution_type`
in `Orbital`, `AstroSpectroSB1`). A few contain genuinely dark, massive
companions (Gaia BH1, BH2; neutron stars; massive white dwarfs). Many
high-mass-function solutions are instead spurious, caused for example by poor
sampling, blending or a luminous companion that biases the photocenter. We
rank every DR3 solution by how likely it is to be a real dark companion. We
**freeze that ranking before Gaia DR4 (2 Dec 2026)** and then score it against
the DR4 orbits, which use 66 months of data instead of 34, so many spurious
DR3 solutions will either fail to reappear or change drastically.

## Layout

| Path | Contents |
|---|---|
| `data/` | Local cache of query results (gitignored; regenerate with the scripts) |
| `src/gaiadc/` | Library code: queries, physics, features, model |
| `tests/` | Unit tests, especially for the physics and units |
| `notebooks/` | Exploration and explanation |
| `predictions/` | `dr3_frozen.csv`. **Never edited after the freeze commit.** |
| `PROGRESS.md` | Session log: what was done, decisions and why, next steps |
| `PREREGISTRATION.md` | (at freeze) Model, features and DR4 scoring plan |

## Setup

```
pip install -r requirements.txt
python -m pytest
```
