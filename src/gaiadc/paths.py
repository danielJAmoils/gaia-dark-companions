"""Central location for repository paths, so no script hard-codes them."""
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "data"            # gitignored local cache
RAW_DIR = DATA_DIR / "raw"               # untouched query results
INTERIM_DIR = DATA_DIR / "interim"       # derived tables (masses, features)
PREDICTIONS_DIR = REPO_ROOT / "predictions"


def ensure_dirs() -> None:
    for d in (RAW_DIR, INTERIM_DIR, PREDICTIONS_DIR):
        d.mkdir(parents=True, exist_ok=True)
