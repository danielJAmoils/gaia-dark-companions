"""Milestone 5: labels from published spectroscopic follow-up of DR3 candidates.

Two label columns, matching the preregistered tests:
  orbit_ok : 1 = RVs confirm the Gaia DR3 orbit; 0 = RVs contradict it (or it
             was judged spurious); NaN = no decisive follow-up.
  dark_ok  : 1 = orbit confirmed AND the companion is shown to be dark;
             0 = orbit refuted OR the companion is luminous (SB2, eclipsing
             triple); NaN = unknown.

PRIMARY source: El-Badry et al. 2026 (arXiv:2608.06453), machine-readable
release doi:10.22002/0jxb3-ny611.
  Table 3 = "reliable joint astrometry+RV solutions, assuming a dark companion"
  Table 4 = "RV-only solutions for systems with RVs inconsistent with their
            Gaia astrometric solutions"
  Table 7 = the full astrometric candidate sample (76), with notes.
Rule: in Table 3 -> orbit_ok = dark_ok = 1.
      Notes "RVs inconsistent with orbital solution" or "BH candidate ruled
      out" -> 0.
      In Table 4 with a note that also says the solution is good/OK ->
      contradictory, so excluded (NaN).
      In Table 4 as an eclipsing binary -> 0 (hierarchical triple; RVs
      contradict the Gaia orbit).
      Everything else (no follow-up, incomplete, possible EB, sdB) -> NaN.

SUPPLEMENTARY sources: sources NOT in Table 7, entered by hand. Each label is
backed by text read from the paper (quoted in `MANUAL`). Sources described
only as "fainter than G = 15" or with follow-up not completed are left
unlabelled.
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

from gaiadc.paths import DATA_DIR, REPO_ROOT
from gaiadc.remote_zip import extract

EB26_URL = "https://data.caltech.edu/api/records/0jxb3-ny611/files/data_release.zip/content"
EB26_DIR = DATA_DIR / "external" / "elbadry2026"
EB26_TABLES = EB26_DIR / "data_release" / "tables"
LABELS_FILE = REPO_ROOT / "labels" / "labels_v1.csv"   # committed: small and public

MANUAL = [
    # (source_id, orbit_ok, dark_ok, reference, evidence)
    (4467000291193143808, 0, 0, "ElBadry2023a App. E",
     "one of 'four of the six sources [where] the astrometric solutions are spurious': "
     "'Period of 1647 days is significantly longer than Gaia DR3 baseline. Implausibly "
     "high companion mass; poor GoF'"),
    (2912474227443068544, 0, 0, "ElBadry2024NS Table 3", "'ruled out by RV follow-up'"),
    (4482912934572480384, 0, 0, "ElBadry2024NS Table 3", "'ruled out by RV follow-up'"),
    (4314242838679237120, 0, 0, "Simon2026 Sect. on individual objects",
     "'none are consistent with all three [RVs]. We therefore rule out the Gaia orbit.'"),
    (6601396177408279040, 0, 0, "Simon2026 Sect. on individual objects",
     "'semi-amplitude is only K1 = 1.46 km/s rather than the predicted 51 km/s'"),
    (6802561484797464832, 0, 0, "Simon2026 Sect. on individual objects",
     "RV period 524.8 d vs Gaia 575 d, K1 = 2.6 km/s, mass function 0.00073 Msun; "
     "Simon2026: Gaia orbits 'incorrect' for all candidates except BH1, BH2, NS1"),
    (1864406790238257536, np.nan, 0, "Simon2026 Sect. on individual objects",
     "SB2: 'detection of a second luminous component invalidates the masses ... "
     "This system does not contain a black hole'; period likely correct, so orbit "
     "reliability is ambiguous"),
]


def fetch_elbadry2026() -> None:
    if (EB26_TABLES / "table7_astrometric_candidates.csv").exists():
        return
    members = ["data_release/README.md"] + [
        f"data_release/tables/{t}.csv" for t in (
            "table3_astrometric_joint_dark_no_zpt_orbits",
            "table4_astrometric_flagged_rv_only_orbits",
            "table7_astrometric_candidates")]
    extract(EB26_URL, EB26_DIR, members)


def _clean_note(s) -> str:
    return re.sub(r"\s*\[.*?\]", "", s if isinstance(s, str) else "").strip()


def elbadry2026_labels() -> pd.DataFrame:
    fetch_elbadry2026()
    t7 = pd.read_csv(EB26_TABLES / "table7_astrometric_candidates.csv")
    t3 = set(pd.read_csv(EB26_TABLES / "table3_astrometric_joint_dark_no_zpt_orbits.csv").source_id)
    t4 = set(pd.read_csv(EB26_TABLES / "table4_astrometric_flagged_rv_only_orbits.csv").source_id)
    out = []
    for sid, raw in zip(t7.source_id, t7.notes):
        note = _clean_note(raw)
        if sid in t3:
            o, dk, why = 1, 1, "Table 3 (reliable joint solution, dark companion)"
        elif note.startswith("RVs inconsistent") or note.startswith("BH candidate ruled out"):
            o, dk, why = 0, 0, f"Table 7 note: {note}"
        elif sid in t4 and note.startswith("EB"):
            o, dk, why = 0, 0, f"Table 4 + Table 7 note: {note} (triple)"
        else:
            o, dk, why = np.nan, np.nan, f"excluded: {note or 'no note'}" + (" [in Table 4]" if sid in t4 else "")
        out.append((sid, o, dk, "ElBadry2026", why))
    return pd.DataFrame(out, columns=["source_id", "orbit_ok", "dark_ok", "reference", "evidence"])


def build_labels() -> pd.DataFrame:
    eb = elbadry2026_labels()
    man = pd.DataFrame(MANUAL, columns=eb.columns)
    overlap = set(man.source_id) & set(eb.source_id)
    assert not overlap, f"manual labels overlap Table 7: {overlap}"
    lab = pd.concat([eb, man], ignore_index=True)
    assert lab.source_id.is_unique
    return lab


def main() -> None:
    lab = build_labels()
    LABELS_FILE.parent.mkdir(exist_ok=True)
    lab.to_csv(LABELS_FILE, index=False)
    print(f"wrote {LABELS_FILE}: {len(lab)} sources")
    for c in ("orbit_ok", "dark_ok"):
        print(c, lab[c].value_counts(dropna=False).to_dict())


if __name__ == "__main__":
    main()
