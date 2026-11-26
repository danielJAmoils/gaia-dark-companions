"""Phase-2 triage, hidden-light step: optical-to-infrared (G - Ks) excess.

A truly dark companion adds no light, so a main-sequence primary should sit on
the single-star (G - Ks) vs (BP - RP) locus. A luminous companion, usually
cooler and redder, adds infrared light, giving (G - Ks) redder than the locus.

Data: 2MASS photometry from the ARI mirror (`twomass`, joined through
`gaiadr3.tmass_psc_xsc_best_neighbour.original_ext_source_id = twomass.mainid`).
Single-star locus: Mamajek dwarf table, G - Ks = (G - V) + (V - Ks) as a
function of Bp - Rp. The table is a DWARF sequence, so the test is applied
only to main-sequence primaries (|dm_ms| < 1 mag), never to giants.
Reddening: E(BP-RP) from gspphot is removed from the colour; E(G-Ks) is
NOT modelled. The excess is therefore only interpreted where A_G is small
(see `low_ext`).

Validated on labels (see PROGRESS.md) before any use for triage.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from gaiadc.paths import INTERIM_DIR
from gaiadc.primary_mass import MAMAJEK_FILE

OUT = INTERIM_DIR / "triage_ir.csv"


def ms_gk_locus() -> pd.DataFrame:
    lines = MAMAJEK_FILE.read_text().splitlines()
    s = next(i for i, l in enumerate(lines) if l.startswith("#SpT"))
    hdr = lines[s].lstrip("#").split(); rows = []
    for l in lines[s + 1:]:
        if l.startswith("#"): break
        p = l.split()
        if len(p) == len(hdr): rows.append(p)
    t = pd.DataFrame(rows, columns=hdr)
    for c in ["Bp-Rp", "G-V", "V-Ks"]: t[c] = pd.to_numeric(t[c], errors="coerce")
    t = t.dropna(subset=["Bp-Rp", "G-V", "V-Ks"])
    t["G-Ks"] = t["G-V"] + t["V-Ks"]
    return t.sort_values("Bp-Rp")[["SpT", "Bp-Rp", "G-Ks"]].reset_index(drop=True)


def fetch_2mass(source_ids, chunk: int = 5000) -> pd.DataFrame:
    import pyvo
    from astropy.table import Table
    from gaiadc.query import _to_dataframe
    from gaiadc.query_extra import make_service
    svc = make_service(); ids = np.unique(np.asarray(source_ids, np.int64)); parts = []
    q = ("SELECT u.source_id, n.original_ext_source_id AS tmass_id, n.angular_distance AS tmass_sep, "
         "t.jmag, t.hmag, t.kmag, t.e_kmag, t.qflg FROM TAP_UPLOAD.ids AS u "
         "JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS n ON n.source_id = u.source_id "
         "JOIN twomass AS t ON t.mainid = n.original_ext_source_id")
    for k in range(0, len(ids), chunk):
        r = svc.run_sync(q, uploads={"ids": Table({"source_id": ids[k:k + chunk]})}, maxrec=2 * chunk)
        parts.append(_to_dataframe(r.to_table()))
    return pd.concat(parts, ignore_index=True)


def gk_excess(g, bp_rp, ks, ebprp=0.0, locus: pd.DataFrame | None = None):
    """(G - Ks)_obs - locus(BP - RP - E(BP-RP)); NaN outside the table's colour range."""
    locus = ms_gk_locus() if locus is None else locus
    c0 = np.asarray(bp_rp, float) - np.nan_to_num(np.asarray(ebprp, float))
    gk_ms = np.interp(c0, locus["Bp-Rp"], locus["G-Ks"], left=np.nan, right=np.nan)
    return (np.asarray(g, float) - np.asarray(ks, float)) - gk_ms
