"""Photometric primary-mass estimate from the Pecaut & Mamajek main sequence.

Table: E. Mamajek, "A Modern Mean Dwarf Stellar Color and Effective
Temperature Sequence", version 2022.04.16 (Pecaut & Mamajek 2013; journal ref not yet verified),
https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt
Columns used: M_G (absolute Gaia G mag), Bp-Rp, Msun.

Method (a deliberately simple baseline; decision logged in PROGRESS.md):
  M_G = G + 5 log10(parallax / mas) - 10 - A_G
  M1  = interpolation of Msun against M_G along the dwarf sequence.

Caveats, which are part of the science and not just bugs:
  * This assumes the primary is on the main sequence. For giants and
    subgiants (e.g. Gaia BH2's primary is a lower giant) M_G is too bright,
    so M1 is OVERESTIMATED, and the implied M2 is overestimated too. We
    therefore also return `dm_ms`, the CMD offset from the main sequence at
    the star's colour, so the model can learn to distrust such stars.
  * A_G comes from gaia_source.ag_gspphot where available, otherwise 0.
    Ignoring extinction makes M_G too faint, so M1 is underestimated.
  * The visible star's light is assumed to be all of the light. A luminous
    companion adds flux, which makes M_G brighter and biases M1 upward.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from gaiadc.paths import DATA_DIR

MAMAJEK_FILE = DATA_DIR / "external" / "EEM_dwarf_UBVIJHK_colors_Teff.txt"
MAMAJEK_URL = "https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt"


def load_main_sequence(path=MAMAJEK_FILE) -> pd.DataFrame:
    """Parse the first table block of the Mamajek file. Returns columns
    [spt, bp_rp, m_g, msun], sorted by M_G (brightest first)."""
    lines = path.read_text().splitlines()
    start = next(i for i, l in enumerate(lines) if l.startswith("#SpT"))
    header = lines[start].lstrip("#").split()
    rows = []
    for l in lines[start + 1:]:
        if l.startswith("#"):          # end of the first block
            break
        parts = l.split()
        if len(parts) == len(header):
            rows.append(parts)
    df = pd.DataFrame(rows, columns=header)
    out = pd.DataFrame({
        "spt": df["SpT"],
        "bp_rp": pd.to_numeric(df["Bp-Rp"], errors="coerce"),
        "m_g": pd.to_numeric(df["M_G"], errors="coerce"),
        "msun": pd.to_numeric(df["Msun"], errors="coerce"),
    }).dropna()
    return out.sort_values("m_g").reset_index(drop=True)


def absolute_g(g_mag, parallax_mas, a_g=0.0):
    """M_G = G + 5 log10(parallax[mas]) - 10 - A_G. NaN for parallax <= 0."""
    plx = np.asarray(parallax_mas, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(plx > 0, np.asarray(g_mag) + 5 * np.log10(plx) - 10 - a_g, np.nan)


def mass_from_mg(m_g, ms: pd.DataFrame):
    """Main-sequence mass from absolute G. NaN outside the table's range
    (we do not extrapolate)."""
    m_g = np.asarray(m_g, float)
    out = np.interp(m_g, ms["m_g"], ms["msun"], left=np.nan, right=np.nan)
    return np.where(np.isfinite(m_g), out, np.nan)


def ms_offset(m_g, bp_rp, ms: pd.DataFrame):
    """dm_ms = M_G(observed) - M_G(main sequence at the same Bp-Rp).
    Strongly negative means the star is brighter than a dwarf of that colour,
    i.e. evolved, or carrying a luminous companion. Positive means below the
    main sequence (e.g. metal-poor stars, or a hot WD companion making the
    star bluer)."""
    by_colour = ms.sort_values("bp_rp")
    mg_ms = np.interp(np.asarray(bp_rp, float), by_colour["bp_rp"], by_colour["m_g"],
                      left=np.nan, right=np.nan)
    return np.asarray(m_g, float) - mg_ms


def primary_mass_table(df: pd.DataFrame, ms: pd.DataFrame | None = None) -> pd.DataFrame:
    """Add m_g_abs, m1_ms, dm_ms and a_g_used columns using the ORBITAL-solution parallax."""
    ms = load_main_sequence() if ms is None else ms
    a_g = df["ag_gspphot"].fillna(0.0).to_numpy() if "ag_gspphot" in df else 0.0
    e_bprp = df["ebpminrp_gspphot"].fillna(0.0).to_numpy() if "ebpminrp_gspphot" in df else 0.0
    out = pd.DataFrame(index=df.index)
    out["a_g_used"] = a_g
    out["m_g_abs"] = absolute_g(df["phot_g_mean_mag"].to_numpy(), df["parallax"].to_numpy(), a_g)
    out["m1_ms"] = mass_from_mg(out["m_g_abs"], ms)
    out["dm_ms"] = ms_offset(out["m_g_abs"], df["bp_rp"].to_numpy() - e_bprp, ms)
    return out
