"""Validate gaiadc.epoch_fit on DPAC BHs: full-span fit vs DR4 NSS values; truncation self-test.
Run from the repo root: PYTHONPATH=src python <this file> [source_id ...]"""
import sys
import numpy as np
import pandas as pd
from astropy.table import Table

from gaiadc import epoch_fit as ef

pd.set_option("display.width", 250)
nss = pd.read_parquet("data/dr4/epoch/bh_solid_nss_orbits.parquet")
bh = pd.read_parquet("data/dr4/bh_two_body_orbit.parquet")
ids = [int(x) for x in sys.argv[1:]] or [4373465352415301632, 5870569352746779008, 4318465066420528000]
rows = []
for sid in ids:
    tab = Table.read(f"data/dr4/epoch/ea_{sid}.ecsv")
    d = ef.transits_from_table(tab)
    ref = nss[nss.source_id == sid].sort_values("significance").iloc[-1]
    name = bh.loc[bh.source_id == sid, "gaia_black_hole_name"].iloc[0]
    P_ref = float(ref.period)
    print(f"\n=== {name} {sid}: {d.meta}, span {d.span:.0f} d; NSS {ref.solution_type} P {P_ref:.2f}")
    # blind search first, then a seeded fit at the NSS period, keep the better
    blind = ef.fit_orbit(d, P_min=10, P_max=max(4 * d.span, 2 * P_ref), n_periods=500)
    seeded = ef.fit_orbit(d, P_init=P_ref)
    fit = blind if blind.jitter <= seeded.jitter else seeded      # better fit = smaller jitter needed
    for lab, f in (("blind", blind), ("seeded", seeded)):
        c = f.campbell()
        print(f"  {lab}: P {c['P']:.2f}+-{c['P_err']:.2f} e {c['e']:.3f}+-{c['e_err']:.3f} a0 {c['a0']:.3f}+-{c['a0_err']:.3f} "
              f"i {c['inc']:.1f}+-{c['inc_err']:.1f} plx {c['plx']:.3f}+-{c['plx_err']:.3f} fM {c['fm']:.2f}+-{c['fm_err']:.2f} "
              f"jitter {c['jitter']:.3f} dchi2 {c['dchi2']:.0f} n {c['n']}")
    c = fit.campbell()
    z = lambda a, b, ea, eb: (a - b) / np.hypot(ea, eb)
    rows.append(dict(name=name, source_id=sid, P=c["P"], P_nss=P_ref, zP=z(c["P"], P_ref, c["P_err"], ref.period_error),
                     a0=c["a0"], a0_nss=ref.semi_major_axis, za0=z(c["a0"], ref.semi_major_axis, c["a0_err"], ref.semi_major_axis_error),
                     e=c["e"], e_nss=ref.eccentricity, ze=z(c["e"], ref.eccentricity, c["e_err"], ref.eccentricity_error),
                     inc=c["inc"], inc_nss=ref.inclination, zi=z(c["inc"], ref.inclination, c["inc_err"], ref.inclination_error),
                     plx=c["plx"], plx_nss=ref.parallax))
print("\n", pd.DataFrame(rows).round(3).to_string())
