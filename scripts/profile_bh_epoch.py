"""Profile likelihood in period for DPAC BHs from DR4 epoch astrometry (exploratory): which periods and mass
functions does the astrometry allow (Delta chi2 < 4, with the fit's jitter)? Usage: PYTHONPATH=src python
scripts/profile_bh_epoch.py <source_id> ..."""
import sys
import numpy as np
import pandas as pd
from astropy.table import Table
from gaiadc import epoch_fit as ef

bh = pd.read_parquet("data/dr4/bh_two_body_orbit.parquet")
for sid in map(int, sys.argv[1:]):
    d = ef.transits_from_table(Table.read(f"data/dr4/epoch/ea_{sid}.ecsv"))
    name = bh.loc[bh.source_id == sid, "gaia_black_hole_name"].iloc[0]
    fit = ef.fit_orbit(d, P_min=10, P_max=8 * d.span, n_periods=500)
    c = fit.campbell()
    grid = np.geomspace(0.5 * fit.P, min(3.0 * fit.P, 10 * d.span), 36)
    prof = ef.profile_period_fm(d, fit, grid)
    prof["dchi2"] = prof.chi2 - prof.chi2.min()
    ok = prof[prof.dchi2 < 4]
    prof.to_csv(f"data/dr4/epoch/profile_{sid}.csv", index=False)
    print(f"\n=== {name}: best P {c['P']:.0f} d (P/T {c['P'] / d.span:.2f}), fM {c['fm']:.2f} +/- {c['fm_err']:.2f}")
    print(f"  Delta chi2 < 4: P {ok.P.min():.0f}-{ok.P.max():.0f} d; fM {ok.fm.min():.2f}-{ok.fm.max():.2f}; "
          f"a0 {ok.a0.min():.2f}-{ok.a0.max():.2f} mas")
    print(prof[["P", "dchi2", "e", "a0", "plx", "fm"]].round(3).to_string(index=False))
