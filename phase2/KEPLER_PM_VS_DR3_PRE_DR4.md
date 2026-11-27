# Independent orbits for 20 Gaia DR3 binaries from Kepler pulsation timing (27 Nov 2026, before DR4)

**Status:** exploratory, post-freeze; dated predictions below. Frozen file untouched.
- Data: `phase2/kepler_pm_vs_dr3_pre_dr4.csv`, SHA-256 `1ccb608d6bc3c7f3795c8d75662d165c59d3e838a8a7cc630a0300cd46d0a5a7`.

## What was done

- Murphy et al. 2018 (MNRAS 474, 4322; VizieR J/MNRAS/474/4322 tables 2 and 3) give phase-modulation (pulsation-timing) orbits for 339 Kepler A/F pulsators. These orbits are independent of Gaia.
- KIC to Gaia DR3: TIC v8.2 cone (2″) on VizieR. All 339 have a Gaia ID.
  - The TIC `GAIA` column is the Gaia DR2 source_id. Matching it to DR3 by equality assumes the ID did not change; it is unchanged for KIC 3975085, but this was not checked for every star.
- 20 have a DR3 `Orbital` solution (none AstroSpectroSB1). **All 20 are unlabelled and in the preregistered primary analysis.**

## Results

- **Periods:** 19 of 20 agree within 3σ (median |ΔP|/P = 2%). The only failure is KIC 3975085 (921 vs 794 ± 20 d, −6.2σ; `phase2/CASE_KIC3975085_PRE_DR4.md`).
  - Excluding it, mean z² = 1.95, so **DR3 period errors look underestimated by ~√2** (n = 19).
- **Orbit size:** r = a0 sin i (DR3 photocentre) / a1 sin i (Kepler, the star itself) has median 0.97 (16–84%: 0.75–1.12). This is as expected for mostly faint companions, and supports the DR3 photocentre scale. No zero-point correction was applied here.
- **Two high-mass-function systems near the DR3 baseline (P ≈ 920–960 d), both with r ≈ 0.6–0.7:**
  - KIC 3975085: f(M) = 0.90 Msun, frozen m2_dark 2.00;
  - KIC 6939291 = Gaia DR3 2102706109980360448: f(M) = 0.40 Msun, which needs M2 ≳ 1.9 Msun for M1 ≈ 1.7. DR3 implies m2_dark = 0.86 because the photocentre orbit is small. A normal ~1.9 Msun companion contributing ~20–30% of the light explains it.
  - Lesson: **a luminous companion makes DR3 underestimate M2**. It is a reminder that the dark-companion assumption can bias in both directions.
- **Frozen scores:** these are 20 real binaries, but score_primary ranges from 0.08 (KIC 7467518, whose period agrees with DR3) to 1.0.

## Dated predictions for DR4 (in the CSV)

- `pred_Y` = 1 for the 19 orbits whose DR3 period agrees with Kepler: DR4 reproduces them.
- `pred_Y` = 0 for KIC 3975085, whose DR3 period is wrong.
- These 20 serve as an **external truth set**. When DR4 marks a Kepler-confirmed orbit "not reproduced", the cause is wrong DR3 parameters, not a fake binary. This lets us separate the two kinds of failure in the benchmark.

## Limitations

- n = 20, all A/F pulsators in the Kepler field.
- Murphy's period for KIC 3975085 disagrees with our own re-analysis (921 vs ~995 d); other systems were not re-analysed.
