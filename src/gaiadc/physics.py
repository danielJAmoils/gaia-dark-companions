"""Orbit physics: Thiele-Innes -> Campbell elements, astrometric mass function,
and implied companion mass.

Sources:
- Halbwachs et al. 2023 (Gaia DR3 astrometric binary processing; see papers/REFERENCES.md),
  Appendix A (Eqs. A.1-A.5) for the Thiele-Innes <-> Campbell conversion and
  Eq. 13 for the mass function.
- El-Badry et al. 2023a,b (Gaia BH1, BH2) for the validation numbers in tests.

Units used throughout:
    angles on the sky (a0, A, B, F, G, parallax): mas
    period: days (as in the Gaia table)
    masses: solar masses
    distances in physical units: au
"""
from __future__ import annotations

import numpy as np

DAYS_PER_YEAR = 365.25  # Julian year; Halbwachs+2023 Eq. 13 uses 365.25


# ---------------------------------------------------------------------------
# Thiele-Innes <-> Campbell
# ---------------------------------------------------------------------------
def campbell_to_thiele_innes(a, inc, omega, Omega):
    """Halbwachs+2023 Eq. A.1. Angles in radians. Returns (A, B, F, G) in units of a.

    omega = argument of periastron, Omega = position angle of ascending node.
    Used for building synthetic test orbits; Gaia gives us A, B, F, G directly.
    """
    co, so = np.cos(omega), np.sin(omega)
    cO, sO = np.cos(Omega), np.sin(Omega)
    ci = np.cos(inc)
    A = a * (co * cO - so * sO * ci)
    B = a * (co * sO + so * cO * ci)
    F = -a * (so * cO + co * sO * ci)
    G = -a * (so * sO - co * cO * ci)
    return A, B, F, G


def semimajor_axis_from_ti(A, B, F, G):
    """Photocentre semi-major axis a0, in the same units as A, B, F, G
    (mas for Gaia). Halbwachs+2023 Eq. A.2:
        u = (A^2 + B^2 + F^2 + G^2) / 2,   v = AG - BF,
        a0 = sqrt(u + sqrt((u + v)(u - v)))
    """
    A, B, F, G = map(np.asarray, (A, B, F, G))
    u = 0.5 * (A**2 + B**2 + F**2 + G**2)
    v = A * G - B * F
    # (u+v)(u-v) >= 0 mathematically; clip tiny negative round-off.
    return np.sqrt(u + np.sqrt(np.clip((u + v) * (u - v), 0.0, None)))


def inclination_from_ti(A, B, F, G):
    """Orbital inclination in degrees, in [0, 180].

    From Eq. A.1 one can show AG - BF = a^2 cos(i). This is equivalent to
    Halbwachs+2023 Eq. A.6, and simpler; the round-trip test checks it.
    """
    a = semimajor_axis_from_ti(A, B, F, G)
    v = np.asarray(A) * np.asarray(G) - np.asarray(B) * np.asarray(F)
    return np.degrees(np.arccos(np.clip(v / a**2, -1.0, 1.0)))


# ---------------------------------------------------------------------------
# Mass function and companion mass
# ---------------------------------------------------------------------------
def astrometric_mass_function(a0_mas, parallax_mas, period_days):
    """f_M = (a0 / parallax)^3 / P^2  [Msun], with a0/parallax in au and P in yr.

    Halbwachs+2023 Eq. 13. Physics: a0/parallax converts the photocentre
    orbit from an angle to au (parallax in mas = 1/distance in kpc, and
    1 mas at 1 kpc = 1 au). Kepler's third law in solar units is
    a^3 / P^2 = M_tot. For a DARK companion the photocentre is the
    primary, whose orbit is a1 = a * M2 / M_tot, so
        f_M = a1^3 / P^2 = M2^3 / (M1 + M2)^2.
    A luminous companion pulls the photocentre back towards the barycentre,
    so f_M then UNDERESTIMATES M2 (Halbwachs+2023 Eq. 14).
    """
    a_au = np.asarray(a0_mas) / np.asarray(parallax_mas)
    p_yr = np.asarray(period_days) / DAYS_PER_YEAR
    return a_au**3 / p_yr**2


def companion_mass_dark(f_m, m1, iters: int = 200):
    """Solve M2^3 / (M1 + M2)^2 = f_M for M2 (dark-companion assumption).

    The left side increases monotonically with M2 (derivative > 0 for M2 > 0),
    so there is exactly one root. We use vectorised bisection: it is robust and
    fast enough for 1e5 rows. Returns NaN where the inputs are invalid.
    """
    f_m, m1 = np.broadcast_arrays(np.asarray(f_m, float), np.asarray(m1, float))
    bad = ~(np.isfinite(f_m) & np.isfinite(m1) & (f_m > 0) & (m1 >= 0))
    f = np.where(bad, 1.0, f_m)
    m = np.where(bad, 1.0, m1)
    lo = np.zeros_like(f)
    # Upper bound: M2 = f + 2*M1 + 1 always gives g >= f (shown in tests numerically).
    hi = f + 2.0 * m + 1.0
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        g = mid**3 / (m + mid) ** 2
        too_big = g > f
        hi = np.where(too_big, mid, hi)
        lo = np.where(too_big, lo, mid)
    out = 0.5 * (lo + hi)
    return np.where(bad, np.nan, out)


def amrf(a0_mas, parallax_mas, period_days, m1):
    """Astrometric mass-ratio function A = a0 / (parallax * (M1 P^2)^(1/3)),
    i.e. (f_M / M1)^(1/3). Shahaf et al. 2019, as used in El-Badry+2023a.
    Main-sequence binaries and triples cannot exceed A of about 0.6
    (El-Badry+2023a)."""
    return (astrometric_mass_function(a0_mas, parallax_mas, period_days) / m1) ** (1 / 3)
