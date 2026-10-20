"""
Duan, Moller and Weare pure-gas equation of state (shared helper)
=================================================================

The reduced 15-constant equation of state of Duan, Moller and Weare (1992b),
used for the pure gas by three comparison models: Duan and Sun (2003, CO2),
Duan and Mao (2006, CH4) and Duan, Sun, Liu and Zhu (2007, H2S; constants of
Duan, Moller and Weare 1996). Each model passes its own printed constants
a1..a15 and its own reduced temperature; the choice of volume root stays in
the model.

Equations:

    Z = Pr Vr / Tr = 1 + (a1 + a2/Tr^2 + a3/Tr^3)/Vr + (a4 + a5/Tr^2 + a6/Tr^3)/Vr^2
                       + (a7 + a8/Tr^2 + a9/Tr^3)/Vr^4 + (a10 + a11/Tr^2 + a12/Tr^3)/Vr^5
                       + a13/(Tr^3 Vr^2) (a14 + a15/Vr^2) exp(-a15/Vr^2)

    ln phi = Z - 1 - ln Z + B/Vr + C/(2 Vr^2) + D/(4 Vr^4) + E/(5 Vr^5)
             + a13/(2 Tr^3 a15) [a14 + 1 - (a14 + 1 + a15/Vr^2) exp(-a15/Vr^2)]

with B, C, D, E the four temperature groups of the first line.

References:
    Duan, Z., Moller, N., Weare, J.H., 1992. Geochim. Cosmochim. Acta 56, 2605-2617.
    Duan, Z., Moller, N., Weare, J.H., 1996. Chem. Geol. 130, 15-20.
"""

from __future__ import annotations

import math


# =============================================================================
# Equation of state
# =============================================================================

def virial_terms(a: tuple, tr: float) -> tuple[float, float, float, float]:
    """The four temperature groups (B, C, D, E) of the equation of state.

    Args:
        a: the constants a1..a15.
        tr: reduced temperature.

    Returns:
        (B, C, D, E).
    """
    return (a[0] + a[1] / tr**2 + a[2] / tr**3,
            a[3] + a[4] / tr**2 + a[5] / tr**3,
            a[6] + a[7] / tr**2 + a[8] / tr**3,
            a[9] + a[10] / tr**2 + a[11] / tr**3)


def z(a: tuple, vr: float, tr: float) -> float:
    """Compressibility factor Z at reduced volume vr and reduced temperature tr."""
    b, c, d, e = virial_terms(a, tr)
    a13, a14, a15 = a[12], a[13], a[14]
    return (1.0 + b / vr + c / vr**2 + d / vr**4 + e / vr**5
            + a13 / (tr**3 * vr**2) * (a14 + a15 / vr**2) * math.exp(-a15 / vr**2))


def ln_phi(a: tuple, vr: float, tr: float) -> float:
    """ln of the pure-gas fugacity coefficient at (vr, tr)."""
    b, c, d, e = virial_terms(a, tr)
    a13, a14, a15 = a[12], a[13], a[14]
    zz = z(a, vr, tr)
    return (zz - 1.0 - math.log(zz) + b / vr + c / (2.0 * vr**2) + d / (4.0 * vr**4) + e / (5.0 * vr**5)
            + a13 / (2.0 * tr**3 * a15) * (a14 + 1.0 - (a14 + 1.0 + a15 / vr**2) * math.exp(-a15 / vr**2)))


# =============================================================================
# Root bracketing
# =============================================================================

def bisect(func, lo: float, hi: float, flo: float) -> float:
    """Bisection on one sign-changing bracket [lo, hi] (flo = func(lo)).

    Stops at a relative width of 1e-14 or after 200 halvings.
    """
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        fmid = func(mid)
        if fmid == 0.0 or (hi - lo) < 1.0e-14 * mid:
            return mid
        if (flo < 0.0) == (fmid < 0.0):
            lo, flo = mid, fmid
        else:
            hi = mid
    return 0.5 * (lo + hi)
