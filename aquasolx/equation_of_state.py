"""
Peng-Robinson equation of state for the gas-rich phase
=======================================================

Scope: fugacity coefficients of the components of the gas-rich (non-aqueous)
phase of a gas + water binary, from the two-parameter Peng-Robinson (1976)
equation of state with the classical one-fluid mixing rule and one binary
interaction parameter k_ij on the attractive term. The same machinery gives
the fugacity coefficient of pure water vapour at its saturation pressure,
which anchors the pure-water fugacity (water_properties.py).

Equations (SI units inside: T in K, P in Pa, R in J/(mol K)):

    alpha_i = [1 + m_i (1 - sqrt(T / Tc_i))]^2,
              m_i = 0.37464 + 1.54226 w_i - 0.26992 w_i^2
    a_i     = 0.45724 R^2 Tc_i^2 / Pc_i * alpha_i
    b_i     = 0.07780 R Tc_i / Pc_i
    a       = sum_i sum_j y_i y_j sqrt(a_i a_j) (1 - k_ij),   b = sum_i y_i b_i
    A       = a P / (R T)^2,   B = b P / (R T)
    Z^3 - (1 - B) Z^2 + (A - 2B - 3B^2) Z - (A B - B^2 - B^3) = 0
    ln phi_i = (b_i/b)(Z - 1) - ln(Z - B)
               + A / (2 sqrt(2) B) * (b_i/b - 2 sum_j y_j a_ij / a)
                 * ln[(Z + (1 + sqrt 2) B) / (Z + (1 - sqrt 2) B)]

The m-polynomial above is the Peng-Robinson (1976) one and is the default
everywhere in this model. Two published comparison models (Ziabakhsh-Ganji and
Kooi 2012 as printed, and Wang et al. 2026, which uses the same Peng-Robinson
form) evaluate the alpha function with the coefficients printed in
Ziabakhsh-Ganji and Kooi (2012), Eq. (20): m = 0.37646 + 1.4522 w - 0.26992 w^2.
Those models pass ZG2012_PRINTED_M_COEFFICIENTS as ``m_coefficients``.

Root choice. The cubic is solved with numpy.roots; only real roots with
Z > B are physical. Two policies are offered:

    "stable"  one root: that root; three roots: the root of lower Gibbs
              energy (Danesh 1998 comparison).
    "vapour"  the largest real root.

The dissolved-gas solubility uses the stable root. The water content of the
gas-rich phase is reported on the vapour root by default, because the water
content measurements sample the vapour phase.

References:
    Peng, D.-Y., Robinson, D.B., 1976. Ind. Eng. Chem. Fundam. 15, 59-64.
    Danesh, A., 1998. PVT and Phase Behaviour of Petroleum Reservoir Fluids.
    Ziabakhsh-Ganji, Z., Kooi, H., 2012. Int. J. Greenh. Gas Control 11, 21-34
        (Eqs. 15-23).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Sequence

import numpy as np


# =============================================================================
# Constants
# =============================================================================

R_J_PER_MOL_K = 8.314462618

_SQRT2 = math.sqrt(2.0)
_DELTA1 = 1.0 + _SQRT2
_DELTA2 = 1.0 - _SQRT2

#: Peng-Robinson (1976) alpha m-polynomial (c0, c1, c2), m = c0 + c1 w + c2 w^2.
PR1976_M_COEFFICIENTS = (0.37464, 1.54226, -0.26992)
#: The same polynomial as printed in Ziabakhsh-Ganji and Kooi (2012), Eq. (20);
#: used only by the comparison models that evaluate that printed form.
ZG2012_PRINTED_M_COEFFICIENTS = (0.37646, 1.4522, -0.26992)

#: Allowed cubic-root policies.
ROOT_POLICIES = ("stable", "vapour")


# =============================================================================
# Component properties
# =============================================================================

@dataclass(frozen=True)
class Component:
    """Critical properties of one component.

    Attributes:
        name: component name (for messages only).
        Tc_K: critical temperature, K.
        Pc_Pa: critical pressure, Pa.
        omega: acentric factor, dimensionless.
    """

    name: str
    Tc_K: float
    Pc_Pa: float
    omega: float


# =============================================================================
# Alpha function and pure-component parameters
# =============================================================================

def alpha_pr(T_K: float, comp: Component,
             m_coefficients: tuple = PR1976_M_COEFFICIENTS) -> float:
    """Peng-Robinson alpha function.

    Args:
        T_K: temperature, K.
        comp: component critical properties.
        m_coefficients: (c0, c1, c2) of the m-polynomial; default Peng-Robinson (1976).

    Returns:
        alpha, dimensionless.
    """
    c0, c1, c2 = m_coefficients
    m = c0 + c1 * comp.omega + c2 * comp.omega**2
    return (1.0 + m * (1.0 - math.sqrt(T_K / comp.Tc_K))) ** 2


def attraction_parameter(T_K: float, comp: Component,
                         m_coefficients: tuple = PR1976_M_COEFFICIENTS) -> float:
    """Pure-component attraction parameter a_i, Pa m^6 mol^-2.

    Args:
        T_K: temperature, K.
        comp: component critical properties.
        m_coefficients: (c0, c1, c2) of the alpha m-polynomial.

    Returns:
        a_i in SI units.
    """
    return (0.45724 * R_J_PER_MOL_K**2 * comp.Tc_K**2 / comp.Pc_Pa
            * alpha_pr(T_K, comp, m_coefficients))


def covolume(comp: Component) -> float:
    """Pure-component co-volume b_i, m^3 mol^-1.

    Args:
        comp: component critical properties.

    Returns:
        b_i in SI units.
    """
    return 0.07780 * R_J_PER_MOL_K * comp.Tc_K / comp.Pc_Pa


# =============================================================================
# Mixing rule
# =============================================================================

def mixing_rule(y: Sequence[float], a_list: Sequence[float], b_list: Sequence[float],
                kij_matrix: np.ndarray):
    """Classical one-fluid mixing rule with k_ij on the attractive term.

    Args:
        y: mole fractions of the gas-rich phase.
        a_list: pure-component attraction parameters.
        b_list: pure-component co-volumes.
        kij_matrix: symmetric binary interaction matrix, zero diagonal.

    Returns:
        (a_mix, b_mix, a_ij) with a_ij the cross-parameter matrix.
    """
    n = len(y)
    a_ij = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            a_ij[i, j] = math.sqrt(a_list[i] * a_list[j]) * (1.0 - kij_matrix[i, j])
    a_mix = sum(y[i] * y[j] * a_ij[i, j] for i in range(n) for j in range(n))
    b_mix = sum(y[i] * b_list[i] for i in range(n))
    return a_mix, b_mix, a_ij


# =============================================================================
# Cubic roots and root choice
# =============================================================================

def _cubic_roots(A: float, B: float) -> list[float]:
    """Real roots Z > B of the Peng-Robinson cubic, sorted ascending."""
    coeffs = [1.0, -(1.0 - B), (A - 2.0 * B - 3.0 * B**2), -(A * B - B**2 - B**3)]
    roots = np.roots(coeffs)
    real_roots = [r.real for r in roots if abs(r.imag) < 1e-9 and r.real > B]
    return sorted(real_roots)


def stable_root(A: float, B: float) -> float:
    """Compressibility factor of lower Gibbs energy.

    One physical root: that root. Three roots: the lowest root if
    (G_high - G_low)/RT > 0, else the highest (Danesh 1998).

    Args:
        A: reduced attraction parameter.
        B: reduced co-volume.

    Returns:
        Z, dimensionless.

    Raises:
        ValueError: no physical root (Z > B) exists.
    """
    roots = _cubic_roots(A, B)
    if not roots:
        raise ValueError(f"No physical (Z>B) real root found for A={A}, B={B}")
    if len(roots) == 1:
        return roots[0]

    Zl, Zh = roots[0], roots[-1]
    dG_RT = (
        (Zh - Zl)
        + math.log((Zl - B) / (Zh - B))
        - (A / (B * (_DELTA2 - _DELTA1)))
        * math.log(((Zl + _DELTA1 * B) / (Zl + _DELTA2 * B)) * ((Zh + _DELTA2 * B) / (Zh + _DELTA1 * B)))
    )
    return Zl if dG_RT > 0 else Zh


def stable_root_phase(T_K: float, P_Pa: float, y: Sequence[float], components: Sequence[Component],
                kij_matrix: np.ndarray, m_coefficients: tuple = PR1976_M_COEFFICIENTS) -> tuple[str, int]:
    """Which root the stable-root rule picks for a mixture, and how many physical roots there are.

    The chosen Z is "liquid" (liquid-like) when it lies below the mean of the
    three roots of the cubic, (1 - B) / 3, else "vapour". A, B are those of
    ln_phi_mixture at the same state.

    Args:
        T_K, P_Pa, y, components, kij_matrix, m_coefficients: as ln_phi_mixture.

    Returns:
        ("liquid" or "vapour", number of real roots Z > B).
    """
    a_list = [attraction_parameter(T_K, c, m_coefficients) for c in components]
    b_list = [covolume(c) for c in components]
    a_mix, b_mix, _a_ij = mixing_rule(y, a_list, b_list, kij_matrix)
    A = a_mix * P_Pa / (R_J_PER_MOL_K * T_K) ** 2
    B = b_mix * P_Pa / (R_J_PER_MOL_K * T_K)
    Z = stable_root(A, B)
    return ("liquid" if Z < (1.0 - B) / 3.0 else "vapour"), len(_cubic_roots(A, B))


def _vapour_root(A: float, B: float) -> float:
    """Largest physical root of the cubic."""
    roots = _cubic_roots(A, B)
    if not roots:
        raise ValueError(f"No physical (Z>B) real root found for A={A}, B={B}")
    return roots[-1]


# =============================================================================
# Fugacity coefficients
# =============================================================================

def ln_phi_mixture(T_K: float, P_Pa: float, y: Sequence[float],
                   components: Sequence[Component], kij_matrix: np.ndarray,
                   root: str = "stable",
                   m_coefficients: tuple = PR1976_M_COEFFICIENTS) -> list[float]:
    """Natural log of the fugacity coefficient of every component in a mixture.

    Args:
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        y: mole fractions, same order as ``components``.
        components: component critical properties.
        kij_matrix: symmetric binary interaction matrix, zero diagonal.
        root: cubic-root policy, one of ``ROOT_POLICIES``.
        m_coefficients: (c0, c1, c2) of the alpha m-polynomial; default Peng-Robinson (1976).

    Returns:
        list of ln(phi_i), one per component.

    Raises:
        ValueError: unknown root policy, or no physical root.
    """
    n = len(y)
    a_list = [attraction_parameter(T_K, c, m_coefficients) for c in components]
    b_list = [covolume(c) for c in components]
    a_mix, b_mix, a_ij = mixing_rule(y, a_list, b_list, kij_matrix)

    A = a_mix * P_Pa / (R_J_PER_MOL_K * T_K) ** 2
    B = b_mix * P_Pa / (R_J_PER_MOL_K * T_K)
    if root == "stable":
        Z = stable_root(A, B)
    elif root == "vapour":
        Z = _vapour_root(A, B)
    else:
        raise ValueError(f"root must be one of {ROOT_POLICIES}; got {root!r}")

    ln_phis = []
    for i in range(n):
        Bi_over_B = b_list[i] / b_mix
        sum_j_yj_aij = sum(y[j] * a_ij[i, j] for j in range(n))
        term1 = Bi_over_B * (Z - 1.0)
        term2 = -math.log(Z - B)
        term3 = (A / (2.0 * _SQRT2 * B)) * (Bi_over_B - 2.0 * sum_j_yj_aij / a_mix) * math.log(
            (Z + _DELTA1 * B) / (Z + _DELTA2 * B)
        )
        ln_phis.append(term1 + term2 + term3)
    return ln_phis


def ln_phi_pure_vapour(T_K: float, P_Pa: float, comp: Component) -> float:
    """ln(phi) of a pure component on the vapour root (largest root).

    The vapour branch is fixed, not chosen by the Gibbs comparison, because
    this value anchors the fugacity of saturated water vapour.

    Args:
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        comp: component critical properties.

    Returns:
        ln(phi), dimensionless.

    Raises:
        ValueError: no physical root.
    """
    a = attraction_parameter(T_K, comp)
    b = covolume(comp)
    A = a * P_Pa / (R_J_PER_MOL_K * T_K) ** 2
    B = b * P_Pa / (R_J_PER_MOL_K * T_K)
    Z = _vapour_root(A, B)
    term1 = (Z - 1.0)
    term2 = -math.log(Z - B)
    term3 = (A / (2.0 * _SQRT2 * B)) * (1.0 - 2.0) * math.log(
        (Z + _DELTA1 * B) / (Z + _DELTA2 * B))
    return term1 + term2 + term3
