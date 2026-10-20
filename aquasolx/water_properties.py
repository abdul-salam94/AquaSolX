"""
Pure-water and NaCl-brine properties
====================================

Scope: the water properties the solubility model needs at (T, P):

  * saturation pressure and liquid density of pure water (IAPWS-IF97
    Regions 4 and 1; IAPWS-95 through CoolProp outside Region 1);
  * the fugacity of pure liquid water, f0_w(T, P);
  * the vapour pressure of an NaCl brine (Shibue 2003), used by the brine
    water activity in salt_model.py;
  * for the comparison models only: the Shibue brine-to-water vapour-pressure
    ratio and the Wagner and Pruss saturated-liquid density (IAPWS SR1-86).

Equations:

  IF97 Region 4 (saturation line), IAPWS R7-97(2012) Eq. (30):
      theta = T + n9 / (T - n10)
      p_sat = [2C / (-B + sqrt(B^2 - 4AC))]^4  MPa,
      A = theta^2 + n1 theta + n2, B = n3 theta^2 + n4 theta + n5,
      C = n6 theta^2 + n7 theta + n8
  IF97 Region 1 (liquid), Eqs. (7)-(8):
      v = (R T / P*) * gamma_pi(pi, tau),  pi = P/P*, tau = T*/T,
      P* = 16.53 MPa, T* = 1386 K
  Pure-water fugacity (saturation anchor + Poynting correction):
      f0_w = phi_sat(T) * p_sat(T) * exp[V_avg (P - p_sat) / (R T)],
      phi_sat from Peng-Robinson on the vapour root at (T, p_sat),
      V_avg = (V_sat + V_P) / 2 from the liquid density at p_sat and at P.
  Shibue (2003) brine vapour pressure, Eq. (9):
      ln P_sat(T, X) = ln Pc(X) + g(T) + h(X),
      X = m / (m + 1000/18.0153)  (undissociated NaCl mole fraction).

Routing of water states. Inside IF97 Region 1 (273.15-623.15 K and
p_sat(T) <= P <= 100 MPa) every property comes from IF97. Above 100 MPa (at
273.15-623.15 K) the saturation state stays on IF97 and the liquid density at
P comes from IAPWS-95 (CoolProp). Between 623.15 K and the critical
temperature every property comes from IAPWS-95 (CoolProp), the saturated
liquid taken at quality 0. Below the triple point or at and above the
critical temperature no liquid-water reference state exists and a
ValueError is raised. A pressure below p_sat(T) at 273.15-623.15 K is
refused by the IF97 liquid density (the water reference is the liquid).
Inside the model's fitted range (T <= 473.15 K, P <= 100 MPa) CoolProp is
never called.

References:
    IAPWS R7-97(2012), Revised Release on the IAPWS Industrial Formulation 1997
        for the Thermodynamic Properties of Water and Steam.
    Shibue, Y., 2003. Fluid Phase Equilib. 213, 39-51 (Tables 1 and 4).
    Bell, I.H. et al., 2014. Ind. Eng. Chem. Res. 53, 2498-2508 (CoolProp).
"""

from __future__ import annotations

import math

from . import equation_of_state as eos

try:
    from CoolProp.CoolProp import PropsSI as _PropsSI
except ImportError:  # CoolProp is needed only outside IF97 Region 1
    _PropsSI = None


# =============================================================================
# Constants
# =============================================================================

#: Molar mass of water used by the Poynting and brine terms, kg/mol.
MW_H2O_KG_MOL = 18.0152e-3
#: Gas constant, J/(mol K).
R_J_PER_MOL_K = eos.R_J_PER_MOL_K

T_TRIPLE_H2O_K = 273.16
T_CRIT_H2O_K = 647.096

IF97_T_MIN_K = 273.15
IF97_T_MAX_R1_K = 623.15
IF97_P_MAX_R1_PA = 100.0e6

IF97_R_KJ_PER_KGK = 0.461526  # specific gas constant of water, IF97 Table 1
IF97_PSTAR_R1_MPA = 16.53     # Region 1 reference pressure, Eq. (7)
IF97_TSTAR_R1_K = 1386.0      # Region 1 reference temperature, Eq. (7)

# Region 1 coefficients (I_i, J_i, n_i), i = 1..34, IF97 Table 2.
_IF97_R1_IJN = (
    (0, -2, 0.14632971213167),
    (0, -1, -0.84548187169114),
    (0, 0, -0.37563603672040e1),
    (0, 1, 0.33855169168385e1),
    (0, 2, -0.95791963387872),
    (0, 3, 0.15772038513228),
    (0, 4, -0.16616417199501e-1),
    (0, 5, 0.81214629983568e-3),
    (1, -9, 0.28319080123804e-3),
    (1, -7, -0.60706301565874e-3),
    (1, -1, -0.18990068218419e-1),
    (1, 0, -0.32529748770505e-1),
    (1, 1, -0.21841717175414e-1),
    (1, 3, -0.52838357969930e-4),
    (2, -3, -0.47184321073267e-3),
    (2, 0, -0.30001780793026e-3),
    (2, 1, 0.47661393906987e-4),
    (2, 3, -0.44141845330846e-5),
    (2, 17, -0.72694996297594e-15),
    (3, -4, -0.31679644845054e-4),
    (3, 0, -0.28270797985312e-5),
    (3, 6, -0.85205128120103e-9),
    (4, -5, -0.22425281908000e-5),
    (4, -2, -0.65171222895601e-6),
    (4, 10, -0.14341729937924e-12),
    (5, -8, -0.40516996860117e-6),
    (8, -11, -0.12734301741641e-8),
    (8, -6, -0.17424871230634e-9),
    (21, -29, -0.68762131295531e-18),
    (23, -31, 0.14478307828521e-19),
    (29, -38, 0.26335781662795e-22),
    (30, -39, -0.11947622640071e-22),
    (31, -40, 0.18228094581404e-23),
    (32, -41, -0.93537087292458e-25),
)

# Region 4 coefficients n_1..n_10, IF97 Table 34 / Eq. (30).
_IF97_R4_N = (
    0.11670521452767e4,
    -0.72421316703206e6,
    -0.17073846940092e2,
    0.12020824702470e5,
    -0.32325550322333e7,
    0.14915108613530e2,
    -0.48232657361591e4,
    0.40511340542057e6,
    -0.23855557567849,
    0.65017534844798e3,
)


# =============================================================================
# IAPWS-IF97 Region 4: saturation pressure
# =============================================================================

def p_sat_if97_Pa(T_K: float) -> float:
    """Saturation pressure of pure water, IF97 Region 4.

    Args:
        T_K: temperature, K.

    Returns:
        p_sat in Pa.
    """
    n1, n2, n3, n4, n5, n6, n7, n8, n9, n10 = _IF97_R4_N
    theta = T_K + n9 / (T_K - n10)
    A = theta**2 + n1 * theta + n2
    B = n3 * theta**2 + n4 * theta + n5
    C = n6 * theta**2 + n7 * theta + n8
    p_MPa = (2.0 * C / (-B + math.sqrt(B**2 - 4.0 * A * C))) ** 4
    return p_MPa * 1.0e6


# =============================================================================
# IAPWS-IF97 Region 1: liquid density
# =============================================================================

def _if97_gamma_pi_region1(pi: float, tau: float) -> float:
    """d(gamma)/d(pi) for IF97 Region 1, Eq. (7)."""
    s = 0.0
    for I, J, n in _IF97_R1_IJN:
        if I == 0:
            continue
        s += n * I * (7.1 - pi) ** (I - 1) * (tau - 1.222) ** J
    return -s


def in_if97_region1(T_K: float, P_Pa: float) -> bool:
    """True if (T, P) lies in IF97 Region 1 (273.15-623.15 K, p_sat(T) <= P <= 100 MPa).

    Args:
        T_K: temperature, K.
        P_Pa: pressure, Pa.

    Returns:
        True inside Region 1.
    """
    if not (IF97_T_MIN_K <= T_K <= IF97_T_MAX_R1_K):
        return False
    if P_Pa > IF97_P_MAX_R1_PA:
        return False
    try:
        p_sat_pa = p_sat_if97_Pa(T_K)
    except (ValueError, ZeroDivisionError):
        return False
    return P_Pa >= p_sat_pa


def rho_liquid_if97_kg_m3(T_K: float, P_Pa: float) -> float:
    """Pure liquid-water density from IF97 Region 1.

    Args:
        T_K: temperature, K.
        P_Pa: pressure, Pa.

    Returns:
        density in kg/m^3.

    Raises:
        ValueError: (T, P) outside Region 1 (this includes P below p_sat(T)).
    """
    if not in_if97_region1(T_K, P_Pa):
        raise ValueError(
            f"(T={T_K} K, P={P_Pa} Pa) is outside IF97 Region 1 "
            f"({IF97_T_MIN_K}-{IF97_T_MAX_R1_K} K, p_sat(T) <= P <= {IF97_P_MAX_R1_PA} Pa)"
        )
    pi = P_Pa / (IF97_PSTAR_R1_MPA * 1.0e6)
    tau = IF97_TSTAR_R1_K / T_K
    gamma_pi = _if97_gamma_pi_region1(pi, tau)
    R_J_PER_KGK = IF97_R_KJ_PER_KGK * 1000.0
    v = (R_J_PER_KGK * T_K / (IF97_PSTAR_R1_MPA * 1.0e6)) * gamma_pi
    return 1.0 / v


# =============================================================================
# IAPWS-95 through CoolProp (outside IF97 Region 1 only)
# =============================================================================

def _require_coolprop() -> None:
    if _PropsSI is None:
        raise RuntimeError("CoolProp is not installed; it is needed outside IF97 Region 1")


def p_sat_iapws95_Pa(T_K: float) -> float:
    """Saturation pressure of pure water from IAPWS-95 (CoolProp), Pa."""
    _require_coolprop()
    return _PropsSI("P", "T", T_K, "Q", 0, "Water")


def rho_iapws95_kg_m3(T_K: float, P_Pa: float) -> float:
    """Pure-water density at (T, P) from IAPWS-95 (CoolProp), kg/m^3."""
    _require_coolprop()
    return _PropsSI("Dmass", "T", T_K, "P", P_Pa, "Water")


def rho_sat_liquid_iapws95_kg_m3(T_K: float) -> float:
    """Saturated-liquid water density from IAPWS-95 (CoolProp), at quality 0, kg/m^3."""
    _require_coolprop()
    return _PropsSI("Dmass", "T", T_K, "Q", 0, "Water")


def rho_liquid_kg_m3(T_K: float, P_Pa: float) -> float:
    """Liquid-water density: IF97 Region 1 inside the region, else IAPWS-95.

    Args:
        T_K: temperature, K.
        P_Pa: pressure, Pa.

    Returns:
        density in kg/m^3.
    """
    if in_if97_region1(T_K, P_Pa):
        return rho_liquid_if97_kg_m3(T_K, P_Pa)
    return rho_iapws95_kg_m3(T_K, P_Pa)


# =============================================================================
# Water reference state for the Henry constant
# =============================================================================

def _check_liquid_water_exists(T_K: float) -> None:
    if T_K >= T_CRIT_H2O_K:
        raise ValueError(
            f"T = {T_K} K is at or above the water critical temperature ({T_CRIT_H2O_K} K): "
            f"no liquid-water reference state exists (allowed: {T_TRIPLE_H2O_K} K <= T < {T_CRIT_H2O_K} K)"
        )
    if T_K < T_TRIPLE_H2O_K:
        raise ValueError(
            f"T = {T_K} K is below the water triple point ({T_TRIPLE_H2O_K} K): "
            f"no liquid-water reference state exists (allowed: {T_TRIPLE_H2O_K} K <= T < {T_CRIT_H2O_K} K)"
        )


def henry_water_state(T_K: float, P_Pa: float) -> tuple[float, float]:
    """Saturation pressure and liquid density at P for the Henry-constant leg.

    Args:
        T_K: temperature, K.
        P_Pa: pressure, Pa.

    Returns:
        (p_sat in Pa, liquid density at P in kg/m^3).

    Raises:
        ValueError: no liquid-water reference state, or P below p_sat(T).
    """
    in_T = IF97_T_MIN_K <= T_K <= IF97_T_MAX_R1_K
    if in_T and P_Pa <= IF97_P_MAX_R1_PA:
        return p_sat_if97_Pa(T_K), rho_liquid_if97_kg_m3(T_K, P_Pa)
    if in_T:
        return p_sat_if97_Pa(T_K), rho_liquid_kg_m3(T_K, P_Pa)
    _check_liquid_water_exists(T_K)
    p_sat_Pa = p_sat_iapws95_Pa(T_K)
    if abs(P_Pa - p_sat_Pa) <= 1.0e-6 * p_sat_Pa:
        rho = rho_sat_liquid_iapws95_kg_m3(T_K)
    else:
        rho = rho_iapws95_kg_m3(T_K, P_Pa)
    return p_sat_Pa, rho


# =============================================================================
# Fugacity of pure liquid water
# =============================================================================

def pure_water_fugacity_bar(T_K: float, P_Pa: float, water: eos.Component) -> float:
    """Fugacity of pure liquid water, f0_w = phi_sat p_sat exp[V_avg (P - p_sat)/(R T)].

    The saturation anchor phi_sat is the Peng-Robinson fugacity coefficient of
    pure water on the vapour root at (T, p_sat). The Poynting term averages the
    liquid molar volume at p_sat and at P (two-point trapezoid).

    Args:
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        water: critical properties of water.

    Returns:
        f0_w in bar.

    Raises:
        ValueError: no liquid-water reference state, or P below p_sat(T).
    """
    in_T = IF97_T_MIN_K <= T_K <= IF97_T_MAX_R1_K
    if in_T and P_Pa <= IF97_P_MAX_R1_PA:
        p_sat_Pa = p_sat_if97_Pa(T_K)
        branch = "if97"
    elif in_T:
        p_sat_Pa = p_sat_if97_Pa(T_K)
        branch = "high_pressure"
    else:
        _check_liquid_water_exists(T_K)
        p_sat_Pa = p_sat_iapws95_Pa(T_K)
        branch = "above_623K"

    phi_sat = math.exp(eos.ln_phi_pure_vapour(T_K, p_sat_Pa, water))
    f_sat_Pa = phi_sat * p_sat_Pa

    if branch == "if97":
        rho_sat = rho_liquid_if97_kg_m3(T_K, p_sat_Pa)
        rho_P = rho_liquid_if97_kg_m3(T_K, P_Pa)
    elif branch == "high_pressure":
        rho_sat = rho_liquid_if97_kg_m3(T_K, p_sat_Pa)
        rho_P = rho_liquid_kg_m3(T_K, P_Pa)
    else:
        rho_sat = rho_sat_liquid_iapws95_kg_m3(T_K)
        if abs(P_Pa - p_sat_Pa) <= 1.0e-6 * p_sat_Pa:
            rho_P = rho_sat
        else:
            rho_P = rho_iapws95_kg_m3(T_K, P_Pa)

    V_sat = MW_H2O_KG_MOL / rho_sat
    V_P = MW_H2O_KG_MOL / rho_P
    V_avg = 0.5 * (V_sat + V_P)
    poynting = math.exp(V_avg * (P_Pa - p_sat_Pa) / (R_J_PER_MOL_K * T_K))
    f0_Pa = f_sat_Pa * poynting
    return f0_Pa * 1.0e-5


def saturated_liquid_volume_m3_mol(T_K: float) -> float:
    """Molar volume of saturated liquid water (IF97 to 623.15 K, IAPWS-95 above).

    Args:
        T_K: temperature, K.

    Returns:
        molar volume in m^3/mol.
    """
    if T_K <= IF97_T_MAX_R1_K:
        rho = rho_liquid_if97_kg_m3(T_K, p_sat_if97_Pa(T_K))
    else:
        rho = rho_sat_liquid_iapws95_kg_m3(T_K)
    return MW_H2O_KG_MOL / rho


# =============================================================================
# Shibue (2003) NaCl brine vapour pressure
# =============================================================================

# Wagner-type saturation exponent (pure water limit), Shibue Eq. (8).
_SHIBUE_A = (-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502)
_SHIBUE_EXP = (1.0, 1.5, 3.0, 3.5, 4.0, 7.5)

# NaCl critical pressure of the solution, Pc = 22.064 + q5 X + ... + q10 X^6
# (Eq. 4, Table 1); q1..q4 belong to the critical temperature (Eq. 3).
_SHIBUE_Q_NACL = (
    8.78054e1,    # q1
    2.42541e3,    # q2
    -6.07779e3,   # q3
    1.17033e6,    # q4
    9.00404e2,    # q5
    -2.92542e4,   # q6
    1.39806e6,    # q7
    -2.80756e7,   # q8
    2.41637e8,    # q9
    -7.18726e8,   # q10
)
# h(X) coefficients (a1, a2, a3, b1, b2, u, X_max), Table 4.
_SHIBUE_H_NACL = (1.28746e-1, -7.31097e-1, -3.15058e2, 3.92767e2, -2.46440e3, 0.024, 0.117)

SHIBUE_PC_H2O_MPA = 22.064
SHIBUE_TC_H2O_K = 647.096
#: Stated applicability of Shibue (2003) for NaCl: 273.15-643 K and X <= 0.117.
SHIBUE_T_MIN_K = 273.15
SHIBUE_T_MAX_K = 643.0
SHIBUE_X_MAX_NACL = 0.117

_NW_MOL_PER_KG = 1000.0 / 18.0153


def nacl_mole_fraction(m_NaCl: float) -> float:
    """Undissociated NaCl mole fraction X = m / (m + 1000/18.0153).

    Args:
        m_NaCl: NaCl molality, mol/kg water.

    Returns:
        X, dimensionless (0 for m <= 0).
    """
    if m_NaCl <= 0.0:
        return 0.0
    return m_NaCl / (m_NaCl + _NW_MOL_PER_KG)


def _shibue_pc_MPa(X: float) -> float:
    """Critical pressure of the NaCl solution, MPa (Shibue Eq. 4)."""
    if X <= 0.0:
        return SHIBUE_PC_H2O_MPA
    q = _SHIBUE_Q_NACL
    q5, q6, q7, q8, q9, q10 = q[4], q[5], q[6], q[7], q[8], q[9]
    return (SHIBUE_PC_H2O_MPA + q5 * X + q6 * X**2 + q7 * X**3
            + q8 * X**4 + q9 * X**5 + q10 * X**6)


def _shibue_h(X: float) -> float:
    """Compositional term h(X), Shibue Eq. (10) dilute, Eq. (13) concentrated."""
    a1, a2, a3, b1, b2, u, _xmax = _SHIBUE_H_NACL
    if X <= 0.0:
        return 0.0
    if X <= u:
        return a2 * X / (X + a1**2) + a3 * X * X
    slope_u = a1**2 * a2 / (u + a1**2) ** 2 + 2.0 * a3 * u
    h_u = a2 * u / (u + a1**2) + a3 * u * u
    return (slope_u * (X - u) + b1 * (X - u) ** 2
            + b2 * (X - u) * (X * X - u * u) + h_u)


def p_sat_brine_shibue_MPa(T_K: float, m_NaCl: float = 0.0) -> float:
    """Vapour pressure of an NaCl solution, Shibue (2003) Eq. (9).

    Args:
        T_K: temperature, K.
        m_NaCl: NaCl molality, mol/kg water.

    Returns:
        vapour pressure in MPa.
    """
    X = nacl_mole_fraction(m_NaCl)
    tau = 1.0 - T_K / SHIBUE_TC_H2O_K
    g = (SHIBUE_TC_H2O_K / T_K) * sum(a * tau**e for a, e in zip(_SHIBUE_A, _SHIBUE_EXP))
    return _shibue_pc_MPa(X) * math.exp(g + _shibue_h(X))


def p_sat_brine_shibue_bar(T_K: float, m_NaCl: float = 0.0) -> float:
    """Vapour pressure of an NaCl solution, Shibue (2003) Eq. (9), in bar.

    Args:
        T_K: temperature, K.
        m_NaCl: NaCl molality, mol/kg water.

    Returns:
        vapour pressure in bar.
    """
    return 10.0 * p_sat_brine_shibue_MPa(T_K, m_NaCl)


def shibue_brine_ratio(m_NaCl: float) -> float:
    """Ratio of the brine to the pure-water vapour pressure under Shibue (2003).

        P_sat(T, m) / P_sat(T, 0) = (Pc(X) / 22.064 MPa) exp[h(X)]

    The ratio does not depend on T, because g(T) carries no composition term.

    Args:
        m_NaCl: NaCl molality, mol/kg water.

    Returns:
        the ratio, dimensionless (1 at m = 0).
    """
    X = nacl_mole_fraction(m_NaCl)
    return (_shibue_pc_MPa(X) / SHIBUE_PC_H2O_MPA) * math.exp(_shibue_h(X))


def shibue_in_range(T_K: float, m_NaCl: float) -> bool:
    """True if (T, m) lies inside the stated applicability of Shibue (2003) for NaCl.

    Args:
        T_K: temperature, K.
        m_NaCl: NaCl molality, mol/kg water.

    Returns:
        True inside 273.15-643 K and X <= 0.117.
    """
    return (SHIBUE_T_MIN_K <= T_K <= SHIBUE_T_MAX_K
            and 0.0 <= nacl_mole_fraction(m_NaCl) <= SHIBUE_X_MAX_NACL)


# =============================================================================
# Saturated-liquid density, Wagner and Pruss saturation equations
# =============================================================================

# IAPWS SR1-86(1992), Revised Supplementary Release on Saturation Properties of
# Ordinary Water Substance, Eq. (2):
#     rho'/rho_c = 1 + b1 tau^(1/3) + b2 tau^(2/3) + b3 tau^(5/3)
#                    + b4 tau^(16/3) + b5 tau^(43/3) + b6 tau^(110/3),
#     tau = 1 - T/T_c,  T_c = 647.096 K,  rho_c = 322 kg/m^3.
# Used by the Duan and Mao (2006) comparison model.
WP1993_TC_K = 647.096
WP1993_RHOC_KG_M3 = 322.0
WP1993_SAT_LIQUID_B = (1.99274064, 1.09965342, -0.510839303, -1.75493479, -45.5170352, -6.74694450e5)
WP1993_SAT_LIQUID_EXP = (1.0 / 3.0, 2.0 / 3.0, 5.0 / 3.0, 16.0 / 3.0, 43.0 / 3.0, 110.0 / 3.0)


def rho_sat_liquid_wp1993_kg_m3(T_K: float) -> float:
    """Saturated-liquid water density, IAPWS SR1-86(1992) Eq. (2), kg/m^3.

    Args:
        T_K: temperature, K (0 < T < 647.096 K).

    Returns:
        density, kg/m^3.

    Raises:
        ValueError: T outside 0 < T < 647.096 K.
    """
    if not 0.0 < T_K < WP1993_TC_K:
        raise ValueError(f"saturated-liquid density needs 0 < T < {WP1993_TC_K} K; got {T_K}")
    tau = 1.0 - T_K / WP1993_TC_K
    return WP1993_RHOC_KG_M3 * (1.0 + sum(b * tau**e for b, e in zip(WP1993_SAT_LIQUID_B, WP1993_SAT_LIQUID_EXP)))
