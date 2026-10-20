"""
Duan and Mao (2006): CH4 solubility in water and NaCl brine
===========================================================

Paper: Z. Duan and S. Mao, Geochimica et Cosmochimica Acta 70 (2006)
3369-3386, DOI 10.1016/j.gca.2006.03.018.

Two models:
    duan_mao_2006_ch4     x_gas: the CH4 molality of Eq. (8), reported as the
                          salt-free mole fraction x = m / (m + 55.508);
    duan_mao_2006_ch4_ks  k_s = 2 lambda_CH4-Na + m xi_CH4-Na-Cl (natural log,
                          molality).

Equations (T in K, P total pressure in bar):
    y_CH4 = 1 - y_H2O                                                        (Eq. 4)
    y_H2O = x_H2O P_S / (phi_H2O P) exp[v_l (P - P_S) / (R T)]               (Eq. 5)
    phi_H2O = exp(a1 + a2 P + a3 P^2 + a4 P T + a5 P/T + a6 P^2/T)            (Eq. 6, Table 1)
    ln(y_CH4 P / m_CH4) = mu/RT - ln phi_CH4 + 2 lambda m + xi m^2           (Eq. 8)
    Par(T, P) = c1 + c2 T + c3/T + c4 T^2 + c5/T^2 + c6 P + c7 P T + c8 P/T
                + c9 P/T^2 + c10 P^2 T                                       (Eq. 9, Table 3)
    phi_CH4: the Duan, Moller and Weare (1992) pure-CH4 equation of state
    (Appendix A; constants from DMW 1992 Table 3, CH4 column), T_c = 190.6 K,
    P_c = 46.41 bar, R = 83.14472 bar cm3/(K mol).

Constants the paper does not print:
    * P_S: the paper cites Shibue (2003) for "the saturation pressure of
      water"; the NaCl solution's vapour pressure is used, which reproduces
      the printed brine tables.
    * v_l: the Wagner and Pruss saturated-liquid density as issued in
      IAPWS SR1-86(1992), Eq. (2); M_H2O = 18.015268 g/mol.
    * x_NaCl in x_H2O = 1 - 2 x_NaCl is taken as m / (m + 1000/M_H2O).
    * Table 3's c10 = -0.46797718e-10 belongs to the lambda column.

Volume root: CH4 is supercritical at every temperature served, so the
largest-volume root in [0.1, 10] x the ideal-gas volume is taken and must be
mechanically stable; otherwise the state is refused.

Stated validity: 273-523 K, 1-2000 bar, 0-6 mol/kg NaCl.
"""

from __future__ import annotations

import math
from types import MappingProxyType

from .. import water_properties as wp
from . import duan_moller_weare_eos as dmw
from .interface import Box, ComparisonModel, x_from_molality


# =============================================================================
# Printed coefficients
# =============================================================================

def _d(s: str) -> float:
    """A printed Fortran D-exponent literal ('0.83143711D+01') as a float; '' (blank cell) is 0."""
    if not s:
        return 0.0
    mant, exp = s.upper().split("D")
    return float(mant) * 10.0 ** int(exp)


# Table 1 (printed p. 3372), Eq. (6).
TABLE_1_PRINTED = MappingProxyType({
    "a1": "-1.42006707D-02", "a2": "1.08369910D-02", "a3": "-1.59213160D-06",
    "a4": "-1.10804676D-05", "a5": "-3.14287155D00", "a6": "1.06338095D-03",
})

# Table 3 (printed p. 3374), Eq. (9); blank cells are ''.
TABLE_3_PRINTED = MappingProxyType({
    "mu": MappingProxyType({
        "c1": "0.83143711D+01", "c2": "-0.72772168D-03", "c3": "0.21489858D+04", "c4": "-0.14019672D-04",
        "c5": "-0.66743449D+06", "c6": "0.76985890D-02", "c7": "-0.50253331D-05", "c8": "-0.30092013D+01",
        "c9": "0.48468502D+03", "c10": "",
    }),
    "lambda_Na": MappingProxyType({
        "c1": "-0.81222036D+00", "c2": "0.10635172D-02", "c3": "0.18894036D+03", "c4": "", "c5": "",
        "c6": "0.44105635D-04", "c7": "", "c8": "", "c9": "", "c10": "-0.46797718D-10",
    }),
    "xi_Na_Cl": MappingProxyType({
        "c1": "-0.29903571D-02", "c2": "", "c3": "", "c4": "", "c5": "", "c6": "", "c7": "", "c8": "", "c9": "", "c10": "",
    }),
})

# Duan, Moller and Weare (1992), Table 3, CH4 column (printed p. 2607); alpha, beta,
# gamma are a13, a14, a15 of the equation of state.
DMW1992_TABLE_3_CH4 = MappingProxyType({
    "a1": "8.72553928D-02", "a2": "-7.52599476D-01", "a3": "3.75419887D-01", "a4": "1.07291342D-02",
    "a5": "5.49626360D-03", "a6": "-1.84772802D-02", "a7": "3.18993183D-04", "a8": "2.11079375D-04",
    "a9": "2.01682801D-05", "a10": "-1.65606189D-05", "a11": "1.19614546D-04", "a12": "-1.08087289D-04",
    "alpha": "4.48262295D-02", "beta": "7.53970000D-01", "gamma": "7.71670000D-02",
})

WATER_PHI_COEFFS = tuple(_d(TABLE_1_PRINTED[f"a{i}"]) for i in range(1, 7))
MU_COEFFS = tuple(_d(TABLE_3_PRINTED["mu"][f"c{i}"]) for i in range(1, 11))
LAMBDA_COEFFS = tuple(_d(TABLE_3_PRINTED["lambda_Na"][f"c{i}"]) for i in range(1, 11))
XI_COEFFS = tuple(_d(TABLE_3_PRINTED["xi_Na_Cl"][f"c{i}"]) for i in range(1, 11))
EOS_A = tuple(_d(DMW1992_TABLE_3_CH4[k]) for k in (
    "a1", "a2", "a3", "a4", "a5", "a6", "a7", "a8", "a9", "a10", "a11", "a12", "alpha", "beta", "gamma"))

R_BAR_CM3 = 83.14472   # bar cm3 / (K mol)
CH4_TC_K = 190.6
CH4_PC_BAR = 46.41
M_WATER_G_PER_MOL = 18.015268
N_WATER_PER_KG = 1000.0 / M_WATER_G_PER_MOL

BOX = Box(T_min_K=273.15, T_max_K=523.15, P_min_Pa=1.0e5, P_max_Pa=2000.0e5, m_min=0.0, m_max=6.0)


# =============================================================================
# Par(T, P) and the water side
# =============================================================================

def par(coeffs: tuple, T_K: float, P_bar: float) -> float:
    """Eq. (9), T in K and P in bar (total pressure)."""
    c1, c2, c3, c4, c5, c6, c7, c8, c9, c10 = coeffs
    return (c1 + c2 * T_K + c3 / T_K + c4 * T_K**2 + c5 / T_K**2 + c6 * P_bar + c7 * P_bar * T_K
            + c8 * P_bar / T_K + c9 * P_bar / T_K**2 + c10 * P_bar**2 * T_K)


def mu0_over_RT(T_K: float, P_bar: float) -> float:
    """mu/RT of dissolved CH4, Eq. (9)."""
    return par(MU_COEFFS, T_K, P_bar)


def lambda_ch4_na(T_K: float, P_bar: float) -> float:
    """lambda_CH4-Na, Eq. (9)."""
    return par(LAMBDA_COEFFS, T_K, P_bar)


def xi_ch4_na_cl(T_K: float, P_bar: float) -> float:
    """xi_CH4-Na-Cl, Eq. (9)."""
    return par(XI_COEFFS, T_K, P_bar)


def water_phi(T_K: float, P_bar: float) -> float:
    """Fugacity coefficient of water in the gas phase, Eq. (6)."""
    a1, a2, a3, a4, a5, a6 = WATER_PHI_COEFFS
    return math.exp(a1 + a2 * P_bar + a3 * P_bar**2 + a4 * P_bar * T_K + a5 * P_bar / T_K + a6 * P_bar**2 / T_K)


def water_content_y(T_K: float, P_bar: float, m_NaCl: float) -> tuple[float, float]:
    """Eq. (5): (y_H2O, P_S in bar), P_S the NaCl solution's vapour pressure (Shibue 2003).

    Raises:
        ValueError: T at or above 647.096 K.
    """
    if T_K >= wp.SHIBUE_TC_H2O_K:
        raise ValueError("Eq. (5) needs the water vapour pressure; no saturation state at or above 647.096 K")
    psat_bar = wp.p_sat_brine_shibue_bar(T_K, max(m_NaCl, 0.0))
    x_water = 1.0 if m_NaCl <= 0.0 else 1.0 - 2.0 * m_NaCl / (m_NaCl + N_WATER_PER_KG)
    v_l_cm3 = M_WATER_G_PER_MOL * 1000.0 / wp.rho_sat_liquid_wp1993_kg_m3(T_K)
    y = x_water * psat_bar / (water_phi(T_K, P_bar) * P_bar) * math.exp(v_l_cm3 * (P_bar - psat_bar) / (R_BAR_CM3 * T_K))
    return y, psat_bar


# =============================================================================
# Pure-CH4 fugacity coefficient
# =============================================================================

def solve_vr(T_K: float, P_bar: float) -> float:
    """Reduced volume of pure CH4: the largest-volume root in [0.1, 10] x ideal.

    Raises:
        ValueError: no root, or the root is not mechanically stable.
    """
    Tr, Pr = T_K / CH4_TC_K, P_bar / CH4_PC_BAR
    ideal = Tr / Pr

    def f(Vr: float) -> float:
        return dmw.z(EOS_A, Vr, Tr) - Pr * Vr / Tr

    n = 800
    lo_v, hi_v = 0.1 * ideal, 10.0 * ideal
    grid = [lo_v * (hi_v / lo_v) ** (i / n) for i in range(n + 1)]
    vals = [f(v) for v in grid]
    brackets = [(grid[i], grid[i + 1]) for i in range(n) if (vals[i] < 0.0) != (vals[i + 1] < 0.0)]
    if not brackets:
        raise ValueError(f"Eq. (A1): no volume root in [0.1, 10] x ideal at T={T_K} K, P={P_bar} bar")
    lo_b, hi_b = brackets[-1]
    Vr = dmw.bisect(f, lo_b, hi_b, f(lo_b))
    h = 1.0e-6 * Vr
    if not (dmw.z(EOS_A, Vr + h, Tr) / (Vr + h) - dmw.z(EOS_A, Vr - h, Tr) / (Vr - h)) < 0.0:
        raise ValueError(f"Eq. (A1): the largest-volume root is not mechanically stable at T={T_K} K, P={P_bar} bar")
    return Vr


def ln_phi_ch4(T_K: float, P_bar: float) -> float:
    """ln phi of pure CH4 (Appendix A)."""
    return dmw.ln_phi(EOS_A, solve_vr(T_K, P_bar), T_K / CH4_TC_K)


# =============================================================================
# CH4 molality
# =============================================================================

def molality_ch4(T_K: float, P_bar: float, m_NaCl: float) -> tuple[float, dict]:
    """Eq. (8) solved for m_CH4 (mol/kg water).

    Returns:
        (m_CH4, diagnostics).

    Raises:
        ValueError: y_CH4 <= 0 (pressure not above the water vapour pressure)
            or no valid volume root.
    """
    y_water, psat_bar = water_content_y(T_K, P_bar, m_NaCl)
    y_ch4 = 1.0 - y_water
    if y_ch4 <= 0.0:
        raise ValueError(f"y_CH4 = {y_ch4:.4g} <= 0 from Eq. (5): the pressure is not above the water vapour pressure")
    lnphi = ln_phi_ch4(T_K, P_bar)
    mu = mu0_over_RT(T_K, P_bar)
    lam = lambda_ch4_na(T_K, P_bar)
    xi = xi_ch4_na_cl(T_K, P_bar)
    m = math.exp(math.log(y_ch4 * P_bar) + lnphi - mu - 2.0 * lam * m_NaCl - xi * m_NaCl**2)
    return m, {"m_gas": m, "y_H2O": y_water, "y_CH4": y_ch4, "P_sat_bar": psat_bar, "ln_phi_CH4": lnphi,
               "mu0_over_RT": mu, "lambda_Na": lam, "xi_Na_Cl": xi, "P_bar": P_bar}


# =============================================================================
# Models
# =============================================================================

class DuanMao2006CH4(ComparisonModel):
    """Duan and Mao (2006), CH4 solubility (x_gas)."""

    name = "duan_mao_2006_ch4"
    citation = "Duan & Mao (2006), Geochimica et Cosmochimica Acta 70, 3369-3386, DOI 10.1016/j.gca.2006.03.018"
    quantity = "x_gas"
    gases = ("CH4",)
    boxes = BOX

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        m, diag = molality_ch4(T_K, P_Pa * 1.0e-5, m_NaCl)
        return x_from_molality(m), "Duan & Mao (2006) Eqs. (4)-(9), (A1)-(A4)", diag


class DuanMao2006CH4Ks(ComparisonModel):
    """Duan and Mao (2006), effective Sechenov coefficient k_s = 2 lambda + m xi."""

    name = "duan_mao_2006_ch4_ks"
    citation = DuanMao2006CH4.citation + " -- effective k_s"
    quantity = "k_s"
    gases = ("CH4",)
    boxes = BOX

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        P_bar = P_Pa * 1.0e-5
        lam, xi = lambda_ch4_na(T_K, P_bar), xi_ch4_na_cl(T_K, P_bar)
        return 2.0 * lam + m_NaCl * xi, "Eq. (7) effective k_s; natural-log molality basis", {"lambda_Na": lam, "xi_Na_Cl": xi, "P_bar": P_bar}


MODELS = (DuanMao2006CH4(), DuanMao2006CH4Ks())
