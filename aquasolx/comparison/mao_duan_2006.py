"""
Mao and Duan (2006): N2 solubility in water and NaCl brine
==========================================================

Paper: S. Mao and Z. Duan, Fluid Phase Equilibria 248 (2006) 103-114,
DOI 10.1016/j.fluid.2006.07.020.

Two models:
    mao_duan_2006     x_gas: the N2 molality of Eq. (7), reported as the
                      salt-free mole fraction;
    mao_duan_2006_ks  k_s = 2 lambda_N2-Na + m xi_N2-Na-Cl (natural log, molality).

Equations (T in K, P total pressure in bar):
    y_H2O = x_H2O P_S / (phi_H2O P) exp[v_l (P - P_S) / (R T)],  y_N2 = 1 - y_H2O  (Eq. 4)
    phi_H2O = exp(a1 + a2 P + a3 P^2 + a4 P T + a5 P/T + a6 P^2/T)                   (Eq. 5, Table 1)
    m_N2 = y_N2 P phi_N2 exp(-mu/RT - 2 lambda m - xi m^2)                             (Eq. 7)
    Par(T, P) = c1 + c2 T + c3/T + c4 T^2 + c5/T^2 + c6 P + c7 P T + c8 P/T
                + c9 P^2/T                                                              (Eq. 8, Table 3)
    phi_N2: the Duan, Moller and Weare (1996) pure-N2 equation of state,
    Appendix A1-A5 (sigma = 3.63 Angstrom, epsilon/k = 101 K).

Substitutions (the paper cites Shibue 2003 and Wagner and Pruss): the
pure-water saturation pressure and saturated-liquid density are IAPWS-95
values from CoolProp; on brine the pure-water saturation pressure is
multiplied by the Shibue (2003) brine-to-water vapour-pressure ratio. The
paper's brine fit stops at 400 K; the model does not refuse 400-590 K with
salt and says so in its note.

Stated validity: 273-590 K, 1-600 bar, 0-6 mol/kg NaCl.
"""

from __future__ import annotations

import math

from scipy.optimize import brentq

from .. import water_properties as wp
from .interface import Box, ComparisonModel, x_from_molality


# =============================================================================
# Printed coefficients
# =============================================================================

# Table 1 (printed p. 104), Eq. (5).
TABLE_1_PRINTED = {
    "a1": "1.86357885E-03",
    "a2": "1.17332094E-02",
    "a3": "7.82682497E-07",
    "a4": "-1.15662779E-05",
    "a5": "-3.13619739E+00",
    "a6": "-1.29464029E-03",
}
WATER_PHI_COEFFS = tuple(float(TABLE_1_PRINTED[f"a{i}"]) for i in range(1, 7))

# Table 3 (printed p. 106), Eq. (8); blank cells are zero.
TABLE_3_PRINTED = {
    "mu": {
        "c1": "-0.23093813E+02", "c2": "0.56048525E-01", "c3": "0.98808898E+04",
        "c4": "-0.51091621E-04", "c5": "-0.13220298E+07", "c6": "-0.49542866E-03",
        "c7": "0.12698747E-05", "c8": "0.51411144E+00", "c9": "-0.64733978E-04",
    },
    "lambda_Na": {
        "c1": "-0.24434074E+01", "c2": "0.36351795E-02", "c3": "0.44747364E+03",
        "c4": "0.0", "c5": "0.0", "c6": "-0.13711527E-04", "c7": "0.0",
        "c8": "0.0", "c9": "0.71037217E-05",
    },
    "xi_Na_Cl": {
        "c1": "-0.58071053E-02", "c2": "0.0", "c3": "0.0", "c4": "0.0",
        "c5": "0.0", "c6": "0.0", "c7": "0.0", "c8": "0.0", "c9": "0.0",
    },
}
MU_COEFFS = tuple(float(TABLE_3_PRINTED["mu"][f"c{i}"]) for i in range(1, 10))
LAMBDA_COEFFS = tuple(float(TABLE_3_PRINTED["lambda_Na"][f"c{i}"]) for i in range(1, 10))
XI_COEFFS = tuple(float(TABLE_3_PRINTED["xi_Na_Cl"][f"c{i}"]) for i in range(1, 10))

# Appendix A (printed p. 113), A1-A5.
APPENDIX_PRINTED = {
    "a1": "3.75504388E-02", "a2": "-1.08730273E+04", "a3": "1.10964861E+06",
    "a4": "5.41589372E-04", "a5": "1.12094559E+02", "a6": "-5.92191393E+03",
    "a7": "4.37200027E-06", "a8": "4.95790731E-01", "a9": "-1.64902948E+02",
    "a10": "-7.07442825E-08", "a11": "9.65727297E-03", "a12": "4.87945175E-01",
    "a13": "1.62257402E+04", "a14": "8.99000000E-03",
}
EOS_A = tuple(float(APPENDIX_PRINTED[f"a{i}"]) for i in range(1, 15))

R_BAR_DM3 = 0.08314467
SIGMA_ANGSTROM = 3.63
EPSILON_K = 101.0
M_WATER_G_PER_MOL = 18.015268
M_WATER_PER_KG = 1000.0 / M_WATER_G_PER_MOL

BOX = Box(T_min_K=273.15, T_max_K=590.0, P_min_Pa=1.0e5, P_max_Pa=600.0e5, m_min=0.0, m_max=6.0)


# =============================================================================
# Par(T, P) and the water side
# =============================================================================

def _par(T_K: float, P_bar: float, coeffs: tuple) -> float:
    c1, c2, c3, c4, c5, c6, c7, c8, c9 = coeffs
    return (c1 + c2 * T_K + c3 / T_K + c4 * T_K**2 + c5 / T_K**2
            + c6 * P_bar + c7 * P_bar * T_K + c8 * P_bar / T_K
            + c9 * P_bar**2 / T_K)


def mu0_over_RT(T_K: float, P_bar: float) -> float:
    """mu/RT of dissolved N2, Eq. (8)."""
    return _par(T_K, P_bar, MU_COEFFS)


def lambda_Na(T_K: float, P_bar: float) -> float:
    """lambda_N2-Na, Eq. (8)."""
    return _par(T_K, P_bar, LAMBDA_COEFFS)


def xi_Na_Cl(T_K: float, P_bar: float) -> float:
    """xi_N2-Na-Cl, Eq. (8)."""
    return _par(T_K, P_bar, XI_COEFFS)


def water_phi(T_K: float, P_bar: float) -> float:
    """Fugacity coefficient of water in the gas phase, Eq. (5)."""
    a1, a2, a3, a4, a5, a6 = WATER_PHI_COEFFS
    return math.exp(a1 + a2 * P_bar + a3 * P_bar**2 + a4 * P_bar * T_K
                    + a5 * P_bar / T_K + a6 * P_bar**2 / T_K)


def water_content_y(T_K: float, P_bar: float, m_NaCl: float) -> float:
    """y_H2O from Eq. (4) with Eq. (5)'s phi_H2O."""
    psat_bar = wp.p_sat_iapws95_Pa(T_K) * 1.0e-5
    if m_NaCl > 0.0:
        psat_bar *= wp.shibue_brine_ratio(m_NaCl)
    if m_NaCl <= 0.0:
        x_water = 1.0
    else:
        x_nacl = m_NaCl / (m_NaCl + M_WATER_PER_KG)
        x_water = 1.0 - 2.0 * x_nacl
    rho_sat = wp.rho_sat_liquid_iapws95_kg_m3(T_K)
    v_l_cm3 = M_WATER_G_PER_MOL * 1000.0 / rho_sat
    exponent = v_l_cm3 * (P_bar - psat_bar) / (83.14472 * T_K)
    return x_water * psat_bar / (water_phi(T_K, P_bar) * P_bar) * math.exp(exponent)


# =============================================================================
# Pure-N2 fugacity coefficient
# =============================================================================

def _eos_terms(Tm: float, Vm: float) -> tuple[float, float, float, float, float]:
    a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13, a14 = EOS_A
    b1 = a1 + a2 / Tm**2 + a3 / Tm**3
    b2 = a4 + a5 / Tm**2 + a6 / Tm**3
    b4 = a7 + a8 / Tm**2 + a9 / Tm**3
    b5 = a10 + a11 / Tm**2 + a12 / Tm**3
    u = a14 / Vm**2
    special = a13 / (Tm**3 * Vm**2) * (1.0 + u) * math.exp(-u)
    return b1, b2, b4, b5, special


def _pressure_reduced(Tm: float, Vm: float) -> float:
    b1, b2, b4, b5, special = _eos_terms(Tm, Vm)
    z = 1.0 + b1 / Vm + b2 / Vm**2 + b4 / Vm**4 + b5 / Vm**5 + special
    return z * R_BAR_DM3 * Tm / Vm


def _eos_volume_phi(T_K: float, P_bar: float) -> tuple[float, float]:
    """Solve A1 for the gas volume and evaluate A5: (Vm in dm3, phi_N2).

    The gas root is bracketed from the ideal-gas volume outward, so a dense
    crossing at high pressure is never selected.

    Raises:
        ValueError: no bracketed root.
    """
    sigma3 = SIGMA_ANGSTROM**3
    Pm = 3.0626 * sigma3 * P_bar / EPSILON_K
    Tm = 154.0 * T_K / EPSILON_K
    ideal = R_BAR_DM3 * Tm / Pm

    def residual(Vm: float) -> float:
        return _pressure_reduced(Tm, Vm) - Pm

    fideal = residual(ideal)
    if fideal > 0.0:
        lo, hi = ideal, ideal * 10.0
    else:
        lo, hi = ideal * 0.1, ideal
    flo, fhi = residual(lo), residual(hi)
    if flo * fhi > 0.0:
        grid = [ideal * 10.0**e for e in range(-8, 9)]
        pairs = [(grid[i], grid[i + 1]) for i in range(len(grid) - 1)
                 if residual(grid[i]) * residual(grid[i + 1]) <= 0.0]
        if not pairs:
            raise ValueError("Duan-Moller-Weare EOS volume root not bracketed")
        lo, hi = max(pairs, key=lambda p: (p[0] * p[1])**0.5)
    Vm = brentq(residual, lo, hi, xtol=1.0e-13, rtol=1.0e-12, maxiter=200)
    b1, b2, b4, b5, special = _eos_terms(Tm, Vm)
    z = 1.0 + b1 / Vm + b2 / Vm**2 + b4 / Vm**4 + b5 / Vm**5 + special
    u = EOS_A[13] / Vm**2
    integral_special = EOS_A[12] / (Tm**3 * EOS_A[13]) * (1.0 - (1.0 + 0.5 * u) * math.exp(-u))
    ln_phi = (z - 1.0 - math.log(z) + b1 / Vm + b2 / (2.0 * Vm**2)
              + b4 / (4.0 * Vm**4) + b5 / (5.0 * Vm**5) + integral_special)
    return Vm, math.exp(ln_phi)


# =============================================================================
# N2 molality
# =============================================================================

def molality_n2(T_K: float, P_bar: float, m_NaCl: float) -> tuple[float, dict]:
    """Eq. (7): m_N2 (mol/kg water) and diagnostics.

    Raises:
        ValueError: y_N2 <= 0, or no volume root.
    """
    y_water = water_content_y(T_K, P_bar, m_NaCl)
    y_n2 = 1.0 - y_water
    if y_n2 <= 0.0:
        raise ValueError("non-positive nitrogen gas fraction from Eq. 5")
    Vm, phi = _eos_volume_phi(T_K, P_bar)
    mu = mu0_over_RT(T_K, P_bar)
    lam = lambda_Na(T_K, P_bar)
    xi = xi_Na_Cl(T_K, P_bar)
    m_n2 = y_n2 * P_bar * phi * math.exp(-mu - 2.0 * lam * m_NaCl - xi * m_NaCl**2)
    return m_n2, {"m_gas": m_n2, "y_H2O": y_water, "y_N2": y_n2, "phi_N2": phi,
                  "Vm_dm3": Vm, "mu0_over_RT": mu, "lambda_Na": lam, "xi_Na_Cl": xi,
                  "P_bar": P_bar}


# =============================================================================
# Models
# =============================================================================

class MaoDuan2006(ComparisonModel):
    """Mao and Duan (2006), N2 solubility (x_gas)."""

    name = "mao_duan_2006"
    citation = "Mao & Duan (2006), Fluid Phase Equilibria 248, 103-114, DOI 10.1016/j.fluid.2006.07.020"
    quantity = "x_gas"
    gases = ("N2",)
    boxes = BOX

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        P_bar = P_Pa * 1.0e-5
        m_n2, diag = molality_n2(T_K, P_bar, m_NaCl)
        note = "Eqs. 4--8 and Appendix A1--A5"
        if m_NaCl > 0.0 and T_K > 400.0:
            note += "; caveat: NaCl fit stated only through 400 K"
        return x_from_molality(m_n2), note, diag


class MaoDuan2006Ks(ComparisonModel):
    """Mao and Duan (2006), effective Sechenov coefficient k_s = 2 lambda + m xi."""

    name = "mao_duan_2006_ks"
    citation = MaoDuan2006.citation + " -- effective Sechenov coefficient from Eq. 6"
    quantity = "k_s"
    gases = ("N2",)
    boxes = BOX

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        P_bar = P_Pa * 1.0e-5
        lam = lambda_Na(T_K, P_bar)
        xi = xi_Na_Cl(T_K, P_bar)
        return 2.0 * lam + m_NaCl * xi, "Eq. 6 effective k_s; natural-log molality basis", {"lambda_Na": lam, "xi_Na_Cl": xi, "P_bar": P_bar}


MODELS = (MaoDuan2006(), MaoDuan2006Ks())
