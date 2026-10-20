"""
Wang, Smith, Stenby and Yan (2026): non-iterative gamma-phi gas-brine model
===========================================================================

Paper: Int. J. Greenhouse Gas Control 156 (2026) 104784,
DOI 10.1016/j.ijggc.2026.104784 (Eqs. 2-14, pp. 3-5).

Two models, eight gases (H2, CH4, CO2, N2, H2S, C2H6, C3H8, n-C4H10):
    wang_2026     x_gas: the salt-free aqueous gas mole fraction from the
                  binary K-factor closure;
    wang_2026_ks  k_s: the effective NaCl Sechenov coefficient (natural log,
                  molality; independent of P and m).

Method:
    1. Henry's constant, Eq. (7): ln(H/MPa) = A0 + A1/T + A2/T^2 + A3/T^3
       + A4/T^4 + A5 ln T + A6 T, with the Table 2 entries multiplied by the
       printed column factors 10^4, 10^6, 10^8 and 10^11 (the only reading that
       gives H(H2, 298.15 K) close to 7.1 GPa).
    2. Water vapour pressure: the Chou (1971) refit, Eq. (8).
    3. Partial molar volumes, Eqs. (9)-(10), with saturated-liquid water
       properties from IAPWS-95 (CoolProp) in place of the cited
       Rowe-Chou and Brelvi-O'Connell correlations.
    4. Salting-out, Eq. (12), on the log10 Weisenberger-Schumpe basis:
       ln gamma_g* = ln(10) sum_i (h_i + h_g) m_i (the printed "ln" reproduces
       the paper's own H2 comparison only on this reading); water activity
       term Eq. (14) with Table 7.
    5. Peng-Robinson fugacity coefficients (classical mixing, k_ij of
       Table 1, alpha m-polynomial as printed by Ziabakhsh-Ganji and Kooi
       2012); the paper prints no critical properties, so the critical
       properties of this repository (published/critical_properties.csv)
       are used.
    6. K_g = H* exp(V_i (P - P_s)/(R T) - ln phi_g) / P,
       K_w = P_s exp(ln gamma_w* + V_w (P - P_s)/(R T) - ln phi_w) / P,
       x_g = (1 - K_w) / (K_g - K_w),  y_w = K_w (1 - x_g).

Stated validity: 273.15-474.15 K, 0-70 MPa, 0-6 mol/kg NaCl (per-gas ranges
of Tables 2 and 5 are narrower and are not enforced).
"""

from __future__ import annotations

import math

import CoolProp.CoolProp as CP
import numpy as np

from .. import equation_of_state as eos
from .. import parameters
from .interface import Box, ComparisonModel, gas_key


# =============================================================================
# Printed coefficients
# =============================================================================

TABLE_1_PRINTED = {
    "h2": "0.45", "n2": "0.48", "co2": "0.18", "h2s": "0.13",
    "ch4": "0.49", "c2h6": "0.49", "c3h8": "0.55", "nc4h10": "0.51",
}
TABLE_2_PRINTED = {
    "h2": ("123.6366", "-0.5528", "0", "0", "0", "-16.8893", "0", "273-353"),
    "n2": ("179.2846", "-0.8632", "0", "0", "0", "-24.7981", "0", "273-348"),
    "co2": ("-6.8346", "1.2817", "-3.7668", "2.997", "0", "0", "0", "273-433"),
    "h2s": ("4.3781", "-0.2809", "0", "0", "0", "2.5629", "-0.0187", "273-603"),
    "ch4": ("-1.7733", "0.7837", "-1.509", "0.206", "0", "0", "0", "297-518"),
    "c2h6": ("281.4196", "-1.3284", "0", "0", "0", "-40.9202", "0.0143", "273-373"),
    "c3h8": ("545.7504", "-2.1334", "0", "0", "0", "-85.8495", "0.0775", "285-422"),
    "nc4h10": ("292.7116", "-1.3546", "0", "0", "0", "-42.8597", "0.0177", "273-353"),
}
TABLE_3_PRINTED = {
    "h2": ("0.87", "-2", "1.20", "259", "2.92", "273-373", "0.1-100"),
    "n2": ("1.14", "-2.3", "2.00", "377", "3.1", "273-398", "0.1-100"),
    "co2": ("1.2", "-1.8", "1.79", "650", "3", "298-705", "20-35"),
    "h2s": ("1.53", "-2.5", "1.27", "767", "2.87", "283-705", "0.1-35"),
    "ch4": ("1.23", "-2", "2.18", "426", "3.11", "298-705", "0.1-35"),
    "c2h6": ("1.81", "-3.4", "2.80", "498", "3.31", "290-303", "0.1"),
    "c3h8": ("2.46", "-4.4", "3.20", "498", "3.56", "290-303", "0.1-3.1"),
    "nc4h10": ("3.1", "-5.5", "4.00", "503", "3.75", "298-303", "0.1"),
}
TABLE_5_PRINTED = {
    "h2": ("18.504", "-149.929", "3.917", "-33.74", "273-423"),
    "n2": ("25.312", "-207.795", "5.596", "-49.881", "283-373"),
    "co2": ("1.435", "-9.842", "0.131", "0", "273-433"),
    "h2s": ("-0.448", "0.046", "0", "0", "283-393"),
    "ch4": ("5.961", "-43.846", "1.015", "-7.617", "273-573"),
    "c2h6": ("1.275", "-4.228", "0", "0", "273-348"),
    "c3h8": ("1.547", "-4.254", "0", "0", "273-345"),
    "nc4h10": ("2.082", "-5.65", "0", "0", "273-345"),
}
TABLE_7_PRINTED = {
    "na": ("865.3496", "7.2657", "496.032", "157.2981", "-175.871", "96.4094", "10.6117", "9.2724", "-11.3704"),
    "cl": ("-874.437", "-0.3929", "-497.519", "317.1065", "-180.997", "-20.5086", "-9.2991", "-10.27", "11.5865"),
}

GASES = ("CO2", "CH4", "H2", "N2", "H2S", "C2H6", "C3H8", "n-C4H10")
KIJ = {g: float(v) for g, v in TABLE_1_PRINTED.items()}

# Eq. (7): printed columns A1 x 10^4, A2 x 10^6, A3 x 10^8, A4 x 10^11, applied by multiplication.
_H_SCALE = (1.0, 1.0e4, 1.0e6, 1.0e8, 1.0e11, 1.0, 1.0)
HENRY = {g: tuple(float(v) * s for v, s in zip(row[:7], _H_SCALE)) for g, row in TABLE_2_PRINTED.items()}

# Eqs. (9)-(10): (N, a = printed x 1e-9, b = printed x 1e-3, epsilon/k, sigma).
VOLUME = {
    g: (float(row[0]), float(row[1]) * 1.0e-9, float(row[2]) * 1.0e-3, float(row[3]), float(row[4]))
    for g, row in TABLE_3_PRINTED.items()
}

ION_H = {"na": 0.1143, "cl": 0.0318}
_B_SCALE = (1.0e-1, 1.0e-4, 1.0e-5, 1.0e-9)
B_GAS = {g: tuple(float(v) * s for v, s in zip(row[:4], _B_SCALE)) for g, row in TABLE_5_PRINTED.items()}
WATER_SALT = {ion: tuple(float(v) for v in row) for ion, row in TABLE_7_PRINTED.items()}

R_CM3_MPA = 8.31446
OMEGA_WATER = 55.51e-6
C1 = 0.0033
C2 = 0.002
NA = 6.02214076e23
LAMBDA = 1.22
SIGMA_WW_A = 2.56
EPS_WW_K = 1255.0
M_WATER_KG_MOL = 0.018015268

BOX = Box(T_min_K=273.15, T_max_K=474.15, P_min_Pa=0.0, P_max_Pa=70.0e6, m_min=0.0, m_max=6.0)


# =============================================================================
# Henry's constant, water vapour pressure and water properties
# =============================================================================

def ln_henry_MPa(key: str, T_K: float) -> float:
    """Eq. (7), ln(H/MPa); key is the lower-case gas key ("co2", "nc4h10")."""
    a = HENRY[key]
    return a[0] + a[1] / T_K + a[2] / T_K**2 + a[3] / T_K**3 + a[4] / T_K**4 + a[5] * math.log(T_K) + a[6] * T_K


def henry_MPa(key: str, T_K: float) -> float:
    """Eq. (7), H in MPa."""
    return math.exp(ln_henry_MPa(key, T_K))


def water_psat_MPa(T_K: float) -> float:
    """Eq. (8), the Chou (1971) refit, MPa."""
    return math.exp(68.721249 - 7380.4001 / T_K - 9.0977349 * math.log(T_K) + 0.0070871862 * T_K)


def _water_props(T_K: float) -> tuple[float, float, float]:
    """Saturated-liquid water (IAPWS-95, CoolProp): (rho kg/m3, V_w cm3/mol, kappa 1/bar)."""
    rho = float(CP.PropsSI("Dmass", "T", T_K, "Q", 0, "Water"))
    kap_pa = float(CP.PropsSI("isothermal_compressibility", "T", T_K, "Q", 0, "Water"))
    return rho, M_WATER_KG_MOL / rho * 1.0e6, kap_pa * 1.0e5


def _b_virial(sigma_A: float, epsilon_over_k_K: float, T_K: float) -> float:
    pref = 2.0 * math.pi * NA * sigma_A**3 * 1.0e-24 / 3.0
    return pref * (1.0 - (LAMBDA**3 - 1.0) * (math.exp(epsilon_over_k_K / T_K) - 1.0))


def partial_molar_volume_cm3(key: str, T_K: float) -> tuple[float, float]:
    """Eqs. (9)-(10) at the saturation line: (V_i infinite dilution, V_w), cm3/mol."""
    N, a, b, eps, sigma = VOLUME[key]
    rho, Vw, kap = _water_props(T_K)
    B_iw = _b_virial(sigma, eps, T_K)
    B_ww = _b_virial(SIGMA_WW_A, EPS_WW_K, T_K)
    bracket = 2.0 * OMEGA_WATER * (B_iw - N * B_ww) * math.exp(-C1 * rho)
    bracket += (a / T_K**5 + b) * (math.exp(C2 * rho) - 1.0)
    V = N * Vw + 10.0 * kap * R_CM3_MPA * T_K * (1.0 - N) + 10.0 * kap * R_CM3_MPA * T_K * rho * bracket
    return V, Vw


# =============================================================================
# Salt terms
# =============================================================================

def ln_gamma_g_star(key: str, T_K: float, m_NaCl: float) -> float:
    """Eq. (12) on the log10 Weisenberger-Schumpe basis, returned as ln."""
    hg = sum(c * T_K**i for i, c in enumerate(B_GAS[key]))
    s = (ION_H["na"] + hg) * m_NaCl + (ION_H["cl"] + hg) * m_NaCl
    return math.log(10.0) * s


def ks_kg_per_mol(key: str, T_K: float) -> float:
    """Effective NaCl k_s, natural log, molality."""
    hg = sum(c * T_K**i for i, c in enumerate(B_GAS[key]))
    return math.log(10.0) * (ION_H["na"] + ION_H["cl"] + 2.0 * hg)


def ln_gamma_w_star(T_K: float, m_NaCl: float) -> float:
    """Eq. (14) with Table 7: ln(P_sat brine / P_sat water)."""
    if m_NaCl == 0.0:
        return 0.0
    root = m_NaCl**1.5
    m2 = m_NaCl**2
    out = 0.0
    for ion in ("na", "cl"):
        a, b, c, d, e, f, g, h, i = WATER_SALT[ion]
        out += a * m_NaCl + b * root + c * m2
        out += (d * m_NaCl + e * root + f * m2) / T_K
        out += (g * m_NaCl + h * root + i * m2) * math.log(T_K)
    return out


# =============================================================================
# Fugacity coefficients
# =============================================================================

def _ln_phi_pair(gas: str, T_K: float, P_Pa: float) -> tuple[float, float]:
    """(ln phi of the pure gas, ln phi of water at infinite dilution in the gas)."""
    comps = parameters.load_coefficients().components
    gas_comp, water_comp = comps[parameters.gas_name(gas)], comps[parameters.WATER]
    kij = np.zeros((2, 2), dtype=float)
    kij[0, 1] = kij[1, 0] = KIJ[gas_key(gas)]
    lng = eos.ln_phi_mixture(T_K, P_Pa, [1.0], [gas_comp], np.zeros((1, 1)),
                             m_coefficients=eos.ZG2012_PRINTED_M_COEFFICIENTS)[0]
    _lng_mix, lnw_mix = eos.ln_phi_mixture(T_K, P_Pa, [1.0, 0.0], [gas_comp, water_comp], kij,
                                           m_coefficients=eos.ZG2012_PRINTED_M_COEFFICIENTS)
    return float(lng), float(lnw_mix)


# =============================================================================
# Models
# =============================================================================

class Wang2026(ComparisonModel):
    """Wang et al. (2026), solubility of eight gases (x_gas)."""

    name = "wang_2026"
    citation = ("Wang, Smith, Stenby & Yan (2026), Int. J. Greenhouse Gas Control 156, 104784, "
                "DOI 10.1016/j.ijggc.2026.104784")
    quantity = "x_gas"
    gases = GASES
    boxes = BOX

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        if P_Pa <= 0.0:
            raise ValueError("total pressure must be positive for the K-factor denominator")
        key = gas_key(gas)
        p_sat = water_psat_MPa(T_K)
        V_i, Vw = partial_molar_volume_cm3(key, T_K)
        lng, lnw = _ln_phi_pair(gas, T_K, P_Pa)
        p_MPa = P_Pa * 1.0e-6
        delta = p_MPa - p_sat
        lng_salt = ln_gamma_g_star(key, T_K, m_NaCl)
        lnaw = ln_gamma_w_star(T_K, m_NaCl)
        K_g = henry_MPa(key, T_K) * math.exp(lng_salt + V_i * delta / (R_CM3_MPA * T_K) - lng) / p_MPa
        K_w = p_sat * math.exp(lnaw + Vw * delta / (R_CM3_MPA * T_K) - lnw) / p_MPa
        den = K_g - K_w
        if abs(den) < 1.0e-14:
            raise ValueError("degenerate K-factor pair")
        x_g = (1.0 - K_w) / den
        y_w = K_w * (1.0 - x_g)
        if not math.isfinite(x_g):
            return None, "non-finite K-factor closure", {}
        return x_g, "Wang et al. Eqs. (2)-(14), non-iterative binary K-factor closure", {
            "H_MPa": henry_MPa(key, T_K), "Hstar_MPa": henry_MPa(key, T_K) * math.exp(lng_salt),
            "K_gas": K_g, "K_water": K_w, "y_water": y_w, "V_i_cm3_mol": V_i, "Vw_cm3_mol": Vw,
            "ln_gamma_g_star": lng_salt, "ln_gamma_w_star": lnaw, "phi_gas": math.exp(lng),
            "phi_water_inf": math.exp(lnw), "P_sat_MPa": p_sat, "ks_kg_mol": ks_kg_per_mol(key, T_K),
        }


class Wang2026Ks(ComparisonModel):
    """Wang et al. (2026), effective NaCl Sechenov coefficient (k_s)."""

    name = "wang_2026_ks"
    citation = Wang2026.citation + " -- Eqs. (12)-(13), Table 5"
    quantity = "k_s"
    gases = GASES
    boxes = BOX

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        ks = ks_kg_per_mol(gas_key(gas), T_K)
        return ks, "Eq. (12) log10 Weisenberger-Schumpe sum converted to ln; P and m ignored", {"printed_log10_sum": ks / math.log(10.0)}


MODELS = (Wang2026(), Wang2026Ks())
