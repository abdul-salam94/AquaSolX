"""
Torin-Ollarves and Trusler (2021): H2 solubility in water and NaCl brine
========================================================================

Paper: G.A. Torin-Ollarves and J.P.M. Trusler, Fluid Phase Equilibria 539
(2021) 113025, DOI 10.1016/j.fluid.2021.113025.

Two models:
    torin_ollarves_trusler_2021     x_gas: the Krichevsky-Kasarnovsky model
                                    with a Sechenov term (H2 molality b2,
                                    reported as the salt-free mole fraction);
    torin_ollarves_trusler_2021_ks  k_s of Eq. (22) (natural log, molality).

Equations (Section 5, printed p. 7):
    ln(f2 / b2) = ln(k_12,b) + k_s b_s + (v2 / R T)(p - p_1,sat)            (18)
    f2 = (1 - p_1,sat / p) phi2* p                                         (19)
    ln(k_H / MPa) = a0 + a1 theta + a2 theta^2 + a3 theta^3                 (20)
    v2 / (cm3/mol) = c0 + c1 theta + c2 theta^2                             (21)
    k_s / (kg/mol) = d0 + d1 theta + d2 theta^2 + d3 theta^3                (22)
    theta = T / 273.15 K - 1

b2 = H2 molality, b_s = NaCl molality, phi2* = fugacity coefficient of pure
hydrogen from the Leachman et al. (2009) equation of state, p_1,sat = water
vapour pressure (IAPWS-95); both from CoolProp. Salt-free mole fraction
x2 = b2 / (b2 + 55.508).

Stated validity: 273.15-423.15 K, to about 101 MPa, NaCl to 2.5 mol/kg.
"""

from __future__ import annotations

import math

import CoolProp.CoolProp as CP

from .interface import Box, ComparisonModel, x_from_molality


# =============================================================================
# Printed coefficients
# =============================================================================

# Table 5 (printed p. 8).
TABLE_5_PRINTED = {
    "a0": "4.6449", "a1": "3.3252", "a2": "-10.901", "a3": "8.0526",
    "c0": "19.615", "c1": "-7.6400", "c2": "33.425",
    "d0": "0.2898", "d1": "-1.4330", "d2": "3.9584", "d3": "-3.1666",
}
A = tuple(float(TABLE_5_PRINTED[k]) for k in ("a0", "a1", "a2", "a3"))
C = tuple(float(TABLE_5_PRINTED[k]) for k in ("c0", "c1", "c2"))
D = tuple(float(TABLE_5_PRINTED[k]) for k in ("d0", "d1", "d2", "d3"))
R_J_PER_MOL_K = 8.314462618

BOX = Box(T_min_K=273.15, T_max_K=423.15, P_min_Pa=0.0, P_max_Pa=101.0e6, m_min=0.0, m_max=2.5)


# =============================================================================
# Correlations
# =============================================================================

def theta(T_K: float) -> float:
    """theta = T / 273.15 K - 1."""
    return T_K / 273.15 - 1.0


def ln_kH_MPa(T_K: float) -> float:
    """Eq. (20): ln(k_H / MPa) on the molality scale."""
    t = theta(T_K)
    return A[0] + A[1] * t + A[2] * t**2 + A[3] * t**3


def v2_cm3_per_mol(T_K: float) -> float:
    """Eq. (21): partial molar volume of dissolved H2, cm3/mol."""
    t = theta(T_K)
    return C[0] + C[1] * t + C[2] * t**2


def ks_kg_per_mol(T_K: float) -> float:
    """Eq. (22): Sechenov coefficient, kg/mol, natural log."""
    t = theta(T_K)
    return D[0] + D[1] * t + D[2] * t**2 + D[3] * t**3


def phi_pure_hydrogen(T_K: float, P_Pa: float) -> float:
    """Fugacity coefficient of pure normal hydrogen (Leachman et al. 2009, CoolProp).

        ln phi = alpha_r + Z - 1 - ln Z
    """
    state = CP.AbstractState("HEOS", "Hydrogen")
    state.update(CP.PT_INPUTS, float(P_Pa), float(T_K))
    Z = state.p() / (state.rhomolar() * state.gas_constant() * state.T())
    return math.exp(state.alphar() + Z - 1.0 - math.log(Z))


def water_psat_Pa(T_K: float) -> float:
    """Water vapour pressure, IAPWS-95 (CoolProp), Pa."""
    return float(CP.PropsSI("P", "T", float(T_K), "Q", 0, "Water"))


def molality_h2(T_K: float, P_Pa: float, m_NaCl: float) -> tuple[float, dict]:
    """b2 from Eqs. (18)-(22) and diagnostics.

    Raises:
        ValueError: the pressure is not above the water vapour pressure.
    """
    p_MPa = P_Pa * 1.0e-6
    psat_MPa = water_psat_Pa(T_K) * 1.0e-6
    if p_MPa <= psat_MPa:
        raise ValueError(f"pressure {p_MPa:.4f} MPa is not above the water vapour pressure {psat_MPa:.4f} MPa")
    phi = phi_pure_hydrogen(T_K, P_Pa)
    f2_MPa = (1.0 - psat_MPa / p_MPa) * phi * p_MPa
    poynting = v2_cm3_per_mol(T_K) * (p_MPa - psat_MPa) / (R_J_PER_MOL_K * T_K)
    ln_ratio = ln_kH_MPa(T_K) + ks_kg_per_mol(T_K) * m_NaCl + poynting
    b2 = f2_MPa / math.exp(ln_ratio)
    return b2, {"f2_MPa": f2_MPa, "phi_H2": phi, "psat_MPa": psat_MPa, "ln_kH_MPa": ln_kH_MPa(T_K),
                "k_s": ks_kg_per_mol(T_K), "v2_cm3_mol": v2_cm3_per_mol(T_K)}


# =============================================================================
# Models
# =============================================================================

class TorinOllarvesTrusler2021(ComparisonModel):
    """Torin-Ollarves and Trusler (2021), H2 solubility (x_gas)."""

    name = "torin_ollarves_trusler_2021"
    citation = ("Torín-Ollarves & Trusler (2021), Fluid Phase Equilib. 539, 113025, "
                "DOI 10.1016/j.fluid.2021.113025 -- Eqs. (18)-(22), Table 5")
    quantity = "x_gas"
    gases = ("H2",)
    boxes = BOX

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        b2, diag = molality_h2(T_K, P_Pa, m_NaCl)
        return x_from_molality(b2), "KK model, Eqs. (18)-(22)", {"m_gas": b2, **diag}


class TorinOllarvesTrusler2021Ks(ComparisonModel):
    """Torin-Ollarves and Trusler (2021), Sechenov coefficient of Eq. (22)."""

    name = "torin_ollarves_trusler_2021_ks"
    citation = TorinOllarvesTrusler2021.citation + " -- Eq. (22)"
    quantity = "k_s"
    gases = ("H2",)
    boxes = BOX

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        ks = ks_kg_per_mol(T_K)
        return ks, "Eq. (22); ln basis, molality; P and m ignored", {"k_s_log10_basis": ks / 2.302585092994046}


MODELS = (TorinOllarvesTrusler2021(), TorinOllarvesTrusler2021Ks())
