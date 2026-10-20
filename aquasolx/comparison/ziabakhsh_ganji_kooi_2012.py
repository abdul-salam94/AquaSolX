"""
Ziabakhsh-Ganji and Kooi (2012) as published
============================================

Paper: Z. Ziabakhsh-Ganji and H. Kooi, "An equation of state for
thermodynamic equilibrium of gas mixtures and brines to allow simulation of
the effects of impurities in subsurface CO2 storage", Int. J. Greenhouse Gas
Control 11S (2012) S21-S34, DOI 10.1016/j.ijggc.2012.07.025.

The parent model of this repository, evaluated with the paper's own printed
coefficients (Tables 2-5) for its four gases (CO2, CH4, N2, H2S). Model
``zg_kooi_2012`` returns the salt-free aqueous gas mole fraction x_gas.

Method (T in K, P in bar inside unless stated):
    1. Henry's constant, Eqs. (24)-(25) (Akinfiev and Diamond form):
           ln k_H = (1 - eta) ln f0_w + eta ln(R T rho0_w / M_w)
                    + 2 rho0_w (tau + Gamma P + beta sqrt(1000/T))
       with the paper's Appendix A water: density from Fine and Millero
       (1973), saturation pressure from the Shibue (2003) pure-water curve,
       and f0_w = P_s exp[(P - P_s) v_w / (R T)] (King et al. 1992).
    2. Salt term, Eqs. (26)-(28): ln gamma = 2 lambda m + zeta m^2 with
       Par(T, P) of Eq. (27), P evaluated in MPa (the reading that reproduces
       the paper's own Fig. 2a; the printed text says bar).
    3. Peng-Robinson fugacity coefficients, Eqs. (15)-(22), with the Eq. (20)
       alpha polynomial as printed (m = 0.37646 + 1.4522 w - 0.26992 w^2),
       k_ij of Table 5, gas phase at infinite dilution of water; the paper
       prints no critical properties, so this repository's are used.
    4. Water side, Eqs. (11)-(12): K_H2O = K0(T) exp[(P - 1) 18.1 / (R T)],
       log10 K0 = -2.209 + 3.097e-2 t - 1.098e-4 t^2 + 2.048e-7 t^3 (t in C).
    5. Closure, Eqs. (29a)-(29b):
           B = P phi_g / (k_H gamma),  A = K_H2O / (phi_w P),
           y_w = (1 - B) / (1/A - B),  x_g = B (1 - y_w).

Choices where the print is ambiguous: H2S lambda c10 = 47.75165 (printed
"0.47.751650E+02"); Par(T, P) with P in MPa.

Stated validity: 5-110 C (278.15-383.15 K), 1-600 bar, 0-6 mol/kg NaCl;
states outside are refused unless ignore_stated_range=True.

Note: this port follows the paper's printed equations and constants; the
paper's own Table 6 is not reproduced exactly by them, and no constant is
tuned to close the gap.
"""

from __future__ import annotations

import math

import numpy as np

from .. import equation_of_state as eos
from .. import freshwater_model as fw
from .. import parameters
from .. import salt_model
from .interface import Box, ComparisonModel, gas_key


# =============================================================================
# Printed coefficients
# =============================================================================

GASES = ("CO2", "CH4", "N2", "H2S")
SALT_PRESSURE_UNIT = "MPa"
H2S_C10 = 47.75165
RANGE_T_K = (278.15, 383.15)
RANGE_P_MPA = (0.1, 60.0)
RANGE_M = (0.0, 6.0)

_Z = 0.0
#: Table 2 (eta, tau, beta, Gamma), Table 5 (k_ij), Table 3 (lambda c1..c10),
#: Table 4 (zeta c1..c10); p. S25, as printed.
PRINTED = {
    "co2": dict(henry=(-0.114535, -5.279063, 6.187967, 0.0), kij=0.19014,
                lam=(-0.0652869, 1.6790636E-04, 40.838951, _Z, _Z, -3.9266518E-02, _Z,
                     2.1157167E-02, 6.5486487E-06, _Z),
                zeta=(-1.144624E-02, 2.8274958E-05, _Z, _Z, _Z, 1.3980876E-02, _Z,
                      -1.4349005E-02, _Z, _Z)),
    "h2s": dict(henry=(0.77357854, 0.27049433, 0.27543436, 0.0), kij=0.105,
                lam=(1.03658689, -1.1784797E-03, -1.7754826E+02, -4.5313285E-04, _Z, _Z, _Z,
                     _Z, _Z, H2S_C10),
                zeta=(-0.010274152, _Z, _Z, _Z, _Z, _Z, _Z, _Z, _Z, _Z)),
    "n2": dict(henry=(-0.008194, -5.175337, 6.906469, 0.0), kij=0.32547,
               lam=(-2.0939363, 3.1445269E-03, 3.9139160E+02, -2.9973977E-07, _Z,
                    -1.5918098E-05, _Z, _Z, _Z, _Z),
               zeta=(-6.3981858E-03, _Z, _Z, _Z, _Z, _Z, _Z, _Z, _Z, _Z)),
    "ch4": dict(henry=(-0.092248, -5.779280, 7.262730, 0.0), kij=0.47893,
                lam=(-5.7066455E-01, 7.2997588E-04, 1.5176903E+02, 3.1927112E-05, _Z,
                     -1.6426510E-05, _Z, _Z, _Z, _Z),
                zeta=(-2.9990084E-03, _Z, _Z, _Z, _Z, _Z, _Z, _Z, _Z, _Z)),
}

BAR_PER_PA = 1.0e-5
PA_PER_BAR = 1.0e5


# =============================================================================
# Appendix A water properties
# =============================================================================

# Shibue (2003) pure-water saturation curve (Eq. A7) with the IAPWS critical point.
_SHIBUE_A = (-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502)
_SHIBUE_EXP = (1.0, 1.5, 3.0, 3.5, 4.0, 7.5)
TC_H2O_K = 647.096
PC_H2O_BAR = 220.64


def p_sat_bar(T_K: float) -> float:
    """Pure-water saturation pressure, Shibue (2003) Eq. (A7), bar."""
    tau = 1.0 - T_K / TC_H2O_K
    term = sum(a * tau ** e for a, e in zip(_SHIBUE_A, _SHIBUE_EXP))
    ln_ratio = (TC_H2O_K / T_K) * term
    return PC_H2O_BAR * math.exp(ln_ratio)


def _V0_cm3_per_g(theta_C: float) -> float:
    """Fine and Millero (1973) reference specific volume, Eq. (A2)."""
    num = 1.0 + 18.159725e-3 * theta_C
    den = (
        0.9998396
        + 18.224944e-3 * theta_C
        - 7.922210e-6 * theta_C**2
        - 55.44846e-9 * theta_C**3
        + 149.7562e-12 * theta_C**4
        - 393.2952e-15 * theta_C**5
    )
    return num / den


def rho_water_g_cm3(T_K: float, P_bar: float) -> float:
    """Fine and Millero (1973) pure-water density, Eqs. (A1)-(A5), g/cm3.

    Eq. (A1) is read as V = V0 - V0 P / (B + A1 P + A2 P^2); read literally as
    one fraction it would give V = 0 at 1 bar.
    """
    theta_C = T_K - 273.15
    V0 = _V0_cm3_per_g(theta_C)
    B = (
        19654.320
        + 147.037 * theta_C
        - 2.21554 * theta_C**2
        + 1.0478e-2 * theta_C**3
        - 2.2789e-5 * theta_C**4
    )
    A1 = (
        3.2891
        - 2.3910e-3 * theta_C
        + 2.8446e-4 * theta_C**2
        - 2.8200e-6 * theta_C**3
        + 8.477e-9 * theta_C**4
    )
    A2 = (
        6.245e-5
        - 3.913e-6 * theta_C
        - 3.499e-8 * theta_C**2
        + 7.942e-10 * theta_C**3
        - 3.299e-12 * theta_C**4
    )
    denom = B + A1 * P_bar + A2 * P_bar**2
    V = V0 - (V0 * P_bar) / denom
    return 1.0 / V


def _water_state(T_K: float, P_Pa: float) -> tuple[float, float]:
    """(saturation pressure in Pa, density in kg/m3) of Appendix A at (T, P)."""
    return p_sat_bar(T_K) * PA_PER_BAR, rho_water_g_cm3(T_K, P_Pa * BAR_PER_PA) * 1000.0


def henry_constant_Pa(T_K: float, P_Pa: float, eta: float, tau: float, beta: float, Gamma: float) -> float:
    """Henry's constant of Eqs. (24)-(25) with the Appendix A water, Pa."""
    P_bar = P_Pa * BAR_PER_PA
    Ps_Pa, rho_kg_m3 = _water_state(T_K, P_Pa)
    Ps_bar = Ps_Pa * BAR_PER_PA
    rho_g_cm3 = rho_kg_m3 / 1000.0
    v_cm3_per_mol = fw.MW_H2O_G_MOL * (1.0 / rho_g_cm3)
    f0 = Ps_bar * math.exp((P_bar - Ps_bar) * v_cm3_per_mol / (fw.R_BAR_CM3 * T_K))
    rho0_g_cm3 = _water_state(T_K, P_Pa)[1] / 1000.0
    sqrt_1000_over_T = math.sqrt(1000.0 / T_K)
    ln_kH = fw.ln_henry_constant_bar(
        eta, tau, beta, Gamma,
        math.log(f0),
        math.log(fw.R_BAR_CM3 * T_K / fw.MW_H2O_G_MOL * rho0_g_cm3),
        rho0_g_cm3, P_bar, sqrt_1000_over_T,
    )
    return math.exp(ln_kH) * PA_PER_BAR


# =============================================================================
# Water equilibrium constant, Eqs. (11)-(12)
# =============================================================================

V_H2O_CM3_MOL = 18.1


def K0_H2O_bar(T_K: float) -> float:
    """Eq. (12): water equilibrium constant at 1 bar (t in C)."""
    theta_C = T_K - 273.15
    log10_K0 = -2.209 + 3.097e-2 * theta_C - 1.098e-4 * theta_C**2 + 2.048e-7 * theta_C**3
    return 10.0**log10_K0


def K_H2O_bar(T_K: float, P_bar: float) -> float:
    """Eq. (11): pressure-corrected water equilibrium constant, bar."""
    K0 = K0_H2O_bar(T_K)
    return K0 * math.exp((P_bar - 1.0) * V_H2O_CM3_MOL / (fw.R_BAR_CM3 * T_K))


# =============================================================================
# Solve
# =============================================================================

def mole_fraction(gas: str, T_K: float, P_Pa: float, m_NaCl: float) -> float:
    """x_gas of Eqs. (29a)-(29b) with the printed coefficients (no range check).

    Args:
        gas: "CO2", "CH4", "N2" or "H2S".
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        m_NaCl: NaCl molality, mol/kg water.

    Returns:
        x_gas (may be non-physical; the model checks 0 < x < 1).
    """
    c = PRINTED[gas_key(gas)]
    eta, tau, beta, Gamma = c["henry"]
    kij = c["kij"]
    comps = parameters.load_coefficients().components
    gas_comp, water_comp = comps[parameters.gas_name(gas)], comps[parameters.WATER]
    kmat = np.array([[0.0, kij], [kij, 0.0]])
    ln_phis = eos.ln_phi_mixture(T_K, P_Pa, [1.0, 0.0], [gas_comp, water_comp], kmat,
                                 m_coefficients=eos.ZG2012_PRINTED_M_COEFFICIENTS)
    phi_gas, phi_h2o = float(np.exp(ln_phis[0])), float(np.exp(ln_phis[1]))
    kH_bar = henry_constant_Pa(T_K, P_Pa, eta, tau, beta, Gamma) * 1.0e-5
    salt = parameters.SaltCoefficients(shape=0, lambda_c=tuple(c["lam"]), zeta_c=tuple(c["zeta"]))
    gamma = float(np.exp(salt_model.ln_gamma_nacl(T_K, P_Pa, m_NaCl, salt, SALT_PRESSURE_UNIT)))
    P_bar = P_Pa * 1.0e-5
    B = P_bar * phi_gas / (kH_bar * gamma)
    A = K_H2O_bar(T_K, P_bar) / (phi_h2o * P_bar)
    y_w = (1.0 - B) / (1.0 / A - B)
    return B * (1.0 - y_w)


# =============================================================================
# Model
# =============================================================================

class ZGKooi2012(ComparisonModel):
    """Ziabakhsh-Ganji and Kooi (2012) as published (x_gas)."""

    name = "zg_kooi_2012"
    citation = ("Ziabakhsh-Ganji & Kooi (2012), Int. J. Greenhouse Gas Control 11S, S21-S34, "
                "DOI 10.1016/j.ijggc.2012.07.025 -- as published")
    quantity = "x_gas"
    gases = GASES
    boxes = Box(T_min_K=RANGE_T_K[0], T_max_K=RANGE_T_K[1], P_min_Pa=RANGE_P_MPA[0] * 1.0e6,
                P_max_Pa=RANGE_P_MPA[1] * 1.0e6, m_min=RANGE_M[0], m_max=RANGE_M[1])

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        x = mole_fraction(gas, T_K, P_Pa, m_NaCl)
        if not (math.isfinite(x) and 0.0 < x < 1.0):
            return None, f"non-physical x = {x!r}", {}
        return x, "ZG 2012 Eqs. 24-29 as published (Eq. 27 P in MPa)", {}


MODELS = (ZGKooi2012(),)
