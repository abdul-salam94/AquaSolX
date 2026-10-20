"""
Dubessy, Tarantola and Sterpenich (2005): salting-out of CO2 and H2S
====================================================================

Paper: J. Dubessy, A. Tarantola and J. Sterpenich, Oil & Gas Science and
Technology - Rev. IFP 60(2) (2005) 339-355, DOI 10.2516/ogst:2005021.

Model ``dubessy_2005_ks`` (k_s; CO2, H2S), Table 9 (printed p. 349):

    log10 K(m) = log10 K(0) + m beta1(T) + m^2 beta2(T) + m^3 beta3(T),
    beta_j(T) = sum_{i=0..4} B_ij T^i

The unit of T is not printed with Table 9; K is used, as in the Burgoyne and
Nielsen (2027) code, whose transcription of Table 9 has the same literals.

The effective Sechenov coefficient on the natural-log, molality basis is
k_s = ln(10) (beta1 + m beta2 + m^2 beta3); the log10 value is in
``extras["k_s_log10_basis"]``. The correlation follows the saturation-line
isopleth, so there is no free pressure argument. The -0.011 offset that
Burgoyne and Nielsen (2027) add for CO2 belongs to their model and is not
applied here.

Stated validity: CO2 to 270 C and 300 bar, H2S to 250 C and 150 bar, NaCl to
6 mol/kg.
"""

from __future__ import annotations

from .interface import LN10, Box, ComparisonModel, gas_key

# Table 9 (printed p. 349); column scalings 1, 1e-2, 1e-4, 1e-8, 1e-11 for CO2
# and 1, 1e-2, 1e-4, 1e-7, 1e-10 for H2S are written into the literals.
TABLE_9_PRINTED = {
    "co2": {"B1": ("3.114712456", "-2.7655585e-2", "0.9176713976e-4", "-12.78795941e-8", "6.2704268351e-11"),
            "B2": ("-2.05637458", "2.081980200e-2", "-0.765857702e-4", "12.011325315e-8", "-6.790343083e-11"),
            "B3": ("0.253424331", "-0.26047432e-2", "0.0972580216e-4", "-1.551654794e-8", "0.8948557284e-11")},
    "h2s": {"B1": ("-12.4617636", "12.69373100e-2", "-4.791540697e-4", "7.9817223650e-7", "-4.931093145e-10"),
            "B2": ("5.327383011", "-5.82779828e-2", "2.3650333285e-4", "-4.207913036e-7", "2.7628521914e-10"),
            "B3": ("-0.75715275", "0.831927411e-2", "-0.338668040e-4", "0.6037602785e-7", "-0.397049836e-10")},
}
BOXES = {
    "CO2": Box(T_min_K=273.15, T_max_K=543.15, P_min_Pa=0.0, P_max_Pa=300.0e5, m_min=0.0, m_max=6.0),
    "H2S": Box(T_min_K=273.15, T_max_K=523.15, P_min_Pa=0.0, P_max_Pa=150.0e5, m_min=0.0, m_max=6.0),
}


def beta(gas: str, j: int, T_K: float) -> float:
    """beta_j(T) from the printed literals (j = 1, 2, 3)."""
    coeffs = [float(s) for s in TABLE_9_PRINTED[gas_key(gas)][f"B{j}"]]
    return sum(c * T_K**i for i, c in enumerate(coeffs))


def ks_log10(gas: str, T_K: float, m_NaCl: float) -> float:
    """Effective k_s on the log10 basis at (T, m)."""
    return beta(gas, 1, T_K) + m_NaCl * beta(gas, 2, T_K) + m_NaCl**2 * beta(gas, 3, T_K)


class Dubessy2005Ks(ComparisonModel):
    """Dubessy et al. (2005) Table 9 salting-out coefficient (k_s)."""

    name = "dubessy_2005_ks"
    citation = "Dubessy, Tarantola & Sterpenich (2005), Oil Gas Sci. Technol. - Rev. IFP 60(2), 339-355 -- Table 9"
    quantity = "k_s"
    gases = ("CO2", "H2S")
    boxes = BOXES

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        k10 = ks_log10(gas, T_K, m_NaCl)
        return k10 * LN10, "Table 9; effective k_s at (T, m); ln basis converted exactly from log10", {"k_s_log10_basis": k10}


MODELS = (Dubessy2005Ks(),)
