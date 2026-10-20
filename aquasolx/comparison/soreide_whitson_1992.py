"""
Soreide and Whitson (1992): the generic salting-out coefficient, Eq. (8)
=======================================================================

Paper: I. Soreide and C.H. Whitson, Fluid Phase Equilibria 77 (1992) 217-240,
DOI 10.1016/0378-3812(92)85105-H.

Model ``soreide_whitson_1992_ks`` (k_s; CH4, C2H6, C3H8, n-C4H10):

    k_s = 0.13163 + 4.45e-4 T_b - 7.692e-4 T + 2.6614e-6 T^2 - 2.612e-9 T^3   (Eq. 8)

with T in F and T_b the normal boiling point in K, on the log10 basis of
Eq. (2), S_n/S_w = 10^(-k_s c_sw) (c_sw molal). The value is returned on the
natural-log basis (times ln 10); the printed log10 value is in
``extras["k_s_log10_basis"]``. No pressure or salinity dependence.

Boiling points: CH4 111.6 K (fixed by the paper's Eq. 3: 0.13163 + 4.45e-4 T_b
= 0.1813), C2H6 184.6 K, C3H8 231.1 K, n-C4H10 272.7 K (standard values; the
paper does not print them).

Validity: no numeric box is printed. The temperature is bounded per gas by
the reduced-temperature extent T/T_c of the data in the paper's Fig. 1
(CH4 1.45-3.00, C2H6 0.90-1.20, C3H8 0.70-1.00, n-C4H10 0.62-0.95), with the
critical temperatures of published/critical_properties.csv; pressure and
salinity are not inputs and are not bounded.
"""

from __future__ import annotations

from .. import parameters
from .interface import Box, ComparisonModel, gas_key

# Eq. (8) constants and the boiling points used with them.
SW1992_KS_COEFFICIENTS = {
    "constant": 0.13163,
    "tb": 4.45e-4,
    "tf": -7.692e-4,
    "tf2": 2.6614e-6,
    "tf3": -2.612e-9,
    "tb_k": {"ch4": 111.6, "c2h6": 184.6, "c3h8": 231.1, "nc4h10": 272.7},
}

GASES = ("CH4", "C2H6", "C3H8", "n-C4H10")
#: Reduced-temperature extent of the data in Fig. 1 (p. 221), per gas.
FIG1_TR_WINDOW = {"CH4": (1.45, 3.00), "C2H6": (0.90, 1.20), "C3H8": (0.70, 1.00), "n-C4H10": (0.62, 0.95)}


def generic_ks_log10(gas: str, T_K: float) -> float:
    """Eq. (8): k_s on the log10 basis, kg/mol.

    Args:
        gas: CH4, C2H6, C3H8 or n-C4H10.
        T_K: temperature, K.

    Returns:
        k_s (log10 basis).

    Raises:
        ValueError: a gas outside the four.
    """
    coeffs = SW1992_KS_COEFFICIENTS
    try:
        tb = coeffs["tb_k"][gas_key(gas)]
    except KeyError as exc:
        raise ValueError(f"Eq. (8) is evaluated for {GASES} only; got {gas!r}") from exc
    t_f = (float(T_K) - 273.15) * 9.0 / 5.0 + 32.0
    return float(coeffs["constant"] + coeffs["tb"] * tb + coeffs["tf"] * t_f
                 + coeffs["tf2"] * t_f**2 + coeffs["tf3"] * t_f**3)


def _boxes() -> dict:
    comps = parameters.load_coefficients().components
    return {gas: Box(T_min_K=lo * comps[gas].Tc_K, T_max_K=hi * comps[gas].Tc_K, m_min=0.0, m_max=None)
            for gas, (lo, hi) in FIG1_TR_WINDOW.items()}


class SoreideWhitson1992Ks(ComparisonModel):
    """Soreide and Whitson (1992) Eq. (8) salting-out coefficient (k_s)."""

    name = "soreide_whitson_1992_ks"
    citation = "Søreide & Whitson (1992), Fluid Phase Equilib. 77, 217-240, DOI 10.1016/0378-3812(92)85105-H -- Eq. (8)"
    quantity = "k_s"
    gases = GASES
    boxes = _boxes()

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        ks_log10 = generic_ks_log10(gas, T_K)
        ks_ln = float(ks_log10) * 2.302585092994046
        return ks_ln, "ln basis (converted exactly from the paper's log10 Eq. 2); molal salinity; P and m ignored", {"k_s_log10_basis": float(ks_log10)}


MODELS = (SoreideWhitson1992Ks(),)
