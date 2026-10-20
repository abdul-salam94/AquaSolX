"""
Li, Zhang, Luo and Li (2015): the NaCl salt term of the C1-C4 model
===================================================================

Paper: J. Li, Z. Zhang, X. Luo and X. Li, "Modelling of phase equilibria in
CH4-C2H6-C3H8-nC4H10-NaCl-H2O systems", Applied Geochemistry 56 (2015)
23-36, DOI 10.1016/j.apgeochem.2015.02.013.

Model ``li_2015_ks`` (k_s; CH4, C2H6, C3H8, n-C4H10). The salt term of the
model is separable, Eq. (15) (p. 27); for NaCl with lambda_i,Cl = 0:

    ln gamma = 2 m lambda_i,Na(T, P) + m^2 zeta_i,Na,Cl

with lambda and zeta of Table 7 (p. 27). The model returns the effective
Sechenov coefficient k_s = ln gamma / m = 2 lambda + m zeta (natural log,
molality); at m = 0 it returns the limit 2 lambda (evaluated at m = 1e-9).
The pressure unit of Table 7 is not printed; bar is used (the paper's own
pressure axes and ranges are in bar).

Stated validity: 273.15-473.15 K, 1-1000 bar, 0-6 mol/kg NaCl.
"""

from __future__ import annotations

from .interface import Box, ComparisonModel, gas_key

# Table 7 (printed p. 27).
LI2015_COEFFICIENTS = {
    "ch4": {"a0": -5.7066455e-1, "a_T": 7.2997588e-4, "a_inv_T": 1.5176903e2, "a_P_bar": 3.1927112e-5,
            "a_P_bar_over_T": -1.642651e-5, "zeta": -2.9990084e-3},
    "c2h6": {"a0": -2.143686, "a_T": 2.598765e-3, "a_inv_T": 4.6942351e2, "a_P_bar": -4.6849541e-5,
             "a_P_bar2_T": -8.4616602e-10, "a_P_bar_T": 1.095219e-6, "zeta": -1.0165947e-2},
    "c3h8": {"a0": 0.513068, "a_T": -0.000958, "zeta": -0.007485},
    "nc4h10": {"a0": 0.52862384, "a_T": -1.0298104e-3, "zeta": 0.0206946},
}


def ln_gamma(gas: str, T_K: float, P_Pa: float, m_NaCl: float) -> float:
    """Eq. (15) for NaCl: ln gamma of the gas.

    Args:
        gas: CH4, C2H6, C3H8 or n-C4H10.
        T_K: temperature, K.
        P_Pa: pressure, Pa (bar inside).
        m_NaCl: NaCl molality, mol/kg water.

    Returns:
        ln gamma.

    Raises:
        ValueError: a gas outside the four.
    """
    key = gas_key(gas)
    T = float(T_K)
    P_bar = float(P_Pa) * 1.0e-5
    try:
        coeffs = LI2015_COEFFICIENTS[key]
    except KeyError:
        raise ValueError("Li 2015 covers CH4, C2H6, C3H8 and n-C4H10") from None
    if key == "ch4":
        lam = (coeffs["a0"] + coeffs["a_T"] * T + coeffs["a_inv_T"] / T
               + coeffs["a_P_bar"] * P_bar + coeffs["a_P_bar_over_T"] * P_bar / T)
    elif key == "c2h6":
        lam = (coeffs["a0"] + coeffs["a_T"] * T + coeffs["a_inv_T"] / T
               + coeffs["a_P_bar"] * P_bar + coeffs["a_P_bar2_T"] * P_bar**2 * T
               + coeffs["a_P_bar_T"] * P_bar * T)
    else:
        lam = coeffs["a0"] + coeffs["a_T"] * T
    zeta = coeffs["zeta"]
    return float(2.0 * float(m_NaCl) * lam + float(m_NaCl) ** 2 * zeta)


class Li2015Ks(ComparisonModel):
    """Li et al. (2015) effective salting-out coefficient (k_s)."""

    name = "li_2015_ks"
    citation = "Li, Zhang, Luo & Li (2015), Appl. Geochem. 56, 23-36 -- Eq. (15) with Table 7 (p. 27)"
    quantity = "k_s"
    gases = ("CH4", "C2H6", "C3H8", "n-C4H10")
    boxes = Box(T_min_K=273.15, T_max_K=473.15, P_min_Pa=1.0e5, P_max_Pa=1000.0e5, m_min=0.0, m_max=6.0)

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        m_eval = 1.0e-9 if m_NaCl <= 0.0 else m_NaCl
        lg = ln_gamma(gas, T_K, P_Pa, m_eval)
        ks_ln = lg / m_eval
        return float(ks_ln), "effective k_s = ln gamma / m at (T, P, m); ln basis, molality; P in bar", {
            "ln_gamma": float(lg) if m_NaCl > 0.0 else 0.0, "k_s_log10_basis": float(ks_ln) / 2.302585092994046}


MODELS = (Li2015Ks(),)
