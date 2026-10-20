"""
Akinfiev, Majer and Shvarov (2016): the H2S-H2O-NaCl salt term
==============================================================

Paper: N.N. Akinfiev, V. Majer and Y.V. Shvarov, Chemical Geology 424 (2016)
1-11, DOI 10.1016/j.chemgeo.2016.01.006.

Model ``akinfiev_2016_ks`` (k_s, H2S). Eq. (16) (p. 5):

    ln gamma_s = 2 m_s lambda_ss + 3 m_s^2 tau_sss + 2 m_e B_se + 3 m_e^2 C_see + 6 m_s m_e C_sse

with m_s the H2S molality and m_e the NaCl molality; Eq. (20):
B_se = b_B 100/(T - 228) + c_B T/(T - 760); C_see = 0. Constants (pp. 5-6):
a_lambda -0.19515, b_lambda 0.102822, c_lambda -0.033726, tau_sss 0.004900,
b_B 0.03568, c_B -0.02354, C_sse 0.002558. Natural-log basis, molality, no
pressure dependence.

At fixed H2S molality the salt effect is 2 m_e B_se + 6 m_s m_e C_sse, so the
model returns k_s = 2 B_se + 6 m_s C_sse at the H2S molality passed as
``m_solute``, or the dilute limit 2 B_se when none is passed. Where two
states with different H2S molalities are paired, this is an effective k_s at
the molality passed, not an exact inversion of Eq. (16): the H2S self-terms do
not cancel. The +0.019 offset that Burgoyne and Nielsen (2027) add belongs to
their model and is not applied here.

Stated validity: 283-573 K, 0.1-40 MPa, NaCl 0-6 mol/kg.

Note: this port follows the paper's printed Eqs. (16), (18), (20) and
constants; the paper's own Tables 3-4 are not reproduced exactly by those
equations, so the printed equations are used as they stand.
"""

from __future__ import annotations

from typing import Optional

from .interface import Box, ComparisonModel

PRINTED = {"a_lambda": "-0.19515", "b_lambda": "0.102822", "c_lambda": "-0.033726", "tau_sss": "0.004900",
           "b_B": "0.03568", "c_B": "-0.02354", "C_see": "0", "C_sse": "0.002558"}
C = {k: float(v) for k, v in PRINTED.items()}


def B_se(T_K: float) -> float:
    """Eq. (20): the H2S-NaCl interaction term B_se."""
    return C["b_B"] * 100.0 / (T_K - 228.0) + C["c_B"] * T_K / (T_K - 760.0)


def lambda_ss(T_K: float) -> float:
    """Eq. (18): the H2S self-interaction term lambda_ss."""
    return C["a_lambda"] + C["b_lambda"] * 100.0 / (T_K - 228.0) + C["c_lambda"] * T_K / (T_K - 760.0)


class Akinfiev2016Ks(ComparisonModel):
    """Akinfiev et al. (2016) effective salting-out coefficient of H2S (k_s)."""

    name = "akinfiev_2016_ks"
    citation = "Akinfiev, Majer & Shvarov (2016), Chem. Geol. 424, 1-11 -- Eqs. (16), (18), (20)"
    quantity = "k_s"
    gases = ("H2S",)
    boxes = Box(T_min_K=283.15, T_max_K=573.15, P_min_Pa=1.0e5, P_max_Pa=40.0e6, m_min=0.0, m_max=6.0)
    uses_solute_molality = True

    def _predict_solute(self, gas, T_K, P_Pa, m_NaCl, m_solute: Optional[float]):
        b = B_se(T_K)
        dilute = 2.0 * b
        m_s = 0.0 if m_solute is None else float(m_solute)
        c_term = 6.0 * m_s * C["C_sse"]
        ks = dilute + c_term
        note = ("dilute-H2S limit 2 B_se (Eq. 16 salt part); ln basis, molality" if m_solute is None
                else f"effective k_s = 2 B_se + 6 m_s C_sse at m_s = {m_s:.6g} mol/kg (Eq. 16 salt part); ln basis, molality")
        return ks, note, {"B_se": b, "k_s_dilute_limit": dilute, "C_sse_term": c_term, "m_solute_used": m_s,
                          "k_s_log10_basis": ks / 2.302585092994046}


MODELS = (Akinfiev2016Ks(),)
