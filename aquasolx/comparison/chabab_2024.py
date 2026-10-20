"""
Chabab et al. (2024): H2 k_ij in the Soreide-Whitson framework
==============================================================

Paper: S. Chabab, H. Kerkache, I. Bouchkira, M. Poulain, O. Baudouin,
E. Moine, M. Ducousso, H. Hoang, G. Galliero and P. Cezac, Int. J. Hydrogen
Energy 50 (2024) 648-658.

Model ``chabab_2024`` (x_gas, H2): the aqueous-phase binary interaction
parameter

    k_ij = d0 (1 + alpha0 m) + d1 T_r (1 + alpha1 m) + d2 exp(d3 T_r),
    T_r = T / T_c(H2),  T_c(H2) = 33.145 K,

with d0 = -2.11917, d1 = 0.14888, d2 = -13.01835, d3 = -0.43946,
alpha0 = -2.26322e-2, alpha1 = -4.4736e-3 and m the NaCl molality (Eq. (12)
and Table 5 of the paper, as printed), evaluated inside the Soreide-Whitson
(1992) framework (see sw_framework.py). The Burgoyne and Nielsen (2027) code
carries the same correlation (its function kij_aq_chabab_2023) with alpha0
and alpha1 rounded to -0.0226 and -0.0045; this model uses the printed
values, so the two agree in fresh water and differ slightly in brine.

Validity box: 273.15-473.15 K, P to 1013 bar (the H2 database range of
Burgoyne and Nielsen 2027, Table 3), NaCl to 6 mol/kg.
"""

from __future__ import annotations

import math

from .interface import Box
from .sw_framework import SWFrameworkBIP, engine

CHABAB_2024_CONSTANTS = {"d0": "-2.11917", "d1": "0.14888", "d2": "-13.01835", "d3": "-0.43946",
                         "alpha0": "-2.26322e-2", "alpha1": "-4.4736e-3"}  # Table 5, as printed


def tc_h2() -> float:
    """Critical temperature of H2 used for T_r, K (the engine's value)."""
    return float(engine().BIP_TC_H2)


def kij_chabab_2024(T_K: float, m_NaCl: float) -> float:
    """Aqueous-phase k_ij of H2-water at (T in K, NaCl molality)."""
    p = {k: float(v) for k, v in CHABAB_2024_CONSTANTS.items()}
    Tr = T_K / tc_h2()
    return p["d0"] * (1 + p["alpha0"] * m_NaCl) + p["d1"] * Tr * (1 + p["alpha1"] * m_NaCl) + p["d2"] * math.exp(p["d3"] * Tr)


class Chabab2024(SWFrameworkBIP):
    """Chabab et al. (2024) k_ij inside the Soreide-Whitson 1992 framework (x_gas)."""

    name = "chabab_2024"
    citation = ("Chabab et al. (2024), Int. J. Hydrogen Energy 50, 648-658 -- "
                "k_ij inside the Soreide-Whitson 1992 framework")
    gases = ("H2",)
    engine_gas = "H2"
    boxes = Box(T_min_K=273.15, T_max_K=473.15, P_min_Pa=0.0, P_max_Pa=1013.0e5, m_min=0.0, m_max=6.0)

    def kij(self, T_K, m_NaCl):
        return kij_chabab_2024(T_K, m_NaCl)


MODELS = (Chabab2024(),)
