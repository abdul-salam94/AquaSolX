"""
AquaSolX: solubility of gases in water and NaCl brine
=====================================================

An extension of the Ziabakhsh-Ganji and Kooi (2012) model to eight gases
(H2, CH4, CO2, N2, H2S, C2H6, C3H8, n-C4H10): Henry constant for the aqueous
phase, Peng-Robinson for the gas-rich phase, and an NaCl salt term.

Public calls (SI units: T in K, P in Pa, molality in mol/kg water):

    solubility(gas, T_K, P_Pa, m_NaCl=0.0)        -> (x_gas, m_gas)
    water_content(gas, T_K, P_Pa, m_NaCl=0.0,
                  root="vapour")                   -> y_w
    solve(gas, T_K, P_Pa, m_NaCl=0.0, root="stable") -> EquilibriumResult
    solubility_other_salt(gas, T_K, P_Pa, molality) -> (m_gas, a_w)

Coefficients and limits are read from ``published/`` unless a folder is
passed as ``coefficients_dir``.

Modules:
    water_properties   pure-water and brine properties
    equation_of_state  Peng-Robinson fugacity coefficients
    freshwater_model   Henry constant and the pure-water equilibrium
    salt_model         NaCl salt term, brine water activity, public calls,
                       other chloride salts
    scoring            scores of the model and the comparison models on
                       the shipped data (data/)
    parameters         coefficient and limits tables
"""

from .freshwater_model import FAILURE_CLASSES, SolutionFailure
from .parameters import GASES, DEFAULT_COEFFICIENTS_DIR, load_coefficients
from .salt_model import ROOT_OPTIONS, EquilibriumResult, solubility, solubility_other_salt, solve, water_content

__all__ = [
    "GASES", "ROOT_OPTIONS", "FAILURE_CLASSES", "DEFAULT_COEFFICIENTS_DIR",
    "EquilibriumResult", "SolutionFailure",
    "load_coefficients", "solve", "solubility", "solubility_other_salt", "water_content",
]
