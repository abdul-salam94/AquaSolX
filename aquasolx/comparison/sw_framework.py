"""
Binary interaction parameters inside the Soreide-Whitson (1992) framework
=========================================================================

Shared helper of two comparison models, Yan et al. (2011) for CO2 and Chabab
et al. (2024) for H2. Each publishes an aqueous-phase binary interaction
parameter k_ij(T, m) for the Soreide-Whitson (1992) framework; it is
evaluated inside that framework as implemented in the Burgoyne and Nielsen
(2027) engine (aquasolx/third_party/sw_refresh), framework "sw_original":
the 1992 water alpha function with embedded salinity, pure-gas vapour, and
the published k_ij passed to the engine's own x(k_ij) solver
(SWBinaryVLE._calc_x_with_kij). The non-aqueous k_ij of each paper affects
only the water content and is not used.
"""

from __future__ import annotations

import math
from typing import Optional

from ..third_party import sw_refresh
from .interface import ComparisonModel

FRAMEWORK = "sw_original"


def engine():
    """The Burgoyne and Nielsen engine module."""
    eng, _ = sw_refresh.load_engine()
    return eng


def x_in_sw_framework(engine_gas: str, T_K: float, P_Pa: float, m_NaCl: float, kij: float) -> Optional[float]:
    """Aqueous gas mole fraction in the 1992 framework with a given aqueous-phase k_ij.

    Args:
        engine_gas: the engine's gas name ("CO2", "H2").
        T_K: temperature, K.
        P_Pa: total pressure, Pa.
        m_NaCl: NaCl molality, mol/kg water.
        kij: aqueous-phase binary interaction parameter.

    Returns:
        x_gas, or None where the engine finds no two-phase solution.
    """
    vle = engine().SWBinaryVLE(engine_gas, float(m_NaCl), framework=FRAMEWORK)
    x = vle._calc_x_with_kij(float(T_K), float(P_Pa), float(kij))
    return None if x is None or not math.isfinite(float(x)) else float(x)


class SWFrameworkBIP(ComparisonModel):
    """Base of a k_ij correlation evaluated in the Soreide-Whitson (1992) framework."""

    quantity = "x_gas"
    engine_gas = ""

    def kij(self, T_K: float, m_NaCl: float) -> float:
        """The published aqueous-phase k_ij at (T, m)."""
        raise NotImplementedError

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        k = self.kij(T_K, m_NaCl)
        x = x_in_sw_framework(self.engine_gas, T_K, P_Pa, m_NaCl, k)
        if x is None:
            return None, "no two-phase solution in the S&W framework (NaN)", {"kij_aq": k}
        return x, f"S&W 1992 framework ({FRAMEWORK}) with the published k_ij; pure-gas vapour", {"kij_aq": k}
