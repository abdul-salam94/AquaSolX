"""
Burgoyne and Nielsen (2027): the refreshed Soreide-Whitson framework
====================================================================

Paper: M. Burgoyne and M.H. Nielsen, Fluid Phase Equilibria 612 (2027)
114824, DOI 10.1016/j.fluid.2026.114824.

Model ``burgoyne_nielsen_2027`` (x_gas, eight gases) is a thin adapter over
the authors' own engine, shipped unchanged in aquasolx/third_party/sw_refresh
(see its NOTICE.md). It calls

    SWBinaryVLE(gas, m_NaCl, framework="proposed").calc_gas_solubility(T_K, P_Pa)

the paper's headline model: the refitted water alpha function, the refreshed
aqueous-phase binary interaction parameters and the Sechenov salting-out
routing with the authors' per-gas offsets, with the engine's automatic
salinity method. Nothing of the model is re-implemented and no constant is
changed.

Conventions (from the engine): x_gas is the dissolved-gas mole fraction of
the aqueous phase on the salt-free basis (salt inside the water
pseudo-component); P is the total pressure, Pa, with a pure-gas vapour inside
the aqueous-phase loop; T in K; salinity as NaCl molality. Where the engine
finds no two-phase solution it returns NaN, reported as no_convergence.

Stated validity: 273.15-473.15 K (the paper's fit set is to 200 C), NaCl to
6 mol/kg; pressure up to the upper end of the paper's Table 3 database range
for each gas.
"""

from __future__ import annotations

import math

from ..third_party import sw_refresh
from .interface import Box, ComparisonModel


# =============================================================================
# Configuration
# =============================================================================

#: The engine's gas names.
SW_GAS_NAME = {"H2": "H2", "CO2": "CO2", "H2S": "H2S", "N2": "N2", "CH4": "CH4",
              "C2H6": "C2H6", "C3H8": "C3H8", "n-C4H10": "nC4H10"}
FRAMEWORK = "proposed"
#: Upper end of the database pressure range per gas, bar (the paper's Table 3).
TABLE_3_P_MAX_BAR = {"CO2": 2000.0, "H2S": 309.0, "CH4": 1925.0, "H2": 1013.0, "N2": 1013.0,
                     "C2H6": 3500.0, "C3H8": 192.0, "n-C4H10": 689.0}


def engine():
    """The authors' engine module."""
    eng, _ = sw_refresh.load_engine()
    return eng


# =============================================================================
# Model
# =============================================================================

class BurgoyneNielsen2027(ComparisonModel):
    """Burgoyne and Nielsen (2027), the 'proposed' framework of the authors' code (x_gas)."""

    name = "burgoyne_nielsen_2027"
    citation = ("Burgoyne & Nielsen (2027), Fluid Phase Equilib. 612, 114824, DOI 10.1016/j.fluid.2026.114824 "
                "-- the 'proposed' framework of the authors' own code")
    quantity = "x_gas"
    gases = tuple(SW_GAS_NAME)
    boxes = {g: Box(T_min_K=273.15, T_max_K=473.15, P_min_Pa=0.0, P_max_Pa=p * 1.0e5, m_min=0.0, m_max=6.0)
             for g, p in TABLE_3_P_MAX_BAR.items()}

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        vle = engine().SWBinaryVLE(SW_GAS_NAME[gas], float(m_NaCl), framework=FRAMEWORK)
        x = vle.calc_gas_solubility(float(T_K), float(P_Pa))
        if x is None or not math.isfinite(float(x)):
            return None, "the engine found no two-phase solution (NaN)", {}
        return float(x), f"SWBinaryVLE.calc_gas_solubility, framework={FRAMEWORK}", {}


MODELS = (BurgoyneNielsen2027(),)
