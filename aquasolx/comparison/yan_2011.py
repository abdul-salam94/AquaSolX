"""
Yan, Huang and Stenby (2011): CO2 k_ij in the Soreide-Whitson framework
=======================================================================

Paper: W. Yan, S. Huang and E.H. Stenby, Int. J. Greenhouse Gas Control 5
(2011) 1460-1477.

Model ``yan_2011`` (x_gas, CO2): the aqueous-phase binary interaction
parameter of Eq. (21), printed p. 1468,

    k_AQ = 0.30823655 + 0.11820367 c_s - 9.5381166e-4 c_s^2 - 126.42095/T
           - 6.2924435e-4 c_s T + 9.2946667e-7 c_s T^2

(c_s the NaCl molality, T in K), evaluated inside the Soreide-Whitson (1992)
framework (see sw_framework.py). The non-aqueous k_NA = 0.18756 affects only
the water content and is not used.

Stated validity: up to 473 K (Table 7 caption); database 273-473 K,
0-200 MPa; NaCl to 6 mol/kg.
"""

from __future__ import annotations

from .interface import Box
from .sw_framework import SWFrameworkBIP

YAN_2011_PRINTED = ("0.30823655", "0.11820367", "-9.5381166e-4", "-126.42095", "-6.2924435e-4", "9.2946667e-7")


def kij_yan_2011(T_K: float, m_NaCl: float) -> float:
    """Eq. (21): aqueous-phase k_ij of CO2-water at (T in K, NaCl molality)."""
    a = [float(s) for s in YAN_2011_PRINTED]
    c = m_NaCl
    return a[0] + a[1] * c + a[2] * c**2 + a[3] / T_K + a[4] * c * T_K + a[5] * c * T_K**2


class Yan2011(SWFrameworkBIP):
    """Yan et al. (2011) Eq. (21) inside the Soreide-Whitson 1992 framework (x_gas)."""

    name = "yan_2011"
    citation = ("Yan, Huang & Stenby (2011), Int. J. Greenh. Gas Control 5, 1460-1477 -- "
                "Eq. (21) inside the Soreide-Whitson 1992 framework")
    gases = ("CO2",)
    engine_gas = "CO2"
    boxes = Box(T_min_K=273.15, T_max_K=473.15, P_min_Pa=0.0, P_max_Pa=200.0e6, m_min=0.0, m_max=6.0)

    def kij(self, T_K, m_NaCl):
        return kij_yan_2011(T_K, m_NaCl)


MODELS = (Yan2011(),)
