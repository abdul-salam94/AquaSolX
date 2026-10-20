"""
Fernandez-Prini, Alvarez and Harvey (2003): Henry's constants in water
======================================================================

Paper: R. Fernandez-Prini, J.L. Alvarez and A.H. Harvey, J. Phys. Chem. Ref.
Data 32(2) (2003) 903-916, DOI 10.1063/1.1564818.

Model ``fernandez_prini_2003`` (k_H; H2, N2, CO2, H2S, CH4, C2H6): the
Henry's constant on the water saturation line, mole-fraction basis, Pa,
from their Eq. (15) (printed p. 909):

    ln(k_H / p1*) = A / T_R + B (1 - T_R)^0.355 / T_R + C T_R^(-0.41) exp(1 - T_R),
    T_R = T / 647.096 K

with A, B, C of Table 3 (printed p. 910) and p1* the vapour pressure of
water, here IAPWS-95 from CoolProp (the paper cites the Wagner and Pruss
correlation without printing it). The parameters are read from
fernandez_prini_2003_table3.csv in this folder. C3H8 is excluded by the paper
and n-C4H10 is not in it; neither is covered. Pure water only; the pressure
is not an input.

Validity: the per-gas temperature range of Table 3.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Optional

from .. import parameters
from .. import water_properties as wp
from .interface import Box, ComparisonModel

TABLE_3_PATH = Path(__file__).resolve().parent / "fernandez_prini_2003_table3.csv"
_COLUMNS = ("gas", "A", "B", "C", "T_min_K", "T_max_K", "T_c1_K", "exp_B", "exp_C")


def load_table_3(path: Path = TABLE_3_PATH) -> dict:
    """Read the Table 3 parameters, keyed by the paper name of the gas.

    Returns:
        {gas: dict of A, B, C, T_min_K, T_max_K, T_c1_K, exp_B, exp_C (floats)}.

    Raises:
        ValueError: a column is missing.
    """
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        missing = [c for c in _COLUMNS if c not in (reader.fieldnames or ())]
        if missing:
            raise ValueError(f"{path.name}: missing columns {missing}")
        return {parameters.gas_name(row["gas"]): {k: float(row[k]) for k in _COLUMNS[1:]} for row in reader}


TABLE_3 = load_table_3()


def k_H_Pa(gas: str, T_K: float) -> Optional[float]:
    """Henry's constant of Eq. (15), Pa; None for a gas the paper does not cover."""
    entry = TABLE_3.get(parameters.gas_name(gas))
    if entry is None:
        return None
    T_R = T_K / entry["T_c1_K"]
    ln_ratio = (entry["A"] / T_R
                + entry["B"] * (1.0 - T_R) ** entry["exp_B"] / T_R
                + entry["C"] * math.exp(1.0 - T_R) * T_R ** entry["exp_C"])
    return math.exp(ln_ratio) * wp.p_sat_iapws95_Pa(T_K)


class FernandezPrini2003(ComparisonModel):
    """Fernandez-Prini et al. (2003) Henry's constant (k_H)."""

    name = "fernandez_prini_2003"
    citation = ("Fernández-Prini, Alvarez & Harvey (2003), J. Phys. Chem. Ref. Data 32(2), 903-916, "
                "DOI 10.1063/1.1564818")
    quantity = "k_H"
    gases = tuple(TABLE_3)
    boxes = {g: Box(T_min_K=e["T_min_K"], T_max_K=e["T_max_K"], m_min=0.0, m_max=0.0) for g, e in TABLE_3.items()}

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        value = k_H_Pa(gas, T_K)
        if value is None:
            return None, "gas not in the compilation", {}
        return float(value), "saturation-line k_H; P_Pa ignored", {"ln_kH_over_GPa": math.log(value / 1.0e9)}


MODELS = (FernandezPrini2003(),)
