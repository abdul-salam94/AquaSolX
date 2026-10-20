"""
Published comparison models
===========================

The published models the paper compares with, each in its own file, each
behind one call (interface.py):

    model.predict(gas, T_K, P_Pa, m_NaCl=0.0, *, m_solute=None,
                  ignore_stated_range=False) -> Prediction

Each model returns the one quantity its paper predicts: x_gas (salt-free
aqueous mole fraction), k_s (Sechenov coefficient, natural log, molality) or
k_H (Henry's constant on the water saturation line, Pa). Outside the paper's
stated validity box the model refuses (status "outside_stated_range") unless
``ignore_stated_range=True``.

Full solubility models (x_gas):
    duan_sun_2003                   Duan & Sun (2003), CO2
    duan_mao_2006_ch4               Duan & Mao (2006), CH4
    duan_sun_liu_zhu_2007_h2s       Duan, Sun, Liu & Zhu (2007), H2S
    mao_duan_2006                   Mao & Duan (2006), N2
    torin_ollarves_trusler_2021     Torin-Ollarves & Trusler (2021), H2
    wang_2026                       Wang et al. (2026), eight gases
    zg_kooi_2012                    Ziabakhsh-Ganji & Kooi (2012) as published, CO2 CH4 N2 H2S
    burgoyne_nielsen_2027           Burgoyne & Nielsen (2027), eight gases (third-party engine)
    yan_2011                        Yan et al. (2011) k_ij, CO2, Soreide-Whitson framework
    chabab_2024                     Chabab et al. (2024) k_ij, H2, Soreide-Whitson framework
Salting-out coefficients (k_s):
    duan_sun_2003_ks, duan_mao_2006_ch4_ks, duan_sun_liu_zhu_2007_h2s_ks,
    mao_duan_2006_ks, torin_ollarves_trusler_2021_ks, wang_2026_ks,
    soreide_whitson_1992_ks, dubessy_2005_ks, akinfiev_2016_ks, li_2015_ks
Henry's constant (k_H):
    fernandez_prini_2003            Fernandez-Prini et al. (2003)

Usage:
    >>> from aquasolx import comparison
    >>> p = comparison.predict("duan_sun_2003", "CO2", 323.15, 10e6, 1.0)
    >>> p.status, p.value
"""

from __future__ import annotations

from typing import Optional

from . import (akinfiev_2016, burgoyne_nielsen_2027, chabab_2024, duan_mao_2006, duan_sun_2003,
               duan_sun_liu_zhu_2007, dubessy_2005, fernandez_prini_2003, li_2015, mao_duan_2006,
               soreide_whitson_1992, torin_ollarves_trusler_2021, wang_2026, yan_2011,
               ziabakhsh_ganji_kooi_2012)
from .interface import (QUANTITIES, STATUSES, Box, ComparisonModel, Prediction, molality_from_x,
                        x_from_molality)
from .. import parameters

_MODULES = (duan_sun_2003, duan_mao_2006, duan_sun_liu_zhu_2007, mao_duan_2006, torin_ollarves_trusler_2021,
            wang_2026, ziabakhsh_ganji_kooi_2012, burgoyne_nielsen_2027, yan_2011, chabab_2024,
            soreide_whitson_1992, dubessy_2005, akinfiev_2016, li_2015, fernandez_prini_2003)

#: Every comparison model, by name, in a fixed order.
MODELS: dict[str, ComparisonModel] = {m.name: m for module in _MODULES for m in module.MODELS}


def model_names() -> list[str]:
    """Names of all comparison models."""
    return list(MODELS)


def get_model(name: str) -> ComparisonModel:
    """The comparison model of a name.

    Raises:
        ValueError: unknown name (the message lists the allowed names).
    """
    try:
        return MODELS[name]
    except KeyError:
        raise ValueError(f"unknown comparison model {name!r}; allowed: {model_names()}") from None


def models_covering(gas: str) -> list[ComparisonModel]:
    """The models that cover one gas."""
    name = parameters.gas_name(gas)
    return [m for m in MODELS.values() if name in m.gases]


def predict(model: str, gas: str, T_K: float, P_Pa: float, m_NaCl: float = 0.0, *,
            m_solute: Optional[float] = None, ignore_stated_range: bool = False) -> Prediction:
    """Evaluate one comparison model at one state (see ComparisonModel.predict)."""
    return get_model(model).predict(gas, T_K, P_Pa, m_NaCl, m_solute=m_solute,
                                    ignore_stated_range=ignore_stated_range)


__all__ = ["MODELS", "QUANTITIES", "STATUSES", "Box", "ComparisonModel", "Prediction",
           "get_model", "model_names", "models_covering", "predict", "x_from_molality", "molality_from_x"]
