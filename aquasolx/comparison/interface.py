"""
Common call for the published comparison models
================================================

Every comparison model predicts exactly one quantity, the one its own paper
predicts:

    x_gas   the salt-free mole fraction of the dissolved gas in the aqueous
            phase (a full solubility model);
    k_s     the salting-out (Sechenov) coefficient on one basis for every
            model: natural log, molality, effective at the given (T, P, m), so
            that ln(x_water / x_brine) = k_s m. A paper printed on the log10
            basis is converted exactly (times ln 10); its printed-basis value is
            kept in ``extras["k_s_log10_basis"]``;
    k_H     a Henry's constant on the water saturation line, mole-fraction
            basis, Pa.

A model never raises on a gas it covers. It returns a Prediction whose
``status`` says why a value is missing:

    ok                     value returned
    outside_stated_range   (T, P, m) outside the paper's stated validity box
    gas_not_covered        the paper does not cover this gas
    no_convergence         the model returned no finite value
    error                  the evaluation raised; the reason is in ``note``

``ignore_stated_range=True`` skips only the validity-box refusal, so the model
is evaluated as printed at any state; a state the model cannot evaluate still
returns ``error`` or ``no_convergence``, never a value.

``extras`` carries the model's own intermediate numbers (for example the gas
molality ``m_gas`` or the gas-phase water fraction ``y_H2O`` where the model
computes one); it never carries a second predicted quantity.

Units: T in K, P in Pa (total pressure), NaCl molality in mol/kg water.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Mapping, Optional, Sequence

from .. import parameters
from ..freshwater_model import MOL_WATER_PER_KG


# =============================================================================
# Constants
# =============================================================================

QUANTITIES = ("x_gas", "k_s", "k_H")

STATUS_OK = "ok"
STATUS_OUTSIDE_RANGE = "outside_stated_range"
STATUS_GAS_NOT_COVERED = "gas_not_covered"
STATUS_NO_CONVERGENCE = "no_convergence"
STATUS_ERROR = "error"
STATUSES = (STATUS_OK, STATUS_OUTSIDE_RANGE, STATUS_GAS_NOT_COVERED, STATUS_NO_CONVERGENCE, STATUS_ERROR)

LN10 = 2.302585092994046


# =============================================================================
# Gas names and mole-fraction conversion
# =============================================================================

def gas_key(name: str) -> str:
    """Lower-case key of a gas ("n-C4H10" -> "nc4h10"); raises ValueError for an unknown gas."""
    return parameters.gas_name(name).lower().replace("-", "")


def x_from_molality(m: float) -> float:
    """Salt-free aqueous mole fraction from the gas molality: x = m / (m + 55.508)."""
    return float(m) / (float(m) + MOL_WATER_PER_KG)


def molality_from_x(x: float) -> float:
    """Inverse of x_from_molality: m = 55.508 x / (1 - x)."""
    return float(x) * MOL_WATER_PER_KG / (1.0 - float(x))


# =============================================================================
# Validity box and prediction
# =============================================================================

@dataclass(frozen=True)
class Box:
    """A stated validity box, closed intervals in T (K), P (Pa) and NaCl molality.

    ``None`` on a bound means the paper states no limit on that side;
    ``m_max = 0.0`` means the model is for pure water only.
    """

    T_min_K: Optional[float] = None
    T_max_K: Optional[float] = None
    P_min_Pa: Optional[float] = None
    P_max_Pa: Optional[float] = None
    m_min: Optional[float] = 0.0
    m_max: Optional[float] = None

    def contains(self, T_K: float, P_Pa: float, m_NaCl: float) -> bool:
        """True if (T, P, m) lies inside the box."""
        checks = (
            (self.T_min_K, T_K, self.T_max_K),
            (self.P_min_Pa, P_Pa, self.P_max_Pa),
            (self.m_min, m_NaCl, self.m_max),
        )
        for low, value, high in checks:
            if low is not None and value < low:
                return False
            if high is not None and value > high:
                return False
        return True


@dataclass(frozen=True)
class Prediction:
    """One model's answer at one state.

    ``value`` is None unless ``status == "ok"``.
    """

    model: str
    gas: str
    T_K: float
    P_Pa: float
    m_NaCl: float
    quantity: str
    value: Optional[float]
    status: str
    note: str = ""
    extras: Mapping[str, float] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.quantity not in QUANTITIES:
            raise ValueError(f"unknown quantity {self.quantity!r}; expected one of {QUANTITIES}")
        if self.status not in STATUSES:
            raise ValueError(f"unknown status {self.status!r}; expected one of {STATUSES}")
        if self.status == STATUS_OK:
            if self.value is None or not math.isfinite(float(self.value)):
                raise ValueError("status 'ok' requires a finite value")
        elif self.value is not None:
            raise ValueError(f"status {self.status!r} must carry no value")


# =============================================================================
# Base class
# =============================================================================

class ComparisonModel:
    """A published model. Subclasses set the attributes and implement ``_predict``.

    Attributes:
        name: short name, e.g. "duan_sun_2003".
        citation: the paper.
        quantity: the one quantity the paper predicts ("x_gas", "k_s" or "k_H").
        gases: the gases covered, paper names ("H2", "CO2", "n-C4H10", ...).
        boxes: the stated validity box, one Box for every gas or a dict by gas.
        uses_solute_molality: True for a model whose answer also depends on the
            dissolved-gas molality (passed as ``m_solute``).
    """

    name: str = ""
    citation: str = ""
    quantity: str = "x_gas"
    gases: Sequence[str] = ()
    boxes: Mapping[str, Box] | Box = Box()
    uses_solute_molality: bool = False

    def box_for(self, gas: str) -> Box:
        """The validity box of one gas."""
        if isinstance(self.boxes, Box):
            return self.boxes
        return self.boxes[parameters.gas_name(gas)]

    def predict(self, gas: str, T_K: float, P_Pa: float, m_NaCl: float = 0.0, *,
                m_solute: Optional[float] = None, ignore_stated_range: bool = False) -> Prediction:
        """Evaluate the model at one state.

        Args:
            gas: gas name (any case, with or without hyphen).
            T_K: temperature, K.
            P_Pa: total pressure, Pa.
            m_NaCl: NaCl molality, mol/kg water.
            m_solute: dissolved-gas molality, mol/kg water; read only by a model
                with ``uses_solute_molality``, ignored by every other model.
            ignore_stated_range: evaluate outside the stated validity box too.

        Returns:
            Prediction (never raises for a known gas name).

        Raises:
            ValueError: unknown gas name.
        """
        name = parameters.gas_name(gas)
        if name not in self.gases:
            return self._status(name, T_K, P_Pa, m_NaCl, STATUS_GAS_NOT_COVERED,
                                f"{self.name} does not cover {name}")
        if not ignore_stated_range and not self.box_for(name).contains(T_K, P_Pa, m_NaCl):
            return self._status(name, T_K, P_Pa, m_NaCl, STATUS_OUTSIDE_RANGE, "outside the stated validity box")
        try:
            if self.uses_solute_molality:
                value, note, extras = self._predict_solute(name, float(T_K), float(P_Pa), float(m_NaCl),
                                                           None if m_solute is None else float(m_solute))
            else:
                value, note, extras = self._predict(name, float(T_K), float(P_Pa), float(m_NaCl))
        except Exception as exc:  # a failed evaluation becomes a status, with its reason
            return self._status(name, T_K, P_Pa, m_NaCl, STATUS_ERROR, f"{exc.__class__.__name__}: {exc}")
        if value is None or not math.isfinite(float(value)):
            return self._status(name, T_K, P_Pa, m_NaCl, STATUS_NO_CONVERGENCE, note or "no finite value")
        return Prediction(self.name, name, float(T_K), float(P_Pa), float(m_NaCl), self.quantity,
                          float(value), STATUS_OK, note, dict(extras))

    def _predict(self, gas: str, T_K: float, P_Pa: float, m_NaCl: float):
        """Return (value, note, extras); implemented by each model; may raise."""
        raise NotImplementedError

    def _predict_solute(self, gas: str, T_K: float, P_Pa: float, m_NaCl: float, m_solute: Optional[float]):
        """Like ``_predict`` for a model with ``uses_solute_molality``; m_solute None = its dilute limit."""
        raise NotImplementedError

    def _status(self, gas: str, T_K: float, P_Pa: float, m_NaCl: float, status: str, note: str) -> Prediction:
        return Prediction(self.name, gas, float(T_K), float(P_Pa), float(m_NaCl), self.quantity, None, status, note)
