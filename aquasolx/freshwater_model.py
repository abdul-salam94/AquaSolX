"""
Gas solubility and water content in pure water
==============================================

Scope: the two-phase equilibrium of one gas with liquid water at (T, P): the
dissolved-gas mole fraction of the aqueous phase and the water mole fraction
of the gas-rich phase. The model extends Ziabakhsh-Ganji and Kooi (2012): a
Henry constant from the Akinfiev and Diamond (2003) equation of state for the
aqueous phase, and Peng-Robinson fugacity coefficients for the gas-rich phase.

SOLUTION SCHEME
    1. Henry constant of the gas (Akinfiev and Diamond 2003, as restated by
       Ziabakhsh-Ganji and Kooi 2012 Eqs. 24-25), in their units
       (T in K, P in bar, rho0 in g/cm^3):
           ln k_H = (1 - eta) ln f0_w + eta ln(R T rho0 / M_w)
                    + 2 rho0 (tau + Gamma P + beta sqrt(1000 / T))
    2. Gas fugacity coefficient at infinite dilution of water, phi_g
       (y_gas = 1, stable root), and
           B = P phi_g / (k_H gamma_g)      (gamma_g = 1 in pure water)
    3. Water mole fraction of the gas-rich phase from the fixed point
           y_w = (1 - B) / (1/A - B),   A = f0_w a_w / (phi_w(y_w) P)
       with phi_w from Peng-Robinson at the composition (1 - y_w, y_w)
       (a_w = 1 in pure water).
    4. Dissolved gas:  x_g = B (1 - y_w),   m_g = 55.508 x_g / (1 - x_g).

Fixed-point solver: three successive substitutions from y_w = 0, one Aitken
extrapolation behind a scale-relative guard, then at most 1000 controlled
cycles in which an Aitken proposal is taken only if it is finite, lies in
(0, 1) and lowers the residual below both the previous and the plain-update
residual. Converged when |F(y) - y| <= 1e-13 max(1, |F(y)|).

Failures are never returned as numbers: any failure raises SolutionFailure
with one of the classes listed in FAILURE_CLASSES.

Per-gas constants eta, tau, beta, Gamma (Henry constant) and k_ij
(Peng-Robinson) are read from the coefficient files (parameters.py).

References:
    Akinfiev, N.N., Diamond, L.W., 2003. Geochim. Cosmochim. Acta 67, 613-629.
    Ziabakhsh-Ganji, Z., Kooi, H., 2012. Int. J. Greenh. Gas Control 11, 21-34.
    Spycher, N., Pruess, K., Ennis-King, J., 2003. Geochim. Cosmochim. Acta 67,
        3015-3031 (closed-form pair of step 3-4).
"""

from __future__ import annotations

import math
from collections import namedtuple
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from . import equation_of_state as eos
from . import water_properties as wp


# =============================================================================
# Constants
# =============================================================================

#: Gas constant in the Henry-constant units, cm^3 bar / (K mol).
R_BAR_CM3 = 83.1447
#: Molar mass of water in the Henry-constant units, g/mol.
MW_H2O_G_MOL = 18.0152
BAR_PER_PA = 1.0e-5
PA_PER_BAR = 1.0e5
#: Moles of water per kilogram of water used in the molality conversion.
MOL_WATER_PER_KG = 55.508

# Fixed-point solver controls.
MAX_CYCLES = 1000
RESIDUAL_RTOL = 1.0e-13
AITKEN_RTOL = 1.0e-6
AITKEN_ATOL = 1.0e-14

#: Fresh-water constants of one gas: Henry constant (eta, tau, beta, Gamma) and k_ij.
FreshwaterConstants = namedtuple("FreshwaterConstants", "eta tau beta Gamma kij")

#: The failure classes a solve can raise.
FAILURE_CLASSES = (
    "water_reference_failure",   # no liquid-water reference state at (T, P)
    "not_converged",             # fixed point not converged within MAX_CYCLES
    "out_of_unit_interval",      # a mole fraction left (0, 1)
    "nonfinite_output",          # a non-finite or non-positive intermediate value
)


# =============================================================================
# Failure type
# =============================================================================

class SolutionFailure(RuntimeError):
    """A state the model cannot solve; ``failure_class`` is one of FAILURE_CLASSES."""

    def __init__(self, failure_class: str, detail: str = ""):
        self.failure_class = str(failure_class)
        self.detail = detail
        super().__init__(f"{self.failure_class}: {detail}" if detail else self.failure_class)


def _finite_positive(value: float, label: str) -> float:
    value = float(value)
    if not math.isfinite(value) or value <= 0.0:
        raise SolutionFailure("nonfinite_output", f"invalid {label}={value}")
    return value


# =============================================================================
# Henry constant (Akinfiev and Diamond 2003)
# =============================================================================

def ln_henry_constant_bar(eta: float, tau: float, beta: float, Gamma: float,
                          ln_f0: float, ln_rt_rho: float, rho_g_cm3: float,
                          P_bar: float, sqrt_1000_over_T: float) -> float:
    """ln(k_H / bar) from precomputed water terms.

        ln k_H = (1 - eta) ln f0 + eta ln(R T rho0 / M_w)
                 + 2 rho0 (tau + Gamma P + beta sqrt(1000/T))

    Args:
        eta: dimensionless constant.
        tau: cm^3/g.
        beta: cm^3 K^0.5 / g.
        Gamma: cm^3 / (g bar).
        ln_f0: ln(f0_w / bar).
        ln_rt_rho: ln(R T rho0 / M_w) with R in cm^3 bar/(K mol), rho0 in g/cm^3.
        rho_g_cm3: pure-water density rho0, g/cm^3.
        P_bar: pressure, bar.
        sqrt_1000_over_T: sqrt(1000 / T), T in K.

    Returns:
        ln(k_H / bar).
    """
    delta_B = tau + Gamma * P_bar + beta * sqrt_1000_over_T
    return (
        (1.0 - eta) * ln_f0
        + eta * ln_rt_rho
        + 2.0 * rho_g_cm3 * delta_B
    )


# =============================================================================
# Water terms at one state
# =============================================================================

def water_terms(T_K: float, P_Pa: float, water: eos.Component) -> dict:
    """Water terms shared by the Henry constant and the water-content map.

    Both legs use one pure-water fugacity f0_w (water_properties.py).

    Args:
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        water: critical properties of water.

    Returns:
        dict with ln_f0, ln_rt_rho, rho_g_cm3, sqrt_1000_over_T, P_bar, f0_water_bar.

    Raises:
        SolutionFailure: "water_reference_failure" when no liquid-water
            reference state exists (for example P below p_sat(T)).
    """
    try:
        P_bar = P_Pa * BAR_PER_PA
        _p_sat_Pa, rho_kg_m3 = wp.henry_water_state(T_K, P_Pa)
        rho = rho_kg_m3 / 1000.0
        f0_water_bar = wp.pure_water_fugacity_bar(T_K, P_Pa, water)
        terms = {
            "ln_f0": math.log(f0_water_bar),
            "ln_rt_rho": math.log(R_BAR_CM3 * T_K / MW_H2O_G_MOL * rho),
            "rho_g_cm3": rho,
            "sqrt_1000_over_T": math.sqrt(1000.0 / T_K),
            "P_bar": P_bar,
            "f0_water_bar": f0_water_bar,
        }
    except Exception as exc:
        raise SolutionFailure("water_reference_failure", str(exc)) from exc
    if not all(math.isfinite(float(value)) for value in terms.values()):
        raise SolutionFailure("nonfinite_output", "nonfinite water term")
    return terms


def cached_water_terms(T_K: float, P_Pa: float, water: eos.Component,
                       cache: dict | None = None) -> dict:
    """water_terms, looked up in ``cache`` first when one is given.

    The water terms depend on the state (T, P) and the water properties only,
    never on a gas's constants, so a fit that evaluates the same data points
    many times computes them once per state. The cache is a plain dict keyed
    by (T_K, P_Pa); the caller owns it, uses it with one set of water
    properties only, and drops it when the fit ends. Its size is the number
    of distinct states evaluated. A state that cannot be solved is not stored
    (it raises again on the next call).

    Args:
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        water: critical properties of water.
        cache: dict to read and fill; None computes the terms every time.

    Returns:
        the dict of water_terms (shared with the cache: do not modify it).
    """
    if cache is None:
        return water_terms(T_K, P_Pa, water)
    key = (float(T_K), float(P_Pa))
    terms = cache.get(key)
    if terms is None:
        terms = water_terms(key[0], key[1], water)
        cache[key] = terms
    return terms


# =============================================================================
# Water-content map
# =============================================================================

def water_content_map(gas: eos.Component, water: eos.Component,
                      constants: FreshwaterConstants, T_K: float, P_Pa: float,
                      fixed_B: float | None = None, root: str = "stable",
                      water_activity: float = 1.0, water_terms_cache: dict | None = None):
    """Build the map y_w -> (1 - B) / (1/A - B) at one state.

    Args:
        gas: critical properties of the gas.
        water: critical properties of water.
        constants: fresh-water constants of the gas.
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        fixed_B: B supplied by the caller (brine states); None computes the
            pure-water B = P phi_g / k_H.
        root: cubic-root policy, "stable" or "vapour".
        water_activity: water activity a_w multiplying f0_w (1.0 in pure water).
        water_terms_cache: optional per-state cache of the water terms
            (cached_water_terms); None computes them.

    Returns:
        (mapping, info) where mapping(y) returns (F(y), phi_w(y)) and info
        holds B and phi_g (None when fixed_B is given).

    Raises:
        SolutionFailure: on any non-finite intermediate value.
    """
    T_K, P_Pa = float(T_K), float(P_Pa)
    water_activity = _finite_positive(water_activity, "water_activity")
    terms = cached_water_terms(T_K, P_Pa, water, water_terms_cache)

    try:
        kij = float(constants.kij)
        if not math.isfinite(kij):
            raise SolutionFailure("nonfinite_output", f"invalid kij={kij}")
        kij_matrix = np.array([[0.0, kij], [kij, 0.0]], dtype=float)
        components = [gas, water]

        phi_gas = None
        if fixed_B is None:
            ln_kH_bar = ln_henry_constant_bar(
                constants.eta, constants.tau, constants.beta, constants.Gamma,
                terms["ln_f0"], terms["ln_rt_rho"], terms["rho_g_cm3"],
                terms["P_bar"], terms["sqrt_1000_over_T"],
            )
            k_H_Pa = _finite_positive(math.exp(ln_kH_bar) * PA_PER_BAR, "k_H")
            dilute = eos.ln_phi_mixture(T_K, P_Pa, [1.0, 0.0], components, kij_matrix, root=root)
            phi_gas = _finite_positive(math.exp(float(dilute[0])), "phi_gas")
            B = P_Pa * phi_gas / k_H_Pa
        else:
            B = float(fixed_B)
        if not math.isfinite(B):
            raise SolutionFailure("nonfinite_output", f"invalid B={B}")

        def mapping(y_water: float):
            y_water = float(y_water)
            if not math.isfinite(y_water) or not 0.0 <= y_water < 1.0:
                raise SolutionFailure("out_of_unit_interval", f"mapping input y_w={y_water}")
            ln_phis = eos.ln_phi_mixture(
                T_K, P_Pa, [1.0 - y_water, y_water], components, kij_matrix, root=root,
            )
            phi_water = _finite_positive(math.exp(float(ln_phis[1])), "phi_water")
            A = (terms["f0_water_bar"] * water_activity) / (phi_water * terms["P_bar"])
            denominator = 1.0 / A - B
            if not math.isfinite(denominator) or denominator == 0.0:
                raise SolutionFailure("nonfinite_output", "singular y_w mapping")
            y_output = (1.0 - B) / denominator
            if not math.isfinite(y_output):
                raise SolutionFailure("nonfinite_output", "nonfinite y_w mapping")
            return y_output, phi_water

        return mapping, {"B": B, "phi_g": phi_gas}
    except SolutionFailure:
        raise
    except Exception as exc:
        raise SolutionFailure("nonfinite_output", str(exc)) from exc


# =============================================================================
# Fixed-point solver with Aitken acceleration
# =============================================================================

@dataclass
class FixedPointResult:
    """Outcome of one fixed-point solve.

    Attributes:
        y_w: last iterate.
        converged: True if the residual test passed.
        cycles: controlled cycles used.
        residual: last |F(y) - y|.
    """

    y_w: float
    converged: bool
    cycles: int
    residual: float


def solve_fixed_point(mapping: Callable[[float], tuple[float, float]],
                      max_cycles: int = MAX_CYCLES,
                      residual_rtol: float = RESIDUAL_RTOL,
                      aitken_rtol: float = AITKEN_RTOL,
                      aitken_atol: float = AITKEN_ATOL) -> FixedPointResult:
    """Solve y = F(y) by successive substitution with guarded Aitken steps.

    Args:
        mapping: F, returning (F(y), auxiliary value).
        max_cycles: largest number of controlled cycles.
        residual_rtol: convergence test |F(y) - y| <= rtol max(1, |F(y)|).
        aitken_rtol: relative guard on the Aitken denominator.
        aitken_atol: absolute guard on the Aitken denominator.

    Returns:
        FixedPointResult. Non-convergence is reported, not raised.
    """
    y0, _ = mapping(0.0)
    y1, _ = mapping(y0)
    y2, _ = mapping(y1)

    denom = y2 - 2.0 * y1 + y0
    scale = abs(y0) + abs(y1) + abs(y2)
    if (not math.isfinite(denom)) or abs(denom) <= (aitken_rtol * scale + aitken_atol):
        current = y2
    else:
        current = y0 - (y1 - y0) ** 2 / denom

    if not math.isfinite(current) or not 0.0 < current < 1.0:
        current = y2

    converged = False
    terminal_residual = math.inf
    cycles = 0
    for cycles in range(1, max_cycles + 1):
        mapped, _ = mapping(current)
        terminal_residual = abs(mapped - current)
        if terminal_residual <= residual_rtol * max(1.0, abs(mapped)):
            converged = True
            break

        mapped_twice, _ = mapping(mapped)
        ordinary_residual = abs(mapped_twice - mapped)
        cycle_denom = mapped_twice - 2.0 * mapped + current
        cycle_scale = abs(current) + abs(mapped) + abs(mapped_twice)
        candidate = None
        if (not math.isfinite(cycle_denom)) or abs(cycle_denom) <= (
            aitken_rtol * cycle_scale + aitken_atol
        ):
            pass
        else:
            proposed = current - (mapped - current) ** 2 / cycle_denom
            if math.isfinite(proposed) and 0.0 < proposed < 1.0:
                candidate_mapped, _ = mapping(proposed)
                candidate_residual = abs(candidate_mapped - proposed)
                if candidate_residual < min(terminal_residual, ordinary_residual):
                    candidate = proposed
        current = mapped if candidate is None else candidate

    return FixedPointResult(y_w=current, converged=converged, cycles=cycles,
                            residual=terminal_residual)


# =============================================================================
# One equilibrium state
# =============================================================================

def solve_state(gas: eos.Component, water: eos.Component, constants: FreshwaterConstants,
                T_K: float, P_Pa: float, fixed_B: float | None = None,
                root: str = "stable", water_activity: float = 1.0,
                water_terms_cache: dict | None = None):
    """Solve the water content and dissolved gas at one state.

    Args:
        gas: critical properties of the gas.
        water: critical properties of water.
        constants: fresh-water constants of the gas.
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        fixed_B: B supplied by the caller (brine states); None for pure water.
        root: cubic-root policy, "stable" or "vapour".
        water_activity: water activity a_w (1.0 in pure water).
        water_terms_cache: optional per-state cache of the water terms
            (cached_water_terms); None computes them.

    Returns:
        (m_gas, y_w, info): m_gas in mol/kg water (None when fixed_B is
        given; the caller converts x_gas itself), y_w the water mole fraction
        of the gas-rich phase, info a dict with B, phi_g, x_gas, cycles.

    Raises:
        SolutionFailure: water reference, convergence or range failure.
    """
    mapping, info = water_content_map(gas, water, constants, T_K, P_Pa,
                                      fixed_B=fixed_B, root=root,
                                      water_activity=water_activity,
                                      water_terms_cache=water_terms_cache)
    try:
        loop = solve_fixed_point(mapping)
        if not loop.converged:
            raise SolutionFailure("not_converged", f"residual={loop.residual}")
        y_w = float(loop.y_w)
        if not math.isfinite(y_w) or not 0.0 < y_w < 1.0:
            raise SolutionFailure("out_of_unit_interval", f"y_w={y_w}")
        B = float(info["B"])
        x_gas = B * (1.0 - y_w)
        m_gas = None
        if fixed_B is None:
            if not math.isfinite(x_gas) or not 0.0 < x_gas < 1.0:
                raise SolutionFailure("out_of_unit_interval", f"x_gas={x_gas}")
            m_gas = _finite_positive(MOL_WATER_PER_KG * x_gas / (1.0 - x_gas), "molality")
    except SolutionFailure:
        raise
    except Exception as exc:
        raise SolutionFailure("nonfinite_output", str(exc)) from exc

    info.update(y_w=y_w, x_gas=x_gas, cycles=loop.cycles)
    return m_gas, y_w, info
