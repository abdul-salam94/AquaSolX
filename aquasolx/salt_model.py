"""
NaCl brine: salt term, brine water activity and the public calls
=================================================================

Scope: the NaCl salt correction of the dissolved gas (an activity
coefficient gamma_g), the water activity of the brine on the water side, the
public calls that return the solubility and the water content of one gas
in water or NaCl brine at (T, P, m_NaCl), and the prediction for brines of
other chloride salts.

SOLUTION SCHEME (one state)
    1. Check the gas, the root option and the NaCl molality; check the state
       against the gas's limits (limits.csv). Outside the fitted range the
       state is refused, or, with allow_extrapolation=True, solved with a
       RuntimeWarning. Above core_T_max_K and up to validation_T_max_K a
       UserWarning says the accuracy is reduced.
    2. Salt term (Ziabakhsh-Ganji and Kooi 2012 Eqs. 26-28, NaCl only):
           ln gamma_g = 2 lambda_g m + zeta_g m^2
           Par(T, P) = c1 + c2 T + c3/T + c4 P + c5/P + c6 P/T + c7 T/P^2
                       + c8 P/(630 - T) + c9 T ln P + c10 P/T^2
       (T in K, P in bar), one Par for lambda_g and one for zeta_g.
    3. Brine water activity (gas-free brine, Shibue 2003 vapour pressure):
           a_w = R_phi (P_sX / P_s0) exp[V_w (P_s0 - P_sX) / (R T)]
       P_s0, P_sX: vapour pressures of pure water and of the brine;
       R_phi: ratio of the Peng-Robinson vapour fugacity coefficients of water
       at P_sX and P_s0; V_w: saturated-liquid molar volume of water.
    4. Pure-water solve (freshwater_model.py) gives B. The brine state uses
           B_brine = B / gamma_g   and   A = f0_w a_w / (phi_w P)
       in the same fixed point, then x_g = B_brine (1 - y_w) and
           m_g = 55.508 x_g / (1 - x_g),   x_gas = m_g / (55.508 + m_g).

At m_NaCl = 0, gamma_g = 1 and a_w = 1, so the brine path returns the
pure-water result.

OTHER CHLORIDE SALTS (prediction only, solubility_other_salt)
    The NaCl-fitted model applied unchanged to KCl, CaCl2, MgCl2 and chloride
    mixtures: the salt term takes the full ion vector (Ziabakhsh-Ganji and
    Kooi 2012 Eq. 28)
           ln gamma_g = 2 lambda_g (m_Na + m_K + 2 m_Ca + 2 m_Mg)
                        + zeta_g m_Cl (m_Na + m_K + m_Ca + m_Mg)
    and the water activity is the mole fraction of water,
           a_w = 55.508 / (55.508 + sum of the ion molalities).

Roots. The solubility is reported on the stable root of the cubic. The water
content is reported on the vapour root by default (the phase the water-content
measurements sample); root="stable" gives the root the solubility uses. The two
agree except near conditions where two gas-rich phases coexist with water.

References:
    Ziabakhsh-Ganji, Z., Kooi, H., 2012. Int. J. Greenh. Gas Control 11, 21-34.
    Shibue, Y., 2003. Fluid Phase Equilib. 213, 39-51.

Usage:
    >>> import aquasolx
    >>> x_gas, m_gas = aquasolx.solubility("H2", T_K=323.15, P_Pa=10e6, m_NaCl=2.0)
    >>> y_w = aquasolx.water_content("H2", T_K=323.15, P_Pa=10e6)
    >>> m_gas, a_w = aquasolx.solubility_other_salt("CO2", 323.15, 10e6, {"Ca": 1.0, "Cl": 2.0})
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import equation_of_state as eos
from . import freshwater_model as fw
from . import parameters
from . import water_properties as wp


# =============================================================================
# Constants
# =============================================================================

#: Moles of water per kilogram of water (molality <-> mole fraction).
MOL_WATER_PER_KG = 55.508
BAR_PER_PA = 1.0e-5
MPA_PER_PA = 1.0e-6

#: Root options of the public calls.
ROOT_OPTIONS = ("vapour", "stable")


# =============================================================================
# Salt term: Par(T, P) and ln gamma
# =============================================================================

def par_TP(T_K: float, P_Pa: float, c: tuple, pressure_unit: str = "bar") -> float:
    """The shared T, P form of lambda_g and zeta_g (Ziabakhsh-Ganji and Kooi 2012 Eq. 27).

    Args:
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        c: the ten coefficients c1..c10.
        pressure_unit: unit P is evaluated in inside the form: "bar" (this
            model) or "MPa" (the reading of the 2012 printed coefficients used
            by the Ziabakhsh-Ganji and Kooi 2012 comparison model).

    Returns:
        Par(T, P).

    Raises:
        ValueError: unknown pressure_unit.
    """
    if pressure_unit == "bar":
        P = P_Pa * BAR_PER_PA
    elif pressure_unit == "MPa":
        P = P_Pa * MPA_PER_PA
    else:
        raise ValueError(f"pressure_unit must be one of ('bar', 'MPa'); got {pressure_unit!r}")
    c1, c2, c3, c4, c5, c6, c7, c8, c9, c10 = c
    return (
        c1
        + c2 * T_K
        + c3 / T_K
        + c4 * P
        + c5 / P
        + c6 * P / T_K
        + c7 * T_K / P**2
        + c8 * P / (630.0 - T_K)
        + c9 * T_K * math.log(P)
        + c10 * P / T_K**2
    )


def ln_gamma_nacl(T_K: float, P_Pa: float, m_NaCl: float,
                  salt: parameters.SaltCoefficients, pressure_unit: str = "bar") -> float:
    """ln of the activity coefficient of the dissolved gas in NaCl brine.

        ln gamma_g = 2 lambda_g m + zeta_g m^2

    Args:
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        m_NaCl: NaCl molality, mol/kg water.
        salt: the gas's salt coefficients.
        pressure_unit: unit of P inside Par(T, P), see par_TP.

    Returns:
        ln gamma_g (exactly 0.0 at m = 0).
    """
    if m_NaCl == 0.0:
        return 0.0
    lam_TP = par_TP(T_K, P_Pa, salt.lambda_c, pressure_unit)
    zeta_TP = par_TP(T_K, P_Pa, salt.zeta_c, pressure_unit)
    return float(2.0 * lam_TP * m_NaCl + zeta_TP * m_NaCl * m_NaCl)


# =============================================================================
# Brine water activity
# =============================================================================

def brine_water_activity(T_K: float, m_NaCl: float, water: eos.Component) -> tuple[float, bool]:
    """Water activity of a gas-free NaCl brine.

        a_w = R_phi (P_sX / P_s0) exp[V_w (P_s0 - P_sX) / (R T)]

    Args:
        T_K: temperature, K.
        m_NaCl: NaCl molality, mol/kg water.
        water: critical properties of water.

    Returns:
        (a_w, in_range): a_w exactly 1.0 at m = 0; in_range False when (T, m)
        lies outside the stated applicability of Shibue (2003).
    """
    if m_NaCl <= 0.0:
        return 1.0, True
    P_s0_Pa = wp.p_sat_brine_shibue_MPa(T_K, 0.0) * 1.0e6
    P_sX_Pa = wp.p_sat_brine_shibue_MPa(T_K, m_NaCl) * 1.0e6
    R_phi = math.exp(eos.ln_phi_pure_vapour(T_K, P_sX_Pa, water)
                     - eos.ln_phi_pure_vapour(T_K, P_s0_Pa, water))
    V_w = wp.saturated_liquid_volume_m3_mol(T_K)
    poynting = math.exp(V_w * (P_s0_Pa - P_sX_Pa) / (wp.R_J_PER_MOL_K * T_K))
    a_w = R_phi * (P_sX_Pa / P_s0_Pa) * poynting
    return float(a_w), wp.shibue_in_range(T_K, m_NaCl)


# =============================================================================
# Brine state
# =============================================================================

def solve_brine_state(gas: eos.Component, water: eos.Component,
                      constants: fw.FreshwaterConstants, T_K: float, P_Pa: float,
                      ln_gamma: float, m_NaCl: float, root: str = "stable",
                      water_activity: float | None = None):
    """Dissolved gas and water content in NaCl brine (pure water at m = 0).

    Args:
        gas: critical properties of the gas.
        water: critical properties of water.
        constants: fresh-water constants of the gas.
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        ln_gamma: ln of the gas activity coefficient.
        m_NaCl: NaCl molality, mol/kg water (for another chloride brine, the
            sum of the cation molalities; only checked, see water_activity).
        root: cubic-root policy, "stable" or "vapour".
        water_activity: brine water activity a_w; None (default) uses the
            NaCl value of brine_water_activity. A given value (0 < a_w <= 1)
            is used for brines of other chloride salts.

    Returns:
        (m_gas, y_w, fresh_info): molality of dissolved gas (mol/kg water),
        water mole fraction of the gas-rich phase, and the pure-water B and phi_g.

    Raises:
        ValueError: invalid m_NaCl, gamma, water activity or brine mole fraction.
        SolutionFailure: from the fixed-point solve.
    """
    m_NaCl = float(m_NaCl)
    if not math.isfinite(m_NaCl) or m_NaCl < 0.0:
        raise ValueError(f"invalid m_NaCl={m_NaCl!r}: NaCl molality must be finite and nonnegative")
    _, _, fresh = fw.solve_state(gas, water, constants, T_K, P_Pa, fixed_B=None, root=root)
    freshwater_B = float(fresh["B"])
    gamma = math.exp(float(ln_gamma))
    if not math.isfinite(gamma) or gamma <= 0.0:
        raise ValueError(f"invalid gamma={gamma}")
    if water_activity is None:
        a_w, _in_range = brine_water_activity(T_K, m_NaCl, water)
    else:
        a_w = float(water_activity)
        if not math.isfinite(a_w) or not 0.0 < a_w <= 1.0:
            raise ValueError(f"invalid water_activity={water_activity!r}: must lie in (0, 1]")
    _, y_w, salted = fw.solve_state(gas, water, constants, T_K, P_Pa,
                                    fixed_B=freshwater_B / gamma, root=root,
                                    water_activity=a_w)
    x_gas = float(salted["x_gas"])
    if not math.isfinite(x_gas) or not 0.0 < x_gas < 1.0:
        raise ValueError(f"invalid brine x_gas={x_gas}")
    m_gas = MOL_WATER_PER_KG * x_gas / (1.0 - x_gas)
    if not math.isfinite(m_gas) or m_gas <= 0.0:
        raise ValueError(f"invalid brine molality={m_gas}")
    return float(m_gas), float(y_w), fresh


# =============================================================================
# Limits
# =============================================================================

def _check_temperature_tiers(gas: str, T_K: float, limits: parameters.GasLimits,
                             allow_extrapolation: bool) -> None:
    excl = limits.excluded_above_K
    if T_K > excl:
        msg = (f"T={T_K:.2f} K exceeds the {gas} model's excluded temperature tier "
               f"(>{excl:.2f} K), where the model under-predicts toward the water critical point.")
        if not allow_extrapolation:
            raise ValueError(msg + " Pass allow_extrapolation=True to evaluate anyway.")
        warnings.warn(msg + " allow_extrapolation=True: value returned without the limit.",
                      UserWarning, stacklevel=3)
        return
    core, val = limits.core_T_max_K, limits.validation_T_max_K
    if core < T_K <= val:
        warnings.warn(f"T is in the {gas} model's reduced-accuracy temperature tier "
                      f"({core:.2f}-{val:.2f} K), above its core range.",
                      UserWarning, stacklevel=3)


def _limit_violations(gas: str, T_K: float, P_Pa: float, m_NaCl: float,
                      limits: parameters.GasLimits, allow_extrapolation: bool) -> list[str]:
    violations = []
    if allow_extrapolation and T_K > limits.excluded_above_K:
        violations.append(f"temperature {T_K:g} K exceeds the excluded tier above "
                          f"{limits.excluded_above_K:g} K")
    if T_K < limits.T_min_K:
        violations.append(f"temperature {T_K:g} K below {limits.T_min_K:g} K")
    elif T_K > limits.T_max_K:
        violations.append(f"temperature {T_K:g} K above {limits.T_max_K:g} K")
    if P_Pa < limits.P_min_Pa:
        violations.append(f"pressure {P_Pa:g} Pa below {limits.P_min_Pa:g} Pa")
    elif P_Pa > limits.P_max_Pa:
        violations.append(f"pressure {P_Pa:g} Pa above {limits.P_max_Pa:g} Pa")
    if m_NaCl > limits.m_NaCl_max:
        violations.append(f"m_NaCl {m_NaCl:g} above {limits.m_NaCl_max:g} mol/kg")
    return violations


# =============================================================================
# Public calls
# =============================================================================

@dataclass(frozen=True)
class EquilibriumResult:
    """One solved state.

    Attributes:
        gas: gas name.
        T_K, P_Pa, m_NaCl: the state (K, Pa, mol/kg water).
        root: cubic-root policy the state was solved on.
        x_gas: dissolved-gas mole fraction of the aqueous phase, salt-free basis.
        m_gas: dissolved-gas molality, mol/kg water.
        y_w: water mole fraction of the gas-rich phase.
        gamma_gas: activity coefficient of the dissolved gas (1 in pure water).
        phi_gas: gas fugacity coefficient at infinite dilution of water (pure-water state).
        k_H_Pa: Henry constant of the gas, Pa.
        water_activity: brine water activity a_w (1 in pure water).
        extrapolated: True if the state is outside the gas's limits.
        violations: the limits the state breaks (empty inside the limits).
    """

    gas: str
    T_K: float
    P_Pa: float
    m_NaCl: float
    root: str
    x_gas: float
    m_gas: float
    y_w: float
    gamma_gas: float
    phi_gas: float
    k_H_Pa: float
    water_activity: float
    extrapolated: bool
    violations: tuple


def solve(gas: str, T_K: float, P_Pa: float, m_NaCl: float = 0.0, root: str = "stable",
          coefficients_dir: str | Path | None = None,
          allow_extrapolation: bool = False) -> EquilibriumResult:
    """Solve one gas + water (or NaCl brine) state on one cubic root.

    Args:
        gas: one of parameters.GASES (case and hyphens ignored).
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        m_NaCl: NaCl molality, mol/kg water (0 for pure water).
        root: "stable" (the root the solubility uses) or "vapour".
        coefficients_dir: coefficient folder; None uses ``published/``.
        allow_extrapolation: solve states outside the limits with a warning
            instead of refusing them.

    Returns:
        EquilibriumResult.

    Raises:
        ValueError: unknown gas or root, negative molality, or a state outside
            the limits (unless allow_extrapolation).
        SolutionFailure: the state cannot be solved (for example P below the
            water saturation pressure).
    """
    gas = parameters.gas_name(gas)
    if root not in ROOT_OPTIONS:
        raise ValueError(f"root must be one of {list(ROOT_OPTIONS)}; got {root!r}")
    coeffs = parameters.load_coefficients(coefficients_dir)
    limits = coeffs.limits[gas]

    _check_temperature_tiers(gas, T_K, limits, allow_extrapolation)

    try:
        m_NaCl = float(m_NaCl)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"invalid NaCl molality: {exc}") from None
    if m_NaCl < 0.0:
        raise ValueError(f"m_NaCl must be nonnegative (got {m_NaCl!r})")

    water = coeffs.components[parameters.WATER]
    gas_comp = coeffs.components[gas]

    violations = _limit_violations(gas, T_K, P_Pa, m_NaCl, limits, allow_extrapolation)
    try:
        a_w, in_range = brine_water_activity(T_K, m_NaCl, water)
    except Exception as exc:
        raise ValueError(f"the brine water activity cannot be evaluated at T={T_K:g} K, "
                         f"m_NaCl={m_NaCl:g}: {exc}") from None
    if not in_range:
        violations.append(
            f"(T {T_K:g} K, m_NaCl {m_NaCl:g} mol/kg) outside the applicability of the Shibue (2003) "
            f"brine vapour pressure ({wp.SHIBUE_T_MIN_K:g}-{wp.SHIBUE_T_MAX_K:g} K, "
            f"NaCl mole fraction up to {wp.SHIBUE_X_MAX_NACL:g})"
        )
    if violations and not allow_extrapolation:
        raise ValueError(f"{gas} state outside the model's limits: " + "; ".join(violations))
    if violations:
        warnings.warn(f"{gas} state outside the model's limits, extrapolated: " + "; ".join(violations),
                      RuntimeWarning, stacklevel=2)

    ln_g = float(ln_gamma_nacl(T_K, P_Pa, m_NaCl, coeffs.salt[gas]))
    if m_NaCl == 0.0 and ln_g != 0.0:
        raise RuntimeError("salt term returned a nonzero ln gamma in pure water")
    constants = coeffs.freshwater[gas]
    m_gas, y_w, fresh = solve_brine_state(gas_comp, water, constants, T_K, P_Pa,
                                          ln_g, m_NaCl, root=root)
    phi_gas = float(fresh["phi_g"])
    B = float(fresh["B"])
    x_gas = m_gas / (MOL_WATER_PER_KG + m_gas)
    return EquilibriumResult(
        gas=gas, T_K=T_K, P_Pa=P_Pa, m_NaCl=m_NaCl, root=root,
        x_gas=x_gas, m_gas=m_gas, y_w=y_w,
        gamma_gas=float(math.exp(ln_g)), phi_gas=phi_gas,
        k_H_Pa=float(P_Pa) * phi_gas / B, water_activity=a_w,
        extrapolated=bool(violations), violations=tuple(violations),
    )


def solubility(gas: str, T_K: float, P_Pa: float, m_NaCl: float = 0.0,
               coefficients_dir: str | Path | None = None,
               allow_extrapolation: bool = False) -> tuple[float, float]:
    """Solubility of one gas in water or NaCl brine (stable root).

    Args:
        gas: one of parameters.GASES.
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        m_NaCl: NaCl molality, mol/kg water.
        coefficients_dir: coefficient folder; None uses ``published/``.
        allow_extrapolation: see ``solve``.

    Returns:
        (x_gas, m_gas): salt-free mole fraction and molality (mol/kg water).
    """
    result = solve(gas, T_K, P_Pa, m_NaCl, root="stable",
                   coefficients_dir=coefficients_dir, allow_extrapolation=allow_extrapolation)
    return result.x_gas, result.m_gas


def water_content(gas: str, T_K: float, P_Pa: float, m_NaCl: float = 0.0,
                  root: str = "vapour", coefficients_dir: str | Path | None = None,
                  allow_extrapolation: bool = False) -> float:
    """Water mole fraction of the gas-rich phase in equilibrium with water or brine.

    Args:
        gas: one of parameters.GASES.
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        m_NaCl: NaCl molality, mol/kg water.
        root: "vapour" (default; the phase water-content measurements sample)
            or "stable" (the root the solubility uses).
        coefficients_dir: coefficient folder; None uses ``published/``.
        allow_extrapolation: see ``solve``.

    Returns:
        y_w, the water mole fraction of the gas-rich phase.
    """
    result = solve(gas, T_K, P_Pa, m_NaCl, root=root,
                   coefficients_dir=coefficients_dir, allow_extrapolation=allow_extrapolation)
    return result.y_w


def phase_choice(gas: str, T_K: float, P_Pa: float, coefficients_dir: str | Path | None = None) -> tuple:
    """The stable-root phase choice of the gas-rich phase in pure water at (T, P).

    Two choices are reported: for the pure gas (the fugacity coefficient of the
    dissolved-gas side) and for the wet gas at the solved water content (the
    water-content side). Where the two sides switch from the vapour-like to
    the liquid-like root of the cubic, the model's curves step.

    Args:
        gas: one of parameters.GASES.
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        coefficients_dir: coefficient folder; None uses ``published/``.

    Returns:
        (pure phase, its number of physical roots, wet phase, its number), each
        phase "liquid" or "vapour"; four None when the state cannot be solved.
    """
    gas = parameters.gas_name(gas)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = solve(gas, T_K, P_Pa, 0.0, root="stable", coefficients_dir=coefficients_dir,
                           allow_extrapolation=True)
    except (fw.SolutionFailure, ValueError):
        return (None, None, None, None)
    coeffs = parameters.load_coefficients(coefficients_dir)
    comps = [coeffs.components[gas], coeffs.components[parameters.WATER]]
    k = float(coeffs.freshwater[gas].kij)
    kij = np.array([[0.0, k], [k, 0.0]], dtype=float)
    pure = eos.stable_root_phase(T_K, P_Pa, [1.0, 0.0], comps, kij)
    wet = eos.stable_root_phase(T_K, P_Pa, [1.0 - result.y_w, result.y_w], comps, kij)
    return pure + wet


def phase_switches(gas: str, T_K: float, pressures_MPa, rel_tol: float = 1.0e-6,
                   coefficients_dir: str | Path | None = None) -> tuple[list[float], list[dict]]:
    """Where the model's phase choice switches along an isotherm (pure water), located by bisection.

    The phase choice (phase_choice) is read at every given pressure, for the
    pure gas and for the wet gas separately. Between two neighbours whose
    choice differs, the bracket is bisected in log P until P_hi / P_lo - 1 <=
    rel_tol. A switch is a step of the curves when both bracket ends have
    three physical roots and the choice moves from the vapour-like to the
    liquid-like root.

    Args:
        gas: one of parameters.GASES.
        T_K: temperature, K.
        pressures_MPa: the curve pressures, MPa.
        rel_tol: bracket width at which the bisection stops.
        coefficients_dir: coefficient folder; None uses ``published/``.

    Returns:
        (pressures to add on both sides of every step, MPa, sorted; one record
        per switch: side, P_lo, P_hi, from, to, step).

    Raises:
        RuntimeError: the state cannot be solved inside a bracket.
    """
    grid = sorted(set(float(p) for p in pressures_MPa))

    def probe(P_MPa: float) -> tuple:
        return phase_choice(gas, T_K, P_MPa * 1.0e6, coefficients_dir)

    probes = {P: probe(P) for P in grid}
    added, found = set(), []
    for side, k in (("pure gas", 0), ("wet gas", 2)):
        for lo, hi in zip(grid, grid[1:]):
            a, b = probes[lo][k], probes[hi][k]
            if a == b or a is None or b is None:
                continue
            p_lo, p_hi, r_lo, r_hi = lo, hi, probes[lo], probes[hi]
            while p_hi / p_lo - 1.0 > rel_tol:
                mid = math.sqrt(p_lo * p_hi)
                r_mid = probe(mid)
                if r_mid[k] is None:
                    raise RuntimeError(f"{gas} T={T_K}: the state at P={mid} MPa cannot be solved inside a "
                                       f"phase-switch bracket")
                if r_mid[k] == a:
                    p_lo, r_lo = mid, r_mid
                else:
                    p_hi, r_hi = mid, r_mid
            step = r_lo[k + 1] == 3 and r_hi[k + 1] == 3 and r_lo[k] == "vapour" and r_hi[k] == "liquid"
            found.append({"side": side, "P_lo": p_lo, "P_hi": p_hi, "from": a, "to": b, "step": step})
            if step:
                added.update((p_lo, p_hi))
    return sorted(added - set(grid)), found


def henry_constant_saturation_Pa(gas: str, T_K: float, coefficients_dir: str | Path | None = None) -> float:
    """Henry constant of the model at infinite dilution on the water saturation line.

        k_H = exp[ln k_H(T, p_sat)] (bar -> Pa),   p_sat from IAPWS-IF97

    with ln k_H of freshwater_model.ln_henry_constant_bar and the water terms
    at (T, p_sat(T)). This is the Henry constant the model uses at the lowest
    pressure liquid water allows; it is the quantity tabulated in Henry-constant
    compilations (mole-fraction basis).

    Args:
        gas: one of parameters.GASES.
        T_K: temperature, K.
        coefficients_dir: coefficient folder; None uses ``published/``.

    Returns:
        k_H in Pa.
    """
    gas = parameters.gas_name(gas)
    coeffs = parameters.load_coefficients(coefficients_dir)
    c = coeffs.freshwater[gas]
    p_sat_Pa = wp.p_sat_if97_Pa(T_K)
    terms = fw.water_terms(T_K, p_sat_Pa, coeffs.components[parameters.WATER])
    ln_kH_bar = fw.ln_henry_constant_bar(c.eta, c.tau, c.beta, c.Gamma, terms["ln_f0"], terms["ln_rt_rho"],
                                         terms["rho_g_cm3"], terms["P_bar"], terms["sqrt_1000_over_T"])
    return math.exp(ln_kH_bar) * fw.PA_PER_BAR


# =============================================================================
# Other chloride salts (prediction only)
# =============================================================================

#: Ions the other-salt prediction takes, mol/kg water.
CHLORIDE_IONS = ("Na", "K", "Ca", "Mg", "Cl")


def water_activity_mole_fraction(molality: dict) -> float:
    """Water activity of a chloride brine as the mole fraction of water.

        a_w = x_w = N_w / (N_w + sum_i m_i),   N_w = 55.508 mol/kg

    The rule of Ziabakhsh-Ganji and Kooi (2012), used for every salt other
    than NaCl; the sum runs over every dissolved ion.

    Args:
        molality: ion -> molality, mol/kg water.

    Returns:
        a_w.

    Raises:
        ValueError: the sum of the molalities is not finite or is negative.
    """
    total = sum(float(v) for v in molality.values())
    if not math.isfinite(total) or total < 0.0:
        raise ValueError(f"invalid ion molalities {molality!r}")
    return MOL_WATER_PER_KG / (MOL_WATER_PER_KG + total)


def ln_gamma_chloride(T_K: float, P_Pa: float, molality: dict,
                      salt: parameters.SaltCoefficients, pressure_unit: str = "bar") -> float:
    """ln of the activity coefficient of the dissolved gas in a chloride brine.

        ln gamma_g = 2 lambda_g (m_Na + m_K + 2 m_Ca + 2 m_Mg)
                     + zeta_g m_Cl (m_Na + m_K + m_Ca + m_Mg)

    (Ziabakhsh-Ganji and Kooi 2012 Eq. 28), with the NaCl coefficients of the
    gas. For a pure NaCl brine it equals ln_gamma_nacl.

    Args:
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        molality: ion -> molality, mol/kg water; keys among CHLORIDE_IONS,
            missing ions count as 0.
        salt: the gas's salt coefficients.
        pressure_unit: unit of P inside Par(T, P), see par_TP.

    Returns:
        ln gamma_g (exactly 0.0 in pure water).
    """
    m_Na = molality.get("Na", 0.0)
    m_K = molality.get("K", 0.0)
    m_Ca = molality.get("Ca", 0.0)
    m_Mg = molality.get("Mg", 0.0)
    m_Cl = molality.get("Cl", 0.0)
    if m_Na == m_K == m_Ca == m_Mg == m_Cl == 0.0:
        return 0.0
    lam_TP = par_TP(T_K, P_Pa, salt.lambda_c, pressure_unit)
    zeta_TP = par_TP(T_K, P_Pa, salt.zeta_c, pressure_unit)
    m_charge = m_Na + 2.0 * m_Ca + m_K + 2.0 * m_Mg
    m_cation = m_Na + m_K + m_Mg + m_Ca
    return float(2.0 * lam_TP * m_charge + zeta_TP * m_Cl * m_cation)


def check_chloride_brine(molality: dict) -> dict:
    """Check the ion vector of a brine for the other-salt prediction.

    Args:
        molality: ion -> molality, mol/kg water.

    Returns:
        the nonzero ions, ion -> molality as float.

    Raises:
        ValueError: an ion outside CHLORIDE_IONS, no chloride, or no K, Ca or
            Mg (NaCl brine and pure water go through ``solve``).
    """
    mol = {k: float(v) for k, v in molality.items() if float(v) != 0.0}
    unknown = sorted(set(mol) - set(CHLORIDE_IONS))
    if unknown:
        raise ValueError(f"ions {unknown} are outside the chloride set; allowed: {list(CHLORIDE_IONS)}")
    if not any(mol.get(c, 0.0) > 0.0 for c in ("K", "Ca", "Mg")):
        raise ValueError("a brine with no K, Ca or Mg is NaCl brine or pure water: use solve()")
    if mol.get("Cl", 0.0) <= 0.0:
        raise ValueError("no chloride in the brine")
    return mol


def solubility_other_salt(gas: str, T_K: float, P_Pa: float, molality: dict,
                          coefficients_dir: str | Path | None = None) -> tuple[float, float]:
    """Solubility of one gas in a brine of KCl, CaCl2, MgCl2 or a chloride mixture.

    The model fitted on NaCl brine is applied unchanged, with no refit: the
    salt term takes the gas's NaCl coefficients with the full ion vector
    (ln_gamma_chloride), and the water side takes the mole-fraction water
    activity (water_activity_mole_fraction) in place of the NaCl value.
    The solubility is reported on the stable root. No limits are checked: a
    brine other than NaCl lies outside what the model was fitted on, and the
    result is a prediction.

    Args:
        gas: one of parameters.GASES.
        T_K: temperature, K.
        P_Pa: pressure, Pa.
        molality: ion -> molality, mol/kg water; keys among CHLORIDE_IONS,
            with Cl and at least one of K, Ca, Mg above zero.
        coefficients_dir: coefficient folder; None uses ``published/``.

    Returns:
        (m_gas, a_w): dissolved-gas molality (mol/kg water) and the water
        activity used.

    Raises:
        ValueError: an ion outside CHLORIDE_IONS, no chloride, or a brine with
            no K, Ca or Mg (NaCl brine and pure water go through ``solve``).
        SolutionFailure: the state cannot be solved (for example T at or above
            the critical temperature of water).
    """
    gas = parameters.gas_name(gas)
    mol = check_chloride_brine(molality)
    coeffs = parameters.load_coefficients(coefficients_dir)
    a_w = water_activity_mole_fraction(mol)
    ln_g = ln_gamma_chloride(T_K, P_Pa, mol, coeffs.salt[gas])
    m_cation = sum(mol.get(c, 0.0) for c in ("Na", "K", "Ca", "Mg"))
    m_gas, _y_w, _fresh = solve_brine_state(coeffs.components[gas], coeffs.components[parameters.WATER],
                                            coeffs.freshwater[gas], T_K, P_Pa, ln_g, m_cation,
                                            root="stable", water_activity=a_w)
    return m_gas, a_w
