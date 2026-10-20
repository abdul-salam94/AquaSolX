"""
Fitting the model to the measured data
======================================

Scope: the two fits behind the published coefficients.

1. The fresh-water fit of one gas (Henry constant eta, tau, beta, Gamma and
   the Peng-Robinson interaction parameter k_ij), a five-step fit that
   alternates between the two kinds of fresh-water data:
       step 1  k_ij from the water content of the gas-rich phase, with B = 0
               (the water content alone, before any Henry constant exists)
       step 2  Henry constant from the gas solubility, k_ij of step 1 fixed
       step 3  k_ij from the water content, Henry constant of step 2 fixed
       step 4  Henry constant from the gas solubility, k_ij of step 3 fixed
       step 5  k_ij from the water content, Henry constant of step 4 fixed
   The fitted pair is (Henry constant of step 4, k_ij of step 3). Step 5 is a
   check: the pair is accepted only if refitting k_ij once more moves the
   predictions by less than set limits (the settling check below), and only
   if the water-content fixed point of the model is well behaved at every
   solubility data point with that pair (the fixed-point check below).
   Each step runs from the same 52 fixed starting points: four anchors and
   48 points of an unscrambled Sobol sequence, in scaled coordinates
   z = -1..1 across each parameter's bounds. Each start stops after a set
   number of evaluations (START_EVALUATION_LIMITS), the same on every
   computer. A step is accepted only if a
   second start lands on the best start's point (the agreement rule).
   Gamma mode "zero" fits eta, tau, beta with Gamma = 0; mode "fitted" fits
   all four.

2. The salt fit of one gas: the coefficients of the salt term
       ln gamma_g = 2 lambda_g m + zeta_g m^2,
       lambda_g, zeta_g = Par(T, P) = c1 + c2 T + c3/T + c4 P + ... + c10 P/T^2
   in one of the five shapes of the paper (which of c1..c10 are free), with
   the fresh-water constants of the gas held fixed. The starting points are
   the coefficients of a given coefficient folder (the published ones by
   default; on another shape, the same coefficients restricted to that
   shape's terms) followed by seeded random starts.

Both fits minimise unweighted log residuals, ln(model) - ln(measured), with
scipy.optimize.least_squares (trust-region reflective method). A fresh-water
data point the model cannot solve counts as a residual of 50; a salt-water
data point the model cannot solve stops that start. The pure-water terms of
each data point (density, fugacity) do not depend on any fitted coefficient,
so each fit computes them once per (T, P) and reuses them
(build_water_terms_cache); the results are the same without it.

Choosing the Gamma mode and the salt shape (the held-out tests) is not done
here: the fits of every mode and shape are returned, and the choice is made
from them.

References:
    Ziabakhsh-Ganji, Z., Kooi, H., 2012. Int. J. Greenh. Gas Control 11, 21-34
        (the model this work extends, and the terms of salt shape 5).
    Akinfiev, N.N., Diamond, L.W., 2003. Geochim. Cosmochim. Acta 67, 613-629
        (the Henry-constant equation).
"""

from __future__ import annotations

import csv
import math
import shutil
from collections.abc import Callable, Sequence
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import qmc

from . import equation_of_state as eos
from . import freshwater_model as fw
from . import parameters
from . import salt_model as sm
from . import scoring
from .comparison import ziabakhsh_ganji_kooi_2012 as zg2012


# =============================================================================
# Constants: fresh-water fit
# =============================================================================

#: The two Gamma modes, named as in the Gamma_mode column of the coefficient files.
GAMMA_MODES = ("zero", "fitted")
HENRY_NAMES = ("eta", "tau", "beta", "Gamma")
#: Bounds of the fresh-water parameters (Henry-constant units, see parameters.py).
HENRY_LOWER = (-2.0, -20.0, -10.0, -0.005)
HENRY_UPPER = (2.0, 10.0, 20.0, 0.005)
KIJ_LOWER = (-1.0,)
KIJ_UPPER = (2.0,)

#: least_squares settings of every fresh-water step (in the scaled coordinates z).
FRESHWATER_OPTIMIZER = {
    "method": "trf",
    "jac": "2-point",
    "x_scale": 1.0,
    "loss": "linear",
    "ftol": 1.0e-12,
    "xtol": 1.0e-12,
    "gtol": 1.0e-12,
    "max_nfev": 1000,
}
#: Number of fixed starting points of every fresh-water step.
N_FRESHWATER_STARTS = 52
#: Evaluations of the step's error (every call, the derivative ones included)
#: one start may make, per fit step; a start that needs more stops there and is
#: recorded as not converged. The same on every computer and every step: 400.
#: Every start the paper's fits finished made at most 335 evaluations, so 400
#: stops only one slow starting guess for CO2 (Gamma zero, start 14, steps 2
#: and 4), which the paper's fits stopped after 900 s and which never wins.
START_EVALUATION_LIMITS = {1: 400, 2: 400, 3: 400, 4: 400, 5: 400}
#: Residual given to a fresh-water data point the model cannot solve.
FAILED_POINT_RESIDUAL = 50.0

#: Agreement rule: a second converged start within this relative cost of the best ...
AGREEMENT_COST_RTOL = 1.0e-8
#: ... and within this largest difference in scaled coordinates.
AGREEMENT_Z_ATOL = 1.0e-4

#: Fixed-point check: plain substitutions allowed for the reference solution,
#: its stopping rule, and the two limits (contraction rate, relative error).
REFERENCE_MAX_ITERATIONS = 1000
REFERENCE_RTOL = 1.0e-13
MAX_CONTRACTION_RATE = 0.6
MAX_FIXED_POINT_RELATIVE_ERROR = 0.02

#: Settling check limits (step 5 against steps 2-4).
SETTLE_KIJ_ABS = 0.001              # k_ij move limit: max(0.001, 0.01 |k_ij|)
SETTLE_KIJ_REL = 0.01
SETTLE_AAD_PP = 0.1                 # solubility AAD move, percentage points
SETTLE_WATER_CONTENT_REL = 0.005    # largest water-content prediction move
SETTLE_SOLUBILITY_REL = 0.01        # largest solubility prediction move
SETTLE_SSR_REL = 0.005              # relative move of the solubility sum of squares


# =============================================================================
# Constants: salt fit
# =============================================================================

#: least_squares settings of every salt fit (unscaled coefficients, no bounds).
SALT_OPTIMIZER = {"method": "trf", "ftol": 1.0e-12, "xtol": 1.0e-12, "gtol": 1.0e-12, "max_nfev": 2000}
#: Starts per salt fit: the coefficient-folder start plus seeded random starts.
DEFAULT_SALT_STARTS = 10
#: Random salt starts: seed, and the half-width of the term contribution drawn
#: for each free coefficient at the reference state below (divided by the
#: coefficient's basis value there, so every term starts on a similar scale).
RANDOM_START_SEED = 20261004
RANDOM_START_HALF_WIDTH = 0.2
RANDOM_START_REFERENCE_T_K = 298.15
RANDOM_START_REFERENCE_P_PA = 1.0e7
#: Number of the lowest start costs listed in a salt fit's start summary.
N_BEST_COSTS_REPORTED = 5

#: The four shared salt shapes: (free lambda terms, free zeta terms), as
#: zero-based indices of c1..c10.
_SHAPES_1_TO_4 = {
    1: ((0,), ()),
    2: ((0,), (0,)),
    3: ((0, 1, 2), (0,)),
    4: ((0, 1, 2, 3, 5), (0,)),
}
#: Gases whose salt-water data lie near 1 atm only: the pressure terms of
#: shapes 4 and 5 cannot be fitted from such data, so they stop at shape 3.
LOW_PRESSURE_SALT_GASES = ("C2H6", "C3H8", "n-C4H10")
LOW_PRESSURE_MAX_SHAPE = 3


# =============================================================================
# Errors
# =============================================================================

class FitError(RuntimeError):
    """A fit that cannot give an accepted result (the message says why)."""


class SaltPointFailure(RuntimeError):
    """The model cannot solve one salt-water data point (``index`` in the fit rows)."""

    def __init__(self, index: int, detail: str = ""):
        self.index = int(index)
        super().__init__(f"salt-water data point {index}: {detail}")


# =============================================================================
# Fresh-water residuals
# =============================================================================

def solubility_residuals(gas: eos.Component, water: eos.Component,
                         constants: fw.FreshwaterConstants, points: Sequence[tuple], *,
                         water_terms_cache: dict | None = None) -> np.ndarray:
    """ln(m_model) - ln(m_measured) at every fresh-water solubility data point.

    Args:
        gas, water: critical properties.
        constants: fresh-water constants.
        points: (T_K, P_Pa, m_gas_mol_per_kg) per data point.
        water_terms_cache: optional per-state cache of the water terms
            (freshwater_model.cached_water_terms); the result does not depend on it.

    Returns:
        the residuals; FAILED_POINT_RESIDUAL where the model cannot solve.
    """
    values = np.empty(len(points), dtype=float)
    for i, (T_K, P_Pa, m_measured) in enumerate(points):
        try:
            m_model, _, _ = fw.solve_state(gas, water, constants, T_K, P_Pa, root="stable",
                                           water_terms_cache=water_terms_cache)
            values[i] = math.log(m_model) - math.log(m_measured)
        except fw.SolutionFailure:
            values[i] = FAILED_POINT_RESIDUAL
    return values


def water_content_residuals(gas: eos.Component, water: eos.Component,
                            constants: fw.FreshwaterConstants, points: Sequence[tuple],
                            fixed_B: float | None = None, *,
                            water_terms_cache: dict | None = None) -> np.ndarray:
    """ln(y_w model) - ln(y_w measured) at every water-content data point (vapour root).

    Args:
        gas, water: critical properties.
        constants: fresh-water constants (only k_ij is used when fixed_B is given).
        points: (T_K, P_Pa, y_water) per data point.
        fixed_B: B of the water-content map; None computes it from the Henry constant.
        water_terms_cache: optional per-state cache of the water terms; the
            result does not depend on it.

    Returns:
        the residuals; FAILED_POINT_RESIDUAL where the model cannot solve.
    """
    values = np.empty(len(points), dtype=float)
    for i, (T_K, P_Pa, y_measured) in enumerate(points):
        try:
            _, y_model, _ = fw.solve_state(gas, water, constants, T_K, P_Pa,
                                           fixed_B=fixed_B, root="vapour",
                                           water_terms_cache=water_terms_cache)
            values[i] = math.log(y_model) - math.log(y_measured)
        except fw.SolutionFailure:
            values[i] = FAILED_POINT_RESIDUAL
    return values


def build_water_terms_cache(water: eos.Component, points: Sequence[tuple]) -> dict:
    """A per-state cache of the water terms at every data point's (T_K, P_Pa).

    The water terms do not depend on any fitted coefficient, so one fit
    computes them once per state (freshwater_model.cached_water_terms). A
    state whose water terms cannot be computed is left out; every evaluation
    there then fails as it would without a cache.

    Args:
        water: critical properties of water.
        points: data points whose first two entries are T_K and P_Pa.

    Returns:
        dict (T_K, P_Pa) -> water terms.
    """
    cache: dict = {}
    for point in points:
        try:
            fw.cached_water_terms(point[0], point[1], water, cache)
        except fw.SolutionFailure:
            pass
    return cache


def step_residuals(step: int, theta: Sequence[float], fixed: Sequence[float],
                   gas: eos.Component, water: eos.Component,
                   solubility_points: Sequence[tuple], water_points: Sequence[tuple], *,
                   water_terms_cache: dict | None = None) -> np.ndarray:
    """Residuals of one step of the five-step fit at the parameters ``theta``.

    Args:
        step: 1..5.
        theta: the step's free parameters (k_ij for steps 1, 3, 5; eta, tau,
            beta and, in Gamma mode "fitted", Gamma for steps 2 and 4).
        fixed: the values held fixed (none for step 1; k_ij for steps 2 and 4;
            eta, tau, beta, Gamma for steps 3 and 5).
        gas, water: critical properties.
        solubility_points, water_points: the fit data.
        water_terms_cache: optional per-state cache of the water terms; the
            result does not depend on it.

    Returns:
        the residual vector.
    """
    theta = tuple(map(float, theta))
    cache = water_terms_cache
    if step == 1:
        constants = fw.FreshwaterConstants(0.0, 0.0, 0.0, 0.0, theta[0])
        return water_content_residuals(gas, water, constants, water_points, fixed_B=0.0,
                                       water_terms_cache=cache)
    if step in (2, 4):
        henry = theta + (0.0,) if len(theta) == 3 else theta
        constants = fw.FreshwaterConstants(*henry, float(fixed[0]))
        return solubility_residuals(gas, water, constants, solubility_points, water_terms_cache=cache)
    if step in (3, 5):
        constants = fw.FreshwaterConstants(*map(float, fixed), theta[0])
        return water_content_residuals(gas, water, constants, water_points, water_terms_cache=cache)
    raise ValueError(f"step must be one of [1, 2, 3, 4, 5]; got {step!r}")


# =============================================================================
# Fresh-water starting points
# =============================================================================

def freshwater_starts(n_params: int) -> np.ndarray:
    """The 52 fixed starting points of a fresh-water step, in scaled coordinates.

    Four anchors (all 0; all 0.5; all -0.5; 0 with the last coordinate 0.5),
    then an unscrambled Sobol sequence of 64 points shifted by -0.5, without
    its first point (equal to the third anchor), first 48 points. The same
    points serve every gas.

    Args:
        n_params: number of free parameters of the step (1, 3 or 4).

    Returns:
        array (52, n_params).
    """
    if int(n_params) != n_params or n_params < 1:
        raise ValueError(f"n_params must be a positive integer; got {n_params!r}")
    n_params = int(n_params)
    anchors = np.vstack((
        np.zeros(n_params),
        np.full(n_params, 0.5),
        np.full(n_params, -0.5),
        np.r_[np.zeros(n_params - 1), 0.5],
    ))
    centred = qmc.Sobol(d=n_params, scramble=False).random_base2(m=6) - 0.5
    if np.array_equal(centred[0], anchors[2]):
        centred = centred[1:]
    return np.vstack((anchors, centred[:N_FRESHWATER_STARTS - len(anchors)]))


def to_physical(z: Sequence[float], lower: Sequence[float], upper: Sequence[float]) -> np.ndarray:
    """Scaled coordinates z (-1..1) to parameter values inside [lower, upper]."""
    z = np.asarray(z, dtype=float)
    lower = np.asarray(lower, dtype=float)
    upper = np.asarray(upper, dtype=float)
    return lower + (z + 1.0) * (upper - lower) / 2.0


def to_scaled(theta: Sequence[float], lower: Sequence[float], upper: Sequence[float]) -> np.ndarray:
    """Parameter values to scaled coordinates z (the inverse of to_physical)."""
    theta = np.asarray(theta, dtype=float)
    lower = np.asarray(lower, dtype=float)
    upper = np.asarray(upper, dtype=float)
    return 2.0 * (theta - lower) / (upper - lower) - 1.0


# =============================================================================
# One fresh-water start and the agreement rule
# =============================================================================

class _StartEvaluationLimit(Exception):
    def __init__(self, evaluations: int):
        self.evaluations = int(evaluations)
        super().__init__(f"start stopped after {self.evaluations} evaluations (the limit)")


def run_freshwater_start(objective_z: Callable, start_z: Sequence[float], n_params: int,
                         evaluation_limit: int) -> dict:
    """Run least_squares from one start inside the scaled box [-1, 1].

    Args:
        objective_z: residual function of the scaled coordinates.
        start_z: the start.
        n_params: number of free parameters.
        evaluation_limit: the most calls of objective_z the start may make
            (START_EVALUATION_LIMITS of its step); the same on every computer.

    Returns:
        a record: start_z, landing_z, converged, evaluation_limited, cost
        (half the sum of squares at the landing), nfev (least_squares' own
        count, without the derivative calls; for a stopped start the
        evaluations made), evaluations (every call), status, message.
        A start is converged only if least_squares reports success with a
        tolerance status and stayed below max_nfev; a start that needs more
        than evaluation_limit calls stops there and is recorded at its start
        point, not converged.
    """
    state = {"evaluations": 0}

    def counted(z):
        if state["evaluations"] >= evaluation_limit:
            raise _StartEvaluationLimit(state["evaluations"])
        state["evaluations"] += 1
        return objective_z(z)

    bounds = (-np.ones(n_params), np.ones(n_params))
    try:
        result = least_squares(counted, start_z, bounds=bounds, **FRESHWATER_OPTIMIZER)
    except _StartEvaluationLimit as stop:
        landing = np.asarray(start_z, dtype=float)
        residual = objective_z(landing)
        return {"start_z": landing.tolist(), "landing_z": landing.tolist(), "converged": False,
                "evaluation_limited": True, "cost": 0.5 * float(np.dot(residual, residual)),
                "nfev": stop.evaluations, "evaluations": stop.evaluations, "status": None, "message": str(stop)}
    residual = objective_z(result.x)
    converged = bool(result.success and result.status != 0
                     and int(result.nfev) < FRESHWATER_OPTIMIZER["max_nfev"])
    return {"start_z": np.asarray(start_z, dtype=float).tolist(),
            "landing_z": np.asarray(result.x, dtype=float).tolist(), "converged": converged,
            "evaluation_limited": False, "cost": 0.5 * float(np.dot(residual, residual)),
            "nfev": int(result.nfev), "evaluations": state["evaluations"], "status": int(result.status),
            "message": str(result.message)}


def agreement(records: Sequence[dict]) -> tuple[dict | None, dict]:
    """The best converged start and whether a second start agrees with it.

    Best = lowest cost among converged starts (ties to the lower start
    index). Agreement = at least one other converged start whose cost is
    within AGREEMENT_COST_RTOL * max(1, best cost) of the best and whose
    landing is within AGREEMENT_Z_ATOL of the best in every scaled coordinate.

    Args:
        records: start records with start_index, converged, cost, landing_z.

    Returns:
        (best record or None, {"agreement", "agreeing_start_indices"}).
    """
    eligible = [r for r in records if r["converged"]]
    best = min(eligible, key=lambda r: (r["cost"], r["start_index"])) if eligible else None
    agreeing = []
    if best is not None:
        threshold = AGREEMENT_COST_RTOL * max(1.0, best["cost"])
        best_z = np.asarray(best["landing_z"], dtype=float)
        agreeing = [r for r in eligible
                    if r is not best and abs(r["cost"] - best["cost"]) <= threshold
                    and float(np.max(np.abs(np.asarray(r["landing_z"], dtype=float) - best_z)))
                    <= AGREEMENT_Z_ATOL]
    return best, {"agreement": bool(agreeing),
                  "agreeing_start_indices": [r["start_index"] for r in agreeing]}


# =============================================================================
# One fresh-water step (52 starts, optionally on several worker processes)
# =============================================================================

#: The data of the fresh-water step being fitted, in this process (one worker
#: process each, or this process when workers = 1). It holds the water-terms
#: cache of the fit; _init_freshwater_worker replaces everything, so the cache
#: lives for one fit_freshwater call (one gas, one Gamma mode) at most.
_WORKER_DATA: dict = {}


def _init_freshwater_worker(gas, water, solubility_points, water_points, water_terms_cache=None) -> None:
    _WORKER_DATA.clear()
    _WORKER_DATA.update(gas=gas, water=water, solubility_points=solubility_points,
                        water_points=water_points,
                        water_terms_cache={} if water_terms_cache is None else water_terms_cache)


def _freshwater_start_task(step: int, fixed: tuple, lower: tuple, upper: tuple,
                           start_index: int, start_z: np.ndarray) -> dict:
    d = _WORKER_DATA
    record = run_freshwater_start(
        partial(_scaled_step_residuals, step, fixed, lower, upper, d["gas"], d["water"],
                d["solubility_points"], d["water_points"], d["water_terms_cache"]),
        start_z, len(lower), START_EVALUATION_LIMITS[step])
    record["start_index"] = start_index
    return record


def _scaled_step_residuals(step, fixed, lower, upper, gas, water, solubility_points, water_points,
                           water_terms_cache, z):
    return step_residuals(step, to_physical(z, lower, upper), fixed, gas, water,
                          solubility_points, water_points, water_terms_cache=water_terms_cache)


def fit_step(step: int, names: Sequence[str], lower: Sequence[float], upper: Sequence[float],
             fixed: Sequence[float], gas: eos.Component, water: eos.Component,
             solubility_points: Sequence[tuple], water_points: Sequence[tuple],
             workers: int = 1, water_terms_cache: dict | None = None) -> dict:
    """Fit one step from the 52 fixed starts and apply the agreement rule.

    Args:
        step: 1..5.
        names: the free parameters' names.
        lower, upper: their bounds.
        fixed: the fixed values (see step_residuals).
        gas, water: critical properties.
        solubility_points, water_points: the fit data.
        workers: worker processes (1 = this process); the result does not depend on it.
        water_terms_cache: per-state cache of the water terms shared by the
            steps of one fit (None: a new cache for this step). Worker
            processes each start from a copy. The result does not depend on it.

    Returns:
        {"step", "parameters", "bounds", "starts" (records in start order),
         "best" (record with "values"), "agreement"}.

    Raises:
        FitError: no second start agrees with the best one.
    """
    if workers < 1:
        raise ValueError("workers must be at least 1")
    lower, upper, fixed = tuple(map(float, lower)), tuple(map(float, upper)), tuple(map(float, fixed))
    starts = freshwater_starts(len(names))
    tasks = [(step, fixed, lower, upper, i, z) for i, z in enumerate(starts, start=1)]
    if water_terms_cache is None:
        water_terms_cache = {}
    if workers == 1:
        _init_freshwater_worker(gas, water, solubility_points, water_points, water_terms_cache)
        try:
            records = [_freshwater_start_task(*t) for t in tasks]
        finally:
            _WORKER_DATA.clear()
    else:
        with ProcessPoolExecutor(max_workers=min(workers, len(tasks)), initializer=_init_freshwater_worker,
                                 initargs=(gas, water, solubility_points, water_points,
                                           water_terms_cache)) as pool:
            records = [f.result() for f in [pool.submit(_freshwater_start_task, *t) for t in tasks]]
    best, agree = agreement(records)
    if best is None or not agree["agreement"]:
        raise FitError(f"step {step}: no second start agrees with the best start "
                       f"(converged starts: {sum(r['converged'] for r in records)} of {len(records)})")
    best = dict(best)
    best["values"] = dict(zip(names, map(float, to_physical(best["landing_z"], lower, upper)), strict=True))
    return {"step": step, "parameters": list(names),
            "bounds": {n: [lo, hi] for n, lo, hi in zip(names, lower, upper, strict=True)},
            "starts": records, "best": best, "agreement": agree}


# =============================================================================
# Fixed-point check of a fitted pair
# =============================================================================

def check_fixed_point(mapping: Callable) -> dict:
    """Check the water-content fixed point of the model at one state.

    The reference solution is plain substitution from y = 0 until
    |F(y) - y| <= REFERENCE_RTOL max(1, |F(y)|) (at most
    REFERENCE_MAX_ITERATIONS). The state passes if the model's own solver
    (freshwater_model.solve_fixed_point) converges, lands within
    MAX_FIXED_POINT_RELATIVE_ERROR of the reference, both lie in (0, 1), and
    the map contracts there (|dF/dy| <= MAX_CONTRACTION_RATE, central
    difference).

    Args:
        mapping: y -> (F(y), auxiliary) at one state.

    Returns:
        {"passed", "checks", "contraction_rate", "relative_error", "failure"}.
    """
    checks = dict.fromkeys(("contraction", "relative_error", "unit_interval", "solver_converged",
                            "reference_converged"), False)
    record = {"checks": checks, "contraction_rate": None, "relative_error": None, "failure": None}

    def value(y):
        return float(mapping(float(y))[0])

    try:
        current, converged = 0.0, False
        for _ in range(REFERENCE_MAX_ITERATIONS):
            updated = value(current)
            if abs(updated - current) <= REFERENCE_RTOL * max(1.0, abs(updated)):
                current, converged = updated, True
                break
            current = updated
        reference = current
        try:
            loop = fw.solve_fixed_point(mapping)
            solver_y, solver_converged = (float(loop.y_w) if loop.converged else math.nan), bool(loop.converged)
        except Exception:  # the check records any solver failure as a failed state
            solver_y, solver_converged = math.nan, False
        step = max(1.0e-8, abs(reference) * 1.0e-5)
        lo = max(0.0, reference - step)
        hi = min(1.0 - np.finfo(float).eps, reference + step)
        contraction = abs((value(hi) - value(lo)) / (hi - lo))
        relative_error = (math.inf if reference == 0.0 or not math.isfinite(solver_y)
                          else abs(solver_y - reference) / abs(reference))
        checks.update(
            contraction=contraction <= MAX_CONTRACTION_RATE,
            relative_error=math.isfinite(relative_error) and relative_error <= MAX_FIXED_POINT_RELATIVE_ERROR,
            unit_interval=all(math.isfinite(y) and 0.0 < y < 1.0 for y in (solver_y, reference)),
            solver_converged=solver_converged,
            reference_converged=converged,
        )
        record.update(contraction_rate=contraction, relative_error=relative_error)
    except (fw.SolutionFailure, ArithmeticError, ValueError) as exc:
        record["failure"] = f"{type(exc).__name__}: {exc}"
    record["passed"] = all(checks.values())
    return record


def fixed_point_check(gas: eos.Component, water: eos.Component, constants: fw.FreshwaterConstants,
                      points: Sequence[tuple], *, water_terms_cache: dict | None = None) -> dict:
    """Run check_fixed_point at every solubility data point for one fitted pair.

    Returns:
        {"passed", "n_points", "n_failed", "failed_points" (indices),
         "largest_contraction_rate", "largest_relative_error"}.
    """
    if not points:
        raise ValueError("the fixed-point check needs at least one data point")
    records = []
    for T_K, P_Pa, _m in points:
        try:
            mapping, _ = fw.water_content_map(gas, water, constants, T_K, P_Pa, fixed_B=None, root="stable",
                                              water_terms_cache=water_terms_cache)
            records.append(check_fixed_point(mapping))
        except fw.SolutionFailure as exc:
            records.append({"passed": False, "contraction_rate": None, "relative_error": None,
                            "failure": str(exc)})
    failed = [i for i, r in enumerate(records) if not r["passed"]]
    rates = [r["contraction_rate"] for r in records if r["contraction_rate"] is not None]
    errors = [r["relative_error"] for r in records if r["relative_error"] is not None]
    return {"passed": not failed, "n_points": len(records), "n_failed": len(failed), "failed_points": failed,
            "largest_contraction_rate": max(rates, default=None),
            "largest_relative_error": max(errors, default=None)}


# =============================================================================
# Settling check (step 5 against steps 2-4)
# =============================================================================

def _within(value: float, limit: float) -> bool:
    value = abs(float(value))
    return value <= limit or math.isclose(value, limit, rel_tol=1.0e-14, abs_tol=1.0e-15)


def _largest_move(before: dict, after: dict) -> float:
    moves = []
    for key in sorted(set(before) | set(after)):
        if key not in before or key not in after or before[key] == 0.0:
            return math.inf
        moves.append(abs(after[key] / before[key] - 1.0))
    return max(moves, default=0.0)


def settling_check(kij3: float, kij5: float, solubility2: dict, solubility4: dict,
                   water3: dict, water5: dict, any_failed_point: bool = False) -> dict:
    """Does the fitted pair stay put when k_ij is refitted once more (step 5)?

    Six checks, all must hold:
      k_ij:          |k_ij(5) - k_ij(3)| <= max(SETTLE_KIJ_ABS, SETTLE_KIJ_REL |k_ij(3)|)
      AAD:           solubility AAD of step 4 vs step 2 within SETTLE_AAD_PP points
      water content: largest relative move of a prediction, step 5 vs step 3 <= SETTLE_WATER_CONTENT_REL
      solubility:    largest relative move of a prediction, step 4 vs step 2 <= SETTLE_SOLUBILITY_REL
      SSR:           relative move of the solubility sum of squares, step 4 vs step 2 <= SETTLE_SSR_REL
      no point:      no data point failed to solve in any of the four evaluations

    Args:
        kij3, kij5: k_ij of steps 3 and 5.
        solubility2, solubility4: solubility summaries (solubility_summary) at
            the step-2 constants (Henry 2, k_ij 1) and the fitted pair.
        water3, water5: water-content summaries at the fitted pair and at
            (Henry 4, k_ij 5).
        any_failed_point: a data point failed in one of the four summaries.

    Returns:
        {"passed", "checks", and the measured moves}.
    """
    kij_limit = max(SETTLE_KIJ_ABS, SETTLE_KIJ_REL * abs(float(kij3)))
    aad_move = abs(float(solubility4["aad_pct"]) - float(solubility2["aad_pct"]))
    ssr2, ssr4 = float(solubility2["ssr"]), float(solubility4["ssr"])
    ssr_move = math.inf if ssr2 == 0.0 else abs(ssr4 / ssr2 - 1.0)
    solubility_move = _largest_move(solubility2["predictions"], solubility4["predictions"])
    water_move = _largest_move(water3["predictions"], water5["predictions"])
    checks = {
        "kij": _within(float(kij5) - float(kij3), kij_limit),
        "aad": _within(aad_move, SETTLE_AAD_PP),
        "water_content": _within(water_move, SETTLE_WATER_CONTENT_REL),
        "solubility": _within(solubility_move, SETTLE_SOLUBILITY_REL),
        "ssr": _within(ssr_move, SETTLE_SSR_REL),
        "no_failed_point": not any_failed_point,
    }
    return {"passed": all(checks.values()), "checks": checks, "kij_limit": kij_limit,
            "kij_move": abs(float(kij5) - float(kij3)), "aad_move_pp": aad_move,
            "largest_water_content_move": water_move, "largest_solubility_move": solubility_move,
            "ssr_relative_move": ssr_move}


# =============================================================================
# Fresh-water summaries
# =============================================================================

def _summary(predicted: dict, measured: dict, n_points: int) -> dict:
    rel = np.asarray([predicted[i] / measured[i] - 1.0 for i in sorted(predicted)], dtype=float)
    finite = len(rel) > 0
    return {
        "aad_pct": float(np.mean(np.abs(rel)) * 100.0) if finite else None,
        "median_abs_deviation_pct": float(np.median(np.abs(rel)) * 100.0) if finite else None,
        "bias_pct": float(np.mean(rel) * 100.0) if finite else None,
        "n_points": n_points,
        "failed_points": [i for i in range(n_points) if i not in predicted],
        "predictions": predicted,
    }


def solubility_summary(gas: eos.Component, water: eos.Component, constants: fw.FreshwaterConstants,
                       points: Sequence[tuple], *, water_terms_cache: dict | None = None) -> dict:
    """AAD, median, bias and sum of squared log residuals of the solubility fit data.

    Returns:
        {"aad_pct", "median_abs_deviation_pct", "bias_pct", "ssr", "n_points",
         "failed_points", "predictions" (index -> m_model)}; a failed point
        adds FAILED_POINT_RESIDUAL^2 to ssr.
    """
    predicted, measured = {}, {}
    for i, (T_K, P_Pa, m_measured) in enumerate(points):
        try:
            m_model, _, _ = fw.solve_state(gas, water, constants, T_K, P_Pa, root="stable",
                                           water_terms_cache=water_terms_cache)
        except fw.SolutionFailure:
            continue
        predicted[i], measured[i] = m_model, m_measured
    log_residuals = [math.log(predicted[i]) - math.log(measured[i]) for i in predicted]
    ssr = sum(r ** 2 for r in log_residuals) + (len(points) - len(predicted)) * FAILED_POINT_RESIDUAL ** 2
    out = _summary(predicted, measured, len(points))
    out["ssr"] = ssr
    return out


def water_content_summary(gas: eos.Component, water: eos.Component, constants: fw.FreshwaterConstants,
                          points: Sequence[tuple], *, water_terms_cache: dict | None = None) -> dict:
    """AAD, median and bias of the water-content fit data (vapour root).

    Returns:
        {"aad_pct", "median_abs_deviation_pct", "bias_pct", "n_points",
         "failed_points", "predictions" (index -> y_w model)}.
    """
    predicted, measured = {}, {}
    for i, (T_K, P_Pa, y_measured) in enumerate(points):
        try:
            _, y_model, _ = fw.solve_state(gas, water, constants, T_K, P_Pa, root="vapour",
                                           water_terms_cache=water_terms_cache)
        except fw.SolutionFailure:
            continue
        predicted[i], measured[i] = y_model, y_measured
    return _summary(predicted, measured, len(points))


def _without_predictions(summary: dict) -> dict:
    return {k: v for k, v in summary.items() if k != "predictions"}


# =============================================================================
# The five-step fresh-water fit
# =============================================================================

def freshwater_points(gas: str, data_dir=None) -> tuple[list[tuple], list[tuple]]:
    """The fresh-water fit data of one gas, in file order.

    Returns:
        (solubility points (T_K, P_Pa, m_gas), water-content points (T_K, P_Pa, y_water)).

    Raises:
        FitError: no water-content data, or a data point outside the fitted
            range (T above 473.15 K or P above 100 MPa).
    """
    gas = parameters.gas_name(gas)
    solubility = [(r["T_K"], r["P_MPa"] * scoring.PA_PER_MPA, r["m_gas_mol_per_kg"])
                  for r in scoring.load_rows("freshwater_solubility.csv", data_dir)
                  if r["gas"] == gas and r["use"] == "fit"]
    water = [(r["T_K"], r["P_MPa"] * scoring.PA_PER_MPA, r["y_water"])
             for r in scoring.load_rows("water_content.csv", data_dir)
             if r["gas"] == gas and r["use"] == "fit"]
    if not water:
        raise FitError(f"{gas}: no water-content fit data; the five-step fit needs them")
    outside = [p for p in solubility + water
               if p[0] > scoring.CALIBRATION_T_MAX_K or p[1] / scoring.PA_PER_MPA > scoring.CALIBRATION_P_MAX_MPA]
    if outside:
        raise FitError(f"{gas}: {len(outside)} fit data points outside the fitted range")
    return solubility, water


def fit_freshwater(gas: str, gamma_mode: str, coefficients_dir=None, data_dir=None, workers: int = 1,
                   progress: Callable[[str], None] | None = None) -> dict:
    """The five-step fresh-water fit of one gas in one Gamma mode.

    Args:
        gas: one of parameters.GASES.
        gamma_mode: "zero" or "fitted".
        coefficients_dir: folder whose critical properties are used (None: published/).
        data_dir: data folder (None: data/).
        workers: worker processes per step.
        progress: called with a short line after each step (e.g. print).

    Returns:
        {"gas", "Gamma_mode", "constants" (eta, tau, beta, Gamma, kij),
         "steps" (five step records), "step5_kij", "fixed_point_check",
         "settling_check", "settled", "solubility", "water_content",
         "n_solubility_points", "n_water_content_points"}.
        "settled" is False when the settling check fails; the constants are
        then not an accepted fit.

    Raises:
        FitError: a step without agreement, or a failed fixed-point check.
    """
    if gamma_mode not in GAMMA_MODES:
        raise ValueError(f"gamma_mode must be one of {list(GAMMA_MODES)}; got {gamma_mode!r}")
    gas = parameters.gas_name(gas)
    coefficient_set = parameters.load_coefficients(coefficients_dir)
    gas_c, water_c = coefficient_set.components[gas], coefficient_set.components[parameters.WATER]
    sol, wat = freshwater_points(gas, data_dir)
    n_henry = 3 if gamma_mode == "zero" else 4
    henry_names, henry_lower, henry_upper = HENRY_NAMES[:n_henry], HENRY_LOWER[:n_henry], HENRY_UPPER[:n_henry]
    say = progress or (lambda _line: None)
    # The water terms of every data point, computed once for the whole fit
    # (worker processes receive a copy); a point whose water terms fail is left
    # out and fails again wherever it is evaluated, as without the cache.
    cache = build_water_terms_cache(water_c, sol + wat)

    def henry_of(step_record) -> tuple:
        v = step_record["best"]["values"]
        return (v["eta"], v["tau"], v["beta"], 0.0 if gamma_mode == "zero" else v["Gamma"])

    def run(step, names, lower, upper, fixed=()):
        record = fit_step(step, names, lower, upper, fixed, gas_c, water_c, sol, wat, workers,
                          water_terms_cache=cache)
        say(f"{gas} Gamma {gamma_mode}: step {step} done")
        return record

    step1 = run(1, ("kij",), KIJ_LOWER, KIJ_UPPER)
    kij1 = step1["best"]["values"]["kij"]
    step2 = run(2, henry_names, henry_lower, henry_upper, (kij1,))
    henry2 = henry_of(step2)
    step3 = run(3, ("kij",), KIJ_LOWER, KIJ_UPPER, henry2)
    kij3 = step3["best"]["values"]["kij"]
    step4 = run(4, henry_names, henry_lower, henry_upper, (kij3,))
    henry4 = henry_of(step4)
    fitted = fw.FreshwaterConstants(*henry4, kij3)

    fixed_point = fixed_point_check(gas_c, water_c, fitted, sol, water_terms_cache=cache)
    if not fixed_point["passed"]:
        raise FitError(f"{gas} Gamma {gamma_mode}: fixed-point check failed at "
                       f"{fixed_point['n_failed']} of {fixed_point['n_points']} data points")

    step5 = run(5, ("kij",), KIJ_LOWER, KIJ_UPPER, henry4)
    kij5 = step5["best"]["values"]["kij"]

    sol2 = solubility_summary(gas_c, water_c, fw.FreshwaterConstants(*henry2, kij1), sol, water_terms_cache=cache)
    sol4 = solubility_summary(gas_c, water_c, fitted, sol, water_terms_cache=cache)
    wat3 = water_content_summary(gas_c, water_c, fitted, wat, water_terms_cache=cache)
    wat5 = water_content_summary(gas_c, water_c, fw.FreshwaterConstants(*henry4, kij5), wat,
                                 water_terms_cache=cache)
    any_failed = any(s["failed_points"] for s in (sol2, sol4, wat3, wat5))
    settling = settling_check(kij3, kij5, sol2, sol4, wat3, wat5, any_failed)
    return {
        "gas": gas, "Gamma_mode": gamma_mode,
        "constants": dict(zip(HENRY_NAMES + ("kij",), map(float, fitted), strict=True)),
        "steps": [step1, step2, step3, step4, step5],
        "step5_kij": kij5,
        "fixed_point_check": fixed_point,
        "settling_check": settling, "settled": settling["passed"],
        "solubility": _without_predictions(sol4), "water_content": _without_predictions(wat3),
        "n_solubility_points": len(sol), "n_water_content_points": len(wat),
    }


# =============================================================================
# Salt shapes
# =============================================================================

def salt_shapes(gas: str) -> dict[int, tuple[tuple, tuple]]:
    """The salt shapes fitted for one gas: shape -> (free lambda terms, free zeta terms).

    Shapes 1-4 are shared (zero-based indices of c1..c10). Shape 5 holds the
    terms Ziabakhsh-Ganji and Kooi (2012) use for the gas (CO2, CH4, N2, H2S
    only), read from their printed coefficients. C2H6, C3H8 and n-C4H10 stop
    at shape 3 (salt-water data near 1 atm only).

    Args:
        gas: one of parameters.GASES.

    Returns:
        dict in shape order.
    """
    gas = parameters.gas_name(gas)
    shapes = dict(_SHAPES_1_TO_4)
    printed = zg2012.PRINTED.get(gas.lower())
    if printed is not None:
        shapes[5] = (tuple(i for i, c in enumerate(printed["lam"]) if c != 0.0),
                     tuple(i for i, c in enumerate(printed["zeta"]) if c != 0.0))
    if gas in LOW_PRESSURE_SALT_GASES:
        shapes = {k: v for k, v in shapes.items() if k <= LOW_PRESSURE_MAX_SHAPE}
    return shapes


def expand_salt(vector: Sequence[float], shape_terms: tuple) -> parameters.SaltCoefficients:
    """Free coefficients of one shape -> the full ten-term lambda and zeta (others 0).

    Args:
        vector: lambda's free coefficients then zeta's, in term order.
        shape_terms: (free lambda terms, free zeta terms).

    Returns:
        SaltCoefficients (shape 0: the shape number is not carried).
    """
    lam_terms, zeta_terms = shape_terms
    vector = np.asarray(vector, dtype=float)
    if vector.shape != (len(lam_terms) + len(zeta_terms),):
        raise ValueError(f"expected {len(lam_terms) + len(zeta_terms)} coefficients, got {vector.shape}")
    lam, zeta = np.zeros(10), np.zeros(10)
    lam[list(lam_terms)] = vector[:len(lam_terms)]
    zeta[list(zeta_terms)] = vector[len(lam_terms):]
    return parameters.SaltCoefficients(shape=0, lambda_c=tuple(map(float, lam)), zeta_c=tuple(map(float, zeta)))


# =============================================================================
# Salt starting points
# =============================================================================

def _basis_at_reference(index: int) -> float:
    unit = [0.0] * 10
    unit[index] = 1.0
    return float(sm.par_TP(RANDOM_START_REFERENCE_T_K, RANDOM_START_REFERENCE_P_PA, tuple(unit), "bar"))


def random_salt_starts(shape_terms: tuple, count: int) -> list[np.ndarray]:
    """``count`` seeded random starts for one shape.

    Each free coefficient gets a term contribution drawn uniform in
    [-RANDOM_START_HALF_WIDTH, +RANDOM_START_HALF_WIDTH] at the reference state
    (298.15 K, 10 MPa), divided by that coefficient's basis value there.
    """
    lam_terms, zeta_terms = shape_terms
    scale = np.asarray([RANDOM_START_HALF_WIDTH / _basis_at_reference(i) for i in (*lam_terms, *zeta_terms)],
                       dtype=float)
    draws = np.random.default_rng(RANDOM_START_SEED).uniform(-1.0, 1.0, size=(int(count), len(scale)))
    return [row * scale for row in draws]


def salt_starts(gas: str, shape: int, start_salt: parameters.SaltCoefficients,
                n_starts: int = DEFAULT_SALT_STARTS) -> list[np.ndarray]:
    """Starting points of one salt fit: the given coefficients, then random starts.

    Args:
        gas: one of parameters.GASES.
        shape: the shape fitted.
        start_salt: the coefficients to start from (a coefficient folder's
            entry for the gas); on another shape only its terms of that shape are used.
        n_starts: total number of starts (at least 1).

    Returns:
        n_starts vectors (lambda's free coefficients, then zeta's).

    Raises:
        ValueError: n_starts < 1, an unknown shape, or start_salt carrying a
            non-zero coefficient outside its own shape's terms.
    """
    n_starts = int(n_starts)
    if n_starts < 1:
        raise ValueError(f"n_starts must be at least 1; got {n_starts}")
    shapes = salt_shapes(gas)
    for own in (shape, start_salt.shape):
        if own not in shapes:
            raise ValueError(f"{gas}: shape {own} is not one of {list(shapes)}")
    own_lam, own_zeta = shapes[start_salt.shape]
    for family, values, terms in (("lambda", start_salt.lambda_c, own_lam), ("zeta", start_salt.zeta_c, own_zeta)):
        outside = [f"c{i + 1}" for i, v in enumerate(values) if float(v) != 0.0 and i not in terms]
        if outside:
            raise ValueError(f"{gas}: starting {family} {outside} lie outside shape {start_salt.shape}")
    lam_terms, zeta_terms = shapes[shape]
    first = np.asarray([float(start_salt.lambda_c[i]) for i in lam_terms]
                       + [float(start_salt.zeta_c[i]) for i in zeta_terms], dtype=float)
    return [first] + random_salt_starts(shapes[shape], n_starts - 1)


# =============================================================================
# Salt residuals
# =============================================================================

def salt_points(gas: str, gas_c: eos.Component, water_c: eos.Component, constants: fw.FreshwaterConstants,
                data_dir=None) -> list[tuple]:
    """The NaCl-brine fit data of one gas with the parts that do not depend on the salt term.

    The pure-water B of each data point and the brine water activity depend
    only on (T, P, m) and the fresh-water constants, so they are computed once.
    Where either cannot be computed it is None, and every fit start that
    reaches that data point stops (as in predict_salt_points).

    Returns:
        (T_K, P_Pa, m_NaCl, m_gas_measured, B_pure_water, a_w) per data point, in file order.
    """
    gas = parameters.gas_name(gas)
    points = []
    for r in scoring.load_rows("brine_solubility.csv", data_dir):
        if r["gas"] != gas or r["use"] != "fit":
            continue
        T_K, P_Pa, m = r["T_K"], r["P_MPa"] * scoring.PA_PER_MPA, r["m_NaCl_mol_per_kg"]
        try:
            _, _, fresh = fw.solve_state(gas_c, water_c, constants, T_K, P_Pa, fixed_B=None, root="stable")
            B_fresh = float(fresh["B"])
        except fw.SolutionFailure:
            B_fresh = None
        try:
            a_w, _in_range = sm.brine_water_activity(T_K, m, water_c)
        except ValueError:
            a_w = None
        points.append((T_K, P_Pa, m, r["m_gas_mol_per_kg"], B_fresh, a_w))
    return points


def predict_salt_points(gas_c: eos.Component, water_c: eos.Component, constants: fw.FreshwaterConstants,
                        salt: parameters.SaltCoefficients, points: Sequence[tuple], *,
                        water_terms_cache: dict | None = None) -> np.ndarray:
    """Model molality at every brine data point (the brine solve of salt_model, pure-water B reused).

    ``water_terms_cache`` is an optional per-state cache of the water terms
    (build_water_terms_cache); the result does not depend on it.

    Raises:
        SaltPointFailure: the model cannot solve a data point.
    """
    predictions = np.empty(len(points), dtype=float)
    for i, (T_K, P_Pa, m, _m_measured, B_fresh, a_w) in enumerate(points):
        if B_fresh is None or a_w is None:
            raise SaltPointFailure(i, "no pure-water solution or brine water activity")
        try:
            gamma = math.exp(sm.ln_gamma_nacl(T_K, P_Pa, m, salt))
            if not math.isfinite(gamma) or gamma <= 0.0:
                raise ValueError(f"invalid gamma={gamma}")
            _, _, brine = fw.solve_state(gas_c, water_c, constants, T_K, P_Pa, fixed_B=B_fresh / gamma,
                                         root="stable", water_activity=a_w,
                                         water_terms_cache=water_terms_cache)
            x_gas = float(brine["x_gas"])
            if not math.isfinite(x_gas) or not 0.0 < x_gas < 1.0:
                raise ValueError(f"invalid brine x_gas={x_gas}")
            m_gas = sm.MOL_WATER_PER_KG * x_gas / (1.0 - x_gas)
        except (fw.SolutionFailure, ValueError) as exc:
            raise SaltPointFailure(i, str(exc)) from exc
        if not math.isfinite(m_gas) or m_gas <= 0.0:
            raise SaltPointFailure(i, f"invalid prediction {m_gas}")
        predictions[i] = m_gas
    return predictions


def salt_residuals(vector: Sequence[float], shape_terms: tuple, gas_c: eos.Component, water_c: eos.Component,
                   constants: fw.FreshwaterConstants, points: Sequence[tuple], *,
                   water_terms_cache: dict | None = None) -> np.ndarray:
    """ln(m_model) - ln(m_measured) at every brine data point for one shape's free coefficients."""
    predicted = predict_salt_points(gas_c, water_c, constants, expand_salt(vector, shape_terms), points,
                                    water_terms_cache=water_terms_cache)
    measured = np.asarray([p[3] for p in points], dtype=float)
    return np.log(predicted) - np.log(measured)


# =============================================================================
# One salt fit (one gas, one shape)
# =============================================================================

def run_salt_start(residual: Callable, start: Sequence[float]) -> dict:
    """least_squares from one salt start; a data point the model cannot solve stops the start.

    Returns:
        {"start", "landing", "cost", "success", "nfev", "status", "message"}
        (cost None and success False for a stopped start).
    """
    record = {"start": np.asarray(start, dtype=float).tolist()}
    try:
        result = least_squares(residual, start, **SALT_OPTIMIZER)
        landing = residual(result.x)
        record.update(landing=np.asarray(result.x, dtype=float).tolist(),
                      cost=0.5 * float(np.dot(landing, landing)), success=bool(result.success),
                      nfev=int(result.nfev), status=int(result.status), message=str(result.message))
    except SaltPointFailure as exc:
        record.update(landing=None, cost=None, success=False, nfev=None, status=None, message=str(exc))
    return record


def _salt_start_task(shape_terms, gas_c, water_c, constants, points, water_terms_cache, start_index,
                     start) -> dict:
    residual = partial(_salt_residual_of, shape_terms, gas_c, water_c, constants, points, water_terms_cache)
    record = run_salt_start(residual, start)
    record["start_index"] = start_index
    return record


def _salt_residual_of(shape_terms, gas_c, water_c, constants, points, water_terms_cache, vector):
    return salt_residuals(vector, shape_terms, gas_c, water_c, constants, points,
                          water_terms_cache=water_terms_cache)


def fit_salt_shape(gas: str, shape: int, starts: Sequence[np.ndarray], gas_c: eos.Component,
                   water_c: eos.Component, constants: fw.FreshwaterConstants, points: Sequence[tuple],
                   workers: int = 1, water_terms_cache: dict | None = None) -> dict:
    """Fit one salt shape of one gas from every start; keep the lowest cost.

    Args:
        gas: one of parameters.GASES.
        shape: shape number.
        starts: start vectors (salt_starts).
        gas_c, water_c: critical properties.
        constants: the gas's fresh-water constants (held fixed).
        points: salt_points.
        workers: worker processes (1 = this process); the result does not depend on it.
        water_terms_cache: per-state cache of the water terms (None: built
            here from the points). The result does not depend on it.

    Returns:
        {"gas", "shape", "lambda_c", "zeta_c", "cost", "aad_pct", "bias_pct",
         "n_points", "starts" (records), "start_summary"}.

    Raises:
        FitError: every start stopped, or the best landing cannot be solved.
    """
    gas = parameters.gas_name(gas)
    shape_terms = salt_shapes(gas)[shape]
    if water_terms_cache is None:
        water_terms_cache = build_water_terms_cache(water_c, points)
    tasks = [(shape_terms, gas_c, water_c, constants, points, water_terms_cache, i, s)
             for i, s in enumerate(starts, start=1)]
    if int(workers) > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=min(int(workers), len(tasks))) as pool:
            records = [f.result() for f in [pool.submit(_salt_start_task, *t) for t in tasks]]
    else:
        records = [_salt_start_task(*t) for t in tasks]
    eligible = [r for r in records if r["success"] and r["cost"] is not None]
    if not eligible:
        raise FitError(f"{gas} shape {shape}: every start stopped")
    best = min(eligible, key=lambda r: (r["cost"], r["start_index"]))
    salt = expand_salt(best["landing"], shape_terms)
    try:
        predicted = predict_salt_points(gas_c, water_c, constants, salt, points,
                                        water_terms_cache=water_terms_cache)
    except SaltPointFailure as exc:
        raise FitError(f"{gas} shape {shape}: the best landing fails at data point {exc.index}") from exc
    measured = np.asarray([p[3] for p in points], dtype=float)
    rel = predicted / measured - 1.0
    costs = sorted(r["cost"] for r in eligible)[:N_BEST_COSTS_REPORTED]
    return {
        "gas": gas, "shape": shape, "lambda_c": list(salt.lambda_c), "zeta_c": list(salt.zeta_c),
        "cost": float(best["cost"]),
        "aad_pct": float(np.mean(np.abs(rel)) * 100.0), "bias_pct": float(np.mean(rel) * 100.0),
        "n_points": len(points), "starts": records,
        "start_summary": {
            "n_starts": len(records), "n_success": len(eligible), "best_start_index": best["start_index"],
            "best_is_first_start": best["start_index"] == 1, "best_costs": costs,
            "best_costs_relative_spread": (costs[-1] - costs[0]) / max(abs(costs[0]), 1.0e-300),
        },
    }


def fit_salt(gas: str, shapes: Sequence[int] | None = None, coefficients_dir=None, data_dir=None,
             n_starts: int = DEFAULT_SALT_STARTS, workers: int = 1,
             progress: Callable[[str], None] | None = None) -> dict:
    """Fit the salt term of one gas in the given shapes.

    The fresh-water constants and the starting coefficients come from the
    coefficient folder (None: published/).

    Args:
        gas: one of parameters.GASES.
        shapes: shapes to fit; None fits every shape of salt_shapes(gas).
        coefficients_dir: coefficient folder.
        data_dir: data folder (None: data/).
        n_starts: starts per shape (the folder's coefficients first).
        workers: worker processes per shape.
        progress: called with a short line after each shape.

    Returns:
        {"gas", "folder_shape", "n_points", "fits": {shape: fit_salt_shape result}}.
    """
    gas = parameters.gas_name(gas)
    coefficient_set = parameters.load_coefficients(coefficients_dir)
    gas_c, water_c = coefficient_set.components[gas], coefficient_set.components[parameters.WATER]
    constants = coefficient_set.freshwater[gas]
    start_salt = coefficient_set.salt[gas]
    available = salt_shapes(gas)
    shapes = list(available) if shapes is None else [int(s) for s in shapes]
    unknown = [s for s in shapes if s not in available]
    if unknown or not shapes:
        raise ValueError(f"{gas}: shapes {unknown or shapes} not in {list(available)}")
    points = salt_points(gas, gas_c, water_c, constants, data_dir)
    if not points:
        raise FitError(f"{gas}: no NaCl-brine fit data")
    say = progress or (lambda _line: None)
    cache = build_water_terms_cache(water_c, points)
    fits = {}
    for shape in shapes:
        fits[shape] = fit_salt_shape(gas, shape, salt_starts(gas, shape, start_salt, n_starts),
                                     gas_c, water_c, constants, points, workers, water_terms_cache=cache)
        say(f"{gas} salt shape {shape}: AAD {fits[shape]['aad_pct']:.4f} % on {len(points)} data points")
    return {"gas": gas, "folder_shape": start_salt.shape, "n_points": len(points), "fits": fits}


# =============================================================================
# Writing a coefficient folder
# =============================================================================

COEFFICIENT_FILES = ("freshwater_coefficients.csv", "salt_coefficients.csv", "critical_properties.csv",
                     "limits.csv")


def _gamma_mode_check(mode: str) -> str:
    if mode not in GAMMA_MODES:
        raise ValueError(f"Gamma mode must be one of {list(GAMMA_MODES)}; got {mode!r}")
    return mode


def _rewrite_rows(path, replacements: dict) -> None:
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        header, rows = reader.fieldnames, list(reader)
    for row in rows:
        new = replacements.get(parameters.gas_name(row["gas"]))
        if new is not None:
            row.update({k: (repr(float(v)) if isinstance(v, float) else str(v)) for k, v in new.items()})
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=header, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_coefficient_folder(source_dir, dest_dir, freshwater: dict | None = None,
                             salt: dict | None = None):
    """Write a coefficient folder in the format of published/, with fitted gases replaced.

    The four files are copied from ``source_dir`` (unless it is ``dest_dir``
    itself) and the rows of the fitted gases are replaced; every other row,
    the header and the column order stay as they are. The engine reads the
    result with load_coefficients(dest_dir).

    Args:
        source_dir: folder to start from (published/ or an earlier fit's folder).
        dest_dir: folder to write; never published/ or a folder inside it.
        freshwater: gas -> (constants dict eta, tau, beta, Gamma, kij; Gamma mode).
        salt: gas -> (shape, lambda c1..c10, zeta c1..c10).

    Returns:
        dest_dir as a resolved Path.

    Raises:
        ValueError: dest_dir is published/ or inside it.
    """
    source = Path(source_dir).resolve()
    dest = Path(dest_dir).resolve()
    published = parameters.DEFAULT_COEFFICIENTS_DIR.resolve()
    if dest == published or published in dest.parents:
        raise ValueError(f"{dest} is the published coefficient folder or inside it; fits never write there")
    dest.mkdir(parents=True, exist_ok=True)
    if dest != source:
        for name in COEFFICIENT_FILES:
            shutil.copyfile(source / name, dest / name)
    if freshwater:
        _rewrite_rows(dest / "freshwater_coefficients.csv", {
            parameters.gas_name(g): {"eta": c["eta"], "tau_cm3_per_g": c["tau"], "beta_cm3_K05_per_g": c["beta"],
                                     "Gamma_cm3_per_g_bar": c["Gamma"], "kij": c["kij"],
                                     "Gamma_mode": _gamma_mode_check(mode)}
            for g, (c, mode) in freshwater.items()})
    if salt:
        _rewrite_rows(dest / "salt_coefficients.csv", {
            parameters.gas_name(g): {"shape": int(shape),
                                     **{f"lambda_c{k + 1}": float(v) for k, v in enumerate(lam)},
                                     **{f"zeta_c{k + 1}": float(v) for k, v in enumerate(zeta)}}
            for g, (shape, lam, zeta) in salt.items()})
    parameters.clear_cache()
    return dest
