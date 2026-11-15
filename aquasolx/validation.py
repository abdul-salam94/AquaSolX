"""
Validation of the fits: the held-out tests and the choices they make
====================================================================

Scope: the tests the paper reports for the fitted coefficients, and the two
choices made from them (the Gamma mode of each gas and the salt shape of each
gas). No new fit form is introduced: every refit below is the fresh-water or
salt fit of aquasolx.fitting on part of the calibration data.

1. Five-fold test of the fresh-water fit (paper Section 3.4).
   The fresh-water solubility data of one gas are grouped by measurement
   series (the ``series`` column of data/freshwater_solubility.csv), in the
   order the series first appear in the file. The list of series is shuffled
   with Python's random.Random(20260901) and dealt into five folds (series i
   of the shuffled list goes to fold i mod 5). For each fold, the Henry
   constant (eta, tau, beta and, in Gamma mode "fitted", Gamma) is refitted on
   the data of the other four folds, with k_ij held at its fitted value, from
   one start (the fitted constants) inside the fit bounds; the held-out AAD of
   the fold is
       AAD = 100 mean |m_model / m_measured - 1|
   over the fold's data points the model can solve. The held-out error of the
   gas and mode is the median over the five folds.

2. The Gamma mode (paper Section 3.2). Gamma mode "fitted" is chosen only if
   its alternating fit settled, its median held-out AAD is strictly lower than
   that of mode "zero", and its fold held-out AAD is strictly lower in at
   least 4 of the 5 folds (a tied fold is not won). A tie, a missing number,
   a failed fold fit or an unsettled "fitted" fit gives mode "zero".
   After the rule, the salt-water check below may replace the choice for a
   gas listed in BRINE_MODE_OVERRIDES (n-C4H10): a fresh-water choice that
   makes the salt-water held-out score worse is replaced by the other mode.

3. Salt shapes (paper Section 3.3). For each shape of the salt term, every
   NaCl measurement series of the gas is left out in turn: the salt term is
   refitted on the other series (the salt fit of aquasolx.fitting, same
   starts) and the left-out series is predicted. The held-out score of the
   shape is the AAD pooled over the data points of the series scored: every
   series for C2H6, C3H8 and n-C4H10 (salt-water data near 1 atm only) and for
   a gas with fewer than two series without same-lab overlap; otherwise only
   the series with no same-lab overlap (a series measured by a laboratory that
   also supplied the gas's fresh-water calibration data is not independent of
   the fresh-water constants).
   The shape contest keeps the shapes whose held-out score lies within 0.5
   percentage points of the best one and takes, among them, the shape with
   the lowest calibration AAD (exact ties follow parameter count and registered rung order).

4. Extrapolation guards for C2H6, C3H8 and n-C4H10 (salt-water data near
   1 atm only, so the salt term is used far outside its data):
       sign:          lambda_g >= 0 on a 21 x 21 grid from the lowest data
                      T and P up to 473.15 K and 100 MPa
       monotonicity:  ln gamma_g does not rise with temperature, on 21
                      temperatures from the highest data T to the ceiling
                      (473.15 K; 373.15 K for C2H6), at the highest data P
                      and 100 MPa, and at NaCl molalities 0.5, 1, 2, 4, 6
                      mol/kg up to the highest data molality; a rise of at
                      most 1e-9 counts as none
   All candidates are screened before selection, including the strict
   positive-lambda condition at observed states. The documented C2H6 shape-3
   exception remains. Each candidate must also pass every-term-needed local
   conditional 95% intervals at its own coefficients and freshwater pair.
   Missing, stale, rank-deficient or unavailable records fail closed. Among
   admitted shapes within 0.5 pp of the best held-out score, take the lowest
   calibration AAD; exact ties use parameter count and registered rung order.

References:
    Ziabakhsh-Ganji, Z., Kooi, H., 2012. Int. J. Greenh. Gas Control 11, 21-34
        (the model this work extends).
"""

from __future__ import annotations

import math
import random
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import least_squares

from . import equation_of_state as eos
from . import fitting
from . import freshwater_model as fw
from . import parameters
from . import salt_model as sm
from . import scoring


# =============================================================================
# Constants: five-fold test and Gamma mode
# =============================================================================

#: Seed of the shuffle of the measurement series, and the number of folds.
FIVE_FOLD_SEED = 20260901
N_FOLDS = 5
#: A fold's held-out data point counts as failed when its log residual is the
#: fit's failed-point value, not finite, or at least this large.
FAILED_RESIDUAL_LIMIT = 1.0e5
#: The five-fold test passes when the median held-out AAD is at most this
#: factor times the AAD of the fit to all calibration data.
FIVE_FOLD_PASS_FACTOR = 1.5
#: Folds Gamma mode "fitted" must win (strictly lower held-out AAD) to be chosen.
MIN_FOLD_WINS = 4
#: Gases whose Gamma mode is set by the salt-water check (item 2 above).
BRINE_MODE_OVERRIDES = {"n-C4H10": "fitted"}


# =============================================================================
# Constants: salt shapes
# =============================================================================

#: Shapes inside this band (percentage points) of the best held-out score compete on calibration AAD.
SELECTION_BAND_PP = 0.5
#: Two calibration AADs closer than this (percentage points) are a tie.
SELECTION_TIE_PP = 1.0e-9
#: The re-scored held-out score must equal the contest's within this (percentage points).
RESCORE_MATCH_PP = 1.0e-9
#: Series that are scored, as written in the result tables.
SCOPE_ALL = "all measurement series"
SCOPE_NO_OVERLAP = "measurement series with no same-lab overlap"

#: Sign guard box: from the lowest data T and P up to these, on a GUARD_GRID x GUARD_GRID grid.
GUARD_T_MAX_K = 473.15
GUARD_P_MAX_PA = 1.0e8
GUARD_GRID = 21
#: Monotonicity guard: temperature ceiling (default and per gas), steps, pressures, molalities, tolerance.
MONOTONICITY_T_CEILING_K = 473.15
MONOTONICITY_T_CEILING_BY_GAS_K = {"C2H6": 373.15}
MONOTONICITY_STEPS = 21
MONOTONICITY_P_MAX_PA = 1.0e8
MONOTONICITY_MOLALITIES = (0.5, 1.0, 2.0, 4.0, 6.0)
MONOTONICITY_TOLERANCE = 1.0e-9
#: The one written exception to the monotonicity guard (item 4 above).
C2H6_SHAPE3_EXCEPTION = {"gas": "C2H6", "shape": 3, "T_K": 371.9, "T_next_K": 373.15, "P_Pa": 139922.0,
                         "m_NaCl": 6.0, "max_rise": 0.00274738}


# =============================================================================
# Errors
# =============================================================================

class HeldOutFailure(RuntimeError):
    """The model cannot predict a left-out data point with the fold's coefficients.

    The shape then has no held-out score and is left out of the contest.
    """

    def __init__(self, series: str, index: int, detail: str = ""):
        self.series = str(series)
        self.index = int(index)
        super().__init__(f"series {series}, data point {index}: {detail}")


# =============================================================================
# Five-fold test: folds
# =============================================================================

def five_fold_split(series: Sequence[str], seed: int = FIVE_FOLD_SEED, n_folds: int = N_FOLDS,
                    gas: str | None = None) -> dict:
    """Shuffle the measurement series and deal them into folds.

    Args:
        series: the measurement series of every data point, in file order.
        seed: seed of random.Random.
        n_folds: number of folds.

    Returns:
        {"order": series in first-appearance order, "shuffled": the shuffled
         list, "folds": n_folds lists of series}.
    """
    order = list(dict.fromkeys(str(s) for s in series))
    if gas is not None:
        rows = scoring.load_rows("freshwater_series_order.csv")
        registered = [r["series"] for r in sorted((r for r in rows if r["gas"] == parameters.gas_name(gas)),
                                                  key=lambda r: r["fit_order"])]
        if set(registered) == set(order):
            order = registered
    shuffled = list(order)
    random.Random(seed).shuffle(shuffled)
    folds = [[] for _ in range(n_folds)]
    for i, name in enumerate(shuffled):
        folds[i % n_folds].append(name)
    return {"order": order, "shuffled": shuffled, "folds": folds}


def fold_points(points: Sequence[tuple], series: Sequence[str], shuffled: Sequence[str],
                held_series: Sequence[str]) -> tuple[list, list]:
    """The held-out and training data points of one fold.

    Held-out points are taken series by series in the fold's order, training
    points series by series in the shuffled order; inside a series, file order.

    Returns:
        (held-out points, training points).
    """
    by_series: dict[str, list] = {}
    for p, s in zip(points, series, strict=True):
        by_series.setdefault(str(s), []).append(p)
    held_set = set(held_series)
    held = [p for s in held_series for p in by_series[s]]
    train = [p for s in shuffled if s not in held_set for p in by_series[s]]
    return held, train


# =============================================================================
# Five-fold test: one fold
# =============================================================================

def fit_henry_fixed_kij(gas_c: eos.Component, water_c: eos.Component, points: Sequence[tuple], kij: float,
                        start_henry: Sequence[float], gamma_mode: str) -> dict:
    """Refit the Henry constant with k_ij fixed, from one start, inside the fit bounds.

    The fit runs in the scaled coordinates of the alternating fit
    (fitting.FRESHWATER_OPTIMIZER), from the start clipped into the bounds.

    Args:
        gas_c, water_c: critical properties.
        points: (T_K, P_Pa, m_gas) per data point.
        kij: the fixed k_ij.
        start_henry: eta, tau, beta, Gamma to start from.
        gamma_mode: "zero" (Gamma = 0, three constants fitted) or "fitted".

    Returns:
        {"henry" (eta, tau, beta, Gamma), "success", "status", "message",
         "nfev", "ssr"}. success requires least_squares success with a
        tolerance status below the evaluation limit; a fit that raises is
        recorded as not successful at its start.
    """
    if gamma_mode not in fitting.GAMMA_MODES:
        raise ValueError(f"gamma_mode must be one of {list(fitting.GAMMA_MODES)}; got {gamma_mode!r}")
    n_free = 3 if gamma_mode == "zero" else 4
    lower = np.asarray(fitting.HENRY_LOWER[:n_free], dtype=float)
    upper = np.asarray(fitting.HENRY_UPPER[:n_free], dtype=float)
    start = np.asarray(start_henry[:n_free], dtype=float)

    def residual(theta):
        henry = tuple(map(float, theta)) + ((0.0,) if n_free == 3 else ())
        return fitting.solubility_residuals(gas_c, water_c, fw.FreshwaterConstants(*henry, float(kij)), points)

    def residual_z(z):
        return residual(fitting.to_physical(z, lower, upper))

    try:
        result = least_squares(residual_z, np.clip(fitting.to_scaled(start, lower, upper), -1.0, 1.0),
                               bounds=(-np.ones(n_free), np.ones(n_free)), **fitting.FRESHWATER_OPTIMIZER)
        theta = fitting.to_physical(result.x, lower, upper)
        r = residual(theta)
        record = {"success": bool(result.success and result.status != 0
                                  and int(result.nfev) < fitting.FRESHWATER_OPTIMIZER["max_nfev"]),
                  "status": int(result.status), "message": str(result.message), "nfev": int(result.nfev),
                  "ssr": float(np.dot(r, r))}
    except Exception as exc:  # recorded as a failed fold fit, never as a result
        theta = start
        record = {"success": False, "status": None, "message": f"{type(exc).__name__}: {exc}", "nfev": None,
                  "ssr": None}
    henry = [float(v) for v in theta] + ([0.0] if n_free == 3 else [])
    return {"henry": henry, **record}


def held_out_errors(gas_c: eos.Component, water_c: eos.Component, constants: fw.FreshwaterConstants,
                    points: Sequence[tuple]) -> dict:
    """Held-out AAD of fresh-water solubility data points, one point at a time.

    A point counts as failed when the model cannot solve it (its log residual
    is fitting.FAILED_POINT_RESIDUAL, not finite, or at least
    FAILED_RESIDUAL_LIMIT); failed points are listed and left out of the AAD.

    Returns:
        {"aad_pct" (None when no point is valid), "n", "n_valid", "n_failed",
         "failed_points" (indices), "relative_errors" (per valid point)}.
    """
    valid, failed, relative = [], [], []
    for i, p in enumerate(points):
        try:
            r = float(fitting.solubility_residuals(gas_c, water_c, constants, [p])[0])
            if not math.isfinite(r) or abs(r) >= FAILED_RESIDUAL_LIMIT or r == fitting.FAILED_POINT_RESIDUAL:
                raise ValueError("no model solution")
            predicted = float(p[2]) * math.exp(r)
            if not math.isfinite(predicted) or predicted <= 0.0:
                raise ValueError("no finite positive model value")
        except (ValueError, ArithmeticError) as exc:
            failed.append({"index": i, "detail": f"{type(exc).__name__}: {exc}"})
            continue
        try:
            rel = math.expm1(r)
        except OverflowError:
            rel = math.inf
        if math.isfinite(rel):
            valid.append(r)
            relative.append(rel)
        else:
            failed.append({"index": i, "detail": "relative error not finite"})
    aad = float(np.mean(np.abs(np.expm1(np.asarray(valid)))) * 100.0) if valid else None
    return {"aad_pct": aad, "n": len(points), "n_valid": len(valid), "n_failed": len(points) - len(valid),
            "failed_points": failed, "relative_errors": relative}


def _five_fold_task(gas_c, water_c, kij, start_henry, gamma_mode, held, train) -> dict:
    fit = fit_henry_fixed_kij(gas_c, water_c, train, kij, start_henry, gamma_mode)
    fold_constants = fw.FreshwaterConstants(*fit["henry"], float(kij))
    return {"fit": fit, "held_out": held_out_errors(gas_c, water_c, fold_constants, held)}


# =============================================================================
# Five-fold test: one gas and Gamma mode
# =============================================================================

def five_fold_test(gas_c: eos.Component, water_c: eos.Component, points: Sequence[tuple], series: Sequence[str],
                   constants: fw.FreshwaterConstants, gamma_mode: str, full_fit_aad_pct: float | None,
                   fit_converged: bool = True, workers: int = 1) -> dict:
    """The five-fold test of one gas in one Gamma mode.

    Args:
        gas_c, water_c: critical properties.
        points: the fresh-water solubility calibration data, (T_K, P_Pa, m_gas), file order.
        series: the measurement series of each point.
        constants: the fitted constants of this mode (start and fixed k_ij).
        gamma_mode: "zero" or "fitted".
        full_fit_aad_pct: AAD of the fit to all calibration data (for the pass line).
        fit_converged: the alternating fit converged in every step.
        workers: worker processes (one fold each); the result does not depend on it.

    Returns:
        {"Gamma_mode", "seed", "n_folds", "series_order", "shuffled", "folds"
         (per fold: series, n_train, n_held_out, fit, held_out),
         "fold_held_out_aad_pct", "median_held_out_aad_pct", "full_fit_aad_pct",
         "fit_success", "passed", "verdict"}.
    """
    split = five_fold_split(series, gas=gas_c.name)
    henry = (constants.eta, constants.tau, constants.beta, constants.Gamma)
    tasks = []
    for held_series in split["folds"]:
        held, train = fold_points(points, series, split["shuffled"], held_series)
        tasks.append((gas_c, water_c, float(constants.kij), henry, gamma_mode, held, train))
    if int(workers) > 1:
        with ProcessPoolExecutor(max_workers=min(int(workers), len(tasks))) as pool:
            results = [f.result() for f in [pool.submit(_five_fold_task, *t) for t in tasks]]
    else:
        results = [_five_fold_task(*t) for t in tasks]
    folds = [{"fold": i, "series": held_series, "n_train": len(t[6]), "n_held_out": len(t[5]), **r}
             for i, (held_series, t, r) in enumerate(zip(split["folds"], tasks, results, strict=True), start=1)]
    values = [f["held_out"]["aad_pct"] for f in folds if f["held_out"]["aad_pct"] is not None]
    median = float(np.median(values)) if values else None
    success = bool(fit_converged and all(f["fit"]["success"] for f in folds))
    full = None if full_fit_aad_pct is None or not math.isfinite(float(full_fit_aad_pct)) else float(full_fit_aad_pct)
    passed = (bool(success and median <= FIVE_FOLD_PASS_FACTOR * full)
              if median is not None and full is not None else None)
    return {"Gamma_mode": gamma_mode, "seed": FIVE_FOLD_SEED, "n_folds": N_FOLDS,
            "series_order": split["order"], "shuffled": split["shuffled"], "folds": folds,
            "fold_held_out_aad_pct": [f["held_out"]["aad_pct"] for f in folds],
            "median_held_out_aad_pct": median, "full_fit_aad_pct": full,
            "fit_success": success, "passed": passed,
            "verdict": "invalid" if not success else ("pass" if passed else "fail")}


# =============================================================================
# Gamma mode
# =============================================================================

def _finite(value) -> bool:
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def fold_wins(zero: dict | None, fitted: dict | None) -> int | None:
    """Folds where mode "fitted" has the strictly lower held-out AAD; None if a fold list is incomplete.

    A measurement is a dict with "fold_held_out_aad_pct" (N_FOLDS numbers).
    """
    lists = []
    for m in (zero, fitted):
        values = m.get("fold_held_out_aad_pct") if isinstance(m, dict) else None
        if not isinstance(values, (list, tuple)) or len(values) != N_FOLDS or not all(_finite(v) for v in values):
            return None
        lists.append([float(v) for v in values])
    return sum(1 for z, f in zip(*lists) if f < z)


def select_gamma_mode(zero: dict | None, fitted: dict | None) -> tuple[str, str]:
    """Choose the Gamma mode from the two five-fold measurements (item 2 of the module docstring).

    Args:
        zero, fitted: {"settled", "median_held_out_aad_pct", "fit_success",
            "fold_held_out_aad_pct"} of each mode, or None when missing.

    Returns:
        (mode, plain reason).
    """
    if isinstance(zero, dict) and zero.get("settled") is not True:
        raise ValueError("Gamma-zero fit did not settle; no fallback may be adopted")
    if not isinstance(fitted, dict) or not isinstance(zero, dict):
        return "zero", "a measurement is missing"
    if fitted.get("settled") is not True:
        return "zero", "the Gamma-fitted fit did not settle"
    if fitted.get("fit_success") is not True or zero.get("fit_success") is not True:
        return "zero", "a held-out fold fit failed"
    hz, hf = zero.get("median_held_out_aad_pct"), fitted.get("median_held_out_aad_pct")
    if not (_finite(hz) and _finite(hf)):
        return "zero", f"a held-out error is missing or not finite (zero {hz!r}, fitted {hf!r})"
    if float(hf) == float(hz):
        return "zero", f"a tie ({float(hf):.4f} %)"
    if float(hf) > float(hz):
        return "zero", f"Gamma fitted is not better on held-out data ({float(hf):.4f} >= {float(hz):.4f} %)"
    wins = fold_wins(zero, fitted)
    if wins is None:
        return "zero", f"the fold held-out errors are missing, not finite or not {N_FOLDS} per mode"
    if wins < MIN_FOLD_WINS:
        return "zero", (f"Gamma fitted has the lower median ({float(hf):.4f} < {float(hz):.4f} %) but wins only "
                        f"{wins} of {N_FOLDS} folds (needs {MIN_FOLD_WINS})")
    return "fitted", (f"Gamma fitted settled and predicts held-out data better ({float(hf):.4f} < "
                      f"{float(hz):.4f} %, {wins} of {N_FOLDS} folds)")


def apply_brine_override(gas: str, chosen: str, reason: str, measurements: dict) -> dict:
    """Apply BRINE_MODE_OVERRIDES after select_gamma_mode.

    Args:
        gas: one of parameters.GASES.
        chosen, reason: the fresh-water choice.
        measurements: mode -> measurement (needs "settled").

    Returns:
        {"Gamma_mode", "reason", "freshwater_choice", "brine_override" (mode or None)}.

    Raises:
        ValueError: the override's mode did not settle (nothing may then be chosen).
    """
    gas = parameters.gas_name(gas)
    out = {"Gamma_mode": chosen, "reason": reason, "freshwater_choice": chosen, "brine_override": None}
    mode = BRINE_MODE_OVERRIDES.get(gas)
    if mode is None:
        return out
    m = measurements.get(mode) if isinstance(measurements, dict) else None
    if mode not in fitting.GAMMA_MODES or not isinstance(m, dict) or m.get("settled") is not True:
        raise ValueError(f"{gas}: the salt-water check sets Gamma mode {mode!r}, but that fit did not settle")
    out.update(Gamma_mode=mode, brine_override=mode,
               reason=f"salt-water check: Gamma {mode} (fresh-water choice {chosen}: {reason})")
    return out


def brine_mode_check(held_out_by_mode: dict, freshwater_choice: str) -> dict:
    """The salt-water check of the Gamma mode: does the fresh-water choice make salt water worse?

    Args:
        held_out_by_mode: mode -> held-out score (%) of the gas's salt shape
            fitted with that mode's fresh-water constants (both modes).
        freshwater_choice: the mode the five-fold rule chose.

    Returns:
        {"Gamma_mode" (the mode with the lower salt-water held-out score; the
         fresh-water choice on a tie), "override" (True when it differs from
         the fresh-water choice), "held_out_by_mode"}.

    Raises:
        ValueError: a mode's score is missing or not finite.
    """
    scores = {m: held_out_by_mode.get(m) for m in fitting.GAMMA_MODES}
    if not all(_finite(v) for v in scores.values()):
        raise ValueError(f"both modes need a finite salt-water held-out score; got {scores}")
    other = next(m for m in fitting.GAMMA_MODES if m != freshwater_choice)
    worse = float(scores[freshwater_choice]) > float(scores[other])
    mode = other if worse else freshwater_choice
    return {"Gamma_mode": mode, "override": mode != freshwater_choice, "held_out_by_mode": scores}


# =============================================================================
# Salt shapes: data and folds
# =============================================================================

def brine_series(gas: str, data_dir=None) -> tuple[list[str], list[bool]]:
    """Measurement series and same-lab flag of each NaCl-brine calibration data point.

    In the order of fitting.salt_points (file order).

    Raises:
        ValueError: a series with mixed same-lab flags.
    """
    gas = parameters.gas_name(gas)
    rows = [r for r in scoring.load_rows("brine_solubility.csv", data_dir) if r["gas"] == gas and r["use"] == "fit"]
    series = [str(r["series"]) for r in rows]
    overlap = [str(r["same_lab_overlap"]).strip().lower() == "yes" for r in rows]
    flags: dict[str, set] = {}
    for s, o in zip(series, overlap, strict=True):
        flags.setdefault(s, set()).add(o)
    mixed = sorted(s for s, v in flags.items() if len(v) > 1)
    if mixed:
        raise ValueError(f"{gas}: series with mixed same-lab flags: {mixed}")
    return series, overlap


def score_scope(gas: str, series: Sequence[str], overlap: Sequence[bool]) -> str:
    """Which series the held-out score is taken over (SCOPE_ALL or SCOPE_NO_OVERLAP)."""
    gas = parameters.gas_name(gas)
    independent = {s for s, o in zip(series, overlap, strict=True) if not o}
    if gas in fitting.LOW_PRESSURE_SALT_GASES or len(independent) < 2:
        return SCOPE_ALL
    return SCOPE_NO_OVERLAP


def leave_one_series_out(series: Sequence[str]) -> list[tuple[str, list[int], list[int]]]:
    """The folds: one per series (sorted by name), with the left-out and training point indices (file order)."""
    folds = []
    for name in sorted(set(map(str, series))):
        held = [i for i, s in enumerate(series) if s == name]
        train = [i for i, s in enumerate(series) if s != name]
        if not train:
            raise ValueError(f"fold {name!r} has no training data")
        folds.append((name, held, train))
    return folds


# =============================================================================
# Salt shapes: one fit (all data or one fold) as a worker task
# =============================================================================

def _salt_shape_task(gas, shape, starts, gas_c, water_c, constants, train, held, series_name) -> dict:
    fit = fitting.fit_salt_shape(gas, shape, starts, gas_c, water_c, constants, train)
    out = {"aad_pct": fit["aad_pct"], "bias_pct": fit["bias_pct"], "lambda_c": fit["lambda_c"],
           "zeta_c": fit["zeta_c"], "cost": fit["cost"], "start_summary": fit["start_summary"]}
    if held is None:
        return out
    salt = parameters.SaltCoefficients(shape=shape, lambda_c=tuple(fit["lambda_c"]), zeta_c=tuple(fit["zeta_c"]))
    try:
        predicted = fitting.predict_salt_points(gas_c, water_c, constants, salt, held)
    except fitting.SaltPointFailure as exc:
        out["held_out_failure"] = {"series": series_name, "index": exc.index, "detail": str(exc)}
        return out
    measured = np.asarray([p[3] for p in held], dtype=float)
    out["abs_dev_pct"] = [float(v) for v in np.abs(100.0 * (predicted / measured - 1.0))]
    return out


# =============================================================================
# Salt shapes: the contest
# =============================================================================

def select_shape(entries: Sequence[dict]) -> dict:
    """The contest rule: lowest calibration AAD among the shapes within SELECTION_BAND_PP of the best held-out score.

    Args:
        entries: {"shape", "held_out_score_pct", "calibration_aad_pct"} per shape, in shape order.

    Returns:
        {"shape", "best_held_out_score_pct", "band_pp", "cutoff_pct",
         "shapes_inside_band", "winner_held_out_score_pct", "winner_calibration_aad_pct"}.
    """
    if not entries:
        raise ValueError("no shape to select from")
    order = {s: i for i,s in enumerate((1,2,5,3,4))}
    entries = sorted(entries, key=lambda e: order[int(e['shape'])])
    best = min(float(e["held_out_score_pct"]) for e in entries)
    inside = [e for e in entries if float(e["held_out_score_pct"]) <= best + SELECTION_BAND_PP]
    winner = inside[0]
    for e in inside[1:]:
        gap = abs(float(e["calibration_aad_pct"]) - float(winner["calibration_aad_pct"]))
        if float(e["calibration_aad_pct"]) < float(winner["calibration_aad_pct"]) - SELECTION_TIE_PP:
            winner = e
        elif gap < SELECTION_TIE_PP and order[int(e["shape"])] < order[int(winner["shape"])]:
            winner = e
    return {"shape": int(winner["shape"]), "best_held_out_score_pct": best, "band_pp": SELECTION_BAND_PP,
            "cutoff_pct": best + SELECTION_BAND_PP, "shapes_inside_band": [int(e["shape"]) for e in inside],
            "winner_held_out_score_pct": float(winner["held_out_score_pct"]),
            "winner_calibration_aad_pct": float(winner["calibration_aad_pct"])}


def salt_contest(gas: str, shapes: Sequence[int], points: Sequence[tuple], series: Sequence[str],
                 overlap: Sequence[bool], gas_c: eos.Component, water_c: eos.Component,
                 constants: fw.FreshwaterConstants, start_salt: parameters.SaltCoefficients,
                 n_starts: int = fitting.DEFAULT_SALT_STARTS, workers: int = 1) -> dict:
    """Fit and score every shape by leaving out one measurement series at a time.

    Every fit (all data per shape, and one per shape and left-out series)
    runs the salt fit of aquasolx.fitting from
    the starts fitting.salt_starts(gas, shape, start_salt, n_starts).

    Args:
        gas: one of parameters.GASES.
        shapes: shapes to score.
        points: fitting.salt_points of the gas.
        series, overlap: brine_series of the gas.
        gas_c, water_c, constants: critical properties and fresh-water constants.
        start_salt: the coefficients the first start comes from.
        n_starts: starts per fit.
        workers: worker processes (one fit each); the result does not depend on it.

    Returns:
        {"gas", "scope", "shapes": {shape: {"calibration_aad_pct",
         "calibration_bias_pct", "lambda_c", "zeta_c", "folds" (series,
         same_lab_overlap, n_points, held_out_aad_pct, abs_dev_pct),
         "held_out_score_pct", "n_series", "n_overlap_series",
         "n_points_scored"}}, "failed_shapes" (shape -> the failure),
         "selection" (select_shape over the scored shapes)}.

    Raises:
        fitting.FitError: a fit on training data failed (the whole contest stops).
        RuntimeError: no shape could be scored.
    """
    from . import intervals
    gas = parameters.gas_name(gas)
    if len(points) != len(series) or len(series) != len(overlap):
        raise ValueError("points, series and overlap must have the same length")
    scope = score_scope(gas, series, overlap)
    folds = leave_one_series_out(series)
    flag = dict(zip(series, overlap, strict=True))
    tasks, keys = [], []
    for shape in shapes:
        starts = fitting.salt_starts(gas, shape, start_salt, n_starts)
        tasks.append((gas, shape, starts, gas_c, water_c, constants, list(points), None, None))
        keys.append((shape, None))
        for name, held_idx, train_idx in folds:
            tasks.append((gas, shape, starts, gas_c, water_c, constants, [points[i] for i in train_idx],
                          [points[i] for i in held_idx], name))
            keys.append((shape, name))
    if int(workers) > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=min(int(workers), len(tasks))) as pool:
            results = [f.result() for f in [pool.submit(_salt_shape_task, *t) for t in tasks]]
    else:
        results = [_salt_shape_task(*t) for t in tasks]
    by_key = dict(zip(keys, results, strict=True))
    table, failed = {}, {}
    for shape in shapes:
        full = by_key[(shape, None)]
        fold_records, failure = [], None
        for name, held_idx, _train in folds:
            r = by_key[(shape, name)]
            if "held_out_failure" in r:
                failure = failure or r["held_out_failure"]
                continue
            fold_records.append({"series": name, "same_lab_overlap": flag[name], "n_points": len(held_idx),
                                 "held_out_aad_pct": float(np.mean(r["abs_dev_pct"])),
                                 "abs_dev_pct": r["abs_dev_pct"]})
        if failure is not None:
            failed[shape] = failure
            continue
        scored = [f for f in fold_records if scope == SCOPE_ALL or not f["same_lab_overlap"]]
        pooled = [v for f in scored for v in f["abs_dev_pct"]]
        if not pooled:
            raise RuntimeError(f"{gas} shape {shape}: no series to score")
        table[shape] = {"calibration_aad_pct": float(full["aad_pct"]), "calibration_bias_pct": float(full["bias_pct"]),
                        "lambda_c": list(full["lambda_c"]), "zeta_c": list(full["zeta_c"]),
                        "folds": fold_records, "held_out_score_pct": float(np.mean(pooled)),
                        "n_series": len(fold_records),
                        "n_overlap_series": sum(f["same_lab_overlap"] for f in fold_records),
                        "n_points_scored": len(pooled)}
    for shape, entry in table.items():
        entry["intervals"] = intervals.for_shape(shape, entry, points, constants, gas_c, water_c)
    if not table:
        raise RuntimeError(f"{gas}: every shape failed on a left-out data point ({failed})")
    selection = select_shape([{"shape": s, "held_out_score_pct": e["held_out_score_pct"],
                               "calibration_aad_pct": e["calibration_aad_pct"]} for s, e in table.items()])
    return {"gas": gas, "scope": scope, "n_starts": int(n_starts), "shapes": table, "failed_shapes": failed,
            "selection": selection, "freshwater_pair": dict(constants._asdict()),
            "gamma_mode": "zero" if constants.Gamma == 0 else "fitted",
            "rowset_sha256": intervals.rowset_key(points),
            "physical_states": [(p[0], p[1]) for p in points]}


# =============================================================================
# Salt shapes: extrapolation guards
# =============================================================================

def guard_spans(gas: str, data_dir=None) -> dict:
    """The data box the guards start from, from the NaCl-brine calibration data of one gas.

    Returns:
        {"T_min_K", "T_max_K", "P_min_Pa", "P_max_Pa", "m_max"}; P_max_Pa is
        the largest P_MPa of the file times 1e6, P_min_Pa the smallest data
        point pressure in Pa.
    """
    gas = parameters.gas_name(gas)
    rows = [r for r in scoring.load_rows("brine_solubility.csv", data_dir) if r["gas"] == gas and r["use"] == "fit"]
    if not rows:
        raise ValueError(f"{gas}: no NaCl-brine calibration data")
    return {"T_min_K": min(r["T_K"] for r in rows), "T_max_K": max(r["T_K"] for r in rows),
            "P_min_Pa": min(r["P_MPa"] * scoring.PA_PER_MPA for r in rows),
            "P_max_Pa": max(r["P_MPa"] for r in rows) * scoring.PA_PER_MPA,
            "m_max": max(r["m_NaCl_mol_per_kg"] for r in rows)}


def sign_guard(salt: parameters.SaltCoefficients, spans: dict) -> dict:
    """lambda_g on the GUARD_GRID x GUARD_GRID grid from the lowest data T, P to GUARD_T_MAX_K, GUARD_P_MAX_PA.

    Returns:
        {"passed" (no negative node), "min_lambda", "negative_nodes"}.
    """
    values = [float(sm.par_TP(T_K, P_Pa, salt.lambda_c, "bar"))
              for T_K in np.linspace(float(spans["T_min_K"]), GUARD_T_MAX_K, GUARD_GRID)
              for P_Pa in np.linspace(float(spans["P_min_Pa"]), GUARD_P_MAX_PA, GUARD_GRID)]
    negative = int(sum(v < 0.0 for v in values))
    return {"passed": negative == 0, "min_lambda": float(min(values)), "negative_nodes": negative}


def monotonicity_guard(gas: str, salt: parameters.SaltCoefficients, spans: dict) -> dict:
    """Largest rise of ln gamma_g between neighbouring temperatures above the data (item 4 of the module docstring).

    Returns:
        {"passed" (rise <= MONOTONICITY_TOLERANCE), "largest_rise", "node"
         (T_K, T_next_K, P_Pa, m_NaCl of the largest rise, None if no rise),
         "T_ceiling_K"}.
    """
    gas = parameters.gas_name(gas)
    ceiling = MONOTONICITY_T_CEILING_BY_GAS_K.get(gas, MONOTONICITY_T_CEILING_K)
    temperatures = np.linspace(float(spans["T_max_K"]), float(ceiling), MONOTONICITY_STEPS)
    worst, node = 0.0, None
    for P_Pa in (float(spans["P_max_Pa"]), MONOTONICITY_P_MAX_PA):
        for m in [m for m in MONOTONICITY_MOLALITIES if m <= float(spans["m_max"])]:
            values = [float(sm.ln_gamma_nacl(T_K, P_Pa, m, salt)) for T_K in temperatures]
            for T_K, T_next_K, a, b in zip(temperatures[:-1], temperatures[1:], values[:-1], values[1:], strict=True):
                if b - a > worst:
                    worst = float(b - a)
                    node = {"T_K": float(T_K), "T_next_K": float(T_next_K), "P_Pa": float(P_Pa), "m_NaCl": float(m)}
    return {"passed": worst <= MONOTONICITY_TOLERANCE, "largest_rise": worst, "node": node,
            "T_ceiling_K": float(ceiling)}


def exception_admits(gas: str, shape: int, sign: dict, monotonicity: dict) -> bool:
    """Does C2H6_SHAPE3_EXCEPTION keep this shape (fails only the monotonicity guard, at its node, within its rise)?"""
    rule = C2H6_SHAPE3_EXCEPTION
    if parameters.gas_name(gas) != rule["gas"] or int(shape) != rule["shape"]:
        return False
    if monotonicity["passed"] or not sign["passed"] or monotonicity["node"] is None:
        return False
    node = monotonicity["node"]
    same_node = all(float(node[k]) == float(rule[k]) for k in ("T_K", "T_next_K", "P_Pa", "m_NaCl"))
    rise = float(monotonicity["largest_rise"])
    return bool(same_node and math.isfinite(rise) and rise <= float(rule["max_rise"]))


def guard_shape(gas: str, shape: int, entry: dict, spans: dict) -> dict:
    """Both guards for one fitted shape; every shape passes for gases without guards.

    Returns:
        {"shape", "guarded", "sign", "monotonicity", "passed", "admitted" (passed, or kept by the exception)}.
    """
    gas = parameters.gas_name(gas)
    if gas not in fitting.LOW_PRESSURE_SALT_GASES:
        return {"shape": int(shape), "guarded": False, "sign": None, "monotonicity": None, "passed": True,
                "admitted": True}
    salt = parameters.SaltCoefficients(shape=int(shape), lambda_c=tuple(entry["lambda_c"]),
                                       zeta_c=tuple(entry["zeta_c"]))
    sign = sign_guard(salt, spans)
    mono = monotonicity_guard(gas, salt, spans)
    passed = bool(sign["passed"] and mono["passed"])
    return {"shape": int(shape), "guarded": True, "sign": sign, "monotonicity": mono, "passed": passed,
            "admitted": passed or exception_admits(gas, shape, sign, mono)}


def guard_demotion(gas: str, contest: dict, spans: dict) -> dict:
    """Lower the contest's shape by one while it fails a guard (no exception applies here).

    Returns:
        {"shape" (after demotion), "demoted", "exhausted" (shape 1 fails too), "checked" (guard records)}.

    Raises:
        RuntimeError: the next lower shape has no held-out score.
    """
    shape = int(contest["selection"]["shape"])
    checked = []
    if parameters.gas_name(gas) not in fitting.LOW_PRESSURE_SALT_GASES:
        return {"shape": shape, "demoted": False, "exhausted": False, "checked": checked}
    start, exhausted = shape, False
    while True:
        record = guard_shape(gas, shape, contest["shapes"][shape], spans)
        checked.append(record)
        if record["passed"]:
            break
        if shape == 1:
            exhausted = True
            break
        if shape - 1 not in contest["shapes"]:
            raise RuntimeError(f"{gas}: the guard would lower shape {shape} to {shape - 1}, which has no "
                               "held-out score")
        shape -= 1
    return {"shape": shape, "demoted": shape != start, "exhausted": exhausted, "checked": checked}


def rescore(contest: dict, shape: int) -> dict:
    """Recompute the held-out score of one shape from the left-out data points it is scored on.

    Returns:
        {"shape", "scope", "n_series_scored", "n_overlap_series_scored", "n_points_scored", "held_out_score_pct"}.

    Raises:
        RuntimeError: the recomputed score differs from the contest's by more than RESCORE_MATCH_PP.
    """
    entry = contest["shapes"][int(shape)]
    folds = [f for f in entry["folds"] if contest["scope"] == SCOPE_ALL or not f["same_lab_overlap"]]
    values = [v for f in folds for v in f["abs_dev_pct"]]
    score = float(np.mean(values))
    if abs(score - float(entry["held_out_score_pct"])) > RESCORE_MATCH_PP:
        raise RuntimeError(f"shape {shape}: re-scored {score} differs from the contest's {entry['held_out_score_pct']}")
    return {"shape": int(shape), "scope": contest["scope"], "n_series_scored": len(folds),
            "n_overlap_series_scored": sum(f["same_lab_overlap"] for f in folds), "n_points_scored": len(values),
            "held_out_score_pct": score}


def reselect(gas: str, contest: dict, spans: dict) -> dict:
    """The re-selection: guard every scored shape, keep the admitted ones, apply the contest rule to them.

    Returns:
        {"shape", "guards" (shape -> guard_shape record), "excluded_by_guard",
         "kept_by_exception", "selection" (select_shape over the admitted shapes)}.

    Raises:
        RuntimeError: no shape is admitted.
    """
    from . import intervals
    guards = {s: guard_shape(gas, s, e, spans) for s, e in contest["shapes"].items()}
    checks = {s: intervals.admission(e.get("intervals"), intervals.entry_for(s, e),
              freshwater_pair=contest.get("freshwater_pair", {}), gamma_mode=contest.get("gamma_mode"),
              rowset_sha256=contest.get("rowset_sha256")) for s, e in contest["shapes"].items()}
    for shape, entry in contest["shapes"].items():
        salt = parameters.SaltCoefficients(shape, tuple(entry["lambda_c"]), tuple(entry["zeta_c"]))
        states = contest.get("physical_states", [])
        guards[shape]["s4_passed"] = bool(states) and all(sm.par_TP(T, P, salt.lambda_c) > 0 for T, P in states)
        guards[shape]["admitted"] &= guards[shape]["s4_passed"]
    admitted = [s for s in contest["shapes"] if guards[s]["admitted"] and checks[s][0]]
    if not admitted:
        raise RuntimeError(f"{gas}: every shape fails an extrapolation guard")
    selection = select_shape([{"shape": s, "held_out_score_pct": contest["shapes"][s]["held_out_score_pct"],
                               "calibration_aad_pct": contest["shapes"][s]["calibration_aad_pct"]}
                              for s in admitted])
    return {"shape": selection["shape"], "guards": guards,
            "excluded_by_guard": sorted(s for s in contest["shapes"] if not guards[s]["admitted"]),
            "kept_by_exception": sorted(s for s in contest["shapes"] if guards[s]["admitted"] and not guards[s]["passed"]),
            "interval_admission": {s: {"admitted": ok, "reason": why} for s, (ok, why) in checks.items()},
            "selection": selection}


def choose_salt_shape(gas: str, contest: dict, spans: dict) -> dict:
    """Screen candidates, select among admitted shapes, and re-score the chosen shape.

    Args:
        gas: one of parameters.GASES.
        contest: salt_contest result.
        spans: guard_spans of the gas.

    Returns:
        {"contest_shape", "after_guard" (guard_demotion), "rescore", "reselection", "shape" (the chosen shape)}.
    """
    final = reselect(gas, contest, spans)
    # A-9 selects directly among shapes passing physical and interval checks.
    demotion = {"shape":final["shape"], "demoted":False,"exhausted":False,"checked":list(final["guards"].values())}
    score = rescore(contest, final["shape"])
    return {"contest_shape": int(contest["selection"]["shape"]), "after_guard": demotion, "rescore": score,
            "reselection": final, "shape": final["shape"], "spans": spans}


# =============================================================================
# Comparing result tables
# =============================================================================

def table_gaps(new_rows: Sequence[dict], reference_rows: Sequence[dict], key_columns: Sequence[str]) -> dict:
    """Cell-by-cell gaps between two result tables of the same layout.

    Rows are matched on ``key_columns``; text cells must be equal, number
    cells are compared by their relative gap |new - reference| / |reference|
    (absolute where the reference is 0).

    Returns:
        {"missing" (keys only in the reference), "extra" (keys only in the
         new table), "text_differences" [(key, column, new, reference)],
         "largest_relative_gap", "largest_gap_at" (key, column), "n_cells"}.
    """
    def key(row):
        return tuple(str(row[c]) for c in key_columns)

    ref = {key(r): r for r in reference_rows}
    new = {key(r): r for r in new_rows}
    text, worst, at, n = [], 0.0, None, 0
    for k in [k for k in new if k in ref]:
        for column, value in ref[k].items():
            if column in key_columns:
                continue
            a, b = str(new[k].get(column, "")), str(value)
            try:
                fa, fb = float(a), float(b)
            except ValueError:
                if a != b:
                    text.append((k, column, a, b))
                continue
            n += 1
            gap = abs(fa - fb) / abs(fb) if fb != 0.0 else abs(fa - fb)
            if gap > worst or at is None:
                worst, at = gap, (k, column)
    return {"missing": sorted(set(ref) - set(new)), "extra": sorted(set(new) - set(ref)),
            "text_differences": text, "largest_relative_gap": worst, "largest_gap_at": at, "n_cells": n}
