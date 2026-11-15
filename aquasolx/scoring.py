"""
Scores on the shipped data
==========================

Scope: the passes over the measured data points in ``data/`` that give the
paper's scores of the model and of the published comparison models. Each
reads the shipped files, evaluates the model (and, for the miss counts, every
comparison model) point by point, and returns plain dictionaries of numbers.

    other_salt_table      prediction for brines of chloride salts other than
                          NaCl, per gas and salt (SI Table S8)
    root_difference_table     how far the dissolved gas moves when it is taken on
                          the vapour root instead of the stable root, over the
                          calibration data points (Section 2.1)
    cross_model_misses    the calibration data points this work misses by
                          more than a threshold, and what every other model
                          predicts there (Section 6.1); calibration_deviations
                          gives the deviations point by point
    validation_scores     scores of the validation data points in NaCl brine,
                          set aside before fitting (SI Table S3)
    freshwater_deviations_at_kij   the fresh-water deviations with k_ij
                          moved away from its fitted value (the k_ij band of
                          SI Table S5)

DEVIATION (molality basis, every pass)
    dev = 100 (m_calc / m_measured - 1)  %
    AAD = mean |dev|,   bias = mean dev
over the data points the model solves. A comparison model's mole fraction is
converted with m = 55.508 x / (1 - x).

Data points are grouped by measurement series (the ``series`` column) for
the other-salt table and the validation scores, and by source (the
``source`` column) for the miss counts.

Usage:
    >>> from aquasolx import scoring
    >>> table = scoring.other_salt_table(gases=("CH4",))
    >>> table["total"]["aad_pct"]
"""

from __future__ import annotations

import csv
import math
import statistics
import warnings
from collections import Counter
from pathlib import Path
from typing import Optional

from . import comparison
from . import freshwater_model as fw
from . import parameters
from . import salt_model as sm
from . import water_properties as wp
from .comparison.interface import STATUS_OK, molality_from_x


# =============================================================================
# Configuration
# =============================================================================

#: The shipped data folder of the repository.
DEFAULT_DATA_DIR = Path(__file__).resolve().parent.parent / "data"

PA_PER_MPA = 1.0e6

#: Gases of the other-salt table of the paper (SI Table S8).
OTHER_SALT_GASES = ("CO2", "CH4")

#: Root-choice threshold: a data point counts when the two roots differ by more, %.
ROOT_CHOICE_THRESHOLD_PCT = 1.0

#: Miss counts: a data point is missed when |dev| exceeds MISS_PCT; a model is
#: "within" on a missed point when |dev| <= NEAR_PCT.
MISS_PCT = 25.0
NEAR_PCT = 10.0

#: Calibration box of the salt fit: validation data points inside it are the
#: held-out set of each gas; points outside are scored per measurement series.
CALIBRATION_T_MAX_K = 473.15
CALIBRATION_P_MAX_MPA = 100.0

#: The two media of the calibration data.
FRESH_WATER = "fresh water"
NACL_BRINE = "NaCl brine"
MEDIA = (FRESH_WATER, NACL_BRINE)

_FILES = {FRESH_WATER: "freshwater_solubility.csv", NACL_BRINE: "brine_solubility.csv"}
_TEXT_COLUMNS = ("gas", "use", "series", "source", "salt", "same_lab_overlap", "sub_series", "drummond_derived", "group",
                 "medium", "reason", "source_name")


# =============================================================================
# Reading the data files
# =============================================================================

def load_rows(file_name: str, data_dir: str | Path | None = None) -> list[dict]:
    """Read one shipped data file, numbers as float (empty cells as None).

    Args:
        file_name: file in the data folder, e.g. "brine_solubility.csv".
        data_dir: data folder; None uses ``data/`` of the repository.

    Returns:
        the rows in file order, one dict per data point.
    """
    folder = DEFAULT_DATA_DIR if data_dir is None else Path(data_dir)
    with open(folder / file_name, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    for row in rows:
        for key, value in row.items():
            if key not in _TEXT_COLUMNS:
                row[key] = float(value) if value.strip() else None
    return rows


def calibration_rows(gas: str, medium: str, data_dir: str | Path | None = None) -> list[dict]:
    """The calibration (fit) data points of one gas in one medium, in file order.

    Args:
        gas: one of parameters.GASES.
        medium: FRESH_WATER or NACL_BRINE.
        data_dir: data folder; None uses ``data/``.

    Returns:
        rows with ``m_NaCl_mol_per_kg`` set to 0.0 for fresh water.

    Raises:
        ValueError: unknown medium.
    """
    if medium not in MEDIA:
        raise ValueError(f"medium must be one of {list(MEDIA)}; got {medium!r}")
    gas = parameters.gas_name(gas)
    rows = [r for r in load_rows(_FILES[medium], data_dir) if r["gas"] == gas and r["use"] == "fit"]
    if medium == FRESH_WATER:
        for r in rows:
            r["m_NaCl_mol_per_kg"] = 0.0
    return rows


# =============================================================================
# Deviations
# =============================================================================

def deviation_pct(m_calc: float, m_measured: float) -> float:
    """Relative deviation on the molality basis, 100 (m_calc / m_measured - 1), %."""
    return 100.0 * (m_calc / m_measured - 1.0)


def aad_bias_pct(deviations: list[float]) -> tuple[Optional[float], Optional[float]]:
    """(AAD, bias) in % of a list of deviations; (None, None) for an empty list."""
    n = len(deviations)
    if not n:
        return None, None
    return sum(abs(d) for d in deviations) / n, sum(deviations) / n


def _model_m_gas(gas: str, row: dict, coefficients_dir, root: str = "stable",
                 allow_extrapolation: bool = False) -> float:
    """This work's dissolved-gas molality at one data point (mol/kg water)."""
    result = sm.solve(gas, row["T_K"], row["P_MPa"] * PA_PER_MPA, row.get("m_NaCl_mol_per_kg") or 0.0, root=root,
                      coefficients_dir=coefficients_dir, allow_extrapolation=allow_extrapolation)
    return result.m_gas


# =============================================================================
# This work at every data point of a list (shared by the tables)
# =============================================================================

#: Why a data point has no score (the three reasons the tables count).
NO_USABLE_VALUE = "no usable value"            # the file has no T, P or measured value for it
OUTSIDE_FITTED_RANGE = "outside the fitted range"  # refused inside the limits, solved when extrapolating
NO_MODEL_VALUE = "no model value"              # refused even when extrapolating


def _usable(row: dict, measured: str) -> bool:
    return all(row.get(k) is not None for k in ("T_K", "P_MPa", measured))


def score_points(gas: str, rows: list[dict], *, allow_extrapolation: bool = False,
                 coefficients_dir: str | Path | None = None) -> list[dict]:
    """This work's dissolved gas at each data point, with the reason when there is none.

    A point is first solved inside the model's limits (or, with
    allow_extrapolation=True, at any state). A point the limits refuse is
    tried again with extrapolation only to tell "outside the fitted range"
    from "no model value"; that second value is not kept.

    Args:
        gas: one of parameters.GASES.
        rows: data points (dicts with T_K, P_MPa, m_gas_mol_per_kg and, in
            brine, m_NaCl_mol_per_kg; an empty cell is None).
        allow_extrapolation: solve outside the limits (with a warning, silenced here).
        coefficients_dir: coefficient folder; None uses ``published/``.

    Returns:
        one dict per row, in order: ``m_calc`` (mol/kg water or None),
        ``dev_pct`` (100 (m_calc / m_measured - 1) or None) and ``reason``
        ('' when scored, else one of the three reasons above).
    """
    out = []
    for row in rows:
        if not _usable(row, "m_gas_mol_per_kg") or ("m_NaCl_mol_per_kg" in row and row["m_NaCl_mol_per_kg"] is None):
            out.append({"m_calc": None, "dev_pct": None, "reason": NO_USABLE_VALUE})
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                m = _model_m_gas(gas, row, coefficients_dir, allow_extrapolation=allow_extrapolation)
            except (fw.SolutionFailure, ValueError) as first:
                reason = NO_MODEL_VALUE
                if not allow_extrapolation:
                    try:
                        _model_m_gas(gas, row, coefficients_dir, allow_extrapolation=True)
                        reason = OUTSIDE_FITTED_RANGE
                    except (fw.SolutionFailure, ValueError) as second:
                        reason = OUTSIDE_FITTED_RANGE if str(second) != str(first) else NO_MODEL_VALUE
                out.append({"m_calc": None, "dev_pct": None, "reason": reason})
                continue
        out.append({"m_calc": m, "dev_pct": deviation_pct(m, row["m_gas_mol_per_kg"]), "reason": ""})
    return out


def water_content_points(gas: str, rows: list[dict], coefficients_dir: str | Path | None = None) -> list[dict]:
    """This work's water content (vapour root) at each water-content data point.

        dev = 100 (y_calc / y_measured - 1)  %

    The water-content fit reads these points at any state, so they are solved
    with allow_extrapolation=True (the limits box is that of the solubility).

    Args:
        gas: one of parameters.GASES.
        rows: data points with T_K, P_MPa and y_water.
        coefficients_dir: coefficient folder; None uses ``published/``.

    Returns:
        one dict per row: ``y_calc`` and ``dev_pct``.

    Raises:
        RuntimeError: a water-content data point this work cannot solve.
    """
    out = []
    for row in rows:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                y = sm.water_content(gas, row["T_K"], row["P_MPa"] * PA_PER_MPA, 0.0, root="vapour",
                                     coefficients_dir=coefficients_dir, allow_extrapolation=True)
        except (fw.SolutionFailure, ValueError) as exc:
            raise RuntimeError(f"{gas} water content at T={row['T_K']} K, P={row['P_MPa']} MPa cannot be "
                               f"solved ({exc})") from exc
        out.append({"y_calc": y, "dev_pct": 100.0 * (y / row["y_water"] - 1.0)})
    return out


# =============================================================================
# Henry constant against Fernandez-Prini et al. (2003) (SI Table S2)
# =============================================================================

#: Temperature grid of the Henry-constant comparison: from 273.15 K in 10 K steps.
HENRY_T_START_K = 273.15
HENRY_T_STEP_K = 10.0


def henry_grid(gas: str, coefficients_dir: str | Path | None = None) -> list[float]:
    """Grid temperatures of the Henry-constant comparison, K.

    From the later of 273.15 K and the compilation's lower bound, in 10 K
    steps, to the earlier of the gas's core temperature limit and the
    compilation's upper bound (that end added when it is not on a step).
    Empty for a gas the compilation does not cover.
    """
    from .comparison import fernandez_prini_2003 as fp
    entry = fp.TABLE_3.get(parameters.gas_name(gas))
    if entry is None:
        return []
    core_max = parameters.load_coefficients(coefficients_dir).limits[parameters.gas_name(gas)].core_T_max_K
    lo, hi = max(HENRY_T_START_K, entry["T_min_K"]), min(core_max, entry["T_max_K"])
    grid, T = [], lo
    while T <= hi + 1e-9:
        grid.append(round(T, 2))
        T += HENRY_T_STEP_K
    if grid and abs(grid[-1] - hi) > 1e-6:
        grid.append(round(hi, 2))
    return grid


def henry_comparison(gas: str, coefficients_dir: str | Path | None = None) -> dict:
    """This work's Henry constant against the compilation's on its grid.

        dev = 100 (k_H,model / k_H,compilation - 1)  %

    Returns:
        {"T_K": [...], "model_Pa": [...], "compilation_Pa": [...], "dev_pct": [...],
         "n", "mean_signed_dev_pct", "mean_abs_dev_pct", "max_abs_dev_pct"};
        n = 0 (and no statistics) for a gas the compilation does not cover.
    """
    from .comparison import fernandez_prini_2003 as fp
    gas = parameters.gas_name(gas)
    if gas in ("C3H8", "n-C4H10"):
        # SI Table S5.1: experimental propane Henry constants and the recommended
        # butane solubilities, rather than Fernandez-Prini's six-gas compilation.
        from . import equation_of_state as eos
        import numpy as np
        with open(DEFAULT_DATA_DIR / "henry_reference.csv", encoding="utf-8", newline="") as f:
            references = [r for r in csv.DictReader(f) if r["gas"] == gas]
        grid = [float(r["T_K"]) for r in references]
        components = parameters.load_coefficients(coefficients_dir).components
        theirs = []
        for r, T in zip(references, grid):
            if r["reference_Pa"]:
                theirs.append(float(r["reference_Pa"]))
            else:
                # SDS-24 gives x at 101325 Pa gas partial pressure. Convert to
                # fugacity/x at Psat using pure-gas PR phi and Vinf = 76.6 cm3/mol.
                P = 101325.0
                log_phi = eos.ln_phi_mixture(T, P, [1.0, 0.0],
                    [components[gas], components["H2O"]], np.zeros((2, 2)), root="vapour")[0]
                theirs.append(math.exp(log_phi) * P / float(r["reference_x"])
                              / math.exp(76.6e-6 * P / (8.314462618 * T)))
    else:
        grid = henry_grid(gas, coefficients_dir)
        theirs = [fp.k_H_Pa(gas, T) for T in grid]
    ours = [sm.henry_constant_saturation_Pa(gas, T, coefficients_dir) for T in grid]
    devs = [100.0 * (o - t) / t for o, t in zip(ours, theirs)]
    out = {"T_K": grid, "model_Pa": ours, "compilation_Pa": theirs, "dev_pct": devs, "n": len(devs)}
    if devs:
        out.update(mean_signed_dev_pct=sum(devs) / len(devs), mean_abs_dev_pct=sum(abs(d) for d in devs) / len(devs),
                   max_abs_dev_pct=max(abs(d) for d in devs))
    return out


# =============================================================================
# Sechenov coefficients from matched pairs (SI Table S4)
# =============================================================================

#: A brine data point and a fresh-water data point of the same source pair up
#: within these windows; a pair enters the table when m_NaCl >= KS_M_MIN and
#: 0 < k_s <= KS_MAX (kg/mol).
KS_PAIR_DT_K = 0.05
KS_PAIR_DP_REL = 0.002
KS_M_MIN = 0.1
KS_MAX = 1.0


def _x(m: float) -> float:
    return m / (m + sm.MOL_WATER_PER_KG)


def sechenov_pairs(fresh_points: list[dict], brine_points: list[dict]) -> tuple[list[dict], dict]:
    """Matched (brine, fresh-water) pairs of one gas and their measured Sechenov coefficient.

    Each brine calibration point is paired with EVERY fresh-water calibration
    point of the same source within |dT| <= 0.05 K and |dP| / P <= 0.002;

        k_s = mean over the partners of ln(x_fresh / x_brine) / m_NaCl,
        x = m / (m + 55.508)   (natural log, molality basis, kg/mol).

    Args:
        fresh_points, brine_points: dicts with source, T_K, P_MPa, m_NaCl,
            m_measured and m_this_work (this work's molality there).

    Returns:
        (kept pairs, counts): each pair has the brine point, its partners,
        ``ks_measured`` and ``ks_this_work``; counts = {"pairs",
        "below_molality_floor", "outside_band", "kept"}.
    """
    by_source: dict = {}
    for w in fresh_points:
        by_source.setdefault(w["source"], []).append(w)
    kept, counts = [], {"pairs": 0, "below_molality_floor": 0, "outside_band": 0, "kept": 0}
    for b in brine_points:
        if b["m_NaCl"] <= 0.0:
            continue
        partners = [w for w in by_source.get(b["source"], [])
                    if abs(w["T_K"] - b["T_K"]) <= KS_PAIR_DT_K and abs(w["P_MPa"] - b["P_MPa"]) / b["P_MPa"] <= KS_PAIR_DP_REL]
        if not partners:
            continue
        counts["pairs"] += 1
        if b["m_NaCl"] < KS_M_MIN:
            counts["below_molality_floor"] += 1
            continue
        m = b["m_NaCl"]
        ks = sum(math.log(_x(w["m_measured"]) / _x(b["m_measured"])) / m for w in partners) / len(partners)
        if not 0.0 < ks <= KS_MAX:
            counts["outside_band"] += 1
            continue
        ours = sum(math.log(_x(w["m_this_work"]) / _x(b["m_this_work"])) / m for w in partners) / len(partners)
        kept.append({"brine": b, "partners": partners, "ks_measured": ks, "ks_this_work": ours})
    counts["kept"] = len(kept)
    return kept, counts


def sechenov_model_value(model, gas: str, pair: dict):
    """One comparison model's k_s on one pair (full range: its stated range ignored).

    A model that reads the dissolved-gas molality is evaluated once per
    fresh-water partner at the pair-mean molality 0.5 (m_brine + m_partner),
    and its value is the mean over the partners. None when the model gives no value.
    """
    b = pair["brine"]
    P_Pa = b["P_MPa"] * PA_PER_MPA
    if not model.uses_solute_molality:
        p = model.predict(gas, b["T_K"], P_Pa, b["m_NaCl"], ignore_stated_range=True)
        return p.value if p.status == STATUS_OK else None
    values = []
    for w in pair["partners"]:
        p = model.predict(gas, b["T_K"], P_Pa, b["m_NaCl"], m_solute=0.5 * (b["m_measured"] + w["m_measured"]),
                          ignore_stated_range=True)
        if p.status != STATUS_OK:
            return None
        values.append(p.value)
    return sum(values) / len(values)


def sechenov_table(gas: str, fresh_points: list[dict], brine_points: list[dict]) -> dict:
    """Sechenov coefficients of this work and of every k_s comparison model on the matched pairs of one gas.

        score = mean |k_s,model - k_s,measured|   (kg/mol, natural log, molality)

    Every model is evaluated at every pair over the full data range (its
    stated range ignored); a model that gives no value on a pair is scored on
    the pairs it does give (``n_scored`` says how many).

    Args:
        gas: one of parameters.GASES.
        fresh_points, brine_points: calibration points as returned by
            point_deviations (they carry m_this_work).

    Returns:
        {"counts": sechenov_pairs counts, "n_pairs", "this_work": {"mean_abs_dev"},
         "models": {name: {"n_scored", "mean_abs_dev"}}}.
    """
    gas = parameters.gas_name(gas)
    pairs, counts = sechenov_pairs(fresh_points, brine_points)
    out = {"counts": counts, "n_pairs": len(pairs), "this_work": None, "models": {}}
    if not pairs:
        return out
    measured = [p["ks_measured"] for p in pairs]
    out["this_work"] = {"mean_abs_dev": sum(abs(p["ks_this_work"] - k) for p, k in zip(pairs, measured)) / len(pairs)}
    for model in comparison.models_covering(gas):
        if model.quantity != "k_s":
            continue
        devs = [abs(v - k) for v, k in ((sechenov_model_value(model, gas, p), k) for p, k in zip(pairs, measured))
                if v is not None]
        out["models"][model.name] = {"n_scored": len(devs),
                                     "mean_abs_dev": sum(devs) / len(devs) if devs else None}
    return out


# =============================================================================
# Other chloride salts (SI Table S8)
# =============================================================================

def refusal_reason(exc: Exception) -> str:
    """A short reason for a data point the model cannot solve."""
    msg = str(exc)
    if msg.startswith("water_reference_failure") and "water critical temperature" in msg:
        return (f"water reference refuses: T at or above the critical temperature of water "
                f"({wp.T_CRIT_H2O_K:g} K)")
    return f"{type(exc).__name__}: {msg.splitlines()[0][:160] if msg else ''}"


def other_salt_table(gases: tuple = OTHER_SALT_GASES, data_dir: str | Path | None = None,
                     coefficients_dir: str | Path | None = None) -> dict:
    """Score the other-salt prediction (salt_model.solubility_other_salt) per gas and salt.

    Args:
        gases: gases to score, in the order of the table.
        data_dir: data folder; None uses ``data/``.
        coefficients_dir: coefficient folder; None uses ``published/``.

    Returns:
        {"cells": [...], "total": {...}}. One cell per gas and salt, ordered by
        gas, then by attempted points (most first), then by salt name, with
        ``points`` (solved), ``sources`` (measurement series among the solved
        points), ``solved``, ``attempted``, ``aad_pct``, ``bias_pct`` and
        ``refused`` (per reason: rows, series, T_K_min, T_K_max). ``total``
        has attempted, solved, refused, aad_pct and bias_pct.

    Raises:
        ValueError: a data point whose ion vector the prediction does not take.
    """
    names = [parameters.gas_name(g) for g in gases]
    cells: dict = {}
    for row in load_rows("other_salt_solubility.csv", data_dir):
        if row["gas"] not in names:
            continue
        molality = {ion: row[f"m_{ion}_mol_per_kg"] for ion in sm.CHLORIDE_IONS}
        sm.check_chloride_brine(molality)  # a data point the prediction refuses is a data error, never skipped
        c = cells.setdefault((row["gas"], row["salt"]), dict(attempted=0, devs=[], series=set(), refused=Counter(),
                                                            refused_series=set(), refused_T=[]))
        c["attempted"] += 1
        try:
            m_calc, _a_w = sm.solubility_other_salt(row["gas"], row["T_K"], row["P_MPa"] * PA_PER_MPA, molality,
                                                    coefficients_dir=coefficients_dir)
        except (fw.SolutionFailure, ValueError) as exc:
            c["refused"][refusal_reason(exc)] += 1
            c["refused_series"].add(row["series"])
            c["refused_T"].append(row["T_K"])
            continue
        c["devs"].append(deviation_pct(m_calc, row["m_gas_mol_per_kg"]))
        c["series"].add(row["series"])
    out = []
    for (gas, salt), c in sorted(cells.items(), key=lambda kv: (names.index(kv[0][0]), -kv[1]["attempted"], kv[0][1])):
        aad, bias = aad_bias_pct(c["devs"])
        refused = [dict(reason=why, rows=n, series=sorted(c["refused_series"]),
                        T_K_min=min(c["refused_T"]), T_K_max=max(c["refused_T"]))
                   for why, n in sorted(c["refused"].items())]
        out.append(dict(gas=gas, salt=salt, points=len(c["devs"]), sources=len(c["series"]),
                        solved=len(c["devs"]), attempted=c["attempted"], aad_pct=aad, bias_pct=bias, refused=refused))
    all_devs = [d for c in cells.values() for d in c["devs"]]
    attempted = sum(c["attempted"] for c in cells.values())
    aad, bias = aad_bias_pct(all_devs)
    return dict(cells=out, total=dict(attempted=attempted, solved=len(all_devs), refused=attempted - len(all_devs),
                                      aad_pct=aad, bias_pct=bias))


# =============================================================================
# k_ij moved away from its fitted value (Section 4.5, SI Table S5)
# =============================================================================

def freshwater_deviations_at_kij(gas: str, rows: list[dict], kij: float,
                                 coefficients_dir: str | Path | None = None) -> list[float]:
    """This work's deviations on fresh-water data points with k_ij replaced.

    The other fresh-water constants (eta, tau, beta, Gamma) stay as stored;
    only the Peng-Robinson interaction parameter is set to ``kij``. Each
    point is solved on the stable root in pure water, as in the fit, and

        dev = 100 (m_calc / m_measured - 1)  %.

    Args:
        gas: one of parameters.GASES.
        rows: fresh-water data points (T_K, P_MPa, m_gas_mol_per_kg).
        kij: the interaction parameter to use.
        coefficients_dir: coefficient folder; None uses ``published/``.

    Returns:
        one deviation per row, in order.

    Raises:
        RuntimeError: a data point that cannot be solved (no point is dropped).
    """
    gas = parameters.gas_name(gas)
    coeffs = parameters.load_coefficients(coefficients_dir)
    constants = coeffs.freshwater[gas]._replace(kij=float(kij))
    water, gas_comp = coeffs.components[parameters.WATER], coeffs.components[gas]
    out = []
    for row in rows:
        try:
            m_gas, _y_w, _fresh = sm.solve_brine_state(gas_comp, water, constants, row["T_K"],
                                                       row["P_MPa"] * PA_PER_MPA, 0.0, 0.0, root="stable")
        except (fw.SolutionFailure, ValueError) as exc:
            raise RuntimeError(f"{gas} at T={row['T_K']} K, P={row['P_MPa']} MPa, k_ij={kij}: cannot be "
                               f"solved ({exc})") from exc
        out.append(deviation_pct(m_gas, row["m_gas_mol_per_kg"]))
    return out


# =============================================================================
# Root choice (Section 2.1)
# =============================================================================

def root_molalities(gas: str, rows: list[dict], root: str, coefficients_dir: str | Path | None = None) -> list[float]:
    """This work's dissolved-gas molality at each data point on one root ("stable" or "vapour").

    Raises:
        RuntimeError: a data point the root cannot solve.
    """
    out = []
    for row in rows:
        try:
            out.append(_model_m_gas(gas, row, coefficients_dir, root=root))
        except (fw.SolutionFailure, ValueError) as exc:
            raise RuntimeError(f"{gas} at T={row['T_K']} K, P={row['P_MPa']} MPa: the {root} root cannot be "
                               f"solved ({exc})") from exc
    return out


def root_difference_table(threshold_pct: float = ROOT_CHOICE_THRESHOLD_PCT, gases: Optional[tuple] = None,
                      data_dir: str | Path | None = None,
                      coefficients_dir: str | Path | None = None, molalities: Optional[dict] = None) -> dict:
    """How far the dissolved gas moves on the vapour root, over the calibration data points.

    The model takes the dissolved gas on the root of lower Gibbs energy
    ("stable") and the water content on the vapour root. For every
    calibration data point (fresh water and NaCl brine) the dissolved gas is
    computed on both roots and

        d = 100 |m_vapour / m_stable - 1|  %.

    Args:
        threshold_pct: a data point counts when d exceeds it, %.
        gases: gases to measure; None measures all eight.
        data_dir: data folder; None uses ``data/``.
        coefficients_dir: coefficient folder; None uses ``published/``.
        molalities: {gas: {medium: (m_stable list, m_vapour list)}} over the
            calibration rows in file order, computed before; None computes
            them here (root_molalities).

    Returns:
        {"gases": {gas: {medium: {"n_rows", "max_diff_pct", "n_rows_over_threshold",
        "worst_T_K", "worst_P_MPa"}}}, "total": {"n_rows", "n_rows_over_threshold"},
        "threshold_pct"}.

    Raises:
        RuntimeError: a data point that one of the two roots cannot solve.
    """
    out = {"threshold_pct": threshold_pct, "gases": {}, "total": {"n_rows": 0, "n_rows_over_threshold": 0}}
    for gas in (parameters.GASES if gases is None else [parameters.gas_name(g) for g in gases]):
        out["gases"][gas] = {}
        for medium in MEDIA:
            rows = calibration_rows(gas, medium, data_dir)
            if molalities is None:
                stable = root_molalities(gas, rows, "stable", coefficients_dir)
                vapour = root_molalities(gas, rows, "vapour", coefficients_dir)
            else:
                stable, vapour = molalities[gas][medium]
            n = n_over = 0
            worst, worst_row = 0.0, None
            for row, m_stable, m_vapour in zip(rows, stable, vapour, strict=True):
                d = 100.0 * abs(m_vapour / m_stable - 1.0)
                n += 1
                n_over += d > threshold_pct
                if d > worst:
                    worst, worst_row = d, row
            out["gases"][gas][medium] = {
                "n_rows": n, "max_diff_pct": worst, "n_rows_over_threshold": n_over,
                "worst_T_K": None if worst_row is None else worst_row["T_K"],
                "worst_P_MPa": None if worst_row is None else worst_row["P_MPa"]}
            out["total"]["n_rows"] += n
            out["total"]["n_rows_over_threshold"] += n_over
    return out


# =============================================================================
# Cross-model miss counts (Section 6.1)
# =============================================================================

def _x_gas_models(gas: str) -> list:
    """The full solubility models (quantity x_gas) of aquasolx.comparison that cover a gas."""
    return [m for m in comparison.models_covering(gas) if m.quantity == "x_gas"]


def _median(values: list) -> Optional[float]:
    return statistics.median(values) if values else None


def _same_side(a: float, b: float) -> bool:
    return (a > 0) == (b > 0)


def _miss_entry(p: dict, miss_pct: float, near_pct: float) -> dict:
    ours, devs = p["dev_this_work_pct"], p["dev_pct"]
    valued = {m: d for m, d in devs.items() if d is not None}
    return {**{k: p[k] for k in ("T_K", "P_MPa", "m_NaCl", "m_measured", "dev_this_work_pct")},
            "dev_pct": devs,
            "models_miss_same_side": sorted(m for m, d in valued.items() if abs(d) > miss_pct and _same_side(d, ours)),
            "models_miss_other_side": sorted(m for m, d in valued.items()
                                             if abs(d) > miss_pct and not _same_side(d, ours)),
            "models_within_near": sorted(m for m, d in valued.items() if abs(d) <= near_pct),
            "models_no_value": sorted(m for m, d in devs.items() if d is None)}


def _per_model(points: list, misses: list, names: list, miss_pct: float, near_pct: float) -> dict:
    out = {}
    for m in names:
        all_v = [p["dev_pct"][m] for p in points if p["dev_pct"][m] is not None]
        on = [(p["dev_pct"][m], p["dev_this_work_pct"]) for p in misses if p["dev_pct"][m] is not None]
        out[m] = {
            "all_points": {"n_value": len(all_v), "n_no_value": len(points) - len(all_v),
                           "n_miss": sum(abs(d) > miss_pct for d in all_v), "median_dev_pct": _median(all_v)},
            "on_our_misses": {"n_value": len(on), "n_no_value": len(misses) - len(on),
                              "n_miss_same_side": sum(abs(d) > miss_pct and _same_side(d, o) for d, o in on),
                              "n_miss_other_side": sum(abs(d) > miss_pct and not _same_side(d, o) for d, o in on),
                              "n_within_near": sum(abs(d) <= near_pct for d, _ in on),
                              "median_dev_pct": _median([d for d, _ in on])}}
    return out


def _group(points: list, names: list, miss_pct: float, near_pct: float) -> dict:
    misses = [p for p in points if abs(p["dev_this_work_pct"]) > miss_pct]
    return {"n_points": len(points), "n_our_miss": len(misses),
            "n_our_miss_high": sum(p["dev_this_work_pct"] > 0 for p in misses),
            "n_our_miss_low": sum(p["dev_this_work_pct"] < 0 for p in misses),
            "median_dev_this_work_on_misses_pct": _median([p["dev_this_work_pct"] for p in misses]),
            "per_model": _per_model(points, misses, names, miss_pct, near_pct),
            "misses": [_miss_entry(p, miss_pct, near_pct) for p in misses]}


def calibration_deviations(gas: str, medium: str, data_dir: str | Path | None = None,
                           coefficients_dir: str | Path | None = None) -> list[dict]:
    """Deviation of this work and of every full solubility model at each calibration data point.

    Args:
        gas: one of parameters.GASES.
        medium: FRESH_WATER or NACL_BRINE.
        data_dir: data folder; None uses ``data/``.
        coefficients_dir: coefficient folder; None uses ``published/``.

    Returns:
        one dict per data point, in file order: source, T_K, P_MPa, m_NaCl,
        m_measured, dev_this_work_pct and dev_pct (model name -> deviation, %, or
        None where the model gives no value), for every x_gas model of
        aquasolx.comparison that covers the gas, over the full data range.

    Raises:
        RuntimeError: a calibration data point this work cannot solve.
    """
    return point_deviations(parameters.gas_name(gas), calibration_rows(gas, medium, data_dir), coefficients_dir)


def point_deviations(gas: str, rows: list[dict], coefficients_dir: str | Path | None = None,
                     with_models: bool = True) -> list[dict]:
    """calibration_deviations on a given list of calibration data points (any part of one gas and medium).

    Rows need T_K, P_MPa, m_NaCl_mol_per_kg (0.0 in fresh water), m_gas_mol_per_kg, source and series; the
    return is as calibration_deviations, plus ``series``, ``sub_series`` (the part of the series, '' when the
    row has none) and ``m_this_work``. with_models=False evaluates this work only (``dev_pct`` is then empty).
    """
    gas = parameters.gas_name(gas)
    models = _x_gas_models(gas) if with_models else []
    points = []
    for row in rows:
        try:
            m_ours = _model_m_gas(gas, row, coefficients_dir)
        except (fw.SolutionFailure, ValueError) as exc:
            raise RuntimeError(f"{gas} at T={row['T_K']} K, P={row['P_MPa']} MPa, m_NaCl="
                               f"{row['m_NaCl_mol_per_kg']}: this work cannot solve a calibration data point "
                               f"({exc})") from exc
        devs = {}
        for m in models:
            pred = m.predict(gas, row["T_K"], row["P_MPa"] * PA_PER_MPA, row["m_NaCl_mol_per_kg"],
                             ignore_stated_range=True)
            devs[m.name] = (deviation_pct(molality_from_x(pred.value), row["m_gas_mol_per_kg"])
                            if pred.status == STATUS_OK else None)
        points.append({"source": row["source"], "series": row["series"], "sub_series": row.get("sub_series") or "",
                       "T_K": row["T_K"], "P_MPa": row["P_MPa"],
                       "m_NaCl": row["m_NaCl_mol_per_kg"], "m_measured": row["m_gas_mol_per_kg"],
                       "m_this_work": m_ours,
                       "dev_this_work_pct": deviation_pct(m_ours, row["m_gas_mol_per_kg"]),
                       "dev_pct": devs})
    return points


def cross_model_misses(miss_pct: float = MISS_PCT, near_pct: float = NEAR_PCT, gases: Optional[tuple] = None,
                       data_dir: str | Path | None = None,
                       coefficients_dir: str | Path | None = None, points: Optional[dict] = None) -> dict:
    """The calibration data points this work misses, and every other model there.

    Every full solubility model of aquasolx.comparison that covers the gas
    is evaluated at every calibration data point over the full data range
    (ignore_stated_range=True). A point a model cannot evaluate counts as
    "no value", never as a miss.

    Args:
        miss_pct: a point is missed when |dev| exceeds it, %.
        near_pct: a model is within on a missed point when |dev| <= it, %.
        gases: gases to evaluate; None evaluates all eight.
        data_dir: data folder; None uses ``data/``.
        coefficients_dir: coefficient folder; None uses ``published/``.
        points: {gas: {medium: calibration_deviations(...)}} computed before
            (the same points); None computes them here.

    Returns:
        {"miss_pct", "near_pct", "cells": {gas: {medium: cell}}, "totals"}; a
        cell has the models, n_points, n_our_miss (high, low), the median
        deviation on the misses, per_model counts over all points and over
        this work's misses, and the same per source (``sources``, each with
        its list of misses).

    Raises:
        RuntimeError: a calibration data point this work cannot solve.
    """
    doc = {"miss_pct": miss_pct, "near_pct": near_pct, "cells": {}, "totals": {"n_points": 0, "n_our_miss": 0}}
    for gas in (parameters.GASES if gases is None else [parameters.gas_name(g) for g in gases]):
        names = [m.name for m in _x_gas_models(gas)]
        for medium in MEDIA:
            pts = (points[gas][medium] if points is not None
                   else calibration_deviations(gas, medium, data_dir, coefficients_dir))
            if not pts:
                continue
            by_source: dict = {}
            for p in pts:
                by_source.setdefault(p["source"], []).append(p)
            cell = _group(pts, names, miss_pct, near_pct)
            del cell["misses"]  # listed once, under their source
            cell = {"models": names, **cell,
                    "sources": {s: _group(ps, names, miss_pct, near_pct) for s, ps in sorted(by_source.items())}}
            doc["cells"].setdefault(gas, {})[medium] = cell
            doc["totals"]["n_points"] += cell["n_points"]
            doc["totals"]["n_our_miss"] += cell["n_our_miss"]
    return doc


# =============================================================================
# Validation data points in NaCl brine (SI Table S3)
# =============================================================================

def validation_scores(data_dir: str | Path | None = None,
                      coefficients_dir: str | Path | None = None) -> dict:
    """Score the NaCl-brine validation data points (set aside before fitting).

    Every validation data point of ``brine_solubility.csv`` that has a NaCl
    molality is predicted with the published coefficients (no refit; points
    outside the gas's limits are evaluated as extrapolations). A seawater
    series is scored at the NaCl molality of the same salinity. Points inside
    the calibration box of the salt fit (T <= 473.15 K, P <= 100 MPa) form
    each gas's held-out set; points outside it are still scored per
    measurement series.

    Args:
        data_dir: data folder; None uses ``data/``.
        coefficients_dir: coefficient folder; None uses ``published/``.

    Returns:
        {gas: {"held_out": {"n", "aad_pct", "bias_pct"},
               "series": {series: {"salt", "n", "aad_pct", "bias_pct", "in_calibration_box",
                                   "T_K_min", "T_K_max", "P_MPa_min", "P_MPa_max"}},
               "unscored": [{"series", "reason"}]}}
        for every gas with validation data points in NaCl brine.

    Raises:
        RuntimeError: a validation data point the model cannot solve.
    """
    out: dict = {}
    for row in load_rows("brine_solubility.csv", data_dir):
        if row["use"] != "validation":
            continue
        g = out.setdefault(row["gas"], {"held_out": [], "series": {}, "unscored": []})
        if row["m_NaCl_mol_per_kg"] is None or row["m_gas_mol_per_kg"] is None:
            g["unscored"].append({"series": row["series"], "reason": "no NaCl molality given by the source"})
            continue
        try:
            with warnings.catch_warnings():  # extrapolated points are expected here and flagged per series
                warnings.simplefilter("ignore")
                m_calc = _model_m_gas(row["gas"], row, coefficients_dir, allow_extrapolation=True)
        except (fw.SolutionFailure, ValueError) as exc:
            raise RuntimeError(f"{row['gas']} validation point {row['series']} at T={row['T_K']} K, "
                               f"P={row['P_MPa']} MPa cannot be solved ({exc})") from exc
        dev = deviation_pct(m_calc, row["m_gas_mol_per_kg"])
        in_box = row["T_K"] <= CALIBRATION_T_MAX_K and row["P_MPa"] <= CALIBRATION_P_MAX_MPA
        s = g["series"].setdefault(row["series"], {"salt": row["salt"], "devs": [], "in_box": [], "T": [], "P": []})
        s["devs"].append(dev)
        s["in_box"].append(in_box)
        s["T"].append(row["T_K"])
        s["P"].append(row["P_MPa"])
        if in_box:
            g["held_out"].append(dev)
    for g in out.values():
        aad, bias = aad_bias_pct(g["held_out"])
        g["held_out"] = {"n": len(g["held_out"]), "aad_pct": aad, "bias_pct": bias}
        for name, s in list(g["series"].items()):
            aad, bias = aad_bias_pct(s["devs"])
            g["series"][name] = {"salt": s["salt"], "n": len(s["devs"]), "aad_pct": aad, "bias_pct": bias,
                                 "in_calibration_box": all(s["in_box"]),
                                 "T_K_min": min(s["T"]), "T_K_max": max(s["T"]),
                                 "P_MPa_min": min(s["P"]), "P_MPa_max": max(s["P"])}
    return out
