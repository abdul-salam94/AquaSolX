#!/usr/bin/env python3
"""
Write single-gas result tables and data figures of the paper and SI.

This step takes the data and coefficients of step 01 and the model scores of
step 08, scores the remaining data points (validation data points, data
points outside the fitted range, water content, other chloride salts) and
writes, under output/: one plain CSV per paper table, per Supporting
Information table, per Supporting Information gas part and per group of
numbers in the text (tables/), the numbers behind every figure with the
figure itself (figures/), and an aligned-column summary (summary.txt).

Method
------
1. Counts and ranges (Table 2, Table 1 "This work", the brine measurement
   series): plain counts, minima and maxima over the shipped rows by use
   (fit = calibration, validation, outside range).
2. Coefficients (Tables 3 and 5): read from the coefficient folder, never
   recomputed.
3. Scores of this work, molality basis:
       dev = 100 (m_calc / m_measured - 1) %,  AAD = mean |dev|,  bias = mean dev,
   per gas and medium, per source and measurement series (with the share of
   the data points of the medium), on the validation data points (inside the
   fitted range only for fresh water; extrapolated for NaCl brine and for the
   H2S data points above the fitted range, which are banded by temperature).
4. Water content (Table S6.1): this work on the vapour root against every
   water-content data point, AAD of 100 (y_calc / y_measured - 1).
5. The lifted groups of aquasolx.scoring: other chloride salts (Table S17.1),
   the vapour against the stable root (Section 2.1), the misses (Section 6.1).
6. Text numbers: the pressure bands of H2, the Wiebe and Gaddy points, the
   n-C4H10 two-source pairs, the salting-out ratio of the held-out Aljeban et
   al. (2026) series (model brine over model fresh water at each pressure).
7. Validation results (published/validation/, written by the validation
   route): the five-fold cross-validation of the fresh-water fit, the
   leave-one-measurement-series-out scores of every salt shape, the shape
   selection, the extrapolation guard and the n-C4H10 Gamma check. They are
   read, checked against this run (fold sizes and same-lab flags against the
   shipped data, the adopted scores against this run's scores, the median and
   the pooled held-out score against the folds, and the selection rule
   below), and written in the paper's layout. Selection rule of the salt
   shape: among the shapes the guard and interval checks admit, best = the lowest held-out score;
   the shapes within best + band are eligible; the adopted shape is the
   eligible one with the lowest calibration AAD.
8. k_ij band (SI Table S6.1, Section 4.5): k_ij is moved over
       k = k_ij (1 - w) ... k_ij (1 + w)   (grid_points values, plus k_ij)
   with the other fresh-water constants fixed, w from
   published/kij_sweep_width.csv; the AAD of the fresh-water calibration data
   points is computed at each k and its spread (max - min, percentage
   points) is reported per gas and as the largest over the gases.
9. Cited literature values (published/literature_values.csv):
   C2H6 (SI Table S15.2): the over-prediction implied by the two Sechenov
       constants alone, 100 (10^((k_series - k_smoothed) c) - 1) %, at the
       lowest and highest NaCl molality c of the validation series;
   Note S2: the Ziabakhsh-Ganji and Kooi (2012) port against the paper's own
       Fig. 2a curve (largest |x_port / x_curve - 1|, and that value rounded
       up to one decimal as the printed bound) and Table 6 (mean of the
       printed deviations; AAD of the port, in mole fraction).
10. Figures 2-8 and the ten revised SI figures (pipeline/figures.py): the model curves and the
   data points as drawn, written as data and drawn as PNG.

Why one table per printed table?
--------------------------------
Each number of the paper sits in one output file under the paper's own column
names, so a reader can find any printed value and see the rows behind it.
Every value is written at full precision; the paper rounds.

Inputs / Outputs
----------------
Reads : the dictionary of steps 01 and 08; published/validation/*.csv,
        published/kij_sweep_width.csv, published/literature_values.csv
Writes: output/tables/*.csv, output/figures/*, output/summary.txt
        (nothing is written outside the output folder)

Usage
-----
  python run.py reproduce                  # every table and figure
  python run.py reproduce --quick          # headline tables only (Tables 2-6
                                           # for this work), no figures
"""

from __future__ import annotations

import json
import math
import statistics
import sys
import warnings
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np

from aquasolx import parameters, scoring
from aquasolx.comparison import ziabakhsh_ganji_kooi_2012 as zg
from aquasolx import salt_model as sm
from aquasolx import water_properties as wp

from pipeline import shared

# =============================================================================
# Configuration
# =============================================================================

GASES = parameters.GASES
FRESH, BRINE = scoring.FRESH_WATER, scoring.NACL_BRINE
#: SI gas part of each gas.
SI_PART = {"H2": "S1", "CH4": "S2", "CO2": "S3", "N2": "S4", "H2S": "S5", "C2H6": "S6", "C3H8": "S7",
           "n-C4H10": "S8"}
#: The three media of the per-source tables.
MEDIUM_FRESH = "fresh water"
MEDIUM_BRINE_FIT = "brine, calibration data points"
MEDIUM_BRINE_VALIDATION = "brine, validation set"
#: H2S data points above the fitted range, banded by temperature (K): (473.15, 543.15], (543.15, 623.15], above.
H2S_BAND_EDGES_K = (473.15, 543.15, 623.15)
#: The source whose data points the last column of Table S11.5 counts (every one, whether drummond_derived or not).
DRUMMOND_SOURCE = "Drummond1981"
#: Text numbers of the H2 fresh-water paragraph.
H2_LOW_BAND_MPA = (0.0, 1.0)
H2_STORAGE_BAND_MPA = (5.0, 35.0)
WIEBE_SOURCE = "Wiebe1934"
WIEBE_T_COLD_K = 273.15
WIEBE_P_PARTIAL_MPA = (2.53, 81.06)     # H2 partial pressures printed by the source; total = partial + p_sat(T)
#: CH4: the cold, high-pressure data set measured in the hydrate region, on its 298.15 K isotherm.
OU_SOURCE, OU_T_K = "Ou2015", 298.15
#: The hot end of the CO2 fresh-water data and of the H2S brine data starts above this temperature.
HOT_EDGE_K = 373.15
#: C3H8: the highest pressure of the sources other than this one.
C3H8_MAIN_SOURCE = "Kobayashi1953"
#: n-C4H10 two-source states: (Wehe1961, Reamer1952) data points with |dT| < 0.3 K and |dP|/P < 2 %.
TWO_SOURCE = ("Wehe1961", "Reamer1952")
TWO_SOURCE_DT_K, TWO_SOURCE_DP_REL = 0.3, 0.02
#: The held-out measurement series whose salting-out ratio the paper compares (fresh water and NaCl at one T, m).
RATIO_SOURCE = "Aljeban2026"
RATIO_GASES = ("H2", "CH4")
#: Shipped results and literature values (read only; published/ is never written).
VALIDATION_DIR = shared.PUBLISHED_DIR / "validation"
KIJ_WIDTH_FILE = shared.PUBLISHED_DIR / "kij_sweep_width.csv"
LITERATURE_FILE = shared.PUBLISHED_DIR / "literature_values.csv"
#: The shipped validation results must agree with this run's own numbers to this many percentage points.
CHECK_PP = 1.0e-9
GAMMA_WORD = {"zero": "fixed at 0", "fitted": "fitted"}
#: C2H6 validation series whose Sechenov constant the compilation evaluator doubts (SI Table S15.2).
SECHENOV_GAS, SECHENOV_SOURCE = "C2H6", "Czerski1962"
SECHENOV_SERIES_ITEM = "Sechenov constant of the measurement series (Czerski and Czaplinski 1962)"
SECHENOV_SMOOTHED_ITEM = "Sechenov constant, smoothed value of the evaluator"
#: Ziabakhsh-Ganji and Kooi (2012), the items of literature_values.csv used by Note S1.
ZG_FIG2A_ITEM = "Fig. 2a: model curve, mole fraction x 100, read from the figure"
ZG_TABLE6_X_ITEM = "Table 6: measured mole fraction x 100"
ZG_TABLE6_AD_ITEM = "Table 6: printed absolute deviation of the model"
NOTE_S1_BOUND_DECIMALS = 1
PA_PER_BAR = 1.0e5


def _stats(devs: list[float]) -> tuple:
    aad, bias = scoring.aad_bias_pct(devs)
    return len(devs), aad, bias


def _span(values: list[float]) -> tuple:
    values = [v for v in values if v is not None]
    return (min(values), max(values)) if values else (None, None)


# =============================================================================
# Model evaluations not made in step 08
# =============================================================================

def evaluate(ctx: dict) -> dict:
    """Score the validation, outside-range and water-content data points and the vapour root (in parallel)."""
    workers, cdir, data = ctx.get("workers", 1), ctx["coefficients_dir"], ctx["data"]
    jobs = []        # (function, args, keywords, key)

    def add(function, gas, rows, key, *extra, **kw):
        for piece in shared.chunks(rows):
            jobs.append((function, (gas, piece, *extra), kw, key))

    for gas in GASES:
        fresh_val = [r for r in data["freshwater"] if r["gas"] == gas and r["use"] == "validation"]
        add(scoring.score_points, gas, fresh_val, ("fresh validation", gas), allow_extrapolation=False,
            coefficients_dir=cdir)
        add(scoring.water_content_points, gas, [r for r in data["water_content"] if r["gas"] == gas],
            ("water content", gas), coefficients_dir=cdir)
        for medium, key in ((FRESH, "freshwater"), (BRINE, "brine")):
            rows = [dict(r) for r in data[key] if r["gas"] == gas and r["use"] == "fit"]
            if medium == FRESH:
                for r in rows:
                    r["m_NaCl_mol_per_kg"] = 0.0
            add(scoring.root_molalities, gas, rows, ("vapour", gas, medium), root="vapour", coefficients_dir=cdir)
    h2s_out = {key: [r for r in data[key] if r["gas"] == "H2S" and r["use"] == "outside range"]
               for key in ("freshwater", "brine")}
    for key, rows in h2s_out.items():
        add(scoring.score_points, "H2S", rows, ("h2s outside", key), allow_extrapolation=True, coefficients_dir=cdir)
    # model at zero salt at the held-out brine points of the salting-out ratio
    for gas in RATIO_GASES:
        rows = [dict(r, m_NaCl_mol_per_kg=0.0) for r in data["brine"]
                if r["gas"] == gas and r["use"] == "validation" and r["source"] == RATIO_SOURCE]
        add(scoring.score_points, gas, rows, ("ratio fresh", gas), allow_extrapolation=True, coefficients_dir=cdir)
    # the k_ij band: the fresh-water calibration data points at every k of the gas's grid
    grids = kij_grids(ctx)
    for gas, grid in grids.items():
        rows = [r for r in data["freshwater"] if r["gas"] == gas and r["use"] == "fit"]
        for k in grid:
            add(scoring.freshwater_deviations_at_kij, gas, rows, ("kij", gas, k), k, coefficients_dir=cdir)

    by_keywords: dict = defaultdict(list)
    for i, (function, args, kw, key) in enumerate(jobs):
        by_keywords[(function, tuple(sorted(kw.items())))].append(i)
    results: list = [None] * len(jobs)
    for (function, kw), idx in by_keywords.items():
        out = shared.run_tasks(function, [jobs[i][1] for i in idx], workers, **dict(kw))
        for i, r in zip(idx, out):
            results[i] = r
    merged: dict = defaultdict(list)
    for (_f, _a, _k, key), r in zip(jobs, results):
        merged[key].extend(r)
    ev = {"fresh_validation": {g: merged[("fresh validation", g)] for g in GASES},
          "water_content": {g: merged[("water content", g)] for g in GASES},
          "vapour": {g: {m: merged[("vapour", g, m)] for m in (FRESH, BRINE)} for g in GASES},
          "h2s_outside": {k: (h2s_out[k], merged[("h2s outside", k)]) for k in h2s_out},
          "ratio_fresh": {g: merged[("ratio fresh", g)] for g in RATIO_GASES},
          "kij": {g: [(k, merged[("kij", g, k)]) for k in grid] for g, grid in grids.items()}}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ev["brine_validation"] = scoring.validation_scores(ctx.get("data_dir"), cdir)
        ev["brine_validation_points"] = {
            g: scoring.score_points(g, [r for r in data["brine"] if r["gas"] == g and r["use"] == "validation"],
                                    allow_extrapolation=True, coefficients_dir=cdir) for g in GASES}
    ev["other_salt"] = scoring.other_salt_table(data_dir=ctx.get("data_dir"), coefficients_dir=cdir)
    cal = ctx["calibration"]
    molalities = {g: {m: ([p["m_this_work"] for p in cal[g][m]], ev["vapour"][g][m]) for m in (FRESH, BRINE)}
                  for g in GASES}
    ev["roots"] = scoring.root_difference_table(data_dir=ctx.get("data_dir"), coefficients_dir=cdir,
                                                molalities=molalities)
    return ev


# =============================================================================
# Tables: data counts, ranges and coefficients
# =============================================================================

def table_2(ctx: dict) -> tuple[list[str], list[list]]:
    """Table 2: data points per gas, by medium and use (with the data points set aside for other reasons, the
    bracketed counts), and the ranges of the calibration data points."""
    d = ctx["data"]
    head = ["Gas", "Sources, fresh water", "Sources, NaCl brine", "Calibration data points, fresh water",
            "Calibration data points, NaCl brine", "Validation data points, fresh water",
            "Validation data points, NaCl brine", "Set aside outside the fitted range, fresh water",
            "Set aside outside the fitted range, NaCl brine", "Set aside for other reasons, fresh water",
            "Set aside for other reasons, NaCl brine", "T min, fresh water (K)", "T max, fresh water (K)",
            "P min, fresh water (MPa)", "P max, fresh water (MPa)", "T min, NaCl brine (K)",
            "T max, NaCl brine (K)", "P min, NaCl brine (MPa)", "P max, NaCl brine (MPa)",
            "m NaCl min (mol/kg)", "m NaCl max (mol/kg)"]
    rows, tot = [], Counter()
    src_fresh, src_brine = set(), set()
    for gas in GASES:
        f = [r for r in d["freshwater"] if r["gas"] == gas]
        b = [r for r in d["brine"] if r["gas"] == gas]
        ff = [r for r in f if r["use"] == "fit"]
        bf = [r for r in b if r["use"] == "fit"]
        c = {"sf": len({r["source"] for r in ff}), "sb": len({r["source"] for r in bf}), "nf": len(ff), "nb": len(bf),
             "vf": sum(r["use"] == "validation" for r in f),
             "vb": sum(r["use"] == "validation" and r["salt"] == "NaCl" for r in b),
             "of": sum(r["use"] == "outside range" for r in f), "ob": sum(r["use"] == "outside range" for r in b),
             "xf": sum(r["gas"] == gas and r["medium"] == "fresh water" for r in d["set_aside"]),
             "xb": sum(r["gas"] == gas and r["medium"] == "NaCl brine" for r in d["set_aside"])}
        src_fresh |= {r["source"] for r in ff}
        src_brine |= {r["source"] for r in bf}
        tot.update({k: v for k, v in c.items() if k not in ("sf", "sb")})
        rows.append([gas, c["sf"], c["sb"], c["nf"], c["nb"], c["vf"], c["vb"], c["of"], c["ob"], c["xf"], c["xb"],
                     *_span([r["T_K"] for r in ff]), *_span([r["P_MPa"] for r in ff]),
                     *_span([r["T_K"] for r in bf]), *_span([r["P_MPa"] for r in bf]),
                     *_span([r["m_NaCl_mol_per_kg"] for r in bf])])
    rows.append(["Total", len(src_fresh), len(src_brine), tot["nf"], tot["nb"], tot["vf"], tot["vb"], tot["of"],
                 tot["ob"], tot["xf"], tot["xb"]] + [None] * 10)
    return head, rows


def table_1_this_work(ctx: dict) -> tuple[list[str], list[list]]:
    """Table 1, "This work": the widest ranges of the calibration data points over the eight gases."""
    d = ctx["data"]
    fit = [r for k in ("freshwater", "brine") for r in d[k] if r["use"] == "fit"]
    brine = [r for r in d["brine"] if r["use"] == "fit"]
    return (["Quantity", "Minimum", "Maximum"],
            [["T, calibration data points (K)", *_span([r["T_K"] for r in fit])],
             ["P, calibration data points (MPa)", *_span([r["P_MPa"] for r in fit])],
             ["P, NaCl brine calibration data points (MPa)", *_span([r["P_MPa"] for r in brine])],
             ["m NaCl, calibration data points (mol/kg)", *_span([r["m_NaCl_mol_per_kg"] for r in brine])]])


def table_3(ctx: dict) -> tuple[list[str], list[list]]:
    """Table 3: the fresh-water coefficients as stored (full precision)."""
    c = ctx["coefficients"]
    head = ["Gas", "eta", "tau (cm3/g)", "beta (cm3 K^0.5/g)", "Gamma (cm3/(g bar))", "k_ij", "Gamma"]
    rows = [[g, c.freshwater[g].eta, c.freshwater[g].tau, c.freshwater[g].beta, c.freshwater[g].Gamma,
             c.freshwater[g].kij, "fitted" if c.Gamma_mode[g] == "fitted" else "fixed at 0"] for g in GASES]
    return head, rows


def table_5(ctx: dict) -> tuple[list[str], list[list]]:
    """Table 5: the NaCl coefficients of the salt term, per gas (zero = not used)."""
    c = ctx["coefficients"]
    head = ["Gas", "Shape"] + [f"lambda c{i}" for i in range(1, 11)] + [f"zeta c{i}" for i in range(1, 11)]
    rows = [[g, c.salt[g].shape, *c.salt[g].lambda_c, *c.salt[g].zeta_c] for g in GASES]
    return head, rows


# =============================================================================
# Tables: scores of this work
# =============================================================================

def model_scores(ctx: dict, ev: dict | None) -> tuple[list[str], list[list]]:
    """This work per gas: calibration data points of each medium and the held-out NaCl validation set."""
    rows = []
    for gas in GASES:
        for medium in (FRESH, BRINE):
            n, aad, bias = _stats([p["dev_this_work_pct"] for p in ctx["calibration"][gas][medium]])
            rows.append([gas, f"{medium}, calibration data points", n, aad, bias])
        if ev is not None and gas in ev["brine_validation"]:
            h = ev["brine_validation"][gas]["held_out"]
            if h["n"]:
                rows.append([gas, "NaCl brine, validation set inside the calibration range", h["n"], h["aad_pct"],
                             h["bias_pct"]])
    return ["Gas", "Data points", "Points", "AAD (%)", "Bias (%)"], rows


def _part(row: dict) -> str:
    """The part of a measurement series that the SI scores on its own line (empty: the whole series)."""
    return row.get("sub_series") or ""


def _group_rows(rows: list[dict], medium_label: str, values: list) -> list[list]:
    """Per (source, measurement series, part) lines: points, share of the medium, AAD, bias."""
    groups: dict = {}
    for r, v in zip(rows, values):
        if v is None:
            continue
        groups.setdefault((r["source"], r["series"], _part(r)), []).append(v)
    total = sum(len(v) for v in groups.values())
    out = []
    for (source, series, part), devs in sorted(groups.items()):
        n, aad, bias = _stats(devs)
        out.append([medium_label, source, series, part, n, 100.0 * n / total, aad, bias])
    return out


def si_deviation_by_source(ctx: dict, ev: dict, gas: str) -> tuple[list[str], list[list]]:
    """SI gas part, deviation by source: every source and series of the gas in each medium."""
    cal = ctx["calibration"][gas]
    rows = _group_rows(cal[FRESH], MEDIUM_FRESH, [p["dev_this_work_pct"] for p in cal[FRESH]])
    rows += _group_rows(cal[BRINE], MEDIUM_BRINE_FIT, [p["dev_this_work_pct"] for p in cal[BRINE]])
    val = [r for r in ctx["data"]["brine"] if r["gas"] == gas and r["use"] == "validation"]
    if val:
        scored = ev["brine_validation_points"][gas]
        inside = [r["T_K"] is not None and r["T_K"] <= scoring.CALIBRATION_T_MAX_K
                  and r["P_MPa"] <= scoring.CALIBRATION_P_MAX_MPA for r in val]
        rows += _group_rows(val, MEDIUM_BRINE_VALIDATION,
                            [s["dev_pct"] if ok else None for s, ok in zip(scored, inside)])
    return (["Medium", "Source", "Measurement series", "Part of the series", "Data points", "Share (%)", "AAD (%)",
             "Bias (%)"], rows)


def si_brine_series(ctx: dict, gas: str) -> tuple[list[str], list[list]]:
    """SI gas part: the NaCl calibration data points per measurement series and the same-lab overlap flag."""
    groups: dict = {}
    for r in ctx["data"]["brine"]:
        if r["gas"] == gas and r["use"] == "fit":
            g = groups.setdefault(r["series"], {"source": r["source"], "n": 0, "overlap": r["same_lab_overlap"]})
            g["n"] += 1
    rows = [[s, g["source"], g["n"], g["overlap"]] for s, g in sorted(groups.items())]
    n_clean = sum(g["n"] for g in groups.values() if g["overlap"] == "no")
    rows.append(["all series with no same-lab overlap", "", n_clean, "no"])
    return ["Measurement series", "Source", "Calibration data points", "Shares a fresh-water source"], rows


def table_s3(ev: dict) -> tuple[list[str], list[list]]:
    """Table S15.2: NaCl validation data points per gas and measurement series (and the gas's held-out set)."""
    rows = []
    for gas in GASES:
        v = ev["brine_validation"].get(gas)
        if v is None:
            continue
        h = v["held_out"]
        inside = [s for s in v["series"].values() if s["in_calibration_box"]]
        rows.append([gas, "all inside the calibration range", "", "", h["n"], h["aad_pct"], h["bias_pct"],
                     min((s["T_K_min"] for s in inside), default=None), max((s["T_K_max"] for s in inside), default=None),
                     min((s["P_MPa_min"] for s in inside), default=None),
                     max((s["P_MPa_max"] for s in inside), default=None), "yes"])
        for series, s in sorted(v["series"].items()):
            rows.append([gas, series, series.rsplit("-", 1)[0], s["salt"], s["n"], s["aad_pct"], s["bias_pct"],
                         s["T_K_min"], s["T_K_max"], s["P_MPa_min"], s["P_MPa_max"],
                         "yes" if s["in_calibration_box"] else "no"])
        for u in v["unscored"]:
            rows.append([gas, u["series"], u["series"].rsplit("-", 1)[0], "NaCl", 0, None, None, None, None, None,
                         None, f"not scored: {u['reason']}"])
    return (["Gas", "Measurement series", "Source", "Salt", "Validation data points", "AAD (%)", "Bias (%)",
             "T min (K)", "T max (K)", "P min (MPa)", "P max (MPa)", "Inside the calibration range"], rows)


def salting_out_ratio(ctx: dict, ev: dict) -> tuple[tuple, tuple]:
    """Section 5.3 / Table S15.2: measured against predicted salting-out ratio of the held-out series.

    At each pressure where the series measured both pure water and brine:
        ratio_measured  = mean m_brine / mean m_fresh   (the data)
        ratio_predicted = m_model(T, P, m_NaCl) / m_model(T, P, 0)
        dev = 100 (ratio_predicted / ratio_measured - 1) %.
    """
    per_p, summary = [], []
    for gas in RATIO_GASES:
        fresh = defaultdict(list)
        for r in ctx["data"]["freshwater"]:
            if r["gas"] == gas and r["source"] == RATIO_SOURCE and r["m_gas_mol_per_kg"] is not None:
                fresh[r["P_MPa"]].append(r["m_gas_mol_per_kg"])
        brine_rows = [r for r in ctx["data"]["brine"]
                      if r["gas"] == gas and r["use"] == "validation" and r["source"] == RATIO_SOURCE]
        model_brine = ev["brine_validation_points"][gas]
        brine_all = [r for r in ctx["data"]["brine"] if r["gas"] == gas and r["use"] == "validation"]
        model_brine = {id(r): s for r, s in zip(brine_all, model_brine)}
        model_fresh = dict(zip([id(r) for r in brine_rows], ev["ratio_fresh"][gas]))
        brine = defaultdict(list)
        for r in brine_rows:
            brine[r["P_MPa"]].append(r)
        devs = []
        for P in sorted(set(fresh) & set(brine)):
            rs = brine[P]
            preds = {(model_brine[id(r)]["m_calc"], model_fresh[id(r)]["m_calc"]) for r in rs}
            if len(preds) != 1:
                raise RuntimeError(f"{gas} {P} MPa: the brine points of one pressure give different model values")
            (mb, mf), = preds
            measured = statistics.mean(r["m_gas_mol_per_kg"] for r in rs) / statistics.mean(fresh[P])
            predicted = mb / mf
            dev = 100.0 * (predicted - measured) / measured
            devs.append((P, dev))
            per_p.append([gas, P, rs[0]["T_K"], rs[0]["m_NaCl_mol_per_kg"], measured, predicted, dev])
        d = [v for _P, v in devs]
        summary.append([gas, RATIO_SOURCE, len(d), statistics.mean(d), min(d), max(d), devs[0][0], devs[0][1],
                        devs[-1][0], devs[-1][1]])
    return ((["Gas", "P (MPa)", "T (K)", "m NaCl (mol/kg)", "Ratio measured", "Ratio predicted", "Deviation (%)"],
             per_p),
            (["Gas", "Source", "Pressures", "Mean deviation (%)", "Lowest deviation (%)", "Highest deviation (%)",
              "Lowest pressure (MPa)", "Deviation at the lowest pressure (%)", "Highest pressure (MPa)",
              "Deviation at the highest pressure (%)"], summary))


def table_s5(ctx: dict, ev: dict) -> tuple[list[str], list[list]]:
    """Table S6.1: water content per gas and source, this work on the vapour root."""
    rows = []
    for gas in GASES:
        data = [r for r in ctx["data"]["water_content"] if r["gas"] == gas]
        res = ev["water_content"][gas]
        groups: dict = defaultdict(list)
        for r, e in zip(data, res):
            groups[(r["source"], r["series"])].append((r, e))
        for (source, series), items in sorted(groups.items()):
            n, aad, _b = _stats([e["dev_pct"] for _r, e in items])
            rows.append([gas, source, series, n, *_span([r["T_K"] for r, _e in items]),
                         *_span([r["P_MPa"] for r, _e in items]), aad])
        n, aad, _b = _stats([e["dev_pct"] for e in res])
        rows.append([gas, "all sources", "", n, *_span([r["T_K"] for r in data]), *_span([r["P_MPa"] for r in data]),
                     aad])
    return (["Gas", "Source", "Measurement series", "Data points", "T min (K)", "T max (K)", "P min (MPa)",
             "P max (MPa)", "AAD (%)"], rows)


def table_s6(ctx: dict, ev: dict) -> tuple[list[str], list[list]]:
    """Table S15.1: fresh-water validation data points per source and series, inside the fitted range."""
    rows = []
    for gas in GASES:
        data = [r for r in ctx["data"]["freshwater"] if r["gas"] == gas and r["use"] == "validation"]
        res = ev["fresh_validation"][gas]
        groups: dict = defaultdict(list)
        for r, s in zip(data, res):
            groups[(r["source"], r["series"], _part(r))].append(s)
        for (source, series, part), items in sorted(groups.items()):
            n, aad, bias = _stats([s["dev_pct"] for s in items if s["reason"] == ""])
            rows.append([gas, source, series, part, n, aad, bias, sum(s["reason"] != "" for s in items)])
        n, aad, bias = _stats([s["dev_pct"] for s in res if s["reason"] == ""])
        rows.append([gas, "all sources", "", "", n, aad, bias, sum(s["reason"] != "" for s in res)])
    return (["Gas", "Source", "Measurement series", "Part of the series", "Data points scored", "AAD (%)",
             "Bias (%)", "Data points not scored"], rows)


def table_s7(ev: dict) -> tuple[list[str], list[list]]:
    """Table S11.5: H2S data points set aside above the fitted range, by temperature band, extrapolated; the last column
    counts the data points of Drummond (1981), by source key (not the drummond_derived mark)."""
    rows = []
    lo, mid, hi = H2S_BAND_EDGES_K
    band_of = lambda T: 1 if T <= mid else 2 if T <= hi else 3
    for key, medium in (("freshwater", "fresh water"), ("brine", "NaCl brine")):
        data, res = ev["h2s_outside"][key]
        # stop on a missing or second Drummond source key: the count below would miss data points
        keys = {r["source"] for r in data if "drummond" in r["source"].lower()}
        if keys != {DRUMMOND_SOURCE}:
            raise ValueError(f"Table S11.5 {medium}: Drummond source keys {sorted(keys)}, expected only {DRUMMOND_SOURCE}")
        for band in (1, 2, 3, "all"):
            sel = [(r, s) for r, s in zip(data, res) if band == "all" or band_of(r["T_K"]) == band]
            if not sel:
                continue
            n, aad, bias = _stats([s["dev_pct"] for _r, s in sel if s["reason"] == ""])
            rows.append([medium, band, *_span([r["T_K"] for r, _s in sel]), len(sel), n, aad, bias,
                         sum(r["source"] == DRUMMOND_SOURCE for r, _s in sel)])
    head = ["Medium", "Band", "T min (K)", "T max (K)", "Data points", "Scored", "AAD (%)", "Bias (%)",
            "Data points from Drummond (1981)"]
    edges = [["band edge", i, e, None, None, None, None, None, None] for i, e in enumerate(H2S_BAND_EDGES_K, 1)]
    return head, edges + rows


def table_s8(ev: dict) -> tuple[list[str], list[list]]:
    """Table S17.1: other chloride salts (prediction with the NaCl-fitted terms)."""
    rows = []
    for c in ev["other_salt"]["cells"]:
        refused = c["refused"][0] if c["refused"] else None
        rows.append([c["gas"], c["salt"], c["points"], c["sources"], c["solved"], c["attempted"], c["aad_pct"],
                     c["bias_pct"], refused["rows"] if refused else 0,
                     refused["T_K_min"] if refused else None, refused["T_K_max"] if refused else None])
    t = ev["other_salt"]["total"]
    rows.append(["all", "all", t["solved"], None, t["solved"], t["attempted"], t["aad_pct"], t["bias_pct"],
                 t["refused"], None, None])
    return (["Gas", "Salt", "Data points", "Sources", "Solved", "Attempted", "AAD (%)", "Bias (%)",
             "Refused", "Refused T min (K)", "Refused T max (K)"], rows)


# =============================================================================
# Tables: comparisons (from step 08)
# =============================================================================

def table_4_6(ctx: dict, medium: str) -> tuple[list[str], list[list]]:
    from pipeline.article_ranges import scores
    rows = [[r["gas"], r["model"], r["model_key"], r["points"], r["scored"], r["aad_pct"], r["bias_pct"]]
            + scores(r["gas"], medium, r["model_key"], ctx["calibration"][r["gas"]][medium])
            for r in ctx["deviation_table"] if r["medium"] == medium]
    return ["Gas", "Model", "Model key", "Calibration data points", "Points scored", "AAD (%)", "Bias (%)",
            "In-range basis", "In-range data points", "In-range points scored", "In-range model AARD (%)",
            "This work on the same in-range points AARD (%)"], rows


def table_s2(ctx: dict) -> tuple[tuple, tuple]:
    summary, grid = [], []
    for gas in GASES:
        h = ctx["henry"][gas]
        if not h["n"]:
            summary.append([gas, 0, None, None, None])
            continue
        summary.append([gas, h["n"], h["mean_signed_dev_pct"], h["mean_abs_dev_pct"], h["max_abs_dev_pct"]])
        grid += [[gas, T, a, b, d] for T, a, b, d in zip(h["T_K"], h["model_Pa"], h["compilation_Pa"], h["dev_pct"])]
    return ((["Gas", "Grid temperatures", "Mean signed deviation (%)", "Mean absolute deviation (%)",
              "Largest absolute deviation (%)"], summary),
            (["Gas", "T (K)", "Henry constant, this work (Pa)", "Henry constant, reference (Pa)",
              "Deviation (%)"], grid))


def table_s4(ctx: dict, labels: dict, not_in_paper: tuple) -> tuple[list[str], list[list]]:
    rows = []
    for gas in GASES:
        s = ctx["sechenov"][gas]
        if not s["n_pairs"]:
            rows.append([gas, 0, "", "", None, None, ""])
            continue
        rows.append([gas, s["n_pairs"], "this work", "this_work", s["n_pairs"], s["this_work"]["mean_abs_dev"], "yes"])
        for name, m in sorted(s["models"].items()):
            rows.append([gas, s["n_pairs"], labels.get(name, name), name, m["n_scored"], m["mean_abs_dev"],
                         "no" if name in not_in_paper else "yes"])
    return (["Gas", "Matched pairs", "Model", "Model key", "Pairs scored", "Mean absolute deviation (kg/mol)",
             "In the paper's Table S16.1"], rows)


def section_6_1(ctx: dict) -> dict:
    """Section 6.1: the misses, per gas and medium, per source, and per model on the sources."""
    doc = ctx["misses"]
    cells, sources, models = [], [], []
    for gas, by_medium in doc["cells"].items():
        for medium, c in by_medium.items():
            cells.append([gas, medium, c["n_points"], c["n_our_miss"], c["n_our_miss_high"], c["n_our_miss_low"],
                          len(c["models"])])
            for src, s in c["sources"].items():
                sources.append([gas, medium, src, s["n_points"], s["n_our_miss"], s["n_our_miss_high"],
                                s["n_our_miss_low"]])
                if not s["n_our_miss"]:
                    continue
                for m, pm in s["per_model"].items():
                    o = pm["on_our_misses"]
                    models.append([gas, medium, src, m, pm["all_points"]["n_miss"], o["n_miss_same_side"],
                                   o["n_miss_other_side"], o["n_within_near"], o["n_no_value"]])
    t = doc["totals"]
    return {
        "section_6_1_misses_by_gas": (["Gas", "Medium", "Calibration data points", "Missed by this work",
                                       "Missed, model above the data", "Missed, model below the data",
                                       "Other models scored"], cells),
        "section_6_1_misses_by_source": (["Gas", "Medium", "Source", "Calibration data points", "Missed by this work",
                                          "Missed, model above the data", "Missed, model below the data"], sources),
        "section_6_1_other_models_at_misses": (["Gas", "Medium", "Source", "Model key",
                                                "Points the model misses (all points of the source)",
                                                "Missed on the same side at this work's misses",
                                                "Missed on the other side at this work's misses",
                                                "Within the near threshold at this work's misses",
                                                "No value at this work's misses"], models),
        "section_6_1_settings": (["Quantity", "Value"],
                                 [["Miss threshold (%)", doc["miss_pct"]], ["Near threshold (%)", doc["near_pct"]],
                                  ["Calibration data points, all gases", t["n_points"]],
                                  ["Missed by this work, all gases", t["n_our_miss"]]]),
    }


def section_2_1(ev: dict) -> tuple[list[str], list[list]]:
    r = ev["roots"]
    rows = [[g, m, c["n_rows"], c["max_diff_pct"], c["n_rows_over_threshold"], c["worst_T_K"], c["worst_P_MPa"]]
            for g, by in r["gases"].items() for m, c in by.items()]
    rows.append(["all", "all", r["total"]["n_rows"], None, r["total"]["n_rows_over_threshold"], None, None])
    rows.append(["threshold (%)", "", r["threshold_pct"], None, None, None, None])
    return (["Gas", "Medium", "Calibration data points", "Largest change (%)", "Data points above the threshold",
             "T at the largest change (K)", "P at the largest change (MPa)"], rows)


# =============================================================================
# Text numbers
# =============================================================================

def text_numbers(ctx: dict, ev: dict) -> tuple[list[str], list[list]]:
    """Numbers printed in the text that come from the scored calibration data points."""
    cal, rows = ctx["calibration"], []
    h2 = cal["H2"][FRESH]
    for lo, hi in (H2_LOW_BAND_MPA, H2_STORAGE_BAND_MPA):
        n, aad, bias = _stats([p["dev_this_work_pct"] for p in h2 if lo <= p["P_MPa"] < hi])
        rows += [["4", f"H2 fresh water, {lo:g}-{hi:g} MPa: data points", "H2", n, ""],
                 ["4", f"H2 fresh water, {lo:g}-{hi:g} MPa: AAD", "H2", aad, "%"],
                 ["4", f"H2 fresh water, band lower edge", "H2", lo, "MPa"],
                 ["4", f"H2 fresh water, band upper edge", "H2", hi, "MPa"]]
    psat = wp.p_sat_if97_Pa(WIEBE_T_COLD_K) / 1e6
    for P in WIEBE_P_PARTIAL_MPA:
        m = [p for p in h2 if p["source"] == WIEBE_SOURCE and abs(p["T_K"] - WIEBE_T_COLD_K) < 1e-6
             and abs(p["P_MPa"] - psat - P) < 5e-3]
        if len(m) != 1:
            raise RuntimeError(f"expected one {WIEBE_SOURCE} point at {WIEBE_T_COLD_K} K, {P} MPa; found {len(m)}")
        rows += [["4", f"H2 {WIEBE_SOURCE} at {WIEBE_T_COLD_K} K and H2 partial pressure {P} MPa: deviation", "H2",
                  m[0]["dev_this_work_pct"], "%"],
                 ["4", f"H2 {WIEBE_SOURCE}: H2 partial pressure", "H2", P, "MPa"]]
    rows.append(["4", f"H2 {WIEBE_SOURCE}: coldest isotherm", "H2", WIEBE_T_COLD_K, "K"])
    c3 = cal["C3H8"][FRESH]
    rows.append(["4", f"C3H8 fresh water: highest pressure of the sources other than {C3H8_MAIN_SOURCE}", "C3H8",
                 max(p["P_MPa"] for p in c3 if p["source"] != C3H8_MAIN_SOURCE), "MPa"])
    ou = {p["T_K"] for p in cal["CH4"][FRESH] if p["source"] == OU_SOURCE and abs(p["T_K"] - OU_T_K) < 0.5}
    if len(ou) != 1:
        raise RuntimeError(f"the {OU_SOURCE} CH4 points near {OU_T_K} K sit at {sorted(ou)}")
    rows.append(["4", f"CH4 {OU_SOURCE} isotherm near {OU_T_K} K", "CH4", ou.pop(), "K"])
    rows.append(["4", "CO2 fresh water: the hot end starts above", "CO2", HOT_EDGE_K, "K"])
    rows.append(["5", "H2S NaCl brine: the hot end starts above", "H2S", HOT_EDGE_K, "K"])
    for gas in GASES:
        n, aad, _b = _stats([e["dev_pct"] for e in ev["water_content"][gas]])
        rows.append(["4", "water content: AAD over every water-content data point", gas, aad, "%"])
    rows.append(["2", "moles of water per kilogram of water", "all", sm.MOL_WATER_PER_KG, "mol/kg"])
    rows.append(["5", "H2S: validation data points in brines of other salts (CaCl2)", "H2S",
                 sum(r["gas"] == "H2S" and r["use"] == "validation" for r in ctx["data"]["other_salt"]), ""])
    return ["Section", "Quantity", "Gas", "Value", "Unit"], rows


def two_source_pairs(ctx: dict) -> tuple[list[str], list[list]]:
    """SI part S8: the n-C4H10 states measured by both Wehe and McKetta (1961) and Reamer et al. (1952)."""
    pts = ctx["calibration"]["n-C4H10"][FRESH]
    a, b = ([p for p in pts if p["source"] == s] for s in TWO_SOURCE)
    rows = []
    for w in sorted(a, key=lambda p: (p["T_K"], p["P_MPa"])):
        for r in b:
            if abs(r["T_K"] - w["T_K"]) < TWO_SOURCE_DT_K and abs(r["P_MPa"] - w["P_MPa"]) / w["P_MPa"] < TWO_SOURCE_DP_REL:
                rows.append([len(rows) + 1, w["T_K"], w["P_MPa"], 1000.0 * w["m_measured"], 1000.0 * r["m_measured"],
                             100.0 * (r["m_measured"] / w["m_measured"] - 1.0)])
    return (["Pair", "T (K)", "P (MPa)", f"m measured, {TWO_SOURCE[0]} (mmol/kg)",
             f"m measured, {TWO_SOURCE[1]} (mmol/kg)", f"{TWO_SOURCE[1]} over {TWO_SOURCE[0]} (%)"], rows)


# =============================================================================
# Validation results (published/validation/, written by the validation route)
# =============================================================================

def _f(row: dict, column: str) -> float:
    return float(row[column])


def _mismatch(what: str) -> None:
    raise ValueError(f"published/validation: {what}; the shipped validation results do not belong to these data "
                     f"and coefficients")


def _five_fold(ctx: dict, gas: str, folds: list[dict], summary: list[dict]) -> tuple[list[list], tuple]:
    """One gas: the fold lines of both Gamma modes, checked; returns (lines, (adopted mode, fold AADs))."""
    fit = [r for r in ctx["data"]["freshwater"] if r["gas"] == gas and r["use"] == "fit"]
    per_series = Counter(r["series"] for r in fit)
    lines, adopted = [], []
    for s in (x for x in summary if x["gas"] == gas):
        mode = s["Gamma_mode"]
        fs = sorted((x for x in folds if x["gas"] == gas and x["Gamma_mode"] == mode), key=lambda x: int(x["fold"]))
        if len(fs) != int(s["folds"]):
            _mismatch(f"{gas}, Gamma {mode}: {len(fs)} folds, the summary says {s['folds']}")
        seen = []
        for x in fs:
            names = x["series_held_out"].split(";")
            n = sum(per_series.get(name, 0) for name in names)      # counted from the shipped data
            if (any(name not in per_series for name in names) or n != int(x["held_out_points"])
                    or len(names) != int(x["measurement_series"])):
                _mismatch(f"{gas}, Gamma {mode}, fold {x['fold']}: its measurement series do not hold "
                          f"{x['held_out_points']} shipped calibration data points")
            seen += names
            lines.append([GAMMA_WORD[mode], int(x["fold"]), len(names), n, _f(x, "held_out_AAD_pct"), s["adopted"]])
        if sorted(seen) != sorted(per_series) or len(per_series) != int(s["measurement_series"]):
            _mismatch(f"{gas}, Gamma {mode}: the folds do not hold every measurement series once")
        aads = [_f(x, "held_out_AAD_pct") for x in fs]
        if statistics.median(aads) != _f(s, "median_held_out_AAD_pct"):
            _mismatch(f"{gas}, Gamma {mode}: the median is not the median of the folds")
        if s["adopted"] == "yes":
            adopted.append((mode, aads, s))
    if [a[0] for a in adopted] != [ctx["coefficients"].Gamma_mode[gas]]:
        _mismatch(f"{gas}: the adopted Gamma mode is not the one of the coefficient files")
    _n, aad, _b = _stats([p["dev_this_work_pct"] for p in ctx["calibration"][gas][FRESH]])
    if abs(_f(adopted[0][2], "full_fit_AAD_pct") - aad) > CHECK_PP:
        _mismatch(f"{gas}: the full-fit AAD is not this run's calibration AAD")
    return lines, adopted[0][:2]


def _salt_shapes(ctx: dict, gas: str, loco: list[dict], contest: list[dict], sel: dict) -> dict:
    """One gas: every salt shape's held-out folds and score, checked, and the selection rule re-applied."""
    fit = [r for r in ctx["data"]["brine"] if r["gas"] == gas and r["use"] == "fit"]
    per_series = Counter(r["series"] for r in fit)
    overlap = {r["series"]: r["same_lab_overlap"] for r in fit}
    source = {r["series"]: r["source"] for r in fit}
    n_cal, aad_cal, _b = _stats([p["dev_this_work_pct"] for p in ctx["calibration"][gas][BRINE]])
    shape = ctx["coefficients"].salt[gas].shape
    shapes = [x for x in contest if x["gas"] == gas]
    adopted = [x for x in shapes if x["adopted"] == "yes"]
    if len(adopted) != 1 or int(adopted[0]["shape"]) != shape or int(sel["adopted_shape"]) != shape:
        _mismatch(f"{gas}: the adopted salt shape is not the one of the coefficient files")
    if abs(_f(adopted[0], "calibration_AAD_pct") - aad_cal) > CHECK_PP:
        _mismatch(f"{gas}: the adopted shape's calibration AAD is not this run's")
    if sel["series_scored"] not in ("all measurement series", "measurement series with no same-lab overlap"):
        _mismatch(f"{gas}: unknown scope {sel['series_scored']!r}")
    scope_all = sel["series_scored"] == "all measurement series"
    lines, folds_of = [], {}
    for x in shapes:
        fl = [y for y in loco if y["gas"] == gas and y["shape"] == x["shape"]]
        for y in fl:
            name = y["series_held_out"]
            if per_series.get(name) != int(y["held_out_points"]) or overlap.get(name) != y["same_lab_overlap"]:
                _mismatch(f"{gas}, shape {x['shape']}: series {name} is not as shipped (points or same-lab flag)")
        if sorted(y["series_held_out"] for y in fl) != sorted(per_series):
            _mismatch(f"{gas}, shape {x['shape']}: the left-out series are not the shipped series")
        scored = [y for y in fl if scope_all or y["same_lab_overlap"] == "no"]
        points = sum(int(y["held_out_points"]) for y in scored)
        pooled = sum(int(y["held_out_points"]) * _f(y, "held_out_AAD_pct") for y in scored) / points
        if (points != int(x["points_scored"]) or abs(pooled - _f(x, "held_out_score_pct")) > CHECK_PP
                or len(fl) != int(x["measurement_series"])
                or sum(y["same_lab_overlap"] == "yes" for y in fl) != int(x["series_with_same_lab_overlap"])):
            _mismatch(f"{gas}, shape {x['shape']}: the held-out score is not the pooled score of its series")
        folds_of[x["shape"]] = fl
        cal = aad_cal if x["adopted"] == "yes" else _f(x, "calibration_AAD_pct")
        lines.append([int(x["shape"]), n_cal, cal, _f(x, "held_out_score_pct"), len(fl), x["excluded_by_guard"],
                      x["excluded_by_interval"],
                      x["adopted"]])
    # Re-apply interval admission to this run's pair, mode and calibration states.
    from aquasolx import fitting, intervals
    cs = ctx["coefficients"]
    gas_c, water_c = cs.components[gas], cs.components[parameters.WATER]
    points = fitting.salt_points(gas, gas_c, water_c, cs.freshwater[gas], ctx.get("data_dir"))
    records = json.loads((VALIDATION_DIR / "salt_intervals.json").read_text(encoding="utf-8"))[gas]
    for x in shapes:
        saved = records[x["shape"]]
        ok, reason = intervals.admission(saved["intervals"], intervals.entry_for(int(x["shape"]), saved["coefficients"]),
                       freshwater_pair=cs.freshwater[gas], gamma_mode=cs.Gamma_mode[gas],
                       rowset_sha256=intervals.rowset_key(points))
        if ok != (x["excluded_by_interval"] == "no"):
            _mismatch(f"{gas}, shape {x['shape']}: interval admission differs: {reason}")
        if x["adopted"] == "yes":
            for family in ("lambda", "zeta"):
                if list(getattr(cs.salt[gas], family + "_c")) != saved["coefficients"][family + "_c"]:
                    _mismatch(f"{gas}: interval coefficients differ from the adopted salt coefficients")
    # the selection rule, re-applied to the shipped scores
    kept = [x for x in shapes if x["excluded_by_guard"] == "no" and x["excluded_by_interval"] == "no"]
    best = min(_f(x, "held_out_score_pct") for x in kept)
    cutoff = best + _f(sel, "selection_band_pp")
    eligible = [x for x in kept if _f(x, "held_out_score_pct") <= cutoff]
    chosen = min(eligible, key=lambda x: _f(x, "calibration_AAD_pct"))
    if (best != _f(sel, "best_held_out_score_pct") or cutoff != _f(sel, "cutoff_pct") or chosen["adopted"] != "yes"
            or sorted(int(x["shape"]) for x in eligible) != sorted(int(v) for v in sel["shapes_inside_band"].split())):
        _mismatch(f"{gas}: the selection rule does not give the adopted shape")
    adopted_folds = folds_of[adopted[0]["shape"]]
    loco_lines = [[y["series_held_out"], source[y["series_held_out"]], y["same_lab_overlap"],
                   int(y["held_out_points"]), _f(y, "held_out_AAD_pct")] for y in adopted_folds]
    worst = max(adopted_folds, key=lambda y: _f(y, "held_out_AAD_pct"))
    return {"shapes": lines, "loco": loco_lines, "score": _f(adopted[0], "held_out_score_pct"), "worst": worst,
            "selection": [gas, shape, sel["series_scored"], best, _f(sel, "selection_band_pp"), cutoff,
                          " ".join(str(int(x["shape"])) for x in eligible)]}


def validation_results(ctx: dict) -> dict:
    """Read the shipped validation results, check them against the shipped data and this run, and lay them out.

    Returns:
        {table stem: (header, rows)}: per gas the five-fold lines, the salt shapes and the left-out series;
        the held-out scores of every gas, the shape selection, the guard breach and the n-C4H10 Gamma check.

    Raises:
        ValueError: a shipped result that disagrees with the shipped data or with this run (named).
    """
    folds = shared.read_table(VALIDATION_DIR / "five_fold_folds.csv")
    summary = shared.read_table(VALIDATION_DIR / "five_fold_summary.csv")
    loco = shared.read_table(VALIDATION_DIR / "salt_leave_one_series_out.csv")
    contest = shared.read_table(VALIDATION_DIR / "salt_shape_contest.csv")
    selection = {r["gas"]: r for r in shared.read_table(VALIDATION_DIR / "salt_shape_selection.csv")}
    tables, held, select = {}, [], []
    for gas in GASES:
        p = f"si_{SI_PART[gas]}_{gas}"
        five, (mode, aads) = _five_fold(ctx, gas, folds, summary)
        tables[f"{p}_five_fold"] = (["Gamma", "Fold", "Measurement series", "Held-out data points",
                                     "Held-out AAD (%)", "Adopted Gamma"], five)
        salt = _salt_shapes(ctx, gas, loco, contest, selection[gas])
        tables[f"{p}_salt_shapes"] = (["Shape", "Calibration data points", "Calibration AAD (%)",
                                       "Held-out score (%)", "Measurement series", "Excluded by the guard",
                                       "Excluded by the interval check",
                                       "Adopted"], salt["shapes"])
        tables[f"{p}_salt_leave_one_series_out"] = (["Measurement series", "Source", "Shares a fresh-water source",
                                                     "Held-out data points", "Held-out AAD (%)"], salt["loco"])
        w = salt["worst"]
        held.append([gas, GAMMA_WORD[mode], statistics.median(aads), min(aads), max(aads),
                     ctx["coefficients"].salt[gas].shape, salt["score"], selection[gas]["series_scored"],
                     w["series_held_out"], int(w["held_out_points"]), _f(w, "held_out_AAD_pct")])
        select.append(salt["selection"])
    tables["held_out_scores"] = (["Gas", "Gamma", "Five-fold median held-out AAD (%)", "Lowest fold (%)",
                                  "Highest fold (%)", "Salt shape", "Leave-one-series-out score (%)",
                                  "Series scored", "Worst left-out series", "Its data points", "Its AAD (%)"], held)
    tables["salt_shape_selection"] = (["Gas", "Adopted shape", "Series scored", "Best held-out score (%)",
                                       "Selection band (percentage points)", "Cutoff (%)",
                                       "Shapes inside the band"], select)
    guard = shared.read_table(VALIDATION_DIR / "salt_guard_breach.csv")
    tables["salt_guard_breach"] = (["Gas", "Shape", "Guard", "T (K)", "Next T (K)", "P (MPa)", "m NaCl (mol/kg)",
                                    "Rise of ln gamma"],
                                   [[r["gas"], int(r["shape"]), r["guard"], _f(r, "T_K"), _f(r, "T_next_K"),
                                     _f(r, "P_MPa"), _f(r, "m_NaCl_mol_per_kg"), _f(r, "ln_gamma_rise")]
                                    for r in guard])
    gamma = shared.read_table(VALIDATION_DIR / "gamma_mode_brine_check.csv")
    for r in gamma:
        if (r["adopted"] == "yes") != (r["Gamma_mode"] == ctx["coefficients"].Gamma_mode[r["gas"]]):
            _mismatch(f"{r['gas']}: the Gamma check's adopted mode is not the one of the coefficient files")
    tables["gamma_mode_brine_check"] = (["Gas", "Gamma", "Salt shape", "Brine held-out score (%)",
                                         "Brine calibration AAD (%)", "Adopted"],
                                        [[r["gas"], GAMMA_WORD[r["Gamma_mode"]], int(r["shape"]),
                                          _f(r, "brine_held_out_score_pct"), _f(r, "brine_calibration_AAD_pct"),
                                          r["adopted"]] for r in gamma])
    return tables


# =============================================================================
# k_ij band and cited literature values
# =============================================================================

def kij_grids(ctx: dict) -> dict:
    """{gas: sorted k values}: grid_points values over k_ij (1 -/+ w), plus k_ij itself."""
    widths = {r["gas"]: r for r in shared.read_table(KIJ_WIDTH_FILE)}
    out = {}
    for gas in GASES:
        k, w = ctx["coefficients"].freshwater[gas].kij, _f(widths[gas], "relative_half_width")
        grid = np.linspace(k * (1.0 - w), k * (1.0 + w), int(widths[gas]["grid_points"])).tolist()
        out[gas] = sorted(set(grid) | {k})
    return out


KIJ_BAND_HEADER = ["Gas", "k_ij", "Relative half-width", "k_ij low end", "k_ij high end", "Grid points",
                   "AAD at k_ij (%)", "Lowest AAD (%)", "Highest AAD (%)", "AAD move (percentage points)"]


def kij_band_row(ctx: dict, gas: str, sweep: list[tuple]) -> list:
    """One gas of the k_ij band: sweep = [(k, deviations of the calibration data points at k)] over kij_grids.

    Raises:
        RuntimeError: the AAD at the fitted k_ij is not this run's calibration AAD (the sweep is not of this model).
    """
    k = ctx["coefficients"].freshwater[gas].kij
    w = _f({r["gas"]: r for r in shared.read_table(KIJ_WIDTH_FILE)}[gas], "relative_half_width")
    aads = [(kk, scoring.aad_bias_pct(devs)[0]) for kk, devs in sweep]
    at_k = dict(aads)[k]
    _n, aad, _b = _stats([p["dev_this_work_pct"] for p in ctx["calibration"][gas][FRESH]])
    if abs(at_k - aad) > CHECK_PP:
        raise RuntimeError(f"{gas}: the AAD at the fitted k_ij ({at_k}) is not the calibration AAD ({aad})")
    values = [a for _k, a in aads]
    return [gas, k, w, aads[0][0], aads[-1][0], len(aads), at_k, min(values), max(values), max(values) - min(values)]


def table_kij_band(ctx: dict, ev: dict) -> tuple[list[str], list[list]]:
    """SI Table S6.1 note and Section 4.5: the k_ij band of each gas and how far the fresh-water AAD moves over it."""
    rows = [kij_band_row(ctx, gas, ev["kij"][gas]) for gas in GASES]
    rows.append(["largest over the gases"] + [None] * 8 + [max(r[-1] for r in rows)])
    return KIJ_BAND_HEADER, rows


def _literature(item: str) -> list[dict]:
    rows = [r for r in shared.read_table(LITERATURE_FILE) if r["item"] == item]
    if not rows:
        raise ValueError(f"{LITERATURE_FILE.name}: no rows of {item!r}")
    return rows


def c2h6_sechenov_excess(ctx: dict) -> tuple[list[str], list[list]]:
    """SI Table S15.2, C2H6: the over-prediction the two Sechenov constants alone imply, at the lowest and highest
    NaCl molality of the validation series."""
    (k_series,), (k_smoothed,) = ([_f(r, "value") for r in _literature(i)]
                                  for i in (SECHENOV_SERIES_ITEM, SECHENOV_SMOOTHED_ITEM))
    ms = sorted({r["m_NaCl_mol_per_kg"] for r in ctx["data"]["brine"] if r["gas"] == SECHENOV_GAS
                 and r["use"] == "validation" and r["source"] == SECHENOV_SOURCE})
    if len(ms) < 2:
        raise RuntimeError(f"{SECHENOV_SOURCE}: {len(ms)} distinct NaCl molalities")
    excess = lambda c: 100.0 * (10.0 ** ((k_series - k_smoothed) * c) - 1.0)  # noqa: E731
    return (["Gas", "Source", "Sechenov constant, measurement series (dm3/mol)",
             "Sechenov constant, evaluator (dm3/mol)", "m NaCl lowest (mol/kg)", "m NaCl highest (mol/kg)",
             "Excess at the lowest m (%)", "Excess at the highest m (%)"],
            [[SECHENOV_GAS, SECHENOV_SOURCE, k_series, k_smoothed, ms[0], ms[-1], excess(ms[0]), excess(ms[-1])]])


def note_s1(ctx: dict) -> tuple[list[str], list[list]]:
    """Note S1: the Ziabakhsh-Ganji and Kooi (2012) port against the paper's own Fig. 2a curve and Table 6."""
    def x_pct(r: dict) -> float:
        return 100.0 * zg.mole_fraction(r["gas"], _f(r, "T_K"), _f(r, "P_bar") * PA_PER_BAR,
                                        _f(r, "m_NaCl_mol_per_kg"))
    fig = _literature(ZG_FIG2A_ITEM)
    devs = [100.0 * (x_pct(r) - _f(r, "value")) / _f(r, "value") for r in fig]
    worst = max(abs(d) for d in devs)
    scale = 10 ** NOTE_S1_BOUND_DECIMALS
    t6 = _literature(ZG_TABLE6_X_ITEM)
    printed = [_f(r, "value") for r in _literature(ZG_TABLE6_AD_ITEM)]
    ads = [100.0 * abs(_f(r, "value") - x_pct(r)) / _f(r, "value") for r in t6]
    return (["Quantity", "Value"],
            [["Fig. 2a: curve points", len(devs)],
             ["Fig. 2a: largest deviation of the port from the curve (%)", worst],
             ["Fig. 2a: that deviation rounded up to one decimal, the printed bound (%)", math.ceil(worst * scale) / scale],
             ["Table 6: rows", len(t6)],
             ["Table 6: mean of the printed deviations (%)", statistics.mean(printed)],
             ["Table 6: AAD of the port (%)", statistics.mean(ads)]])


# =============================================================================
# Writing
# =============================================================================

def write_all(ctx: dict, ev: dict | None, out: Path) -> dict:
    """Write every table; returns {file stem: (header, rows)} for the summary."""
    tables: dict = {"table_2_experimental_data": table_2(ctx), "table_3_freshwater_coefficients": table_3(ctx),
                    "table_5_salt_coefficients": table_5(ctx), "model_scores": model_scores(ctx, ev),
                    "table_1_this_work": table_1_this_work(ctx),
                    "table_4_freshwater_deviation": table_4_6(ctx, FRESH),
                    "table_6_brine_deviation": table_4_6(ctx, BRINE)}
    if ev is not None:
        step08 = shared.load_step("08_comparison_models")
        s2, s2_grid = table_s2(ctx)
        ratio, ratio_summary = salting_out_ratio(ctx, ev)
        tables.update({"table_S2_henry_constants": s2, "table_S2_henry_constants_by_temperature": s2_grid,
                       "table_S3_NaCl_validation": table_s3(ev),
                       "table_S3_salting_out_ratio": ratio_summary, "table_S3_salting_out_ratio_by_pressure": ratio,
                       "table_S4_sechenov": table_s4(ctx, step08.MODEL_LABELS, step08.NOT_IN_PAPER_TABLES),
                       "table_S5_water_content": table_s5(ctx, ev), "table_S6_freshwater_validation": table_s6(ctx, ev),
                       "table_S7_h2s_above_range": table_s7(ev), "table_S8_other_chloride_salts": table_s8(ev),
                       "section_2_1_roots": section_2_1(ev), "text_numbers": text_numbers(ctx, ev),
                       "si_S8_n-C4H10_two_source_pairs": two_source_pairs(ctx),
                       "table_S5_kij_band": table_kij_band(ctx, ev),
                       "table_S3_c2h6_sechenov_excess": c2h6_sechenov_excess(ctx),
                       "note_S1_ziabakhsh_ganji_kooi_2012": note_s1(ctx)})
        tables.update(section_6_1(ctx))
        for gas in GASES:
            p = f"si_{SI_PART[gas]}_{gas}"
            tables[f"{p}_deviation_by_source"] = si_deviation_by_source(ctx, ev, gas)
            tables[f"{p}_brine_series"] = si_brine_series(ctx, gas)
        if Path(ctx["coefficients_dir"]).resolve() == shared.PUBLISHED_DIR.resolve():
            tables.update(validation_results(ctx))
        else:
            print("Validation results not written: published/validation/ holds the results of the published "
                  "coefficients, not of the coefficient folder given.")
    # Map stable helper keys to the revised Supporting Information table and
    # section numbers so output filenames match the printed paper.
    r1_names = {
        "table_S2_henry_constants": "table_S5.1_henry_constants",
        "table_S2_henry_constants_by_temperature": "table_S5.1_henry_constants_by_temperature",
        "table_S3_NaCl_validation": "table_S15.2_NaCl_validation",
        "table_S3_salting_out_ratio": "table_S15.2_salting_out_ratio",
        "table_S3_salting_out_ratio_by_pressure": "table_S15.2_salting_out_ratio_by_pressure",
        "table_S4_sechenov": "table_S16.1_sechenov",
        "table_S5_water_content": "table_S6.1_water_content",
        "table_S6_freshwater_validation": "table_S15.1_freshwater_validation",
        "table_S7_h2s_above_range": "table_S11.5_h2s_above_range",
        "table_S8_other_chloride_salts": "table_S17.1_other_chloride_salts",
        "table_S5_kij_band": "table_S6.1_kij_band",
        "table_S3_c2h6_sechenov_excess": "table_S15.2_c2h6_sechenov_excess",
        "si_S8_n-C4H10_two_source_pairs": "si_S14_n-C4H10_two_source_pairs",
    }
    for gas, old_part in SI_PART.items():
        new_part = f"S{int(old_part[1:]) + 6}"
        for stem in tables:
            prefix = f"si_{old_part}_{gas}_"
            if stem.startswith(prefix):
                suffix = stem.removeprefix(prefix)
                number = {'deviation_by_source':1, 'five_fold':3 if gas=='n-C4H10' else 2,
                          'salt_shapes':4 if gas=='n-C4H10' else 3,
                          'salt_leave_one_series_out':5 if gas=='n-C4H10' else 4,
                          'brine_series':5 if gas=='n-C4H10' else 4,
                          'two_source_pairs':2}[suffix]
                r1_names[stem] = f"table_{new_part}.{number}_{gas}_{suffix}"
    for stem, (head, rows) in tables.items():
        shared.write_table(out / "tables" / f"{r1_names.get(stem, stem)}.csv", head, rows)
    return tables


def summary_lines(ctx: dict, tables: dict) -> list[str]:
    """The aligned-column printed summary (also written to output/summary.txt)."""
    lines = ["Reproduction summary", "====================", ""]
    head, rows = tables["model_scores"]
    lines += ["This work, per gas"] + shared.aligned(head, rows) + [""]
    head, rows = tables["table_3_freshwater_coefficients"]
    lines += ["Fresh-water coefficients (Table 3)"] + shared.aligned(head, rows, decimals=6) + [""]
    dev = {}
    for r in ctx["deviation_table"]:
        dev.setdefault((r["gas"], r["medium"]), []).append((r["model"], r["aad_pct"]))
    if any(len(v) > 1 for v in dev.values()):
        rows = [[g, m, len(v) - 1, v[0][1], min((a for n, a in v[1:] if a is not None), default=None)]
                for (g, m), v in dev.items()]
        lines += ["AAD of this work and the best published model (Tables 4 and 6)"]
        lines += shared.aligned(["Gas", "Medium", "Published models", "This work AAD (%)",
                                 "Best published AAD (%)"], rows) + [""]
    lines.append(f"Tables written: {len(tables)} (output/tables/)")
    return lines


def run(ctx: dict) -> dict:
    """Pipeline entry: score the remaining data points, write the tables (and figures unless quick)."""
    out = Path(ctx.get("out") or shared.DEFAULT_OUT_DIR)
    ev = None if ctx.get("quick") else evaluate(ctx)
    tables = write_all(ctx, ev, out)
    if not ctx.get("quick"):
        from pipeline import figures
        figures.run(ctx, out / "figures")
    lines = summary_lines(ctx, tables)
    (out / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    ctx["tables"] = tables
    ctx["evaluated"] = ev
    return ctx


def main() -> None:
    ctx = shared.load_step("01_load").run({"workers": shared.default_workers()})
    shared.load_step("08_comparison_models").run(ctx)
    run(ctx)


if __name__ == "__main__":
    main()
