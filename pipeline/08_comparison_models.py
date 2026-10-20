#!/usr/bin/env python3
"""
Score this work and the published comparison models on the shipped data.

This step evaluates the model of this work and every published comparison
model at every calibration data point of every gas, in fresh water and in NaCl
brine, and turns the deviations into the paper's comparisons: the deviation
tables of fresh water and NaCl brine (Tables 4 and 6), the Sechenov
coefficients on matched pairs (Table S4), the Henry constants against
Fernandez-Prini et al. (2003) (Table S2) and the counts of the data points
this work misses and what the other models predict there (Section 6.1). Its
results are handed to step 06, which writes every table.

Method
------
1. This work at each calibration data point (published coefficients, stable
   root) and every full solubility model that covers the gas, evaluated over
   the full data range (its stated range ignored):
       dev = 100 (m_calc / m_measured - 1) %,  m = 55.508 x / (1 - x)
       AAD = mean |dev|,  bias = mean dev.
2. Sechenov coefficients: every brine calibration point is paired with the
   fresh-water calibration points of the same source at the same T and P
   (|dT| <= 0.05 K, |dP|/P <= 0.002);
       k_s = mean over the partners of ln(x_fresh / x_brine) / m_NaCl,
   pairs kept for m_NaCl >= 0.1 mol/kg and 0 < k_s <= 1 kg/mol; each model
   scored as mean |k_s,model - k_s,measured|.
3. Henry constants: this work at infinite dilution on the water saturation
   line against the compilation's Eq. (15), every 10 K over the common range:
       dev = 100 (k_H,model / k_H,compilation - 1) %.
4. Misses: the points where |dev| of this work exceeds 25 %, per gas, medium
   and source, with every other model's deviation there (within 10 % counts
   as near).

Why every model over the full data range?
-----------------------------------------
The models were fitted to different, mostly smaller data sets. Scoring each
one on every data point of this work, including conditions outside the range
its authors state, puts all models on the same rows; a model that cannot be
evaluated at a point says so and the table reports how many points it scored.

Inputs / Outputs
----------------
Reads : the dictionary of step 01 (data and coefficients)
Writes: nothing (step 06 writes the tables)

Usage
-----
  python run.py reproduce            # runs 01 -> 08 -> 06
  python run.py reproduce --quick    # the headline numbers only (no misses,
                                     # Sechenov or Henry tables)
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from aquasolx import comparison, parameters, scoring

from pipeline import shared

# =============================================================================
# Configuration
# =============================================================================

MEDIA = scoring.MEDIA                                      # ("fresh water", "NaCl brine")
DATA_KEY = {scoring.FRESH_WATER: "freshwater", scoring.NACL_BRINE: "brine"}

#: The names the paper prints for the comparison models.
MODEL_LABELS = {
    "zg_kooi_2012": "Ziabakhsh-Ganji and Kooi (2012)", "wang_2026": "Wang et al. (2026)",
    "burgoyne_nielsen_2027": "Burgoyne and Nielsen (2027)",
    "torin_ollarves_trusler_2021": "Torín-Ollarves and Trusler (2021)", "chabab_2024": "Chabab et al. (2024)",
    "duan_sun_2003": "Duan and Sun (2003)", "yan_2011": "Yan et al. (2011)", "mao_duan_2006": "Mao and Duan (2006)",
    "duan_mao_2006_ch4": "Duan and Mao (2006)", "duan_sun_liu_zhu_2007_h2s": "Duan et al. (2007)",
    "duan_sun_2003_ks": "Duan and Sun (2003)", "dubessy_2005_ks": "Dubessy et al. (2005)",
    "akinfiev_2016_ks": "Akinfiev et al. (2016)", "torin_ollarves_trusler_2021_ks": "Torín-Ollarves and Trusler (2021)",
    "mao_duan_2006_ks": "Mao and Duan (2006)", "duan_mao_2006_ch4_ks": "Duan and Mao (2006)",
    "duan_sun_liu_zhu_2007_h2s_ks": "Duan et al. (2007)", "li_2015_ks": "Li et al. (2015)",
    "wang_2026_ks": "Wang et al. (2026)", "soreide_whitson_1992_ks": "Søreide and Whitson (1992)",
}
#: Shipped but in none of the paper's tables (kept as a published reference).
NOT_IN_PAPER_TABLES = ("soreide_whitson_1992_ks",)


def label(model_name: str) -> str:
    return MODEL_LABELS.get(model_name, model_name)


# =============================================================================
# Calibration points
# =============================================================================

def calibration_points(ctx: dict, workers: int, with_models: bool = True) -> dict:
    """{gas: {medium: points}}: this work (and every x_gas model) at every calibration data point."""
    tasks, keys = [], []
    for gas in parameters.GASES:
        for medium in MEDIA:
            rows = [dict(r) for r in ctx["data"][DATA_KEY[medium]] if r["gas"] == gas and r["use"] == "fit"]
            if medium == scoring.FRESH_WATER:
                for r in rows:
                    r["m_NaCl_mol_per_kg"] = 0.0
            for piece in shared.chunks(rows):
                tasks.append((gas, piece, ctx["coefficients_dir"]))
                keys.append((gas, medium))
    results = shared.run_tasks(scoring.point_deviations, tasks, workers, with_models=with_models)
    out: dict = {g: {m: [] for m in MEDIA} for g in parameters.GASES}
    for (gas, medium), pts in zip(keys, results):
        out[gas][medium].extend(pts)
    return out


# =============================================================================
# Tables
# =============================================================================

def deviation_table(points: dict) -> list[dict]:
    """Tables 4 and 6: per gas and medium, this work and every model over every calibration point."""
    rows = []
    for gas in parameters.GASES:
        for medium in MEDIA:
            pts = points[gas][medium]
            aad, bias = scoring.aad_bias_pct([p["dev_this_work_pct"] for p in pts])
            rows.append({"gas": gas, "medium": medium, "model": "this work", "model_key": "this_work",
                         "points": len(pts), "scored": len(pts), "aad_pct": aad, "bias_pct": bias})
            names = sorted({m for p in pts for m in p["dev_pct"]})
            for name in names:
                devs = [p["dev_pct"][name] for p in pts if p["dev_pct"][name] is not None]
                aad, bias = scoring.aad_bias_pct(devs)
                rows.append({"gas": gas, "medium": medium, "model": label(name), "model_key": name,
                             "points": len(pts), "scored": len(devs), "aad_pct": aad, "bias_pct": bias})
    return rows


def sechenov_tables(points: dict, workers: int) -> dict:
    """Table S4: {gas: scoring.sechenov_table(...)} over the matched pairs."""
    tasks = [(gas, points[gas][scoring.FRESH_WATER], points[gas][scoring.NACL_BRINE]) for gas in parameters.GASES]
    return dict(zip(parameters.GASES, shared.run_tasks(scoring.sechenov_table, tasks, workers)))


def henry_tables(ctx: dict, workers: int) -> dict:
    """Table S2: {gas: scoring.henry_comparison(...)}."""
    tasks = [(gas, ctx["coefficients_dir"]) for gas in parameters.GASES]
    return dict(zip(parameters.GASES, shared.run_tasks(scoring.henry_comparison, tasks, workers)))


# =============================================================================
# Step
# =============================================================================

def run(ctx: dict) -> dict:
    """Pipeline entry: add ``calibration``, ``deviation_table`` and, unless quick, the other comparisons."""
    workers = ctx.get("workers", 1)
    ctx["calibration"] = calibration_points(ctx, workers, with_models=not ctx.get("quick"))
    ctx["deviation_table"] = deviation_table(ctx["calibration"])
    if not ctx.get("quick"):
        ctx["sechenov"] = sechenov_tables(ctx["calibration"], workers)
        ctx["henry"] = henry_tables(ctx, workers)
        ctx["misses"] = scoring.cross_model_misses(points=ctx["calibration"])
    n = sum(len(v) for g in ctx["calibration"].values() for v in g.values())
    print(f"Comparison models scored on {n} calibration data points "
          f"({len(comparison.MODELS)} published models in the package)")
    return ctx


def main() -> None:
    ctx = shared.load_step("01_load").run({"workers": shared.default_workers()})
    run(ctx)


if __name__ == "__main__":
    main()
