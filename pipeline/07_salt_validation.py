#!/usr/bin/env python3
"""
Choose the salt shape of each gas by leaving out one measurement series at a time.

This step fits every salt shape of each gas (paper Section 3.3) to the
NaCl-brine calibration data, scores each shape on data it was not fitted to
(each measurement series left out in turn), picks the shape by the paper's
rule, applies the extrapolation guards of C2H6, C3H8 and n-C4H10, re-scores
the pick and re-selects among the shapes the guards keep. It writes the
results in the format of published/validation/ to output/validation/, prints
how far they are from the published ones, and writes the chosen shape's
coefficients into the refit coefficient folder output/coefficients/
(published/ is never written).

Method
------
1. Fits: for each shape, the salt term is fitted to all calibration data
   (calibration AAD) and, for each measurement series, to the other series;
   every fit runs from the same starts (the coefficient folder's salt
   coefficients on that shape, then seeded random starts, 10 in total by
   default), with the folder's fresh-water constants held fixed.
2. Held-out score of a shape: the AAD pooled over the left-out data points
   of the series scored (every series for C2H6, C3H8, n-C4H10 and for a gas
   with fewer than two series without same-lab overlap; otherwise the series
   with no same-lab overlap). A shape whose fit cannot predict a left-out
   point has no score and does not compete.
3. Contest: among the shapes within 0.5 percentage points of the best
   held-out score, the lowest calibration AAD (ties to the smaller shape).
4. Guards (C2H6, C3H8, n-C4H10 only): lambda_g >= 0 up to 473.15 K and
   100 MPa, and ln gamma_g not rising with temperature above the data (up to
   473.15 K; 373.15 K for C2H6); the contest's shape is lowered by one while
   it fails. Re-score: the held-out score of that shape, recomputed from its
   scored points. Re-selection: the contest rule over the shapes that pass
   both guards; C2H6 shape 3 is kept by the one written exception (a rise of
   at most 0.00274738 at 371.9 -> 373.15 K, 0.139922 MPa, 6 mol/kg).

Why leave out whole series?
---------------------------
More flexible shapes always fit the calibration data better. Predicting a
whole laboratory's series that the fit has not seen shows whether the extra
terms describe salting-out or the scatter of particular data sets; the band
then prefers the simpler shape when the held-out scores are close.

Inputs / Outputs
----------------
Reads : data/brine_solubility.csv, the coefficient folder (default:
        output/coefficients/ if present, else published/),
        published/validation/salt_*.csv (for the gaps)
Writes: output/validation/salt_leave_one_series_out.csv,
        salt_shape_contest.csv, salt_shape_selection.csv,
        salt_guard_breach.csv, salt_validation.json, salt_validation.txt;
        the chosen shapes into output/coefficients/

Usage
-----
  python pipeline/07_salt_validation.py                    # every gas, every shape
  python pipeline/07_salt_validation.py --gas H2 --starts 3  # quick: one gas, fewer starts
  python pipeline/07_salt_validation.py --workers 32
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

# One thread per worker process (see step 02).
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_name] = "1"

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from aquasolx import fitting, parameters, validation

from pipeline import shared

# =============================================================================
# Configuration
# =============================================================================

VALIDATION_SUBDIR = "validation"
COEFFICIENTS_SUBDIR = "coefficients"
TABLES = {
    "salt_leave_one_series_out.csv": (["gas", "shape", "series_held_out", "same_lab_overlap", "held_out_points",
                                       "held_out_AAD_pct"], ["gas", "shape", "series_held_out"]),
    "salt_shape_contest.csv": (["gas", "shape", "calibration_AAD_pct", "held_out_score_pct", "measurement_series",
                                "series_with_same_lab_overlap", "points_scored", "excluded_by_guard", "adopted"],
                               ["gas", "shape"]),
    "salt_shape_selection.csv": (["gas", "adopted_shape", "series_scored", "best_held_out_score_pct",
                                  "selection_band_pp", "cutoff_pct", "shapes_inside_band"], ["gas"]),
    "salt_guard_breach.csv": (["gas", "shape", "guard", "T_K", "T_next_K", "P_MPa", "m_NaCl_mol_per_kg",
                               "ln_gamma_rise"], ["gas", "shape"]),
}
MONOTONICITY_WORDS = "ln gamma rises with temperature"


# =============================================================================
# One gas
# =============================================================================

def validate_gas(gas: str, source: parameters.CoefficientSet, n_starts: int, data_dir, workers: int) -> dict:
    """Contest, guards, re-score and re-selection of one gas."""
    gas_c, water_c = source.components[gas], source.components[parameters.WATER]
    constants = source.freshwater[gas]
    points = fitting.salt_points(gas, gas_c, water_c, constants, data_dir)
    series, overlap = validation.brine_series(gas, data_dir)
    contest = validation.salt_contest(gas, list(fitting.salt_shapes(gas)), points, series, overlap, gas_c, water_c,
                                      constants, source.salt[gas], n_starts, workers)
    choice = validation.choose_salt_shape(gas, contest, validation.guard_spans(gas, data_dir))
    return {"contest": contest, "choice": choice}


# =============================================================================
# Tables
# =============================================================================

def table_rows(results: dict) -> dict:
    """Rows of the four salt tables (the layout of published/validation/)."""
    rows = {name: [] for name in TABLES}
    for gas, r in results.items():
        contest, choice = r["contest"], r["choice"]
        final = choice["reselection"]
        for shape, e in contest["shapes"].items():
            for f in e["folds"]:
                rows["salt_leave_one_series_out.csv"].append(
                    [gas, shape, f["series"], f["same_lab_overlap"], f["n_points"], f["held_out_aad_pct"]])
            rows["salt_shape_contest.csv"].append(
                [gas, shape, e["calibration_aad_pct"], e["held_out_score_pct"], e["n_series"], e["n_overlap_series"],
                 e["n_points_scored"], shape in final["excluded_by_guard"], shape == choice["shape"]])
        sel = final["selection"]
        rows["salt_shape_selection.csv"].append(
            [gas, choice["shape"], contest["scope"], sel["best_held_out_score_pct"], sel["band_pp"], sel["cutoff_pct"],
             " ".join(str(s) for s in sel["shapes_inside_band"])])
        for shape in final["kept_by_exception"]:
            node = final["guards"][shape]["monotonicity"]
            rows["salt_guard_breach.csv"].append(
                [gas, shape, MONOTONICITY_WORDS, node["node"]["T_K"], node["node"]["T_next_K"],
                 node["node"]["P_Pa"] / 1.0e6, node["node"]["m_NaCl"], node["largest_rise"]])
    return rows


def gaps_against_published(val_dir: Path, gases: list[str]) -> list[str]:
    """Largest relative gap of each written table against published/validation/ (printed, no verdict)."""
    lines = []
    for name, (_header, keys) in TABLES.items():
        new = _read_or_empty(val_dir / name)
        ref = [r for r in _read_or_empty(shared.PUBLISHED_DIR / "validation" / name) if r["gas"] in gases]
        g = validation.table_gaps(new, ref, keys)
        lines.append(f"{name}: {g['n_cells']} number cells, largest relative gap {g['largest_relative_gap']:.3e} "
                     f"at {g['largest_gap_at']}; text differences {len(g['text_differences'])}; "
                     f"rows missing {len(g['missing'])}, extra {len(g['extra'])}")
        lines += [f"    {k} {c}: {a!r} (published {b!r})" for k, c, a, b in g["text_differences"]]
        lines += [f"    missing {k}" for k in g["missing"]] + [f"    extra {k}" for k in g["extra"]]
    return lines


def _read_or_empty(path: Path) -> list[dict]:
    try:
        return shared.read_table(path)
    except ValueError:  # a table with a header and no rows (e.g. no guard breach for these gases)
        return []


# =============================================================================
# Step
# =============================================================================

def run(ctx: dict) -> dict:
    """Pipeline entry: salt-shape validation of every gas; tables; chosen shapes into output/coefficients/.

    Reads from ``ctx``: out, gases (None: every gas), workers, data_dir,
    salt_starts (default 10), fit_coefficients_dir (set by steps 02/03) or
    coefficients_dir. Sets ``ctx["salt_validation"]`` and ``ctx["fit_coefficients_dir"]``.
    """
    out = Path(ctx.get("out") or shared.DEFAULT_OUT_DIR)
    source = parameters.load_coefficients(ctx.get("fit_coefficients_dir") or ctx.get("coefficients_dir"))
    gases = [parameters.gas_name(g) for g in (ctx.get("gases") or parameters.GASES)]
    n_starts = int(ctx.get("salt_starts") or fitting.DEFAULT_SALT_STARTS)
    workers = shared.workers_of(ctx)
    results = {}
    for gas in gases:
        t0 = time.perf_counter()
        results[gas] = validate_gas(gas, source, n_starts, ctx.get("data_dir"), workers)
        c = results[gas]["choice"]
        print(f"{gas}: contest shape {c['contest_shape']}, after the guards {c['after_guard']['shape']}, "
              f"re-selected shape {c['shape']} ({time.perf_counter() - t0:.1f} s, {workers} workers)")
    val_dir = out / VALIDATION_SUBDIR
    for name, rows in table_rows(results).items():
        shared.write_table(val_dir / name, TABLES[name][0], rows)
    (val_dir / "salt_validation.json").write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    lines = [f"Salt validation, {n_starts} starts per fit, {workers} worker processes"]
    lines += shared.aligned(["gas", "scope", "contest", "after guards", "re-selected", "held-out %", "calibration %"],
                            [[g, r["contest"]["scope"], r["choice"]["contest_shape"], r["choice"]["after_guard"]["shape"],
                              r["choice"]["shape"], r["contest"]["shapes"][r["choice"]["shape"]]["held_out_score_pct"],
                              r["contest"]["shapes"][r["choice"]["shape"]]["calibration_aad_pct"]]
                             for g, r in results.items()], decimals=4)
    lines += ["", "Gaps to published/validation/:"] + gaps_against_published(val_dir, gases)
    (val_dir / "salt_validation.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    folder = fitting.write_coefficient_folder(source.directory, out / COEFFICIENTS_SUBDIR, salt={
        g: (r["choice"]["shape"], r["contest"]["shapes"][r["choice"]["shape"]]["lambda_c"],
            r["contest"]["shapes"][r["choice"]["shape"]]["zeta_c"]) for g, r in results.items()})
    ctx["fit_coefficients_dir"] = folder
    ctx["salt_validation"] = results
    return ctx


def main() -> None:
    parser = argparse.ArgumentParser(description="Salt-shape validation: leave one measurement series out.")
    parser.add_argument("--gas", action="append", choices=parameters.GASES, help="gas (repeatable; default all)")
    parser.add_argument("--starts", type=int, default=fitting.DEFAULT_SALT_STARTS,
                        help=f"salt starts per fit (default {fitting.DEFAULT_SALT_STARTS})")
    parser.add_argument("--coefficients", type=Path, default=None,
                        help="coefficient folder (default output/coefficients/ if present, else published/)")
    parser.add_argument("--out", type=Path, default=shared.DEFAULT_OUT_DIR, help="output folder (default output/)")
    parser.add_argument("--workers", type=int, default=shared.default_workers(),
                        help=f"worker processes (one fit each) ({shared.DEFAULT_WORKERS_TEXT})")
    args = parser.parse_args()
    if args.starts < 1:
        parser.error(f"--starts {args.starts}: must be at least 1")
    folder = args.coefficients
    if folder is None and (args.out / COEFFICIENTS_SUBDIR).is_dir():
        folder = args.out / COEFFICIENTS_SUBDIR
    run({"coefficients_dir": folder, "out": args.out, "workers": args.workers, "gases": args.gas,
         "salt_starts": args.starts})


if __name__ == "__main__":
    main()
