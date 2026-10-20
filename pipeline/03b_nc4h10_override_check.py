#!/usr/bin/env python3
"""
Check the Gamma mode of n-C4H10 on salt water.

For n-C4H10 the five-fold fresh-water test (step 03) chooses Gamma mode
"zero", but the paper uses mode "fitted": with the "zero" constants the salt
term predicts the salt-water data much worse. This step recomputes that
comparison: it scores the gas's salt shape on salt water with the fresh-water
constants of each mode and re-derives the choice. It writes the comparison in
the format of published/validation/gamma_mode_brine_check.csv to
output/validation/ and prints how far it is from the published one. It
changes no coefficient.

Method
------
1. For each Gamma mode, the fresh-water constants are those of the step-02
   fit of that mode; the salt shape is the coefficient folder's shape.
2. With those constants, the salt shape is fitted to all NaCl-brine
   calibration data (calibration AAD) and scored by leaving out one
   measurement series at a time (held-out score, every series scored), from
   the starts of the salt fit (the folder's salt coefficients, then seeded
   random starts). The shape must pass the extrapolation guards (or be kept
   by their written exception); a shape that fails stops the step.
3. The mode with the lower held-out score is chosen; when it is not the
   fresh-water choice of step 03, the salt-water check overrides it.

Why check on salt water?
------------------------
The salt term is fitted on top of the fresh-water constants. For n-C4H10 the
fresh-water data hardly separate the two modes, but the salt-water data do:
a fresh-water choice that roughly doubles the salt-water error is not kept.

Inputs / Outputs
----------------
Reads : output/fits/freshwater_n-C4H10_<mode>.json (step 02, both modes),
        output/validation/gamma_mode_test.json (step 03, the fresh-water
        choice), data/brine_solubility.csv, the coefficient folder (default:
        output/coefficients/ if present, else published/),
        published/validation/gamma_mode_brine_check.csv (for the gaps)
Writes: output/validation/gamma_mode_brine_check.csv, gamma_mode_brine_check.json,
        gamma_mode_brine_check.txt

Usage
-----
  python pipeline/03b_nc4h10_override_check.py
  python pipeline/03b_nc4h10_override_check.py --starts 3    # quick: fewer salt starts
  python pipeline/03b_nc4h10_override_check.py --workers 16
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

# One thread per worker process (see step 02).
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_name] = "1"

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from aquasolx import fitting, freshwater_model as fw, parameters, validation

from pipeline import shared

# =============================================================================
# Configuration
# =============================================================================

VALIDATION_SUBDIR = "validation"
FITS_SUBDIR = "fits"
COEFFICIENTS_SUBDIR = "coefficients"
HEADER = ["gas", "Gamma_mode", "shape", "brine_held_out_score_pct", "brine_calibration_AAD_pct", "adopted"]


# =============================================================================
# Check
# =============================================================================

def score_mode(gas: str, mode: str, fits_dir: Path, source: parameters.CoefficientSet, n_starts: int, data_dir,
               workers: int) -> dict:
    """Held-out score and calibration AAD of the folder's salt shape with one mode's fresh-water constants."""
    record = json.loads((fits_dir / f"freshwater_{gas}_{mode}.json").read_text(encoding="utf-8"))
    constants = fw.FreshwaterConstants(*(float(record["constants"][k]) for k in fitting.HENRY_NAMES + ("kij",)))
    gas_c, water_c = source.components[gas], source.components[parameters.WATER]
    shape = source.salt[gas].shape
    points = fitting.salt_points(gas, gas_c, water_c, constants, data_dir)
    series, overlap = validation.brine_series(gas, data_dir)
    contest = validation.salt_contest(gas, [shape], points, series, overlap, gas_c, water_c, constants,
                                      source.salt[gas], n_starts, workers)
    if shape in contest["failed_shapes"]:
        raise RuntimeError(f"{gas} Gamma {mode}: shape {shape} failed on a left-out point")
    guard = validation.guard_shape(gas, shape, contest["shapes"][shape], validation.guard_spans(gas, data_dir))
    if not guard["admitted"]:
        raise RuntimeError(f"{gas} Gamma {mode}: shape {shape} fails an extrapolation guard")
    entry = contest["shapes"][shape]
    return {"shape": shape, "settled": record["settled"] is True, "held_out_score_pct": entry["held_out_score_pct"],
            "calibration_aad_pct": entry["calibration_aad_pct"], "scope": contest["scope"], "guard": guard,
            "folds": [{k: f[k] for k in ("series", "n_points", "held_out_aad_pct")} for f in entry["folds"]]}


def freshwater_choice(ctx: dict, out: Path, gas: str) -> str:
    """The fresh-water choice of step 03 (from ctx, else from its written record)."""
    results = ctx.get("gamma_mode_test")
    if results is None:
        results = json.loads((out / VALIDATION_SUBDIR / "gamma_mode_test.json").read_text(encoding="utf-8"))
    return results[gas]["choice"]["freshwater_choice"]


# =============================================================================
# Step
# =============================================================================

def run(ctx: dict) -> dict:
    """Pipeline entry: the salt-water check of the Gamma mode for the gases of validation.BRINE_MODE_OVERRIDES.

    Reads from ``ctx``: out, workers, data_dir, salt_starts (default 10),
    gases (None: every gas of the check), fit_coefficients_dir or
    coefficients_dir, gamma_mode_test (step 03). Sets ``ctx["brine_mode_check"]``.
    """
    out = Path(ctx.get("out") or shared.DEFAULT_OUT_DIR)
    source = parameters.load_coefficients(ctx.get("fit_coefficients_dir") or ctx.get("coefficients_dir"))
    wanted = [parameters.gas_name(g) for g in (ctx.get("gases") or parameters.GASES)]
    gases = [g for g in validation.BRINE_MODE_OVERRIDES if g in wanted]
    n_starts = int(ctx.get("salt_starts") or fitting.DEFAULT_SALT_STARTS)
    workers = shared.workers_of(ctx)
    results, rows, lines = {}, [], []
    for gas in gases:
        scores = {mode: score_mode(gas, mode, out / FITS_SUBDIR, source, n_starts, ctx.get("data_dir"), workers)
                  for mode in fitting.GAMMA_MODES}
        pick = freshwater_choice(ctx, out, gas)
        check = validation.brine_mode_check({m: s["held_out_score_pct"] for m, s in scores.items()}, pick)
        agrees = check["Gamma_mode"] == validation.BRINE_MODE_OVERRIDES[gas]
        results[gas] = {"scores": scores, "freshwater_choice": pick, "check": check,
                        "agrees_with_the_override_used": agrees}
        for mode, s in scores.items():
            rows.append([gas, mode, s["shape"], s["held_out_score_pct"], s["calibration_aad_pct"],
                         mode == check["Gamma_mode"]])
        lines.append(f"{gas}: fresh-water choice {pick}; salt-water held-out "
                     + ", ".join(f"{m} {s['held_out_score_pct']:.4f} %" for m, s in scores.items())
                     + f" -> Gamma {check['Gamma_mode']}"
                     + f" ({'agrees' if agrees else 'DISAGREES'} with the mode step 03 applies, "
                     f"{validation.BRINE_MODE_OVERRIDES[gas]})")
    val_dir = out / VALIDATION_SUBDIR
    path = shared.write_table(val_dir / "gamma_mode_brine_check.csv", HEADER, rows)
    (val_dir / "gamma_mode_brine_check.json").write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    ref = [r for r in shared.read_table(shared.PUBLISHED_DIR / "validation" / path.name) if r["gas"] in results]
    g = validation.table_gaps(shared.read_table(path), ref, ["gas", "Gamma_mode"]) if rows else None
    if g is not None:
        lines.append(f"{path.name}: largest relative gap to published/validation/ {g['largest_relative_gap']:.3e} at "
                     f"{g['largest_gap_at']}; text differences {g['text_differences']}")
    (val_dir / "gamma_mode_brine_check.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    ctx["brine_mode_check"] = results
    return ctx


def main() -> None:
    parser = argparse.ArgumentParser(description="Salt-water check of the Gamma mode (n-C4H10).")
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
    run({"coefficients_dir": folder, "out": args.out, "workers": args.workers, "salt_starts": args.starts})


if __name__ == "__main__":
    main()
