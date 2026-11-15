#!/usr/bin/env python3
"""
Choose the Gamma mode of each gas by the five-fold held-out test.

This step runs the five-fold test of the fresh-water fit (paper Section 3.4)
for both Gamma modes of each gas, chooses the mode by the paper's rule
(Section 3.2) and applies the salt-water check of n-C4H10. It reads the
settle-until-pass fits of both modes written by step 02 (run with --both-gamma-modes),
writes the fold results in the format of published/validation/ to
output/validation/, prints how far they are from the published ones, and puts
the chosen mode's constants into the refit coefficient folder
output/coefficients/ (published/ is never written).

Method
------
1. Folds: the measurement series of the gas's fresh-water solubility
   calibration data (the series column), in the source-group encounter order
   recorded by data/freshwater_series_order.csv, are
   shuffled with random.Random(20260901) and dealt into 5 folds.
2. For each fold and mode, the Henry constant (eta, tau, beta; and Gamma in
   mode "fitted") is refitted on the other four folds from the mode's fitted
   constants as the one start, k_ij held at the fitted value, inside the fit
   bounds; the held-out AAD of the fold is
       AAD = 100 mean |m_model / m_measured - 1|
   over the fold's data points. The held-out error of a mode is the median
   over the folds.
3. Mode "fitted" is chosen only if its freshwater fit settled, its median
   held-out AAD is strictly lower than mode "zero"'s, and it wins at least 4
   of the 5 folds (strictly lower fold AAD); otherwise mode "zero".
4. n-C4H10: the salt-water check (step 03b) found that the fresh-water choice
   makes salt water worse, so n-C4H10 takes mode "fitted" (refused if that
   fit did not settle).

Why a held-out test?
--------------------
Mode "fitted" adds a fourth constant and always fits the calibration data at
least as well; whether it predicts data it was not fitted to is the question.
Holding out whole measurement series, not single points, keeps each
laboratory's data either in or out, so the test does not reward fitting one
laboratory's systematic offset.

Inputs / Outputs
----------------
Reads : output/fits/freshwater_<gas>_<mode>.json (step 02, both modes),
        data/freshwater_solubility.csv, the coefficient folder (default:
        output/coefficients/ if step 02 wrote it, else published/),
        published/validation/five_fold_*.csv (for the gaps)
Writes: output/validation/five_fold_folds.csv, five_fold_summary.csv,
        gamma_mode_test.json, gamma_mode_test.txt; the chosen modes into
        output/coefficients/

Usage
-----
  python pipeline/03_gamma_mode_test.py                    # every gas
  python pipeline/03_gamma_mode_test.py --gas H2 --gas N2  # quick: fewer gases
  python pipeline/03_gamma_mode_test.py --workers 5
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

from aquasolx import fitting, freshwater_model as fw, parameters, scoring, validation

from pipeline import shared

# =============================================================================
# Configuration
# =============================================================================

VALIDATION_SUBDIR = "validation"
FITS_SUBDIR = "fits"
COEFFICIENTS_SUBDIR = "coefficients"
FOLDS_HEADER = ["gas", "Gamma_mode", "fold", "measurement_series", "held_out_points", "held_out_AAD_pct",
                "series_held_out"]
SUMMARY_HEADER = ["gas", "Gamma_mode", "folds", "measurement_series", "seed", "median_held_out_AAD_pct",
                  "full_fit_AAD_pct", "adopted"]


# =============================================================================
# One gas
# =============================================================================

def read_fit(fits_dir: Path, gas: str, mode: str) -> dict:
    """The step-02 record of one gas and mode (FileNotFoundError if step 02 did not write it)."""
    path = fits_dir / f"freshwater_{gas}_{mode}.json"
    return json.loads(path.read_text(encoding="utf-8"))


def measure(gas: str, mode: str, fits_dir: Path, source: parameters.CoefficientSet, data_dir, workers: int) -> dict:
    """Five-fold test of one gas and mode from its step-02 fit; a missing or failed input is recorded, not raised."""
    try:
        record = read_fit(fits_dir, gas, mode)
        constants = fw.FreshwaterConstants(*(float(record["constants"][k]) for k in fitting.HENRY_NAMES + ("kij",)))
        rows = scoring.calibration_rows(gas, scoring.FRESH_WATER, data_dir)
        points = [(r["T_K"], r["P_MPa"] * scoring.PA_PER_MPA, r["m_gas_mol_per_kg"]) for r in rows]
        converged = all(bool(s["best"]["converged"]) for s in record["steps"])
        test = validation.five_fold_test(source.components[gas], source.components[parameters.WATER], points,
                                         [r["series"] for r in rows], constants, mode,
                                         record["solubility"]["aad_pct"], converged, workers)
        return {"settled": record["settled"] is True, "constants": record["constants"], **test}
    except (FileNotFoundError, KeyError, ValueError) as exc:
        return {"settled": False, "fit_success": False, "median_held_out_aad_pct": None,
                "error": f"{type(exc).__name__}: {exc}"}


def choose(gas: str, measurements: dict) -> dict:
    """The Gamma-mode rule and the salt-water override for one gas."""
    chosen, reason = validation.select_gamma_mode(measurements.get("zero"), measurements.get("fitted"))
    return {**validation.apply_brine_override(gas, chosen, reason, measurements),
            "fitted_fold_wins": validation.fold_wins(measurements.get("zero"), measurements.get("fitted"))}


# =============================================================================
# Tables
# =============================================================================

def table_rows(results: dict) -> tuple[list[list], list[list]]:
    """Rows of five_fold_folds.csv and five_fold_summary.csv (the layout of published/validation/)."""
    folds, summary = [], []
    for gas, r in results.items():
        for mode in fitting.GAMMA_MODES:
            m = r["measurements"][mode]
            if "folds" not in m:
                continue
            for f in m["folds"]:
                folds.append([gas, mode, f["fold"], len(f["series"]), f["n_held_out"], f["held_out"]["aad_pct"],
                              ";".join(f["series"])])
            summary.append([gas, mode, m["n_folds"], len(m["series_order"]), m["seed"], m["median_held_out_aad_pct"],
                            m["full_fit_aad_pct"], mode == r["choice"]["Gamma_mode"]])
    return folds, summary


def gaps_against_published(out_dir: Path) -> list[str]:
    """Largest relative gap of each written table against published/validation/ (printed, no verdict)."""
    lines = []
    for name, keys in (("five_fold_folds.csv", ["gas", "Gamma_mode", "fold"]),
                       ("five_fold_summary.csv", ["gas", "Gamma_mode"])):
        new = shared.read_table(out_dir / name)
        ref = [r for r in shared.read_table(shared.PUBLISHED_DIR / "validation" / name)
               if r["gas"] in {n["gas"] for n in new}]
        g = validation.table_gaps(new, ref, keys)
        lines.append(f"{name}: {g['n_cells']} number cells, largest relative gap {g['largest_relative_gap']:.3e} "
                     f"at {g['largest_gap_at']}; text differences {len(g['text_differences'])}; "
                     f"rows missing {len(g['missing'])}, extra {len(g['extra'])}")
        lines += [f"    {k} {c}: {a!r} (published {b!r})" for k, c, a, b in g["text_differences"]]
    return lines


# =============================================================================
# Step
# =============================================================================

def run(ctx: dict) -> dict:
    """Pipeline entry: five-fold test of both modes, Gamma-mode choice, tables, chosen modes into output/coefficients/.

    Reads from ``ctx``: out, gases (None: every gas), workers, data_dir,
    fit_coefficients_dir (set by step 02) or coefficients_dir. Sets
    ``ctx["gamma_mode_test"]`` (per gas: measurements and choice) and
    ``ctx["fit_coefficients_dir"]``.

    Raises:
        RuntimeError: after writing the tables, when a measurement could not be made.
    """
    out = Path(ctx.get("out") or shared.DEFAULT_OUT_DIR)
    fits_dir = out / FITS_SUBDIR
    source = parameters.load_coefficients(ctx.get("fit_coefficients_dir") or ctx.get("coefficients_dir"))
    gases = [parameters.gas_name(g) for g in (ctx.get("gases") or parameters.GASES)]
    workers = shared.workers_of(ctx)
    results = {}
    for gas in gases:
        measurements = {mode: measure(gas, mode, fits_dir, source, ctx.get("data_dir"), workers)
                        for mode in fitting.GAMMA_MODES}
        results[gas] = {"measurements": measurements, "choice": choose(gas, measurements)}
        c = results[gas]["choice"]
        print(f"{gas}: Gamma {c['Gamma_mode']} -- {c['reason']}")
    val_dir = out / VALIDATION_SUBDIR
    folds, summary = table_rows(results)
    shared.write_table(val_dir / "five_fold_folds.csv", FOLDS_HEADER, folds)
    shared.write_table(val_dir / "five_fold_summary.csv", SUMMARY_HEADER, summary)
    (val_dir / "gamma_mode_test.json").write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    lines = shared.aligned(["gas", "median zero %", "median fitted %", "fitted wins", "fitted settled", "Gamma mode"],
                           [[g, r["measurements"]["zero"].get("median_held_out_aad_pct"),
                             r["measurements"]["fitted"].get("median_held_out_aad_pct"),
                             r["choice"]["fitted_fold_wins"], r["measurements"]["fitted"]["settled"],
                             r["choice"]["Gamma_mode"]] for g, r in results.items()], decimals=4)
    lines += ["", "Gaps to published/validation/:"] + gaps_against_published(val_dir)
    (val_dir / "gamma_mode_test.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    usable = {g: r for g, r in results.items() if "constants" in r["measurements"][r["choice"]["Gamma_mode"]]}
    folder = fitting.write_coefficient_folder(source.directory, out / COEFFICIENTS_SUBDIR, freshwater={
        g: (r["measurements"][r["choice"]["Gamma_mode"]]["constants"], r["choice"]["Gamma_mode"])
        for g, r in usable.items()})
    ctx["fit_coefficients_dir"] = folder
    ctx["gamma_mode_test"] = results
    failed = [f"{g} {m}: {r['measurements'][m]['error']}" for g, r in results.items() for m in fitting.GAMMA_MODES
              if "error" in r["measurements"][m]]
    if failed:
        raise RuntimeError("Gamma-mode test incomplete (the mode chosen is 'zero' where a measurement is missing): "
                           + "; ".join(failed))
    return ctx


def main() -> None:
    parser = argparse.ArgumentParser(description="Five-fold test of both Gamma modes and the Gamma-mode choice.")
    parser.add_argument("--gas", action="append", choices=parameters.GASES, help="gas (repeatable; default all)")
    parser.add_argument("--coefficients", type=Path, default=None,
                        help="coefficient folder (default output/coefficients/ if present, else published/)")
    parser.add_argument("--out", type=Path, default=shared.DEFAULT_OUT_DIR, help="output folder (default output/)")
    parser.add_argument("--workers", type=int, default=shared.default_workers(),
                        help=f"worker processes (one fold each) ({shared.DEFAULT_WORKERS_TEXT})")
    args = parser.parse_args()
    folder = args.coefficients
    if folder is None and (args.out / COEFFICIENTS_SUBDIR).is_dir():
        folder = args.out / COEFFICIENTS_SUBDIR
    run({"coefficients_dir": folder, "out": args.out, "workers": args.workers, "gases": args.gas})


if __name__ == "__main__":
    main()
