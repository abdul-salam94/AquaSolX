#!/usr/bin/env python3
"""
Fit the NaCl salt term of each gas, in one shape or in every shape.

This step refits, for each gas, the coefficients of the salt term on the
shipped NaCl-brine calibration data (data/brine_solubility.csv), with the
gas's fresh-water constants held fixed. It writes the fitted coefficients of
the coefficient folder's shape into output/coefficients/salt_coefficients.csv
(published/ is never written) and, per gas, a record of every shape fitted to
output/fits/salt_<gas>.json.

Method
------
1. Data: every calibration (use = fit) data point of the gas in NaCl brine,
   in file order; P in Pa, m = NaCl molality (mol/kg water).
2. Salt term (Ziabakhsh-Ganji and Kooi 2012 Eqs. 26-27; T in K, P in bar):
       ln gamma_g = 2 lambda_g m + zeta_g m^2
       Par(T, P) = c1 + c2 T + c3/T + c4 P + c5/P + c6 P/T + c7 T/P^2
                   + c8 P/(630 - T) + c9 T ln P + c10 P/T^2
   Shapes (free terms; all others zero):
       1: lambda c1                 2: lambda c1, zeta c1
       3: lambda c1 c2 c3, zeta c1  4: lambda c1 c2 c3 c4 c6, zeta c1
       5: the terms Ziabakhsh-Ganji and Kooi (2012) use (CO2, CH4, N2, H2S)
   C2H6, C3H8 and n-C4H10 stop at shape 3 (their brine data lie near 1 atm).
3. Model value at each data point: the pure-water solution gives B; the
   brine state uses B / gamma_g and the brine water activity in the same
   fixed point (aquasolx/salt_model.py), m_model = 55.508 x / (1 - x).
4. Residuals r = ln m_model - ln m_measured, unweighted; least squares
   (trust-region reflective, tolerances 1e-12, at most 2000 evaluations, no
   bounds) from N starts: the coefficient folder's coefficients of the gas
   (on another shape, only that shape's terms), then N - 1 seeded random
   starts; the lowest cost wins (ties to the earlier start). A data point
   the model cannot solve stops that start.

Why start from the folder's coefficients?
-----------------------------------------
The salt term has few coefficients and one clear minimum per shape, so a
handful of starts finds it; starting from the published coefficients means
the salt refit polishes them, while the random starts show whether another
minimum lies lower. The search from scratch is the fresh-water fit (step 02,
52 fixed starts).

Inputs / Outputs
----------------
Reads : data/brine_solubility.csv; the coefficient folder (default: the one
        step 02 wrote when run in a route, else published/): fresh-water
        constants, salt shape and starting coefficients
Writes: output/coefficients/ (salt rows of the fitted gases replaced),
        output/fits/salt_<gas>.json, output/fits/salt_fit_report.txt

Usage
-----
  python pipeline/04_fit_salt.py                      # every gas, its folder shape, 10 starts
  python pipeline/04_fit_salt.py --all-shapes          # every shape (for the shape contest)
  python pipeline/04_fit_salt.py --gas H2 --starts 3   # quick: fewer gases and starts
  python pipeline/04_fit_salt.py --coefficients output/coefficients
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

from aquasolx import fitting, parameters

from pipeline import shared

# =============================================================================
# Configuration
# =============================================================================

COEFFICIENTS_SUBDIR = "coefficients"
FITS_SUBDIR = "fits"
REPORT_NAME = "salt_fit_report.txt"


# =============================================================================
# Report
# =============================================================================

def report(results: dict) -> list[str]:
    """Aligned table: per gas and shape, the in-sample AAD and bias and the winning start."""
    header = ["gas", "shape", "folder shape", "data points", "AAD %", "bias %", "starts ok", "best start",
              "time s"]
    rows = []
    for gas, r in results.items():
        for shape, fit in r["fits"].items():
            s = fit["start_summary"]
            rows.append([gas, shape, "yes" if shape == r["folder_shape"] else "", fit["n_points"], fit["aad_pct"],
                         fit["bias_pct"], f"{s['n_success']}/{s['n_starts']}", s["best_start_index"],
                         f"{r['wall_time_s']:.1f}" if shape == r["folder_shape"] else ""])
    return shared.aligned(header, rows, decimals=4)


# =============================================================================
# Step
# =============================================================================

def run(ctx: dict) -> dict:
    """Pipeline entry: refit the salt term, write output/coefficients/ and output/fits/.

    Reads from ``ctx``: fit_coefficients_dir (set by step 02) or
    coefficients_dir (None: published/), out, workers, gases (None: every
    gas), all_shapes (False: the folder's shape only), salt_starts (default
    10), data_dir.
    """
    out = Path(ctx.get("out") or shared.DEFAULT_OUT_DIR)
    source = parameters.load_coefficients(ctx.get("fit_coefficients_dir") or ctx.get("coefficients_dir"))
    gases = [parameters.gas_name(g) for g in (ctx.get("gases") or parameters.GASES)]
    n_starts = int(ctx.get("salt_starts") or fitting.DEFAULT_SALT_STARTS)
    workers = shared.workers_of(ctx)
    results = {}
    for gas in gases:
        shapes = None if ctx.get("all_shapes") else [source.salt[gas].shape]
        t0 = time.perf_counter()
        r = fitting.fit_salt(gas, shapes, source.directory, ctx.get("data_dir"), n_starts, workers, progress=print)
        r["wall_time_s"] = time.perf_counter() - t0
        r["workers"] = workers
        path = out / FITS_SUBDIR / f"salt_{gas}.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(r, indent=1) + "\n", encoding="utf-8")
        results[gas] = r
    folder = fitting.write_coefficient_folder(source.directory, out / COEFFICIENTS_SUBDIR, salt={
        gas: (r["folder_shape"], r["fits"][r["folder_shape"]]["lambda_c"], r["fits"][r["folder_shape"]]["zeta_c"])
        for gas, r in results.items()})
    lines = [f"Salt fit, {n_starts} starts per shape, {workers} worker processes; coefficients written to {folder}"]
    lines += report(results)
    (out / FITS_SUBDIR / REPORT_NAME).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    ctx["fit_coefficients_dir"] = folder
    ctx["salt_fits"] = results
    return ctx


def main() -> None:
    parser = argparse.ArgumentParser(description="Refit the NaCl salt term.")
    parser.add_argument("--gas", action="append", choices=parameters.GASES, help="gas to fit (repeatable; default all)")
    parser.add_argument("--all-shapes", action="store_true", help="fit every shape of each gas")
    parser.add_argument("--starts", type=int, default=fitting.DEFAULT_SALT_STARTS,
                        help=f"starts per shape (default {fitting.DEFAULT_SALT_STARTS})")
    parser.add_argument("--coefficients", type=Path, default=None, help="coefficient folder (default published/)")
    parser.add_argument("--out", type=Path, default=shared.DEFAULT_OUT_DIR, help="output folder (default output/)")
    parser.add_argument("--workers", type=int, default=shared.default_workers(),
                        help=f"worker processes per shape ({shared.DEFAULT_WORKERS_TEXT})")
    args = parser.parse_args()
    if args.starts < 1:
        parser.error(f"--starts {args.starts}: must be at least 1")
    run({"coefficients_dir": args.coefficients, "out": args.out, "workers": args.workers, "gases": args.gas,
         "all_shapes": args.all_shapes, "salt_starts": args.starts})


if __name__ == "__main__":
    main()
