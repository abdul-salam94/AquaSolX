#!/usr/bin/env python3
"""Fit freshwater constants by the article's settle-until-pass procedure.

The initial water-content fit is followed by alternating Henry fits and
interaction-parameter audits. From round 2, all settling checks must pass;
otherwise continue up to 12 rounds / 25 steps. Adopt H[r], K[r-1], record the
uninstalled K[r] audit, and run the final fixed-point checks. An unsettled
mode is recorded and cannot be installed. Each step uses 52 fixed starts.

Reads the shipped calibration data and coefficient properties. Writes
output/coefficients/ and output/fits/ only. No published coefficients or
experimental inputs are changed. See aquasolx/fitting.py for the numerical
criteria and README.md for the command routes.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

# One thread per worker process: the fits run many worker processes, and
# numerical libraries that start their own threads in each of them multiply
# memory use without speeding anything up.
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_name] = "1"

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from aquasolx import fitting, parameters

from pipeline import shared

# =============================================================================
# Configuration
# =============================================================================

#: The coefficient folder the fits write (inside the output folder).
COEFFICIENTS_SUBDIR = "coefficients"
#: The per-gas fit records.
FITS_SUBDIR = "fits"
REPORT_NAME = "freshwater_fit_report.txt"


# =============================================================================
# Fits
# =============================================================================

def modes_to_fit(folder_mode: str, both: bool) -> list[str]:
    """The Gamma modes fitted for one gas: the folder's mode, or both modes."""
    return list(fitting.GAMMA_MODES) if both else [folder_mode]


def fit_gas(gas: str, folder_mode: str, both: bool, coefficients_dir, data_dir, workers: int,
            fits_dir: Path) -> dict:
    """Fit one gas in its Gamma mode(s), write each record, return the accepted fits by mode.

    A fit that is not accepted stops the run, with one exception: when both
    modes are fitted, a "fitted"-mode fit that does not settle is recorded as
    unsettled and the run goes on (it cannot then be chosen).
    """
    accepted = {}
    for mode in modes_to_fit(folder_mode, both):
        t0 = time.perf_counter()
        result = fitting.fit_freshwater(gas, mode, coefficients_dir, data_dir, workers, progress=print)
        result["wall_time_s"] = time.perf_counter() - t0
        result["workers"] = workers
        path = fits_dir / f"freshwater_{gas}_{mode}.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
        if result["settled"]:
            accepted[mode] = result
        elif mode == "fitted" and both:
            print(f"{gas} Gamma fitted: did not settle ({_failed_checks(result)}); recorded, not usable")
        else:
            raise fitting.FitError(f"{gas} Gamma {mode}: did not settle ({_failed_checks(result)}); see {path}")
    if folder_mode not in accepted:
        raise fitting.FitError(f"{gas}: no accepted fit in the folder's Gamma mode {folder_mode!r}")
    return accepted


def _failed_checks(result: dict) -> str:
    return ", ".join(k for k, ok in result["settling_check"]["checks"].items() if not ok)


def report(results: dict) -> list[str]:
    """Aligned table of the fitted constants and fit quality per gas and mode."""
    header = ["gas", "Gamma mode", "eta", "tau", "beta", "Gamma", "k_ij", "AAD sol %", "AAD y_w %",
              "settled", "time s"]
    rows = []
    for gas, by_mode in results.items():
        for mode, r in by_mode.items():
            c = r["constants"]
            rows.append([gas, mode, c["eta"], c["tau"], c["beta"], c["Gamma"], c["kij"],
                         r["solubility"]["aad_pct"], r["water_content"]["aad_pct"], r["settled"],
                         f"{r['wall_time_s']:.1f}"])
    return shared.aligned(header, rows, decimals=6)


# =============================================================================
# Step
# =============================================================================

def run(ctx: dict) -> dict:
    """Pipeline entry: refit the fresh-water constants, write output/coefficients/ and output/fits/.

    Reads from ``ctx``: coefficients_dir (None: published/), out, workers,
    gases (None: every gas), both_gamma_modes (False: the folder's mode only),
    data_dir. Sets ``ctx["fit_coefficients_dir"]`` to the written folder.
    """
    out = Path(ctx.get("out") or shared.DEFAULT_OUT_DIR)
    source = parameters.load_coefficients(ctx.get("coefficients_dir"))
    gases = [parameters.gas_name(g) for g in (ctx.get("gases") or parameters.GASES)]
    both = bool(ctx.get("both_gamma_modes", False))
    workers = shared.workers_of(ctx)
    fits_dir = out / FITS_SUBDIR
    results = {}
    for gas in gases:
        results[gas] = fit_gas(gas, source.Gamma_mode[gas], both, source.directory, ctx.get("data_dir"),
                               workers, fits_dir)
    fitted = {gas: by_mode[source.Gamma_mode[gas]]["constants"] for gas, by_mode in results.items()}
    folder = fitting.write_coefficient_folder(source.directory, out / COEFFICIENTS_SUBDIR,
                                              freshwater={g: (c, source.Gamma_mode[g]) for g, c in fitted.items()})
    lines = [f"Fresh-water fit, {workers} worker processes; coefficients written to {folder}"] + report(results)
    (out / FITS_SUBDIR).mkdir(parents=True, exist_ok=True)
    (out / FITS_SUBDIR / REPORT_NAME).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    ctx["fit_coefficients_dir"] = folder
    ctx["freshwater_fits"] = results
    return ctx


def main() -> None:
    parser = argparse.ArgumentParser(description="Refit the fresh-water constants (settle-until-pass fit).")
    parser.add_argument("--gas", action="append", choices=parameters.GASES, help="gas to fit (repeatable; default all)")
    parser.add_argument("--both-gamma-modes", action="store_true", help="fit Gamma modes zero and fitted")
    parser.add_argument("--coefficients", type=Path, default=None, help="coefficient folder (default published/)")
    parser.add_argument("--out", type=Path, default=shared.DEFAULT_OUT_DIR, help="output folder (default output/)")
    parser.add_argument("--workers", type=int, default=shared.default_workers(),
                        help=f"worker processes per step ({shared.DEFAULT_WORKERS_TEXT})")
    args = parser.parse_args()
    run({"coefficients_dir": args.coefficients, "out": args.out, "workers": args.workers, "gases": args.gas,
         "both_gamma_modes": args.both_gamma_modes})


if __name__ == "__main__":
    main()
