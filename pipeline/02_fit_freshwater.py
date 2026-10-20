#!/usr/bin/env python3
"""
Fit the fresh-water constants of each gas: the five-step fit.

This step refits, for each gas, the Henry constant (eta, tau, beta and, in
Gamma mode "fitted", Gamma) and the Peng-Robinson interaction parameter k_ij
from the shipped calibration data in pure water: the gas solubility
(data/freshwater_solubility.csv) and the water content of the gas-rich phase
(data/water_content.csv). It writes a coefficient folder in the format of
published/ to output/coefficients/ (published/ is never written) and one
record per gas and Gamma mode to output/fits/.

Method
------
1. Data: every calibration (use = fit) data point of the gas, in file order;
   pressures in Pa (P = 1e6 P_MPa).
2. Residuals, unweighted:
       solubility:     r = ln m_model - ln m_measured        (stable root)
       water content:  r = ln y_w,model - ln y_w,measured    (vapour root)
   a data point the model cannot solve counts as r = 50.
3. Five steps, each a least-squares fit (trust-region reflective, tolerances
   1e-12, at most 1000 evaluations as least_squares counts them, without the
   derivative ones) from the same 52 fixed starts in scaled coordinates
   z = -1..1 over the bounds
       eta -2..2, tau -20..10, beta -10..20, Gamma -0.005..0.005, k_ij -1..2:
       1. k_ij from the water content with B = 0
       2. Henry constant from the solubility, k_ij of step 1 fixed
       3. k_ij from the water content, Henry constant of step 2 fixed
       4. Henry constant from the solubility, k_ij of step 3 fixed
       5. k_ij from the water content, Henry constant of step 4 fixed
   Each start stops after 400 evaluations of the model's error, the same on
   every computer, and then counts as not converged; this stops only one slow
   starting guess for CO2, which never wins.
   A step is accepted when a second converged start lands on the best one
   (cost within 1e-8 relative, every scaled coordinate within 1e-4).
4. The fitted pair is (Henry constant of step 4, k_ij of step 3). It must
   pass the fixed-point check at every solubility data point (the model's
   water-content solver converges, agrees with plain substitution within 2 %,
   and the map contracts, |dF/dy| <= 0.6) and the settling check (refitting
   k_ij in step 5 moves k_ij, the solubility AAD and sum of squares, and every
   prediction by less than set limits; see aquasolx/fitting.py).

Why five steps?
---------------
The two kinds of data pin down different constants: the water content fixes
k_ij once the Henry constant is known, the solubility fixes the Henry
constant once k_ij is known. Alternating the two, from a start where the
water content is fitted alone (B = 0), avoids a joint fit in which each
constant could trade against the other. Step 5 shows the alternation has
settled. The 52 fixed starts make the fit a search from scratch, not a polish
of the published values: the same starts serve every gas.

Inputs / Outputs
----------------
Reads : data/freshwater_solubility.csv, data/water_content.csv, the
        coefficient folder (default published/: critical properties, Gamma
        mode, the constants of gases not refitted)
Writes: output/coefficients/ (the four coefficient files, fitted gases
        replaced), output/fits/freshwater_<gas>_<mode>.json,
        output/fits/freshwater_fit_report.txt

Usage
-----
  python pipeline/02_fit_freshwater.py                     # every gas, its published Gamma mode
  python pipeline/02_fit_freshwater.py --gas H2 --gas N2   # quick: fewer gases
  python pipeline/02_fit_freshwater.py --both-gamma-modes  # both modes (for the held-out mode test)
  python pipeline/02_fit_freshwater.py --workers 32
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
    parser = argparse.ArgumentParser(description="Refit the fresh-water constants (five-step fit).")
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
