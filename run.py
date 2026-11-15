#!/usr/bin/env python3
"""
One command for the routes of the paper: reproduce, refit and validate.

    python run.py reproduce           every printed table and data figure of
                                      the paper and its Supporting Information,
                                      from the published coefficients (no fit)
    python run.py reproduce --refit   the paper's full procedure: refit the
                                      fresh-water constants in both Gamma modes,
                                      choose the mode by the held-out test, fit
                                      and choose the salt shape by leaving one
                                      measurement series out, compare the fitted
                                      coefficients with published/, then every
                                      table and figure from the fitted ones
    python run.py refit               a fast direct refit: the fresh-water
                                      constants in the published Gamma mode and
                                      the salt term in the published shape (no
                                      model choice), compared with published/,
                                      then every table and figure from them
    python run.py validate            the paper's checks of the model choices:
                                      the five-fold held-out test of both Gamma
                                      modes, the salt-water check of the n-C4H10
                                      Gamma mode, and the salt-shape test that
                                      leaves one measurement series out

Each route runs numbered steps of pipeline/ in order (see ROUTES below):

    01_load                      read and check data/ and the coefficient folder
    02_fit_freshwater            settle-until-pass fresh-water fit, 52 fixed starts
    03_gamma_mode_test           five-fold held-out test of both Gamma modes
    03b_nc4h10_override_check    salt-water check of the n-C4H10 Gamma mode
    04_fit_salt                  salt term in the coefficient folder's shape
    05_compare                   fitted coefficients against published/
    07_salt_validation           every salt shape, one measurement series left
                                 out at a time, and the shape choice
    08_comparison_models         this work and the published models at every
                                 calibration data point
    06_tables_and_figures        result tables and Figures 2-8, S7.1-S14.1
    09_article_mixture          article mixture calculation, Table 8 and Figure 9
    10_printed_tables           all 51 printed R1 tables, CPA ranges and S18 intervals
    11_article_text_results     salt-effect minima and consistent wet-feed sensitivity

Everything is written to the output folder (default output/): the routes
that fit write their coefficient folder to output/coefficients/ in the format
of published/, and the later steps of the route read it from there. The
starting coefficient folder is published/ unless --coefficients names another
one in the same format. No route writes to published/.

Usage
-----
  python run.py reproduce                         # full paper and SI, no optimisation
  python run.py reproduce --quick                 # headline tables only, seconds
  python run.py reproduce --coefficients DIR      # another coefficient folder
  python run.py reproduce --refit --workers 32    # the full procedure (hours)
  python run.py refit --gas H2 --salt-starts 3    # one gas, fewer salt starts
  python run.py validate --gas N2 --out DIR
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

REPO_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_DIR))

from aquasolx import fitting, parameters

from pipeline import shared

# =============================================================================
# Configuration
# =============================================================================

#: The steps of each route, in order. A second 01_load reads the coefficient
#: folder the route has just fitted, so 08 and 06 score the fitted coefficients.
ROUTES = {
    "reproduce": ("01_load", "08_comparison_models", "06_tables_and_figures", "09_article_mixture", "10_printed_tables", "11_article_text_results"),
    "reproduce --refit": ("01_load", "02_fit_freshwater", "03_gamma_mode_test", "07_salt_validation",
                          "05_compare", "01_load", "08_comparison_models", "06_tables_and_figures", "09_article_mixture", "10_printed_tables", "11_article_text_results"),
    "refit": ("01_load", "02_fit_freshwater", "04_fit_salt", "05_compare", "01_load",
              "08_comparison_models", "06_tables_and_figures", "09_article_mixture", "10_printed_tables", "11_article_text_results"),
    "validate": ("01_load", "02_fit_freshwater", "03_gamma_mode_test", "03b_nc4h10_override_check",
                 "07_salt_validation"),
}
#: Route settings the fitting steps read: both Gamma modes or the folder's mode
#: (step 02), every salt shape or the folder's shape (step 04). Step 07 fits
#: every salt shape itself.
SETTINGS = {
    "reproduce": {},
    "reproduce --refit": {"both_gamma_modes": True},
    "refit": {"both_gamma_modes": False, "all_shapes": False},
    "validate": {"both_gamma_modes": True},
}
#: Routes that fit; only these take --gas.
FITTING_ROUTES = ("reproduce --refit", "refit", "validate")


# =============================================================================
# Arguments
# =============================================================================

def parse(argv=None) -> argparse.Namespace:
    """Read the command line; refuse an option the chosen route does not take."""
    parser = argparse.ArgumentParser(
        description="AquaSolX: reproduce, refit or validate the paper's model. Every route writes to the output folder "
                    "only; none writes to published/.",
        epilog=__doc__.split("Each route runs")[0].strip().split("\n", 1)[1],
        formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    parser.add_argument("route", choices=("reproduce", "refit", "validate"), help="the route to run")
    parser.add_argument("--refit", action="store_true",
                        help="with reproduce: refit everything first by the paper's full procedure (hours)")
    parser.add_argument("--gas", action="append", type=parameters.gas_name, metavar="GAS",
                        help=f"fit and validate this gas only (repeatable; one of {', '.join(parameters.GASES)}); "
                             "routes that fit only; the tables and figures always cover every gas")
    parser.add_argument("--salt-starts", type=int, default=None, metavar="N",
                        help=f"refit only: starts per salt fit (default {fitting.DEFAULT_SALT_STARTS}, the "
                             "starting folder's salt coefficients first); the fresh-water fit always runs its 52 fixed starts")
    parser.add_argument("--coefficients", type=Path, default=None,
                        help="the starting coefficient folder (default: published/)")
    parser.add_argument("--quick", action="store_true",
                        help="reproduce only: headline numbers only (Tables 2-6 for this work), no figures")
    parser.add_argument("--out", type=Path, default=shared.DEFAULT_OUT_DIR, help="output folder (default: output/)")
    parser.add_argument("--workers", type=int, default=shared.default_workers(),
                        help=f"worker processes ({shared.DEFAULT_WORKERS_TEXT}); the results do not depend on it")
    args = parser.parse_args(argv)
    args.gas = list(dict.fromkeys(args.gas)) if args.gas else None
    args.route_name = "reproduce --refit" if args.route == "reproduce" and args.refit else args.route
    if args.refit and args.route != "reproduce":
        parser.error("--refit goes with reproduce only")
    if args.gas and args.route_name not in FITTING_ROUTES:
        parser.error("--gas goes with the routes that fit (reproduce --refit, refit, validate); "
                     "reproduce always covers every gas")
    if args.salt_starts is not None and args.route_name != "refit":
        parser.error("--salt-starts goes with refit only; the other routes use the paper's "
                     f"{fitting.DEFAULT_SALT_STARTS} salt starts")
    if args.salt_starts is not None and args.salt_starts < 1:
        parser.error("--salt-starts must be 1 or more")
    if args.quick and args.route_name != "reproduce":
        parser.error("--quick goes with reproduce only (no fit)")
    if args.workers < 1:
        parser.error("--workers must be 1 or more")
    args.workers = shared.usable_workers(args.workers)
    return args


def check_out_folder(out: Path, coefficients: Path | None) -> None:
    """Refuse an output folder inside published/ or inside the starting coefficient folder."""
    folders = [shared.PUBLISHED_DIR.resolve()] + ([coefficients.resolve()] if coefficients else [])
    if any(out == p or p in out.parents for p in folders):
        raise SystemExit(f"--out {out} lies in a coefficient folder; no route writes there")


# =============================================================================
# Run
# =============================================================================

def main(argv=None) -> int:
    args = parse(argv)
    out = args.out.resolve()
    check_out_folder(out, args.coefficients)
    steps = ROUTES[args.route_name]
    ctx = {"coefficients_dir": args.coefficients.resolve() if args.coefficients else None, "quick": args.quick,
           "out": out, "workers": args.workers, "gases": args.gas,
           "salt_starts": args.salt_starts or fitting.DEFAULT_SALT_STARTS, **SETTINGS[args.route_name]}
    print(f"{args.route_name}: steps {' -> '.join(steps)}; {args.workers} worker processes"
          + (f"; gases {', '.join(args.gas)}" if args.gas else ""))
    start, times = time.perf_counter(), []
    for step in steps:
        t0 = time.perf_counter()
        print(f"\n--- step {step} ---")
        shared.load_step(step).run(ctx)
        times.append((step, time.perf_counter() - t0))
        print(f"--- step {step}: {times[-1][1]:.1f} s")
    print(f"\n{args.route_name}{' --quick' if args.quick else ''}: done in {time.perf_counter() - start:.1f} s "
          f"with {args.workers} worker processes; output in {out}")
    print("\n".join(shared.aligned(["step", "wall time (s)"], [[s, t] for s, t in times], decimals=1)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
