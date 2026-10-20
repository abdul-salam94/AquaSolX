#!/usr/bin/env python3
"""
Compare a fitted coefficient folder with the published coefficients.

This step reads two coefficient folders in the format of published/ (by
default the refit in output/coefficients/ and published/) and prints, gas by
gas, whether the Gamma mode and the salt shape agree and how far every
coefficient moved. The gaps are written to output/compare/coefficient_gaps.csv.
It prints the gaps only; it passes no verdict.

Method
------
For each gas and each coefficient (eta, tau, beta, Gamma, k_ij; lambda and
zeta c1..c10 of the salt term):
    gap = fitted - published,   relative gap = |gap| / |published|
(relative gap empty where the published value is 0). Per gas, the largest
relative gap over the coefficients that are non-zero in either folder.

Why print every coefficient?
----------------------------
A refit lands close to, but not on, the published values: other computers
and library versions differ in the last digits, and an optimizer amplifies
such differences into small coefficient moves. Listing every coefficient
shows where a refit differs and by how much, so a difference that is more
than the last digits stands out.

Inputs / Outputs
----------------
Reads : the fitted folder (default output/coefficients/), the reference
        folder (default published/)
Writes: output/compare/coefficient_gaps.csv, output/compare/coefficient_gaps.txt

Usage
-----
  python pipeline/05_compare.py
  python pipeline/05_compare.py --fitted my_fit/ --reference published/
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from aquasolx import parameters

from pipeline import shared

# =============================================================================
# Configuration
# =============================================================================

COMPARE_SUBDIR = "compare"
FRESHWATER_NAMES = ("eta", "tau", "beta", "Gamma", "kij")


# =============================================================================
# Gaps
# =============================================================================

def coefficient_rows(gas: str, fitted: parameters.CoefficientSet, reference: parameters.CoefficientSet) -> list[list]:
    """[gas, coefficient, reference, fitted, gap, relative gap] for every coefficient of one gas."""
    pairs = [(n, getattr(reference.freshwater[gas], n), getattr(fitted.freshwater[gas], n)) for n in FRESHWATER_NAMES]
    for family in ("lambda", "zeta"):
        ref_c = getattr(reference.salt[gas], f"{family}_c")
        fit_c = getattr(fitted.salt[gas], f"{family}_c")
        pairs += [(f"{family}_c{k + 1}", r, f) for k, (r, f) in enumerate(zip(ref_c, fit_c))]
    return [[gas, name, r, f, f - r, abs(f - r) / abs(r) if r != 0.0 else None] for name, r, f in pairs]


def compare(fitted_dir, reference_dir) -> tuple[list[list], list[list]]:
    """Every coefficient gap, and one summary row per gas.

    Returns:
        (coefficient rows, summary rows [gas, Gamma mode ref/fit, shape ref/fit,
        largest relative gap, its coefficient]).
    """
    fitted = parameters.load_coefficients(fitted_dir)
    reference = parameters.load_coefficients(reference_dir)
    rows, summary = [], []
    for gas in parameters.GASES:
        gas_rows = coefficient_rows(gas, fitted, reference)
        rows += gas_rows
        moved = [r for r in gas_rows if r[2] != 0.0 or r[3] != 0.0]
        worst = max(moved, key=lambda r: r[5] if r[5] is not None else float("inf"), default=None)
        summary.append([gas, f"{reference.Gamma_mode[gas]} / {fitted.Gamma_mode[gas]}",
                        f"{reference.salt[gas].shape} / {fitted.salt[gas].shape}",
                        "-" if worst is None or worst[5] is None else f"{worst[5]:.3e}",
                        "-" if worst is None else worst[1]])
    return rows, summary


# =============================================================================
# Step
# =============================================================================

def run(ctx: dict) -> dict:
    """Pipeline entry: compare ctx["fit_coefficients_dir"] (default output/coefficients/) with published/."""
    out = Path(ctx.get("out") or shared.DEFAULT_OUT_DIR)
    fitted_dir = ctx.get("fit_coefficients_dir") or out / "coefficients"
    reference_dir = ctx.get("reference_coefficients_dir")
    rows, summary = compare(fitted_dir, reference_dir)
    header = ["gas", "coefficient", "published", "fitted", "gap", "relative gap"]
    shared.write_table(out / COMPARE_SUBDIR / "coefficient_gaps.csv", header, rows)
    lines = [f"Fitted coefficients ({Path(fitted_dir).resolve()}) against the reference "
             f"({parameters.load_coefficients(reference_dir).directory})"]
    lines += shared.aligned(["gas", "Gamma mode ref / fit", "shape ref / fit", "largest relative gap",
                             "coefficient"], summary)
    lines += ["", "Relative gap per coefficient (empty where the published value is 0):"]
    lines += [f"  {r[0]:8s} {r[1]:12s} {r[2]: .17g}  {r[3]: .17g}  "
              + ("" if r[5] is None else f"{r[5]:.3e}") for r in rows if r[2] != 0.0 or r[3] != 0.0]
    (out / COMPARE_SUBDIR / "coefficient_gaps.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    ctx["coefficient_gaps"] = rows
    return ctx


def main() -> None:
    parser = argparse.ArgumentParser(description="Compare a fitted coefficient folder with published/.")
    parser.add_argument("--fitted", type=Path, default=None, help="fitted folder (default output/coefficients/)")
    parser.add_argument("--reference", type=Path, default=None, help="reference folder (default published/)")
    parser.add_argument("--out", type=Path, default=shared.DEFAULT_OUT_DIR, help="output folder (default output/)")
    args = parser.parse_args()
    run({"fit_coefficients_dir": args.fitted, "reference_coefficients_dir": args.reference, "out": args.out})


if __name__ == "__main__":
    main()
