#!/usr/bin/env python3
"""
Load and check the shipped data and the coefficient files.

Every later step starts here. The step reads the four data files of ``data/``
(every measured data point the paper and its Supporting Information use) and
the coefficient folder (``published/`` unless another is given), checks their
columns, labels and units, and hands both on as one dictionary. Nothing is
computed and nothing is written; a short count per file and use is printed.

Method
------
1. Read data/freshwater_solubility.csv, brine_solubility.csv,
   water_content.csv, other_salt_solubility.csv and set_aside_solubility.csv
   (numbers as floats, an empty cell as None).
2. Check each file: the expected columns are present; ``gas`` is one of the
   eight gases; ``use`` is fit, validation or outside range (the set-aside
   file has a ``medium`` and a ``reason`` instead, each from a fixed list);
   temperatures lie between 250 and 800 K, pressures are positive (MPa),
   molalities are not negative, and every calibration (fit) data point has
   all its values (the label columns ``sub_series`` and ``drummond_derived``
   are empty on most rows, ``source_name`` on a few).
3. Read the coefficient folder through aquasolx.load_coefficients (the same
   reader the engine uses), so the steps and the engine see one set. In a
   route that fits, this step runs again after the fits and then reads the
   folder the route has just written (output/coefficients/), so the later
   steps score the fitted coefficients, not the published ones.

Why check here?
---------------
Every number of the paper is a count, range or score over these rows. A
wrong unit or a mislabelled row would move many numbers at once, so the run
stops at the first such row and names it, instead of producing tables.

Inputs / Outputs
----------------
Reads : data/*.csv, the coefficient folder (default published/; after a fit
        in the same route, the fitted folder output/coefficients/)
Writes: nothing

Usage
-----
  python pipeline/01_load.py                 # check and print the counts
  python run.py reproduce                    # runs this step first
"""

from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import aquasolx
from aquasolx import parameters, scoring

from pipeline import shared

# =============================================================================
# Configuration
# =============================================================================

DATA_FILES = {
    "freshwater": ("freshwater_solubility.csv",
                   ("gas", "use", "series", "source", "T_K", "P_MPa", "m_gas_mol_per_kg", "sub_series",
                    "drummond_derived", "source_name")),
    "brine": ("brine_solubility.csv",
              ("gas", "use", "series", "source", "same_lab_overlap", "salt", "T_K", "P_MPa",
               "m_NaCl_mol_per_kg", "m_gas_mol_per_kg", "drummond_derived", "source_name")),
    "water_content": ("water_content.csv",
                      ("gas", "use", "series", "source", "T_K", "P_MPa", "y_water", "source_name")),
    "other_salt": ("other_salt_solubility.csv",
                   ("gas", "use", "series", "source", "salt", "T_K", "P_MPa", "m_Na_mol_per_kg",
                    "m_K_mol_per_kg", "m_Ca_mol_per_kg", "m_Mg_mol_per_kg", "m_Cl_mol_per_kg",
                    "m_gas_mol_per_kg")),
    "set_aside": ("set_aside_solubility.csv",
                  ("gas", "medium", "reason", "source", "T_K", "P_MPa", "m_NaCl_mol_per_kg", "m_gas_mol_per_kg")),
}
USES = ("fit", "validation", "outside range")
#: Columns that may be empty on a calibration data point (labels that apply to a few rows only).
LABEL_COLUMNS = ("same_lab_overlap", "sub_series", "drummond_derived", "source_name")
#: The set-aside file: its media and the reasons a data point was left out before fitting (Table 2 caption).
SET_ASIDE_MEDIA = ("fresh water", "NaCl brine")
SET_ASIDE_REASONS = ("no positive dissolved-gas value", "no usable total pressure", "undersaturated",
                     "mixture with a third component", "hydrate-bearing",
                     "below the temperature range of the water model")
T_RANGE_K = (250.0, 800.0)
MOLALITY_COLUMNS = ("m_NaCl_mol_per_kg", "m_gas_mol_per_kg", "m_Na_mol_per_kg", "m_K_mol_per_kg",
                    "m_Ca_mol_per_kg", "m_Mg_mol_per_kg", "m_Cl_mol_per_kg")


# =============================================================================
# Checks
# =============================================================================

def _fail(file_name: str, i: int, row: dict, why: str) -> None:
    raise ValueError(f"data/{file_name}, data row {i + 1} ({row.get('gas')}, {row.get('series')}): {why}")


def check_rows(file_name: str, columns: tuple, rows: list[dict]) -> None:
    """Fail on the first row with a missing column, an unknown label or a value out of range."""
    if rows and set(columns) - set(rows[0]):
        raise ValueError(f"data/{file_name}: missing columns {sorted(set(columns) - set(rows[0]))}")
    for i, r in enumerate(rows):
        if r["gas"] not in parameters.GASES:
            _fail(file_name, i, r, f"gas must be one of {list(parameters.GASES)}")
        if "use" in columns and r["use"] not in USES:
            _fail(file_name, i, r, f"use must be one of {list(USES)}")
        if "medium" in columns and r["medium"] not in SET_ASIDE_MEDIA:
            _fail(file_name, i, r, f"medium must be one of {list(SET_ASIDE_MEDIA)}")
        if "reason" in columns and r["reason"] not in SET_ASIDE_REASONS:
            _fail(file_name, i, r, f"reason must be one of {list(SET_ASIDE_REASONS)}")
        if "drummond_derived" in columns and r["drummond_derived"] not in ("yes", ""):
            _fail(file_name, i, r, "drummond_derived must be 'yes' or empty")
        if r["T_K"] is not None and not T_RANGE_K[0] <= r["T_K"] <= T_RANGE_K[1]:
            _fail(file_name, i, r, f"T_K = {r['T_K']} outside {T_RANGE_K} (a unit error?)")
        if r["P_MPa"] is not None and not r["P_MPa"] > 0.0:
            _fail(file_name, i, r, f"P_MPa = {r['P_MPa']} is not positive")
        for c in MOLALITY_COLUMNS:
            if c in r and r[c] is not None and r[c] < 0.0:
                _fail(file_name, i, r, f"{c} = {r[c]} is negative")
        if r.get("use") == "fit" and any(r[c] in (None, "") for c in columns if c not in LABEL_COLUMNS):
            _fail(file_name, i, r, "a calibration data point with an empty cell")


# =============================================================================
# Step
# =============================================================================

def load(data_dir: str | Path | None = None, coefficients_dir: str | Path | None = None) -> dict:
    """Read and check the data files and the coefficient folder.

    Args:
        data_dir: data folder; None uses data/ of the repository.
        coefficients_dir: coefficient folder; None uses published/.

    Returns:
        {"data": {"freshwater"|"brine"|"water_content"|"other_salt": rows},
         "coefficients": aquasolx CoefficientSet, "coefficients_dir": the folder,
         "data_dir": the folder}.
    """
    data = {}
    for key, (file_name, columns) in DATA_FILES.items():
        rows = scoring.load_rows(file_name, data_dir)
        check_rows(file_name, columns, rows)
        data[key] = rows
    coefficients = aquasolx.load_coefficients(coefficients_dir)
    return {"data": data, "coefficients": coefficients,
            "coefficients_dir": coefficients.directory, "data_dir": data_dir}


def report(ctx: dict) -> list[str]:
    """Aligned count of the data points per file and use (the set-aside file in its own column)."""
    rows = []
    for key, (file_name, _cols) in DATA_FILES.items():
        n = Counter(r.get("use", "set aside, other reasons") for r in ctx["data"][key])
        rows.append([file_name, n["fit"], n["validation"], n["outside range"], n["set aside, other reasons"],
                     len(ctx["data"][key])])
    folder = Path(ctx["coefficients_dir"]).resolve()
    shown = folder.relative_to(shared.REPO_DIR) if folder.is_relative_to(shared.REPO_DIR) else folder
    lines = [f"Data points (coefficients from {shown})"]
    return lines + shared.aligned(["file", "fit", "validation", "outside range", "set aside, other reasons", "all"],
                                  rows)


def run(ctx: dict) -> dict:
    """Pipeline entry: load into ``ctx`` and print the counts.

    Reads the coefficient folder a fitting step of the route has written
    (``ctx["fit_coefficients_dir"]``) when there is one, else
    ``ctx["coefficients_dir"]`` (None: published/).
    """
    ctx.update(load(ctx.get("data_dir"), ctx.get("fit_coefficients_dir") or ctx.get("coefficients_dir")))
    print("\n".join(report(ctx)))
    return ctx


def main() -> None:
    run({})


if __name__ == "__main__":
    main()
