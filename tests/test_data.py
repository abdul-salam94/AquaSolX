"""
Data-file tests: the shipped measurements load, carry the documented columns and
units, lie inside physical bounds, and run through the engine.

Run from the repository folder:  python -m pytest -q tests/test_data.py

data/README.md documents each file. These are light checks a user can run after
a download or an edit of the data folder; they hold no counts and no stored
copies of the data.
"""

import csv
import math
import re
from pathlib import Path

import pytest

import aquasolx

DATA = Path(__file__).resolve().parent.parent / "data"

COLUMNS = {
    "freshwater_solubility.csv": ["gas", "use", "series", "source", "T_K", "P_MPa", "m_gas_mol_per_kg", "sub_series",
                                  "drummond_derived", "source_name"],
    "brine_solubility.csv": ["gas", "use", "series", "source", "same_lab_overlap", "salt", "T_K", "P_MPa",
                             "m_NaCl_mol_per_kg", "m_gas_mol_per_kg", "drummond_derived", "source_name"],
    "water_content.csv": ["gas", "use", "series", "source", "T_K", "P_MPa", "y_water", "source_name"],
    "other_salt_solubility.csv": ["gas", "use", "series", "source", "salt", "T_K", "P_MPa", "m_Na_mol_per_kg",
                                  "m_K_mol_per_kg", "m_Ca_mol_per_kg", "m_Mg_mol_per_kg", "m_Cl_mol_per_kg",
                                  "m_gas_mol_per_kg"],
    "set_aside_solubility.csv": ["gas", "medium", "reason", "source", "T_K", "P_MPa", "m_NaCl_mol_per_kg",
                                 "m_gas_mol_per_kg"],
}
#: The files with a use and a measurement series (all but the set-aside file).
SERIES_FILES = [name for name in COLUMNS if name != "set_aside_solubility.csv"]
USES = {"fit", "validation", "outside range"}
SET_ASIDE_MEDIA = {"fresh water", "NaCl brine"}
SET_ASIDE_REASONS = {"no positive dissolved-gas value", "no usable total pressure", "undersaturated",
                     "mixture with a third component", "hydrate-bearing",
                     "below the temperature range of the water model"}
MPA_TO_PA = 1.0e6

# Physical bounds (not the fitted range): liquid water exists, pressures of the laboratory, molalities below
# saturation of any salt, mole fractions between 0 and 1.
T_BOUNDS_K = (250.0, 800.0)
P_BOUNDS_MPA = (0.0, 300.0)
MOLALITY_MAX = 30.0
NACL_MAX = 7.0


def _rows(name):
    with open(DATA / name, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        return reader.fieldnames, list(reader)


FILES = {name: _rows(name) for name in COLUMNS}


def _value(row, column):
    """The cell as a float, or None for an empty cell."""
    cell = row[column]
    return None if cell == "" else float(cell)


# ----------------------------------------------------------------------------
# Columns, units and labels
# ----------------------------------------------------------------------------

@pytest.mark.parametrize("name", list(COLUMNS))
def test_columns_as_documented(name):
    """Each file has exactly the columns data/README.md describes, in that order."""
    header, rows = FILES[name]
    assert header == COLUMNS[name]
    assert rows, f"{name} is empty"


@pytest.mark.parametrize("name", SERIES_FILES)
def test_labels(name):
    """gas is one of the eight gases, use one of three values, and each series is its source key (or several keys
    joined by '+') plus a letter."""
    _, rows = FILES[name]
    for row in rows:
        assert row["gas"] in aquasolx.GASES
        assert row["use"] in USES
        keys, sep, letters = row["series"].rpartition("-")
        assert sep and re.fullmatch(r"[a-z]+", letters), row["series"]
        assert row["source"] in keys.split("+"), row["series"]


def test_sources_listed_in_readme():
    """Every source key used in a data file has an entry in the source list of data/README.md."""
    readme = (DATA / "README.md").read_text(encoding="utf-8")
    listed = set(re.findall(r"^- `([^`]+)`:", readme, flags=re.M))
    used = {row["source"] for _, rows in FILES.values() for row in rows}
    assert used <= listed, sorted(used - listed)


def test_brine_labels():
    """salt is NaCl or seawater; same_lab_overlap is yes or no on calibration points and empty otherwise, and one
    value per measurement series."""
    _, rows = FILES["brine_solubility.csv"]
    by_series = {}
    for row in rows:
        assert row["salt"] in ("NaCl", "seawater")
        if row["use"] == "fit":
            assert row["same_lab_overlap"] in ("yes", "no")
            by_series.setdefault((row["gas"], row["series"]), set()).add(row["same_lab_overlap"])
        else:
            assert row["same_lab_overlap"] == ""
    assert all(len(v) == 1 for v in by_series.values())


# ----------------------------------------------------------------------------
# Physical bounds
# ----------------------------------------------------------------------------

def _check_common(row, empty_allowed=()):
    for column in ("T_K", "P_MPa"):
        value = _value(row, column)
        if value is None:
            assert column in empty_allowed and row["use"] == "validation", (column, row)
    T_K, P_MPa = _value(row, "T_K"), _value(row, "P_MPa")
    if T_K is not None:
        assert T_BOUNDS_K[0] < T_K < T_BOUNDS_K[1], row
    assert P_BOUNDS_MPA[0] < P_MPa <= P_BOUNDS_MPA[1], row


def test_sub_series():
    """sub_series appears on fresh-water rows only, and where a series has it, every row of the series (of one use)
    carries one and the series has at least two parts."""
    _, rows = FILES["freshwater_solubility.csv"]
    parts = {}
    for row in rows:
        parts.setdefault((row["gas"], row["series"], row["use"]), set()).add(row["sub_series"])
    for key, labels in parts.items():
        if labels != {""}:
            assert "" not in labels and len(labels) >= 2, (key, labels)


def test_source_name():
    """source_name is the printed form 'Author(s) (year)' (a letter after the year where the paper has several
    papers of one author and year), optionally followed by ', ' and the words that name a table or series, or
    empty; its year is the year of the source key; a row with a sub_series carries no words after the year (the
    figure key adds the part)."""
    for name in ("freshwater_solubility.csv", "brine_solubility.csv", "water_content.csv"):
        _, rows = FILES[name]
        for row in rows:
            if row["source_name"]:
                m = re.fullmatch(r"[^()]+ \((\d{4})[a-z]?\)(, [^()]+)?", row["source_name"])
                assert m and m.group(1) in row["source"], row
                assert not (m.group(2) and row.get("sub_series")), row


def test_drummond_derived():
    """drummond_derived is 'yes' only on H2S data points of Drummond (1981), and empty otherwise."""
    for name in ("freshwater_solubility.csv", "brine_solubility.csv"):
        _, rows = FILES[name]
        for row in rows:
            assert row["drummond_derived"] in ("yes", ""), row
            if row["drummond_derived"]:
                assert row["gas"] == "H2S" and row["source"] == "Drummond1981", row


def test_set_aside_rows():
    """The data points set aside for other reasons: a medium and a reason from the documented lists, physical
    states, a NaCl molality in brine only, and a dissolved gas that is not negative."""
    _, rows = FILES["set_aside_solubility.csv"]
    for row in rows:
        assert row["gas"] in aquasolx.GASES
        assert row["medium"] in SET_ASIDE_MEDIA and row["reason"] in SET_ASIDE_REASONS, row
        T_K, P_MPa = _value(row, "T_K"), _value(row, "P_MPa")
        assert T_BOUNDS_K[0] < T_K < T_BOUNDS_K[1] and P_BOUNDS_MPA[0] < P_MPa <= P_BOUNDS_MPA[1], row
        m_salt = _value(row, "m_NaCl_mol_per_kg")
        assert (m_salt is None) == (row["medium"] == "fresh water"), row
        if m_salt is not None:
            assert 0.0 < m_salt <= NACL_MAX, row
        assert 0.0 <= _value(row, "m_gas_mol_per_kg") < MOLALITY_MAX, row


def test_freshwater_bounds():
    """Temperatures, pressures and molalities are physical; an empty cell occurs only on a validation point."""
    _, rows = FILES["freshwater_solubility.csv"]
    for row in rows:
        _check_common(row, empty_allowed=("T_K",))
        m = _value(row, "m_gas_mol_per_kg")
        if m is None:
            assert row["use"] == "validation"
        else:
            assert 0.0 < m < MOLALITY_MAX, row


def test_brine_bounds():
    """NaCl molality is positive and below saturation; an empty NaCl molality occurs only on a validation point."""
    _, rows = FILES["brine_solubility.csv"]
    for row in rows:
        _check_common(row)
        m_salt = _value(row, "m_NaCl_mol_per_kg")
        if m_salt is None:
            assert row["use"] == "validation"
        else:
            assert 0.0 < m_salt <= NACL_MAX, row
        assert 0.0 < _value(row, "m_gas_mol_per_kg") < MOLALITY_MAX, row


def test_water_content_bounds():
    """Water mole fractions lie between 0 and 1; every point is a calibration point."""
    _, rows = FILES["water_content.csv"]
    for row in rows:
        _check_common(row)
        assert row["use"] == "fit"
        assert 0.0 < _value(row, "y_water") < 1.0, row


def test_other_salt_bounds():
    """Ion molalities are not negative, chloride is present, and the brine holds a salt other than NaCl; the H2S
    data points are validation points in CaCl2 brine."""
    _, rows = FILES["other_salt_solubility.csv"]
    for row in rows:
        if row["gas"] == "H2S":
            assert row["use"] == "validation" and row["salt"] == "CaCl2", row
        _check_common(row)
        ions = {ion: _value(row, f"m_{ion}_mol_per_kg") for ion in ("Na", "K", "Ca", "Mg", "Cl")}
        assert all(0.0 <= v < MOLALITY_MAX for v in ions.values()), row
        assert ions["Cl"] > 0.0 and ions["K"] + ions["Ca"] + ions["Mg"] > 0.0, row
        assert 0.0 < _value(row, "m_gas_mol_per_kg") < MOLALITY_MAX, row


def test_calibration_points_inside_limits():
    """Every calibration point of fresh water and NaCl brine lies inside its gas's limits in published/ (the
    limits are the range of these points)."""
    limits = aquasolx.load_coefficients().limits
    for name in ("freshwater_solubility.csv", "brine_solubility.csv"):
        _, rows = FILES[name]
        for row in rows:
            if row["use"] != "fit":
                continue
            lim = limits[row["gas"]]
            P_Pa = float(row["P_MPa"]) * MPA_TO_PA
            assert lim.T_min_K <= float(row["T_K"]) <= lim.T_max_K, row
            assert lim.P_min_Pa <= P_Pa <= lim.P_max_Pa, row
            if name == "brine_solubility.csv":
                assert float(row["m_NaCl_mol_per_kg"]) <= lim.m_NaCl_max, row


# ----------------------------------------------------------------------------
# End to end: data points through the engine
# ----------------------------------------------------------------------------

def _first_fit_rows(name, gas, n=3):
    _, rows = FILES[name]
    return [row for row in rows if row["gas"] == gas and row["use"] == "fit"][:n]


@pytest.mark.parametrize("gas", aquasolx.GASES)
def test_engine_runs_on_calibration_points(gas):
    """The engine solves the first calibration points of each gas: fresh-water and brine solubility (finite,
    positive molality) and water content (a mole fraction between 0 and 1)."""
    fresh = _first_fit_rows("freshwater_solubility.csv", gas)
    brine = _first_fit_rows("brine_solubility.csv", gas)
    water = _first_fit_rows("water_content.csv", gas)
    assert fresh and brine and water
    for row in fresh:
        _, m_gas = aquasolx.solubility(gas, float(row["T_K"]), float(row["P_MPa"]) * MPA_TO_PA)
        assert math.isfinite(m_gas) and m_gas > 0.0
    for row in brine:
        _, m_gas = aquasolx.solubility(gas, float(row["T_K"]), float(row["P_MPa"]) * MPA_TO_PA,
                                       float(row["m_NaCl_mol_per_kg"]))
        assert math.isfinite(m_gas) and m_gas > 0.0
    for row in water:
        y_w = aquasolx.water_content(gas, float(row["T_K"]), float(row["P_MPa"]) * MPA_TO_PA)
        assert 0.0 < y_w < 1.0
