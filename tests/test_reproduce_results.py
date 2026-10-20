"""
Result tests of the reproduce route for the numbers that come from the shipped
validation results, the k_ij band, the cited literature values, the data points
set aside for other reasons, the Drummond (1981) count and the parts of a
measurement series.

Run from the repository folder:  python -m pytest -q tests/test_reproduce_results.py

The stored values are in tests/reproduce_values.csv (the same file as the
headline results of tests/test_integration.py). Each equals the number the paper
prints, at the printed precision, and was stored from a full reproduce run in
which every computed number of the paper matched. Counts compare exactly,
values within RTOL; nothing here pins a file, a row count or a stamp.
"""

import csv
import math
from pathlib import Path

import pytest

from aquasolx import scoring

HERE = Path(__file__).resolve().parent
RTOL = 1e-10   # same arithmetic; other computers may differ in the last digits


def _stored(table: str) -> list[dict]:
    with open(HERE / "reproduce_values.csv", newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if r["table"] == table]
    assert rows, f"no stored values of {table}"
    return rows


def _same(value, stored: str):
    if stored.lstrip("-").isdigit():
        assert int(value) == int(stored)
    else:
        assert math.isclose(float(value), float(stored), rel_tol=RTOL, abs_tol=0.0)


def _step(name):
    from pipeline import shared
    return shared.load_step(name)


@pytest.fixture(scope="module")
def ctx(tmp_path_factory):
    """Steps 01 and 08 of the quick route (this work at every calibration data point), four worker processes."""
    out = tmp_path_factory.mktemp("reproduce_results")
    c = _step("01_load").run({"workers": 4, "quick": True, "out": out})
    _step("08_comparison_models").run(c)
    return c


def _cell(header_rows, match: dict, column: str):
    header, rows = header_rows
    hits = [r for r in rows if all(r[header.index(k)] == v for k, v in match.items())]
    assert len(hits) == 1, (match, len(hits))
    return hits[0][header.index(column)]


def test_validation_results(ctx):
    """The shipped validation results pass the step's checks and give the held-out scores and the shape selection
    of every gas (five-fold median, leave-one-series-out score, worst left-out series, cutoff)."""
    tables = _step("06_tables_and_figures").validation_results(ctx)
    for table in ("held_out_scores", "salt_shape_selection"):
        for r in _stored(table):
            _same(_cell(tables[table], {"Gas": r["gas"]}, r["quantity"]), r["value"])


def test_validation_results_refuse_a_foreign_file(ctx, tmp_path, monkeypatch):
    """A validation file whose fold does not hold the shipped data points stops the step (it is not printed)."""
    six = _step("06_tables_and_figures")
    for f in six.VALIDATION_DIR.glob("*.csv"):
        (tmp_path / f.name).write_text(f.read_text(encoding="utf-8"), encoding="utf-8")
    path = tmp_path / "five_fold_folds.csv"
    lines = path.read_text(encoding="utf-8").splitlines()
    head = lines[0].split(",")
    cells = lines[1].split(",")
    cells[head.index("held_out_points")] = str(int(cells[head.index("held_out_points")]) + 1)
    path.write_text("\n".join([lines[0], ",".join(cells)] + lines[2:]) + "\n", encoding="utf-8")
    monkeypatch.setattr(six, "VALIDATION_DIR", tmp_path)
    with pytest.raises(ValueError, match="fold 1"):
        six.validation_results(ctx)


def test_kij_band_n_c4h10(ctx):
    """SI Table S5 note: the k_ij band ends of n-C4H10 and how far its fresh-water AAD moves over the band."""
    from pipeline import shared
    six = _step("06_tables_and_figures")
    gas = "n-C4H10"
    grid = six.kij_grids(ctx)[gas]
    rows = [r for r in ctx["data"]["freshwater"] if r["gas"] == gas and r["use"] == "fit"]
    devs = shared.run_tasks(scoring.freshwater_deviations_at_kij, [(gas, rows, k) for k in grid], 4)
    row = six.kij_band_row(ctx, gas, list(zip(grid, devs)))
    for r in _stored("table_S5_kij_band"):
        assert r["gas"] == gas
        _same(row[six.KIJ_BAND_HEADER.index(r["quantity"])], r["value"])


def test_c2h6_sechenov_excess(ctx):
    """SI Table S3, C2H6: the Sechenov constants as cited and the over-prediction they imply."""
    table = _step("06_tables_and_figures").c2h6_sechenov_excess(ctx)
    for r in _stored("table_S3_c2h6_sechenov_excess"):
        _same(_cell(table, {"Gas": r["gas"]}, r["quantity"]), r["value"])


def test_note_s1(ctx):
    """Note S1: the Ziabakhsh-Ganji and Kooi (2012) port against the paper's Fig. 2a curve and Table 6."""
    table = _step("06_tables_and_figures").note_s1(ctx)
    for r in _stored("note_S1_ziabakhsh_ganji_kooi_2012"):
        _same(_cell(table, {"Quantity": r["item"]}, "Value"), r["value"])


def test_h2s_above_range_drummond(ctx):
    """SI Table S7: per medium, the data points above the fitted range and those from Drummond (1981)."""
    six = _step("06_tables_and_figures")
    ev = {"h2s_outside": {}}
    for key in ("freshwater", "brine"):
        rows = [r for r in ctx["data"][key] if r["gas"] == "H2S" and r["use"] == "outside range"]
        ev["h2s_outside"][key] = (rows, scoring.score_points("H2S", rows, allow_extrapolation=True))
    table = six.table_s7(ev)
    for r in _stored("table_S7_h2s_above_range"):
        _same(_cell(table, {"Medium": r["item"], "Band": "all"}, r["quantity"]), r["value"])


def test_parts_of_a_series(ctx):
    """The SI per-source lines of a series printed in parts: C3H8 Kobayashi and Katz (1953), calibration data
    points, and CH4 Schroder (1969), validation data points."""
    six = _step("06_tables_and_figures")
    by_source = six.si_deviation_by_source(ctx, None, "C3H8")
    for r in _stored("si_S7_C3H8_deviation_by_source"):
        _same(_cell(by_source, {"Medium": "fresh water", "Part of the series": r["item"]}, r["quantity"]), r["value"])
    rows = [r for r in ctx["data"]["freshwater"] if r["use"] == "validation"]
    ev = {"fresh_validation": {g: scoring.score_points(g, [r for r in rows if r["gas"] == g]) for g in six.GASES}}
    s6 = six.table_s6(ctx, ev)
    for r in _stored("table_S6_freshwater_validation"):
        _same(_cell(s6, {"Gas": r["gas"], "Part of the series": r["item"]}, r["quantity"]), r["value"])
