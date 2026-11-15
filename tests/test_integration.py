"""
End-to-end tests: coefficient files in, solubility and water content out.

Run from the repository folder:  python -m pytest -q tests

tests/engine_values.csv holds results of this engine for every gas, in pure water
and two NaCl molalities, on both roots, at states inside each gas's limits. They
were checked equal to the reference implementation of the paper's model within a
relative difference of 1e-10 before they were stored.

tests/comparison_values.csv does the same for the published comparison models
(aquasolx.comparison), and tests/scoring_values.csv for the scores over the
shipped data (aquasolx.scoring); see the sections at the end of this file.
"""

import csv
import math
import shutil
import warnings
from pathlib import Path

import pytest

import aquasolx
from aquasolx import parameters

HERE = Path(__file__).resolve().parent
RTOL = 1e-10   # same arithmetic; other computers may differ in the last digits


def _engine_values():
    with open(HERE / "engine_values.csv", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


ROWS = _engine_values()


def _close(a, b):
    return math.isclose(a, b, rel_tol=RTOL, abs_tol=0.0)


def test_published_files_load():
    """published/ holds coefficients, critical properties and limits for all eight gases, inside their own limits."""
    coeffs = aquasolx.load_coefficients()
    assert set(coeffs.freshwater) == set(coeffs.salt) == set(coeffs.limits) == set(aquasolx.GASES)
    for gas in aquasolx.GASES:
        lim = coeffs.limits[gas]
        assert lim.T_min_K < lim.T_max_K and lim.P_min_Pa < lim.P_max_Pa and lim.m_NaCl_max > 0.0
        assert 1 <= coeffs.salt[gas].shape <= 5


def test_every_gas_covered():
    """The stored values cover every gas, pure water and two NaCl molalities."""
    for gas in aquasolx.GASES:
        molalities = {float(r["m_NaCl"]) for r in ROWS if r["gas"] == gas}
        assert 0.0 in molalities and len(molalities) >= 3


@pytest.mark.parametrize("row", ROWS, ids=lambda r: f"{r['gas']}-{r['T_K']}K-{r['P_Pa']}Pa-m{r['m_NaCl']}")
def test_solve_matches_stored_values(row):
    """Solubility (mole fraction and molality) and water content on both roots equal the stored values."""
    gas, T, P, m = row["gas"], float(row["T_K"]), float(row["P_Pa"]), float(row["m_NaCl"])
    x_gas, m_gas = aquasolx.solubility(gas, T, P, m)
    assert _close(x_gas, float(row["x_gas"]))
    assert _close(m_gas, float(row["m_gas"]))
    assert _close(aquasolx.water_content(gas, T, P, m, root="stable"), float(row["y_w_stable"]))
    assert _close(aquasolx.water_content(gas, T, P, m), float(row["y_w_vapour"]))


def test_coefficients_from_another_folder(tmp_path):
    """A copy of the coefficient files in another folder gives the same answers as published/."""
    for f in parameters.DEFAULT_COEFFICIENTS_DIR.glob("*.csv"):
        shutil.copy(f, tmp_path / f.name)
    for row in ROWS[::7]:
        gas, T, P, m = row["gas"], float(row["T_K"]), float(row["P_Pa"]), float(row["m_NaCl"])
        x_gas, m_gas = aquasolx.solubility(gas, T, P, m, coefficients_dir=tmp_path)
        assert _close(x_gas, float(row["x_gas"])) and _close(m_gas, float(row["m_gas"]))


def test_changed_coefficient_changes_answer(tmp_path):
    """The engine really reads the folder it is given: a changed k_ij gives a different water content."""
    for f in parameters.DEFAULT_COEFFICIENTS_DIR.glob("*.csv"):
        shutil.copy(f, tmp_path / f.name)
    path = tmp_path / "freshwater_coefficients.csv"
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
        fields = list(rows[0])
    for r in rows:
        if r["gas"] == "H2":
            r["kij"] = repr(float(r["kij"]) + 0.05)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    base = aquasolx.water_content("H2", 323.15, 10e6)
    changed = aquasolx.water_content("H2", 323.15, 10e6, coefficients_dir=tmp_path)
    assert not _close(base, changed)


# =============================================================================
# Comparison models
# =============================================================================
#
# tests/comparison_values.csv holds results of every comparison model for every
# gas it covers: states inside the model's stated validity box (pure water and
# NaCl brine where the model takes salt), one state outside it, and the same
# state with ignore_stated_range=True. They were checked equal to the reference
# implementation (same status; value within a relative difference of 1e-10)
# before they were stored.

def _comparison_values():
    with open(HERE / "comparison_values.csv", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


COMPARISON_ROWS = _comparison_values()


def test_comparison_values_cover_every_model_and_gas():
    """The stored comparison values cover every model and every gas it covers, with an in-box value for each."""
    from aquasolx import comparison
    for name, model in comparison.MODELS.items():
        for gas in model.gases:
            rows = [r for r in COMPARISON_ROWS if r["model"] == name and r["gas"] == gas]
            assert any(r["status"] == "ok" and r["ignore_stated_range"] == "0" for r in rows), (name, gas)


@pytest.mark.parametrize("row", COMPARISON_ROWS,
                         ids=lambda r: f"{r['model']}-{r['gas']}-{r['T_K']}K-m{r['m_NaCl']}-i{r['ignore_stated_range']}")
def test_comparison_model_matches_stored_values(row):
    """Every comparison model gives the stored status and value."""
    from aquasolx import comparison
    m_solute = float(row["m_solute"]) if row["m_solute"] else None
    p = comparison.predict(row["model"], row["gas"], float(row["T_K"]), float(row["P_Pa"]), float(row["m_NaCl"]),
                           m_solute=m_solute, ignore_stated_range=row["ignore_stated_range"] == "1")
    assert p.status == row["status"]
    assert p.quantity == row["quantity"]
    if row["status"] == "ok":
        assert _close(p.value, float(row["value"]))
    else:
        assert p.value is None


# =============================================================================
# Scores on the shipped data (aquasolx.scoring)
# =============================================================================
#
# tests/scoring_values.csv holds the scores of aquasolx.scoring over data/:
# the other-salt table (every gas and salt of the paper), the validation scores
# in NaCl brine (every gas), the root choice for C3H8 and n-C4H10, and the
# cross-model miss counts for H2, C3H8 and n-C4H10 (cells and the sources with
# misses). They were checked equal to the reference implementation (counts
# exactly, scores within a relative difference of 1e-10) before they were
# stored. The other gases run the same code and take longer.

def _scoring_values():
    with open(HERE / "scoring_values.csv", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    out = {}
    for r in rows:
        out.setdefault(r["table"], []).append(r)
    return out


SCORING = _scoring_values()


def _check(value, stored):
    if stored == "":
        assert value is None
    elif stored in ("True", "False"):
        assert value == (stored == "True")
    elif "." in stored or "e" in stored:
        assert _close(float(value), float(stored))
    elif stored.lstrip("-").isdigit():
        assert value == int(stored)
    else:
        assert value == stored


def test_other_salt_table():
    """The other-salt table (per gas and salt: points, sources, solved, attempted, AAD, bias) equals the stored values."""
    from aquasolx import scoring
    cells = {(c["gas"], c["salt"]): c for c in scoring.other_salt_table()["cells"]}
    stored = SCORING["other_salt"]
    assert set(cells) == {(r["gas"], r["group"]) for r in stored}
    for r in stored:
        _check(cells[(r["gas"], r["group"])][r["quantity"]], r["value"])


def test_validation_scores():
    """The scores of the NaCl-brine validation data points (held-out sets and every series) equal the stored values."""
    from aquasolx import scoring
    scores = scoring.validation_scores()
    for r in SCORING["validation"]:
        g = scores[r["gas"]]
        if r["group"] == "held_out":
            _check(g["held_out"][r["quantity"]], r["value"])
        elif r["group"] == "series":
            _check(g["series"][r["item"]][r["quantity"]], r["value"])
        else:
            assert {"series": r["item"], "reason": r["value"]} in g["unscored"]


def test_root_difference_table():
    """Dissolved gas on the vapour root against the stable root (C3H8, n-C4H10) equals the stored values."""
    from aquasolx import scoring
    stored = SCORING["root_difference"]
    gases = tuple(dict.fromkeys(r["gas"] for r in stored))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        table = scoring.root_difference_table(gases=gases)
    for r in stored:
        _check(table["gases"][r["gas"]][r["group"]][r["quantity"]], r["value"])


def test_cross_model_misses():
    """The misses of this work and of the other models (H2, C3H8, n-C4H10) equal the stored counts."""
    from aquasolx import scoring
    stored = SCORING["misses"]
    gases = tuple(dict.fromkeys(r["gas"] for r in stored))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        doc = scoring.cross_model_misses(gases=gases)
    for r in stored:
        cell = doc["cells"][r["gas"]][r["group"]]
        if not r["item"]:
            _check(cell[r["quantity"]], r["value"])
            continue
        src = cell["sources"][r["item"]]
        if "." not in r["quantity"]:
            _check(src[r["quantity"]], r["value"])
            continue
        model, q = r["quantity"].split(".")
        part = "all_points" if q == "n_miss" else "on_our_misses"
        _check(src["per_model"][model][part][q], r["value"])


# =============================================================================
# The reproduce route (run.py reproduce)
# =============================================================================
#
# tests/reproduce_values.csv holds headline results of the reproduce route:
# this work's AAD and points per gas and medium, Table 2 counts, the stored
# coefficients as Tables 3 and 5 write them, the Henry constants against
# Fernandez-Prini et al. (2003), the Sechenov coefficients of H2, the water
# content, the H2S points above the fitted range and the share of points inside
# the shaded band of Figure 4. Each value equals the number the paper prints,
# at the printed precision, and the reference implementation; it was stored
# from such a checked run. Counts compare exactly, scores within RTOL.

def _reproduce_values():
    with open(HERE / "reproduce_values.csv", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


REPRODUCE = _reproduce_values()


def _same(value, stored: str):
    if stored.lstrip("-").isdigit():
        assert int(value) == int(stored)
    else:
        assert _close(float(value), float(stored))


def _step(name):
    from pipeline import shared
    return shared.load_step(name)


@pytest.fixture(scope="module")
def quick_run(tmp_path_factory):
    """run.py reproduce --quick, in this process (four worker processes)."""
    from pipeline import shared
    out = tmp_path_factory.mktemp("reproduce")
    ctx = _step("01_load").run({"workers": 4, "quick": True, "out": out})
    _step("08_comparison_models").run(ctx)
    _step("06_tables_and_figures").run(ctx)
    tables = {}
    for stem in ("model_scores", "table_2_experimental_data", "table_3_freshwater_coefficients",
                 "table_5_salt_coefficients"):
        with open(out / "tables" / f"{stem}.csv", newline="", encoding="utf-8") as fh:
            tables[stem] = list(csv.DictReader(fh))
    return ctx, tables


def test_quick_route_headline_tables(quick_run):
    """reproduce --quick: this work per gas and medium, Table 2 counts and the coefficients equal the stored values."""
    _ctx, tables = quick_run
    stored = [r for r in REPRODUCE if r["table"] in tables]
    assert len(stored) >= 100
    for r in stored:
        if r["table"] == "model_scores":
            row = next(x for x in tables["model_scores"] if x["Gas"] == r["gas"] and x["Data points"] == r["item"])
        else:
            row = next(x for x in tables[r["table"]] if x["Gas"] == r["gas"])
        _same(row[r["quantity"]], r["value"])


def test_quick_route_writes_nothing_else(quick_run):
    """The quick route writes the headline tables and the summary only (no figures)."""
    ctx, _tables = quick_run
    out = ctx["out"]
    assert (out / "summary.txt").is_file()
    assert not (out / "figures").exists()


def test_henry_constant_comparison():
    """Table S2: grid size, mean and largest absolute deviation for H2, CO2 and C2H6."""
    from aquasolx import scoring
    cols = {"Grid temperatures": "n", "Mean absolute deviation (%)": "mean_abs_dev_pct",
            "Largest absolute deviation (%)": "max_abs_dev_pct"}
    for r in (x for x in REPRODUCE if x["table"] == "table_S2_henry_constants"):
        _same(scoring.henry_comparison(r["gas"])[cols[r["quantity"]]], r["value"])


@pytest.mark.parametrize("table,gas,model,theirs,ours", [
    ("table_4_freshwater_deviation", "H2", "wang_2026", 6.39, 5.79),
    ("table_6_brine_deviation", "H2S", "burgoyne_nielsen_2027", 50.15, 7.68),
])
def test_r1_in_range_comparison_scores(table, gas, model, theirs, ours):
    """Tables 4/6 second lines, within half their printed 0.01 percentage point."""
    from aquasolx import scoring
    from pipeline.article_ranges import scores
    fresh = table == "table_4_freshwater_deviation"
    medium = scoring.FRESH_WATER if fresh else scoring.NACL_BRINE
    file = "freshwater_solubility.csv" if fresh else "brine_solubility.csv"
    rows = [dict(r, m_NaCl_mol_per_kg=0.0) if fresh else r
            for r in scoring.load_rows(file) if r["gas"] == gas and r["use"] == "fit"]
    result = scores(gas, medium, model, scoring.point_deviations(gas, rows))
    assert result[3] == pytest.approx(theirs, rel=0, abs=0.005)
    assert result[4] == pytest.approx(ours, rel=0, abs=0.005)


def test_sechenov_coefficients_h2(quick_run):
    """Table S4, H2: matched pairs and the mean |k_s| deviation of this work and two models."""
    from aquasolx import scoring
    ctx, _tables = quick_run
    cal = ctx["calibration"]["H2"]
    s = scoring.sechenov_table("H2", cal[scoring.FRESH_WATER], cal[scoring.NACL_BRINE])
    for r in (x for x in REPRODUCE if x["table"] == "table_S4_sechenov"):
        if r["quantity"] == "Matched pairs":
            _same(s["n_pairs"], r["value"])
        elif r["item"] == "this_work":
            _same(s["this_work"]["mean_abs_dev"], r["value"])
        else:
            _same(s["models"][r["item"]]["mean_abs_dev"], r["value"])


def test_water_content_table():
    """Table S5: this work's water content (vapour root) over every water-content point of N2 and H2."""
    from aquasolx import scoring
    rows = scoring.load_rows("water_content.csv")
    for r in (x for x in REPRODUCE if x["table"] == "table_S5_water_content"):
        res = scoring.water_content_points(r["gas"], [x for x in rows if x["gas"] == r["gas"]])
        _same(sum(abs(e["dev_pct"]) for e in res) / len(res), r["value"])


def test_h2s_above_the_fitted_range():
    """Table S7: the H2S points above the fitted range, scored as extrapolation, all bands, and those from
    Drummond (1981)."""
    from aquasolx import scoring
    for medium, key in (("fresh water", "freshwater_solubility.csv"), ("NaCl brine", "brine_solubility.csv")):
        rows = [x for x in scoring.load_rows(key) if x["gas"] == "H2S" and x["use"] == "outside range"]
        res = scoring.score_points("H2S", rows, allow_extrapolation=True)
        devs = [e["dev_pct"] for e in res if e["reason"] == ""]
        got = {"Data points": len(rows), "AAD (%)": sum(abs(d) for d in devs) / len(devs),
               "Data points from Drummond (1981)": sum(x["source"] == "Drummond1981" for x in rows)}
        for r in (x for x in REPRODUCE if x["table"] == "table_S7_h2s_above_range" and x["item"] == medium):
            _same(got[r["quantity"]], r["value"])


def test_figure_4_share_inside_the_band(quick_run):
    """Figure 4: the share of calibration points within +/-10 % of the model, per medium."""
    from pipeline import figures
    ctx, _tables = quick_run
    data = {k: ctx["data"][k] for k in ("freshwater", "brine")}
    preds = {}
    for key, medium in (("freshwater", "fresh water"), ("brine", "NaCl brine")):
        for gas in aquasolx.GASES:
            rows = [i + 1 for i, r in enumerate(data[key]) if r["gas"] == gas and r["use"] == "fit"]
            preds.update({(key, row): p["m_this_work"] for row, p in zip(rows, ctx["calibration"][gas][medium])})
    notes = {(n[1], n[2]): n[3] for n in figures.deviation(data, preds)["notes"]}
    for r in (x for x in REPRODUCE if x["table"] == "figure_notes"):
        _same(notes[(r["quantity"], r["item"])], r["value"])


def test_run_refuses_to_write_into_published(tmp_path):
    """No route writes to published/: an output folder inside it is refused before anything runs."""
    import run
    with pytest.raises(SystemExit):
        run.main(["reproduce", "--quick", "--out", str(parameters.DEFAULT_COEFFICIENTS_DIR / "x")])
    assert not (parameters.DEFAULT_COEFFICIENTS_DIR / "x").exists()
