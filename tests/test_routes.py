"""
The routes of run.py: which steps each runs and in what order, the options
each takes, and that none writes to published/.

Run from the repository folder:  python -m pytest -q tests/test_routes.py

No fit runs here: the order and the settings of each route are checked with
stand-in steps that only record what they were given; the one real step used
is 01_load (it reads the data and a coefficient folder, in seconds).
"""

import csv
import shutil
import types
from pathlib import Path

import pytest

import run
from aquasolx import fitting, parameters
from pipeline import shared

PUBLISHED = parameters.DEFAULT_COEFFICIENTS_DIR

#: The step order of each route, as the paper's procedure runs them.
EXPECTED_STEPS = {
    "reproduce": ["01_load", "08_comparison_models", "06_tables_and_figures", "09_article_mixture", "10_printed_tables", "11_article_text_results"],
    "reproduce --refit": ["01_load", "02_fit_freshwater", "03_gamma_mode_test", "07_salt_validation", "05_compare",
                          "01_load", "08_comparison_models", "06_tables_and_figures", "09_article_mixture", "10_printed_tables", "11_article_text_results"],
    "refit": ["01_load", "02_fit_freshwater", "04_fit_salt", "05_compare", "01_load", "08_comparison_models",
              "06_tables_and_figures", "09_article_mixture", "10_printed_tables", "11_article_text_results"],
    "validate": ["01_load", "02_fit_freshwater", "03_gamma_mode_test", "03b_nc4h10_override_check",
                 "07_salt_validation"],
}
COMMAND = {"reproduce": ["reproduce"], "reproduce --refit": ["reproduce", "--refit"], "refit": ["refit"],
           "validate": ["validate"]}


# =============================================================================
# Stand-in steps
# =============================================================================

@pytest.fixture
def recorded(monkeypatch):
    """Replace every step by a stand-in that records (step, a copy of the settings it was given).

    The stand-in of a fitting step sets ctx["fit_coefficients_dir"] the way the
    real step does, so a later 01_load sees it.
    """
    calls = []

    def stand_in(name):
        def run_step(ctx):
            calls.append((name, dict(ctx)))
            if name in ("02_fit_freshwater", "03_gamma_mode_test", "04_fit_salt", "07_salt_validation"):
                ctx["fit_coefficients_dir"] = Path(ctx["out"]) / "coefficients"
            return ctx
        return types.SimpleNamespace(run=run_step)

    monkeypatch.setattr(shared, "load_step", stand_in)
    return calls


# =============================================================================
# Step order and settings
# =============================================================================

def test_every_route_step_exists():
    """Every step a route names is a file of pipeline/ with a run(ctx) entry."""
    for route, steps in run.ROUTES.items():
        for step in steps:
            assert (shared.PIPELINE_DIR / f"{step}.py").is_file(), (route, step)
            assert "\ndef run(ctx: dict)" in (shared.PIPELINE_DIR / f"{step}.py").read_text(encoding="utf-8")


@pytest.mark.parametrize("route", sorted(EXPECTED_STEPS))
def test_route_runs_its_steps_in_order(route, recorded, tmp_path):
    """Each route runs exactly its steps, in the paper's order."""
    assert run.main(COMMAND[route] + ["--out", str(tmp_path / "out")]) == 0
    assert [name for name, _ctx in recorded] == EXPECTED_STEPS[route]


def test_routes_table_matches_the_procedure():
    """run.ROUTES holds the four routes and nothing else, each with the expected steps."""
    assert {r: list(s) for r, s in run.ROUTES.items()} == EXPECTED_STEPS


def test_refit_settings(recorded, tmp_path):
    """refit: one Gamma mode, the folder's salt shape, the salt starts and the gases given."""
    run.main(["refit", "--gas", "h2", "--gas", "N2", "--gas", "H2", "--salt-starts", "3", "--workers", "2",
              "--out", str(tmp_path / "out")])
    ctx = dict(recorded)["02_fit_freshwater"]
    assert ctx["both_gamma_modes"] is False and ctx["all_shapes"] is False
    assert ctx["salt_starts"] == 3 and ctx["gases"] == ["H2", "N2"] and ctx["workers"] == 2


@pytest.mark.parametrize("route", ["reproduce --refit", "validate"])
def test_full_procedure_settings(route, recorded, tmp_path):
    """reproduce --refit and validate: both Gamma modes and the paper's number of salt starts."""
    run.main(COMMAND[route] + ["--out", str(tmp_path / "out")])
    ctx = dict(recorded)["02_fit_freshwater"]
    assert ctx["both_gamma_modes"] is True
    assert ctx["salt_starts"] == fitting.DEFAULT_SALT_STARTS and ctx["gases"] is None


def test_later_steps_see_the_fitted_folder(recorded, tmp_path):
    """After a fit, the second 01_load and the steps after it get the folder the route wrote."""
    out = tmp_path / "out"
    run.main(["refit", "--out", str(out)])
    loads = [ctx for name, ctx in recorded if name == "01_load"]
    assert "fit_coefficients_dir" not in loads[0]
    assert loads[1]["fit_coefficients_dir"] == out.resolve() / "coefficients"


# =============================================================================
# Default number of worker processes
# =============================================================================

@pytest.mark.parametrize("platform", ["win32", "linux"])
@pytest.mark.parametrize("cpus,expected", [(1, 1), (4, 1), (5, 1), (6, 2), (20, 16), (32, 16), (68, 16), (None, 1)])
def test_default_workers_leave_four_processors_free(platform, cpus, expected, monkeypatch):
    """The default is the processor count minus four, at least one (one when the count is unknown) and at
    most 16, on every system."""
    monkeypatch.setattr("sys.platform", platform)
    monkeypatch.setattr("os.cpu_count", lambda: cpus)
    assert shared.default_workers() == expected


@pytest.mark.parametrize("route", sorted(EXPECTED_STEPS))
def test_every_route_uses_the_default_workers(route, recorded, tmp_path, monkeypatch):
    """Without --workers every route runs with the default; --workers overrides it."""
    monkeypatch.setattr("os.cpu_count", lambda: 32)
    run.main(COMMAND[route] + ["--out", str(tmp_path / "out")])
    assert {ctx["workers"] for _name, ctx in recorded} == {16}
    recorded.clear()
    run.main(COMMAND[route] + ["--workers", "3", "--out", str(tmp_path / "out")])
    assert {ctx["workers"] for _name, ctx in recorded} == {3}


@pytest.mark.parametrize("platform,expected", [("win32", 61), ("linux", 100)])
def test_too_many_workers_lowered_on_windows(platform, expected, recorded, tmp_path, monkeypatch, capsys):
    """An explicit --workers above 61 is lowered to 61 on Windows with a printed note, not refused."""
    monkeypatch.setattr("sys.platform", platform)
    assert run.main(["refit", "--workers", "100", "--out", str(tmp_path / "out")]) == 0
    assert {ctx["workers"] for _name, ctx in recorded} == {expected}
    assert ("lowered to 61" in capsys.readouterr().out) == (platform == "win32")
    assert shared.workers_of({"workers": 100}) == expected


def test_step_given_no_worker_count_uses_the_default(monkeypatch):
    """A step run with settings that hold no worker count uses the same default as run.py."""
    monkeypatch.setattr("os.cpu_count", lambda: 32)
    assert shared.workers_of({}) == 16 and shared.workers_of({"workers": 2}) == 2
    with pytest.raises(ValueError):
        shared.workers_of({"workers": 0})


# =============================================================================
# Options a route does not take
# =============================================================================

@pytest.mark.parametrize("argv", [
    ["refit", "--refit"],                       # --refit belongs to reproduce
    ["validate", "--refit"],
    ["reproduce", "--gas", "H2"],               # reproduce covers every gas
    ["validate", "--salt-starts", "2"],         # fewer salt starts: refit only
    ["reproduce", "--refit", "--salt-starts", "2"],
    ["refit", "--salt-starts", "0"],
    ["refit", "--quick"],                       # quick: reproduce from stored coefficients only
    ["reproduce", "--refit", "--quick"],
    ["validate", "--quick"],
    ["refit", "--gas", "argon"],
    ["refit", "--workers", "0"],
    ["fit"],
])
def test_option_refused(argv, recorded):
    """An option the route does not take stops the run before any step."""
    with pytest.raises(SystemExit):
        run.main(argv)
    assert recorded == []


def test_freshwater_starts_cannot_be_reduced():
    """There is no option for fewer fresh-water starts: the fit always runs its 52 fixed starts."""
    for option in ("--starts", "--freshwater-starts", "--fresh", "--salt"):   # no option, nor a shortened one
        with pytest.raises(SystemExit):
            run.parse(["refit", option, "3"])


# =============================================================================
# Nothing is written to published/
# =============================================================================

@pytest.mark.parametrize("route", sorted(EXPECTED_STEPS))
def test_output_in_published_refused(route, recorded):
    """No route writes into published/: an output folder inside it is refused before any step runs."""
    target = PUBLISHED / "route_test_output"
    with pytest.raises(SystemExit):
        run.main(COMMAND[route] + ["--out", str(target)])
    assert recorded == [] and not target.exists()
    with pytest.raises(SystemExit):
        run.main(COMMAND[route] + ["--out", str(PUBLISHED)])
    assert recorded == []


def test_output_in_the_starting_folder_refused(recorded, tmp_path):
    """The starting coefficient folder is not written either."""
    start = tmp_path / "start"
    start.mkdir()
    with pytest.raises(SystemExit):
        run.main(["refit", "--coefficients", str(start), "--out", str(start / "out")])
    assert recorded == [] and not (start / "out").exists()


def test_fitted_folder_writer_refuses_published(tmp_path):
    """The coefficient writer the fitting steps use refuses published/ as its destination."""
    with pytest.raises(ValueError):
        fitting.write_coefficient_folder(PUBLISHED, PUBLISHED)


# =============================================================================
# Step 01 reads the fitted folder when the route made one
# =============================================================================

def _folder_with_kij(tmp_path, gas: str, kij: float) -> Path:
    folder = tmp_path / "fitted"
    folder.mkdir()
    for f in PUBLISHED.glob("*.csv"):
        shutil.copy(f, folder / f.name)
    path = folder / "freshwater_coefficients.csv"
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        if r["gas"] == gas:
            r["kij"] = repr(kij)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return folder


def test_load_step_reads_the_fitted_folder(tmp_path):
    """01_load reads ctx["fit_coefficients_dir"] when set, the starting folder otherwise."""
    load = shared.load_step("01_load")
    published_kij = parameters.load_coefficients().freshwater["H2"].kij
    folder = _folder_with_kij(tmp_path, "H2", published_kij + 0.125)
    fitted = load.run({"fit_coefficients_dir": folder, "coefficients_dir": None})
    assert Path(fitted["coefficients_dir"]).resolve() == folder.resolve()
    assert fitted["coefficients"].freshwater["H2"].kij == published_kij + 0.125
    plain = load.run({"coefficients_dir": None})
    assert Path(plain["coefficients_dir"]).resolve() == PUBLISHED.resolve()
    assert plain["coefficients"].freshwater["H2"].kij == published_kij
