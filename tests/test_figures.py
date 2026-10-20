"""
Light tests of the figure layout, one concept each.

Run from the repository folder:  python -m pytest -q tests/test_figures.py

The figures themselves are checked through their data files and printed
numbers (tests/test_integration.py); these tests check the layout rules the
drawing relies on: one symbol per source, the NaCl key levels, round log
ticks, a key placed clear of the data, the overlap check that refuses to
write a figure whose key covers data, and the names the key prints. Results only: no image comparison.
"""

import pytest

from pipeline import figure_layout as fl
from pipeline import figures
from pipeline import plot_style as ps


def test_one_symbol_per_source_different_within_a_group():
    """A source drawn in two groups keeps one symbol; symbols differ within each group; larger sources first."""
    style, entries = fl.figure_symbols([("A", {"S1": 5, "S2": 9}), ("B", {"S1": 2, "S3": 4})])
    assert style["S2"][0] == ps.MARKERS[0] and style["S1"][0] == ps.MARKERS[1]
    assert style["S3"][0] == ps.MARKERS[0]           # shares no group with S2, so it takes the first symbol
    assert [e[2] for e in entries] == ["S2 (A)", "S1 (A, B)", "S3 (B)"]
    assert [e[2] for e in fl.group_entries(entries, "B")] == ["S1", "S3"]
    coloured, _e = fl.figure_symbols([(None, {"S1": 1, "S2": 1})], coloured=True)
    assert coloured["S1"] == (ps.MARKERS[0], ps.SYMBOL_COLOURS[0]) and coloured["S2"][1] == ps.SYMBOL_COLOURS[1]


def test_salt_key_levels():
    """Salinity lines are keyed at 0.1 mol/kg steps below 1 mol/kg and 0.5 mol/kg from 1 up; one level, one symbol."""
    assert [figures.level_of(m) for m in (0.17, 0.55, 1.2, 1.3, 2.74, 2.75)] == [0.2, 0.6, 1.0, 1.5, 2.5, 3.0]
    style = figures.figure_levels({298.15: [0.5, 1.0, 3.0], 323.15: [1.02, 4.1]})
    assert sorted(style) == [0.5, 1.0, 3.0, 4.0]
    assert style[1.0] == (ps.MARKERS[1], ps.LINE_DASHES[1])
    with pytest.raises(RuntimeError, match="distinct key levels"):
        figures.figure_levels({298.15: [1.1, 1.2]})        # two lines of one panel on one key level


def test_round_log_ticks():
    """Less than two decades on a log axis: round values (1-2-5, then 1-1.5-2-3-5-7), never odd ones."""
    plt = ps.setup()
    fig, ax = plt.subplots()
    ax.set_yscale("log")
    ps.round_log_ticks(ax.yaxis, 2.0, 9.0)
    assert list(ax.yaxis.get_major_locator().tick_values(2.0, 9.0)) == [2.0, 3.0, 5.0, 7.0]
    ps.round_log_ticks(ax.yaxis, 0.15, 0.9)
    assert list(ax.yaxis.get_major_locator().tick_values(0.15, 0.9)) == [0.15, 0.2, 0.3, 0.5, 0.7]
    plt.close(fig)


def _panel_with_data_upper_right():
    plt = ps.setup()
    fig, axes = fl.grid(plt, 1, 1, 0.6, width_mm=ps.COLUMN_WIDTH_MM)
    ax = axes[0, 0]
    ax.plot([0.7 + 0.03 * i for i in range(10)], [0.7 + 0.03 * i for i in range(10)], ls="none", marker="o")
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    handles = [plt.Line2D([], [], ls="none", marker="s")]
    return plt, fig, ax, handles


def test_key_is_placed_clear_of_the_data(tmp_path):
    """The key search puts the key where it covers no data symbol; the figure saves at the printed width."""
    plt, fig, ax, handles = _panel_with_data_upper_right()
    fl.inside_key((ax,), handles, ["Source1999"])
    assert len(fl.panel_keys(ax)) == 1 and fl.overlaps(fig) == []
    path = tmp_path / "clear.png"
    fl.save(fig, path)
    from PIL import Image
    with Image.open(path) as im:
        assert abs(im.size[0] / ps.DPI / ps.MM - ps.COLUMN_WIDTH_MM) < 0.1


def test_a_key_over_the_data_is_refused(tmp_path):
    """The overlap check finds a key covering data symbols, and the figure is not written."""
    plt, fig, ax, handles = _panel_with_data_upper_right()
    ax.legend(handles, ["Source1999 with a long name"], loc="upper right", frameon=False)
    assert any("covers" in hit for hit in fl.overlaps(fig))
    path = tmp_path / "covered.png"
    with pytest.raises(RuntimeError, match="overlapping"):
        fl.save(fig, path)
    assert not path.exists()


def test_figure_key_names():
    """A figure key prints the source's printed name, else its short key, then the named part of its series."""
    base = {"gas": "H2", "use": "fit", "series": "S-a", "T_K": 300.0, "P_MPa": 1.0, "m_gas_mol_per_kg": 0.01}
    rows = [dict(base, source="Wiebe1934", source_name="Wiebe and Gaddy (1934)", sub_series=""),
            dict(base, source="Abdi2007", source_name="", sub_series=""),
            dict(base, source="Kobayashi1953", source_name="Kobayashi and Katz (1953)",
                 sub_series="two-phase, smoothed"),
            dict(base, source="Song1987")]
    labels = [p.label for p in figures.points(rows, "H2")]
    assert labels == ["Wiebe and Gaddy (1934)", "Abdi2007", "Kobayashi and Katz (1953), two-phase, smoothed",
                      "Song1987"]
    # the source cap still counts by series and part, not by printed name
    assert [p.unit for p in figures.points(rows, "H2")][2] == "Kobayashi1953/S-a/two-phase, smoothed"
