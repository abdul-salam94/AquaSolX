"""Calibration identity binds measured rows, independent of computed caches and text storage."""
import csv
import math

import pytest

from aquasolx import fitting, intervals, parameters


@pytest.mark.parametrize("change", ["computed", "order"])
def test_rowset_identity_ignores_computed_values_and_row_order(change):
    points = [(300., 1e6, 1., .01, .0123456789, .97),
              (310., 2e6, 2., .02, .0234567891, .94)]
    other_platform = ([p[:4] + (math.nextafter(p[4], math.inf),
                               math.nextafter(p[5], -math.inf)) for p in points]
                      if change == "computed" else list(reversed(points)))
    assert intervals.rowset_key(points) == intervals.rowset_key(other_platform)


@pytest.mark.parametrize("column", range(4))
def test_rowset_identity_binds_every_measured_value(column):
    point = (300., 1e6, 1., .01, .0123456789, .97)
    changed = list(point)
    changed[column] = math.nextafter(changed[column], math.inf)
    assert intervals.rowset_key([point]) != intervals.rowset_key([changed])
    assert intervals.rowset_key([point]) != intervals.rowset_key([point, point])


def test_calibration_identity_from_lf_and_crlf_files(tmp_path):
    source = fitting.scoring.DEFAULT_DATA_DIR / "brine_solubility.csv"
    with source.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.reader(stream))
    cs = parameters.load_coefficients()
    fingerprints = []
    for name, ending in [("lf", "\n"), ("crlf", "\r\n")]:
        folder = tmp_path / name
        folder.mkdir()
        with (folder / source.name).open("w", newline="", encoding="utf-8") as stream:
            csv.writer(stream, lineterminator=ending).writerows(rows)
        points = fitting.salt_points("H2", cs.components["H2"], cs.components[parameters.WATER],
                                     cs.freshwater["H2"], data_dir=folder)
        fingerprints.append(intervals.rowset_key(points))
    assert fingerprints[0] == fingerprints[1]
