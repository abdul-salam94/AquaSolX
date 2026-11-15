"""Representative results of every printed R1 table, data figure and prose diagnostic.

Table references were transcribed from the revised paper/SI, independently of
the output layouts. Table numbers must round to the paper's printed digits.
Prose checks compare all five diagnostics with the revised paper.
Figure references come from the article figure inputs: half a last printed
digit (absolute floor 1e-14); Figure 9 uses rtol 1e-9 and atol 1e-14.
No image bytes, hashes or output row counts are pinned.
"""
import csv
import json
import math
import re
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TABLES = json.loads((HERE/'article_printed_cells.json').read_text(encoding='utf-8'))
FIGURES = json.loads((HERE/'article_figure_points.json').read_text(encoding='utf-8'))

# Paper values are independent transcriptions of the revised Section 6.5
# A-9 temperature sentence and Section 2.3 wet-feed summaries.
TEXT_RESULTS = [
    ('N-FR-003', '340', '340', True),
    ('N-AC-003', '350', '350', True),
    ('N-AC-004', '350-390', '350-390', True),
    ('N-S2F-p02-265', '0.004', '0.004', True),
    ('N-S2F-p02-266', '181', '181', True),
]


@pytest.fixture(scope='module')
def reproduced(tmp_path_factory):
    out = tmp_path_factory.mktemp('article_outputs')
    completed = subprocess.run(
        [sys.executable, str(ROOT/'run.py'), 'reproduce', '--workers', '16', '--out', str(out)],
        cwd=ROOT, capture_output=True, text=True, encoding='utf-8', errors='replace')
    assert completed.returncode == 0, completed.stdout + completed.stderr
    return out


def grid(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.reader(f))


@pytest.mark.parametrize('trace,expected,paper,match', TEXT_RESULTS, ids=[r[0] for r in TEXT_RESULTS])
def test_printed_text_results(reproduced, trace, expected, paper, match):
    with (reproduced/'tables/text_results.csv').open(encoding='utf-8', newline='') as f:
        row, = [r for r in csv.DictReader(f) if r['Trace'] == trace]
    lo, hi = float(row['Value']), float(row['Value upper'])
    if row['Unit'] == 'K':
        printed = f'{round(lo, -1):.0f}'
        if lo != hi:
            printed += f'-{round(hi, -1):.0f}'
    else:
        printed = f'{lo:.3f}' if row['Unit'] == '%' else f'{lo:.0f}'
    assert printed == row['Value as printed'] == expected
    assert row['Paper value'] == paper
    assert (printed == paper) == match
    assert row['Matches paper'] == ('yes' if match else 'no')


@pytest.mark.parametrize('table', TABLES, ids=lambda t: t['label'])
def test_printed_table_results(reproduced, table):
    rows = grid(reproduced/'tables'/table['file'])[1:]
    normalize = lambda s: re.sub(r'\s+', ' ', s.replace('**', '')).strip()
    for cell in table['cells']:
        assert normalize(rows[cell['row']][cell['column']]) == normalize(cell['expected'])


@pytest.mark.parametrize('figure', FIGURES, ids=lambda f: f['label'])
def test_figure_data_results(reproduced, figure):
    with (reproduced/'figures'/figure['file']).open(encoding='utf-8', newline='') as f:
        rows = list(csv.DictReader(f))
    for point in figure['points']:
        for key, ref in point['values'].items():
            if isinstance(ref['value'], bool):
                assert rows[point['row']][key] == str(ref['value'])
                continue
            assert math.isclose(float(rows[point['row']][key]), ref['value'],
                                rel_tol=1e-9 if figure['label']=='Figure 9' else 0,
                                abs_tol=ref['atol']), (figure['label'], point['row'], key)
