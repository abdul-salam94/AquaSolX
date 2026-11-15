"""Article result parity with the main A-9 instrument (no image or file pins).

Mol fractions/molalities: rtol 1e-9, atol 1e-14. Deviations and pooled
AARD/bias: 1e-7 percentage points; Figure 9 annotations: 0.0005 pp.
"""
import csv, json
from pathlib import Path
import pytest
from aquasolx.article_mixture.generate import generate
from pipeline import figure9

REF = Path(__file__).parent/'article_mixture_reference'


def read(path, comment=False):
    with path.open(newline='',encoding='utf-8') as f:
        if comment: next(f)
        return list(csv.DictReader(f))


@pytest.fixture(scope='module')
def generated(tmp_path_factory):
    out=tmp_path_factory.mktemp('article')
    generate(out)
    return out


@pytest.mark.parametrize('folder,file,keys',[
    ('R2.2','MIXTURE-ROWS.csv',['point_id','source_id','analyte']),
    ('R2.2-brine','BRINE-ROWS.csv',['source','point','scenario','analyte']),
    ('R2.2-brine-full4','FEED-ROWS.csv',['source','point','scenario','mode','analyte'])])
def test_calculation_rows_equal_main_a9(generated,folder,file,keys):
    key=lambda r:tuple(r[k] for k in keys)
    ref={key(r):r for r in read(REF/file)}
    for r in read(generated/folder/file,True):
        expected=ref[key(r)]
        assert float(r['calc']) == pytest.approx(float(expected['calc']),rel=1e-9,abs=1e-14)
        assert float(r['dev_pct']) == pytest.approx(float(expected['dev_pct']),rel=0,abs=1e-7)


def test_table8_equal_main_a9(generated):
    actual=json.loads((generated/'table8.json').read_text())
    ref={r['row']:r for r in json.loads((REF/'table8.json').read_text())}
    for row in actual:
        for k,v in ref[row['row']].items():
            if isinstance(v,(int,float)):
                assert row[k] == pytest.approx(v,rel=1e-9,abs=1e-7)
            else:
                assert row[k] == v


def test_figure9_panel_aards(generated,monkeypatch):
    monkeypatch.setattr(figure9,'INSTRUMENT',generated)
    panels=figure9.load_panel_rows()
    for key,expected in zip(figure9.PANEL_IDS,[2.897,14.435,1.958,6.237,9.858,7.739]):
        assert figure9.aard(panels[key]) == pytest.approx(expected,abs=.0005)
