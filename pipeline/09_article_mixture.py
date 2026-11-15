"""Article-only mixture calculation, Table 8 and Figure 9."""
import csv
from aquasolx.article_mixture.generate import generate
from pipeline import figure9


def run(ctx: dict):
    if ctx.get('quick'):
        return
    root = ctx['out'] / 'article_mixture'
    rows = generate(root, ctx.get('coefficients_dir'))
    tables = ctx['out'] / 'tables'
    tables.mkdir(parents=True, exist_ok=True)
    with (tables/'table8.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    figure9.INSTRUMENT = root
    figure9.OUTPUT = ctx['out']/'figures'
    figure9.main()
