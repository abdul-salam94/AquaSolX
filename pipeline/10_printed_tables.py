"""Every R1 table in its printed layout, backed by regenerated full-precision CSVs.

The published layout supplies labels, literature/data inputs and formatting.
Computed cells contain references to calculated outputs, never saved answers.
"""
from __future__ import annotations

import csv
import json
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

from pipeline import article_tables, shared


def kij_print(value: float) -> str:
    """Table 3 prints each k_ij at 4 significant digits of the full-precision value, rounded half up (R-MS-704)."""
    if not 0.1 <= abs(value) < 1.0:
        raise ValueError(f"k_ij {value!r} lies outside [0.1, 1): 4 significant digits are no longer 4 decimals")
    return str(Decimal(repr(value)).quantize(Decimal("0.0001"), rounding=ROUND_HALF_UP))


def render_tables(out):
    layouts=json.loads((shared.PUBLISHED_DIR/'article_table_layouts.json').read_text(encoding='utf-8'))
    cache={}
    def resolve(part):
        if isinstance(part,str):return part
        name=part['file']
        if name not in cache:
            with (out/'tables'/name).open(encoding='utf-8',newline='') as f:
                cache[name]=list(csv.DictReader(f))
        found=[r for r in cache[name] if all(r[k]==v for k,v in part['where'].items())]
        op=part.get('op')
        if not found or (op not in ('min','max') and len(found)!=1):
            raise ValueError(f'Printed table reference {part}: {len(found)} rows')
        values=[r[c] for r in found for c in part.get('columns',[part.get('column')])]
        if op=='sum':value=sum(float(v) for v in values)
        elif op in ('min','max'):value=(min if op=='min' else max)(float(v) for v in values)
        else:value=values[0]
        if value in ('',None):return 'n/a'
        if 'format' in part:
            value=float(value)*part.get('scale',1)
            value=kij_print(value) if part['format']=='kij' else format(value,part['format'])
        return str(value)
    for table in layouts:
        grid=[[ ''.join(resolve(p) for p in c) if isinstance(c,list) else c for c in row]
              for row in table['rows']]
        stem='table_'+table['label'].removeprefix('Table ')
        shared.write_table(out/'tables'/f'{stem}_printed.csv',table['headers'][-1],grid)
        lines=[table['label']+'. '+table['caption'],'']
        lines+=['| '+' | '.join(h)+' |' for h in table['headers']]
        lines+=['|'+'|'.join('---' for _ in table['headers'][-1])+'|']
        lines+=['| '+' | '.join(r)+' |' for r in grid]
        (out/'tables'/f'{stem}.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    return len(layouts)


def run(ctx: dict) -> dict:
    if ctx.get('quick'):return ctx
    article_tables.write(ctx)
    count=render_tables(Path(ctx['out']))
    print(f'Printed R1 tables written: {count}')
    return ctx
