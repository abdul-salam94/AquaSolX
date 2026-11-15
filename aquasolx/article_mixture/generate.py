"""Regenerate the article-only mixture rows, Table 8 and Figure 9 inputs."""
import csv, json
from pathlib import Path
from . import adapter, brine, coupling, equivalent_salt as eq, inputs, table8


def write_rows(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='', encoding='utf-8') as f:
        f.write('# AquaSolX A-9: article mixture calculation only\n')
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def freshwater_rows():
    with (inputs.D / 'freshwater_cases.csv').open(encoding='utf-8', newline='') as f:
        rows = list(csv.DictReader(f))
    cache = {}
    for r in rows:
        T,P,m = float(r['T_K']), float(r['P_MPa']), float(r['m_nacl'])
        comp = json.loads(r['comp_values'])
        gases = sorted(comp)
        side = 'Y' if r['source_id'] == 'marinakis2013_ch4c2c3_water' else None
        key = (T,P,m,r['comp_values'],r['comp_basis'],r['comp_phase_label'],side)
        if key not in cache:
            for allow in (False, True):
                try:
                    res = coupling.mixture_solve(T,P*1e6,gases,[comp[g] for g in gases],r['comp_basis'],
                         r['comp_phase_label'],m,allow,pair_fn=brine.PF,feed_side=side)
                    cache[key] = res
                    break
                except coupling.MixtureFailure as exc:
                    if exc.cls == 'SCOPE_REFUSAL' and not allow:
                        continue
                    raise RuntimeError(f"{r['point_id']}: {exc}") from exc
        res = cache[key]
        if res.get('scenarios'):
            raise RuntimeError(f"{r['point_id']}: ambiguous feed side")
        calc = res['m' if r['observed_basis'].startswith('molality') else 'x'][r['analyte']]
        r.update(calc=calc, dev_pct=100*(calc/float(r['observed_value'])-1), status='scored',
                 extrapolated=res['extrapolated'], **coupling.predicates(T,P*1e6,gases,m))
    return rows


def feed_rows():
    rows = []
    for kind, cases in [('Gao', inputs.gao_rows()), ('Tang', inputs.tang_rows())]:
        for r in cases:
            ions = eq.gao_ions(r) if kind == 'Gao' else eq.tang_ions(r)
            scen = (brine.gao_scen(r) if kind == 'Gao' else brine.tang_scen(r))
            scen += [('S_orig',None,None,eq.m_equiv(ions,r['comp'],r['T']))]
            for name, ions_s, rule, mn in scen:
                res,err = brine.solve(r['T'],r['P'],r['comp'],'FEED_ONLY',mn,ions=ions_s,aw_rule=rule)
                if err:
                    raise RuntimeError(f"{r['point']} {name}: {err}")
                src = res['scenarios']['Y'] if res.get('scenarios') else res
                analytes = [('total',r['total'])]
                if r.get('obs',{}).get('ch4'):
                    analytes.append(('ch4',r['obs']['ch4']))
                for an,obs in analytes:
                    calc = sum(src['x'].values()) if an == 'total' else src['x'][an]
                    rows.append(dict(source=r['source'],point=r['point'],T_K=r['T'],P_MPa=r['P'],
                          scenario=name,mode='R0_replenished',analyte=an,observed=obs,calc=calc,
                          dev_pct=100*(calc/obs-1),flags=brine.flg(res),
                          m_eq=mn if name == 'S_orig' else '', T_beyond_WS=r['T'] > eq.WS_TMAX))
    return rows


def generate(out, coefficients_dir=None):
    adapter.COEFFICIENTS_DIR = coefficients_dir
    out = Path(out)
    mix, bri, fee = (out / p for p in ('R2.2/MIXTURE-ROWS.csv','R2.2-brine/BRINE-ROWS.csv',
                                         'R2.2-brine-full4/FEED-ROWS.csv'))
    write_rows(mix, freshwater_rows())
    brine.ROWS.clear()
    brine.run_hp()
    brine.run_liu()
    write_rows(bri, brine.ROWS)
    write_rows(fee, feed_rows())
    return table8.make(mix,bri,fee,out/'table8.json')
