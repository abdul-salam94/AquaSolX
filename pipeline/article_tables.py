"""R1 Table 7 and S18: range scores and conditional linearised intervals.

No optimisation is performed. Table 7 uses the publication's range tolerances
and error basis; S18 uses central differences at the adopted coefficients.
"""
from __future__ import annotations

import json
from pathlib import Path

from aquasolx import fitting, intervals, parameters
from pipeline import shared


def coefficient_intervals(gas, coefficients_dir=None, data_dir=None):
    cs = parameters.load_coefficients(coefficients_dir)
    gc, wc, pair = cs.components[gas], cs.components[parameters.WATER], cs.freshwater[gas]
    sol, yw = fitting.freshwater_points(gas, data_dir)
    cache = fitting.build_water_terms_cache(wc, sol + yw)
    names = ['eta', 'tau', 'beta'] + (['Gamma'] if cs.Gamma_mode[gas] == 'fitted' else [])
    rows = []
    for step, ns, lower, upper, fixed in (
        (4, names, fitting.HENRY_LOWER, fitting.HENRY_UPPER, (pair.kij,)),
        (3, ['kij'], fitting.KIJ_LOWER, fitting.KIJ_UPPER,
         (pair.eta, pair.tau, pair.beta, pair.Gamma)),
    ):
        theta = [getattr(pair, n) for n in ns]
        steps = [1e-6 * max(abs(t), (u-l)/2) for t,l,u in zip(theta,lower,upper)]
        residual = lambda th: fitting.step_residuals(step, th, fixed, gc, wc, sol, yw,
                                                     water_terms_cache=cache)
        J, r = intervals.salt_jacobian(residual, theta, steps)
        rec = intervals.linearised_intervals(J, r, theta, ns)
        if rec['status'] != 'ok':
            raise ValueError(f'{gas} S18 freshwater: {rec["reason"]}')
        for name, value, se, (lo,hi) in zip(ns,theta,rec['se'],rec['intervals']):
            rows.append([gas,'freshwater',name,value,se,lo,hi])
    salt = cs.salt[gas]
    points = fitting.salt_points(gas,gc,wc,pair,data_dir)
    vals = {'lambda_c':list(salt.lambda_c),'zeta_c':list(salt.zeta_c)}
    rec = intervals.for_shape(salt.shape, vals, points, pair, gc, wc)
    if rec['status'] != 'ok':
        raise ValueError(f'{gas} S18 salt: {rec["reason"]}')
    for name,value,se,(lo,hi) in zip(rec['names'],rec['theta'],rec['se'],rec['intervals']):
        rows.append([gas,'salt',name,value,se,lo,hi])
    return rows


def cpa_scores(ctx):
    specs = json.loads((shared.PUBLISHED_DIR/'article_cpa_ranges.json').read_text(encoding='utf-8'))
    points = {}
    for gas in parameters.GASES:
        points[gas] = []
        for medium in ('fresh water','NaCl brine'):
            for r in ctx['calibration'][gas][medium]:
                row = dict(r, m_NaCl_mol_per_kg=r['m_NaCl'],
                           m_gas_mol_per_kg=r['m_measured'])
                points[gas].append((medium,row,r['m_this_work']))
        if gas in ('H2','CH4','N2','C2H6'):
            rs = [r for r in ctx['data']['brine'] if r['gas']==gas and r['use']=='validation']
            for r,p in zip(rs,ctx['evaluated']['brine_validation_points'][gas],strict=True):
                if p['m_calc'] is not None:
                    points[gas].append(('NaCl brine',r,p['m_calc']))
    out=[]
    for s in specs:
        chosen=[]
        for medium,r,calc in points[s['gas']]:
            if medium != s['medium']:continue
            vals = (r['T_K'],r['P_MPa'],r.get('m_NaCl_mol_per_kg',0) if medium=='NaCl brine' else 0)
            if not all(b is None or b[0]-tol <= v <= b[1]+tol for v,b,tol in zip(vals,s['box'],s['tolerance'])):continue
            obs=r['m_gas_mol_per_kg']
            if s['quantity']=='xsf':
                calc,obs=calc/(calc+55.508),obs/(obs+55.508)
            chosen.append(abs(calc-obs)/obs*100)
        if not chosen:
            raise ValueError(f"No points in the printed CPA range: {s['key']}")
        out.append([s['key'],s['gas'],s['medium'],len(chosen),sum(chosen)/len(chosen)])
    return ['Key','Gas','Medium','Points','AARD (%)'],out


def write(ctx):
    out=Path(ctx['out'])/'tables'
    cs=ctx['coefficients']
    failed = shared.read_table(shared.PUBLISHED_DIR/'validation/failed_salt_candidates.csv')
    shared.write_table(out/'table_S13.3_C3H8_failed_candidates.csv',
                       ['Gas','Shape','Calibration status','Held-out status','Adopted','Reason'],
                       [[r['gas'],r['shape'],r['status'],r['status'],r['adopted'],r['reason']]
                        for r in failed])
    shared.write_table(out/'table_S1.1_component_properties.csv', ['Gas','Tc_K','Pc_Pa','omega'],
                       [[g,cs.components[g].Tc_K,cs.components[g].Pc_Pa,cs.components[g].omega]
                        for g in (*parameters.GASES,parameters.WATER)])
    head,rows=cpa_scores(ctx)
    shared.write_table(out/'table_7_cpa_scores.csv',head,rows)
    rows=shared.run_tasks(coefficient_intervals,[(g,ctx['coefficients_dir'],ctx.get('data_dir'))
                                                for g in parameters.GASES],ctx.get('workers',1))
    shared.write_table(out/'table_S18_coefficient_intervals.csv',
                       ['Gas','Fit','Coefficient','Value','Standard error','Lower','Upper'],
                       [r for gasrows in rows for r in gasrows])
