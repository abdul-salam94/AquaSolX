"""Shared A-9 landings exercise the settle loop without running an optimizer.

Gate movements: atol 1e-9; final AAD: 1e-8 percentage points;
coefficient values: rtol 1e-12. Stored landings come from the main chain.
"""
import copy, json
from pathlib import Path
import pytest
from aquasolx import fitting, parameters, validation, intervals
from aquasolx import freshwater_model as fw

REF=json.loads((Path(__file__).parent/'a9_reference.json').read_text())


@pytest.mark.parametrize('gas,mode',[('H2','zero'),('H2S','fitted')])
def test_shared_round2_round3_and_final_pair(gas,mode,monkeypatch):
    expected=REF[gas]
    landings=expected['step_landings']
    monkeypatch.setattr(fitting,'fit_step',lambda step,*a,**k:{'best':{'values':landings[step-1]}})
    result=fitting.fit_freshwater(gas,mode)
    cs=parameters.load_coefficients()
    assert list(result['constants'].values()) == pytest.approx(list(cs.freshwater[gas]),rel=1e-12)
    assert result['source_steps'] == expected['source_steps']
    assert result['final_audit']['kij_not_installed'] == expected['final_audit']['kij_not_installed']
    assert result['settled']
    for local,main in zip(result['settle_loop']['rounds'],expected['settle_loop']['rounds'],strict=True):
        assert local['passed'] == main['passed']
        for a,b in [('kij_move','kij_movement'),('aad_move_pp','aad_movement_pp'),
                    ('ssr_relative_move','ssr_relative_movement'),
                    ('largest_water_content_move','max_yw_prediction_movement_fraction'),
                    ('largest_solubility_move','max_solubility_prediction_movement_fraction')]:
            assert local[a] == pytest.approx(main[b],abs=1e-9)
    assert result['solubility']['aad_pct'] == pytest.approx(expected['solubility_aad'],abs=1e-8)
    assert result['water_content']['aad_pct'] == pytest.approx(expected['water_aad'],abs=1e-8)


def test_cap_is_unsettled_and_cannot_be_adopted(monkeypatch):
    landings=REF['H2']['step_landings']
    monkeypatch.setattr(fitting,'fit_step',lambda step,*a,**k:{'best':{'values':
                       landings[(step-1) if step<=5 else (3 if step%2==0 else 4)]}})
    original=fitting.settling_check
    monkeypatch.setattr(fitting,'settling_check',lambda *a,**k:dict(original(*a,**k),passed=False))
    result=fitting.fit_freshwater('H2','zero')
    assert not result['settled'] and result['settle_loop']['cap_reached']
    assert result['fixed_point_check'] is None
    with pytest.raises(ValueError,match='settle'):
        validation.select_gamma_mode(dict(settled=False),dict(settled=True))
    with pytest.raises(ValueError,match='settle'):
        validation.select_gamma_mode(dict(settled=False),None)


@pytest.mark.parametrize('gas',parameters.GASES)
def test_adopted_coefficients_equal_main_records(gas):
    cs=parameters.load_coefficients()
    r=REF[gas]
    f=r['freshwater']
    assert list(cs.freshwater[gas]) == pytest.approx([f[k] for k in
          ['eta','tau_cm3_per_g','beta_cm3_K05_per_g','Gamma_cm3_per_g_bar','kij']],rel=1e-12)
    for family in ['lambda','zeta']:
        assert getattr(cs.salt[gas],family+'_c') == pytest.approx([r['salt'][f'{family}_c{i}'] for i in range(1,11)],rel=1e-12)


def test_rank_deficient_and_unavailable_intervals_fail_closed():
    rec=intervals.linearised_intervals([[1.,1.],[1.,1.],[1.,1.]],[.1,.2,.3],[1.,1.],['a','b'])
    assert not rec['admitted'] and rec['status']=='RANK'
    assert not intervals.admission(None,{},freshwater_pair={},gamma_mode='zero',rowset_sha256='x')[0]


@pytest.mark.parametrize('gas',parameters.GASES)
def test_shared_interval_admission_and_pair_binding(gas):
    v=REF[gas]
    for entry in v['salt_entries']:
        rec=entry['intervals']
        pair=rec['freshwater_pair']
        kwargs=dict(freshwater_pair=pair,gamma_mode=rec['gamma_mode'],rowset_sha256=rec['rowset_sha256'])
        ok,_=intervals.admission(rec,entry,**kwargs)
        expected=v['salt_selection']['interval_admission'][entry['rung']]['admitted']
        assert ok == expected
        wrong=dict(pair,kij=pair['kij']+.01)
        assert not intervals.admission(rec,entry,**dict(kwargs,freshwater_pair=wrong))[0]
        bad=copy.deepcopy(rec);bad['status']='UNAVAILABLE'
        assert not intervals.admission(bad,entry,**kwargs)[0]


@pytest.mark.parametrize('gas',parameters.GASES)
def test_shared_candidate_selection_with_current_freshwater_pair(gas):
    """A-9 candidate-specific records select the main winner, including the new H2S pair."""
    cs=parameters.load_coefficients()
    records=json.loads((cs.directory/'validation/salt_intervals.json').read_text())[gas]
    pts=fitting.salt_points(gas,cs.components[gas],cs.components[parameters.WATER],cs.freshwater[gas])
    shapes={int(s):dict(r['coefficients'],intervals=r['intervals'],
                       held_out_score_pct=r['held_out_score_pct'],calibration_aad_pct=r['calibration_aad_pct'])
            for s,r in records.items()}
    contest=dict(shapes=shapes,freshwater_pair=dict(cs.freshwater[gas]._asdict()),
                 gamma_mode=cs.Gamma_mode[gas],rowset_sha256=intervals.rowset_key(pts),
                 physical_states=[(p[0],p[1]) for p in pts])
    result=validation.reselect(gas,contest,validation.guard_spans(gas))
    assert result['shape']==REF[gas]['salt']['shape']
    assert result['selection']['best_held_out_score_pct']==pytest.approx(
                 REF[gas]['salt_selection']['best_score'],abs=1e-9)
    assert result['selection']['cutoff_pct']==pytest.approx(REF[gas]['salt_selection']['cutoff'],abs=1e-9)
    for shape,rec in result['interval_admission'].items():
        rung='RUNG3Z' if shape==5 else f'RUNG{shape}'
        assert rec['admitted']==REF[gas]['salt_selection']['interval_admission'][rung]['admitted']


def test_shared_conditional_interval_bounds_for_new_h2s_pair():
    cs=parameters.load_coefficients();gas='H2S';shape=3
    # This is the round-3 A-9 fitted-Gamma pair, rather than the old zero-Gamma pair.
    assert cs.freshwater[gas].Gamma != 0
    salt=cs.salt[gas];values=dict(lambda_c=salt.lambda_c,zeta_c=salt.zeta_c)
    gc,wc=cs.components[gas],cs.components[parameters.WATER]
    pts=fitting.salt_points(gas,gc,wc,cs.freshwater[gas])
    actual=intervals.for_shape(shape,values,pts,cs.freshwater[gas],gc,wc)
    expected=next(e['intervals'] for e in REF[gas]['salt_entries'] if e['rung']=='RUNG3')
    assert actual['admitted']==expected['admitted']
    for a,b in zip(actual['intervals'],expected['intervals'],strict=True):
        assert a==pytest.approx(b,rel=1e-10,abs=1e-10)
