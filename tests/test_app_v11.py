import json
from pathlib import Path
from unittest.mock import patch
import numpy as np
import pytest
from streamlit.testing.v1 import AppTest
from atrxl.sources import pair_domain
APP=Path(__file__).resolve().parents[1]/'app.py'
def app(): return AppTest.from_file(str(APP),default_timeout=90).run()

@pytest.mark.parametrize('source',['XrayDB','Henke','NIST'])
def test_dynamic_source_element_domains_before_calculate(source):
    at=app()
    at.selectbox(key='data_source').set_value(source).run()
    at.selectbox(key='domain_mode').set_value('Extended').run()
    for element in ['H','Fe','U']:
        at.session_state['element_a']=element
        at.session_state['element_b']='H'
        at.run()
        expected=pair_domain((element,'H'),source)
        assert any(f"{expected['min_keV']:.10g}–{expected['max_keV']:.10g} keV" in info.value for info in at.caption)
        assert 'result' not in at.session_state
        assert len(at.get('bidi_component'))==2
        assert any('92 verified neutral species' in item.value for item in at.caption)
        assert not at.exception

@pytest.mark.parametrize('energy_on,q_on',[(False,False),(True,False),(False,True),(True,True)])
@pytest.mark.parametrize('mode',['W','ΔW'])
def test_independent_toggles_and_mode_specific_results(mode,energy_on,q_on):
    at=app();at.radio(key='calculation_mode').set_value(mode).run()
    assert ('Efar (keV)' in [x.label for x in at.number_input])==(mode=='ΔW')
    assert ('Enear (keV)' in [x.label for x in at.number_input])==(mode=='ΔW')
    assert ('E (keV)' in [x.label for x in at.number_input])==(mode=='W')
    at.checkbox(key='enable_energy').set_value(energy_on).run()
    at.checkbox(key='enable_q').set_value(q_on).run()
    assert at.number_input(key='emin').disabled==(not energy_on)
    assert at.number_input(key='qlo').disabled==(not q_on)
    at.button(key='calculate').click().run()
    assert not at.exception and not at.error
    result=at.session_state['result']['calculations']
    energy_key='E' if mode=='W' else 'Enear'
    assert (energy_key in result)==energy_on and ('q' in result)==q_on
    assert len(at.get('plotly_chart'))==int(energy_on)+int(q_on)
    point,meta=result[None]
    assert meta['calculation_mode']==mode
    if mode=='W':
        assert 'W_e2' in point and 'delta_W_e2' not in point
        assert len(at.metric)==1 and 'energy_far_keV' not in meta
    else:
        assert 'delta_W_e2' in point and len(at.metric)==3
    for key in ['q',energy_key]:
        if key in result:
            frame,m=result[key]
            assert m['calculation_mode']==mode
            assert ('W_e2' if mode=='W' else 'delta_W_e2') in frame
    if energy_on:
        frame,m=result[energy_key]
        if mode=='ΔW':
            from atrxl import delta_pair_weight
            np.testing.assert_allclose(frame.delta_W_e2,delta_pair_weight('Br-Br',4,frame.energy_near_keV.to_numpy(),12),atol=1e-12)
    # Assert actual plotted ordinates correspond to the requested mode.
    for chart in at.get('plotly_chart'):
        spec=json.loads(chart.proto.spec)
        assert all(('ΔW' in trace['name'])==(mode=='ΔW') for trace in spec['data'])

def test_disabled_scans_never_execute_and_invalid_disabled_inputs_ignored():
    at=app()
    at.checkbox(key='enable_energy').set_value(True).run()
    at.number_input(key='emax').set_value(1.)
    at.checkbox(key='enable_energy').set_value(False).run()
    at.checkbox(key='enable_q').set_value(True).run()
    at.number_input(key='qstep').set_value(-1.)
    at.checkbox(key='enable_q').set_value(False).run()
    with patch('atrxl.calculator.energy_scan',side_effect=AssertionError('disabled energy scan ran')),patch('atrxl.calculator.q_grid',side_effect=AssertionError('disabled q scan ran')):
        at.button(key='calculate').click().run()
    assert not at.exception and not at.error
    assert list(at.session_state['result']['calculations']) == [None]

def test_w_mode_never_calls_delta_calculation():
    at=app();at.radio(key='calculation_mode').set_value('W').run()
    at.checkbox(key='enable_energy').set_value(True).run()
    at.checkbox(key='enable_q').set_value(True).run()
    with patch('atrxl.export._contrast_weights',side_effect=AssertionError('W called ΔW')):
        at.button(key='calculate').click().run()
    assert not at.exception and not at.error

def test_inputs_react_immediately_but_no_auto_calculation():
    at=app();at.button(key='calculate').click().run()
    uid=at.session_state['result']['calculations'][None][1]['calculation_id']
    at.checkbox(key='enable_energy').set_value(True).run()
    assert not at.number_input(key='emin').disabled
    assert at.session_state['result']['calculations'][None][1]['calculation_id']==uid
    assert len(at.metric)==0 and any('Click Calculate' in msg.value for msg in at.info)
    at.button(key='calculate').click().run()
    assert at.session_state['result']['calculations'][None][1]['calculation_id']!=uid
    assert 'Enear' in at.session_state['result']['calculations']

def test_invalid_enabled_scan_preserves_point_and_exports_scan_error():
    at=app();at.checkbox(key='enable_energy').set_value(True).run()
    at.number_input(key='emax').set_value(10.)
    at.button(key='calculate').click().run()
    assert at.error and not at.exception
    result=at.session_state['result']['calculations']
    assert not result[None][0].empty and result['Enear'][0].empty
    assert 'request_error' in result['Enear'][1]
    assert {button.label for button in at.get('download_button')} == {
        'single_point CSV', 'single_point JSON', 'single_point metadata', 'enear_scan metadata',
    }

def test_full_source_and_explicit_phase1_legacy_comparison():
    at=app();at.checkbox(key='enable_comparison').set_value(True).run()
    at.multiselect(key='comparison_sources').set_value(['XrayDB','Henke','Henke_Br_swap','NIST','NIST_Br_swap']).run()
    at.session_state['element_b']='C'
    at.run()
    at.button(key='calculate').click().run()
    assert not at.exception and not at.error
    frame,metadata=at.session_state['result']['calculations'][None]
    values=dict(zip(frame.source,frame.delta_W_e2))
    by_source={item['source']['source']:item['source'] for item in metadata['calculations']}
    for source in ('Henke','NIST'):
        assert set(by_source[source]['tables'])=={'Br','C'}
        assert 'Br-only source swap (EXPLICIT LEGACY)' in by_source[source+'_Br_swap']['scope']
    assert set(values)=={'XrayDB','Henke','Henke_Br_swap','NIST','NIST_Br_swap'}
    assert values['Henke']!=values['Henke_Br_swap']
    assert values['NIST']!=values['NIST_Br_swap']
