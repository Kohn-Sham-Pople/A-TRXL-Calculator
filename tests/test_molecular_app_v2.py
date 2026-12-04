from pathlib import Path
from dataclasses import replace
import numpy as np
from streamlit.testing.v1 import AppTest
from atrxl.geometry import make_frame
ROOT=Path(__file__).resolve().parents[1]

def app():
 at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=90)
 at.session_state['molecular_test_frames']=[make_frame(['Br','Br'],[[-1.1405,0,0],[1.1405,0,0]],name='reference.xyz'),make_frame(['Br','Br'],[[-1.1905,0,0],[1.1905,0,0]],name='target.xyz')]
 frames=at.session_state['molecular_test_frames']
 at.session_state['molecular_test_frames']=[replace(f,source_file='br2.xyz',source_sha256='same-example-file',frame_index=i) for i,f in enumerate(frames)]
 at.run();at.sidebar.radio(key='page').set_value('Molecular Scattering & Contrast').run()
 return at

def test_new_workspace_real_engine_and_exports():
 at=app();assert not at.exception
 at.button(key='molecular_calculate').click().run()
 assert not at.exception and not at.error
 result=at.session_state['molecular_result']
 idx=np.argmin(abs(result['table'].q_Ainv-4.))
 assert abs(float(result['table'].D_e2.iloc[idx])-13.313907793843962)<1e-9
 assert result['metadata']['primary_method']=='four-intensity subtraction'
 assert len(at.get('download_button'))>=8

def test_molecular_stale_results_hidden_and_error_clear():
 at=app();at.button(key='molecular_calculate').click().run()
 uid=at.session_state['molecular_result']['metadata']['calculation_id']
 at.number_input(key='molecular_near').set_value(13.44).run()
 assert at.session_state['molecular_result']['metadata']['calculation_id']==uid
 assert any('old results are hidden' in msg.value for msg in at.info)
 at.number_input(key='molecular_qstep').set_value(0.)
 at.button(key='molecular_calculate').click().run()
 assert at.error and not at.exception and 'molecular_result' not in at.session_state

def test_molecular_path_evolution_and_atomic_workspace_preserved():
 at=app();at.checkbox(key='molecular_enable_path').set_value(True).run();at.button(key='molecular_batch').click().run()
 assert not at.exception and not at.error
 _,q,(values,metadata,*_)=at.session_state['molecular_path']
 assert values.shape==(2,291);np.testing.assert_array_equal(values[0],np.zeros(291))
 assert metadata[0]['frame_id']==at.session_state['molecular_test_frames'][0].frame_id
 at.sidebar.radio(key='page').set_value('Atomic Scattering & Contrast').run()
 at.button(key='calculate').click().run()
 assert not at.exception and not at.error and '-155.2758466592' in at.metric[2].value

def test_molecular_high_precision_source_comparison():
 at=app();at.selectbox(key='molecular_precision').set_value('high').run()
 at.number_input(key='molecular_qhi').set_value(.24)
 at.multiselect(key='molecular_comparisons').set_value(['Henke','NIST'])
 at.button(key='molecular_calculate').click().run()
 assert not at.exception and not at.error
 result=at.session_state['molecular_result']
 assert result['metadata']['precision_dps']==65 and set(result['comparisons'])=={'Henke','NIST'}
