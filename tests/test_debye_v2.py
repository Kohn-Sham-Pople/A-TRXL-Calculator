import numpy as np
import pytest
from dataclasses import replace
from atrxl.geometry import make_frame,align_frames,GeometryError
from atrxl.debye import debye_intensity
from atrxl.difference import double_difference,path_evolution
from atrxl.pair_analysis import pair_analysis
from atrxl.factors import atomic_factor
from atrxl.molecular_export import package_result,json_export,csv_export

@pytest.fixture
def pair():
 r=make_frame(['Br','C','Br'],[[-2.,0,0],[0,0,0],[2.,0,0]])
 t=make_frame(['Br','C','Br'],[[-2.1,0,0],[0,0,0],[2.2,.1,0]])
 return r,t

@pytest.mark.parametrize('source',['XrayDB','Henke','NIST'])
def test_debye_independent_ordered_complex_sum(pair,source):
 r,t=pair;q=np.array([0.,.2,1.1,4.,6.]);out=debye_intensity(r,q,12,source)
 f=np.array([atomic_factor(el,q,12,source) for el in r.elements]);expected=np.zeros(len(q),complex)
 for i in range(3):
  for j in range(3):
   distance=np.linalg.norm(r.coordinates_angstrom[i]-r.coordinates_angstrom[j])
   expected+=f[i]*np.conj(f[j])*np.sinc(q*distance/np.pi)
 np.testing.assert_allclose(out.total,expected.real,atol=1e-10,rtol=1e-14)
 np.testing.assert_allclose(out.self_terms+out.pair_terms,out.total,atol=1e-12)
 assert out.total[0]==pytest.approx(abs(f[:,0].sum())**2,abs=1e-10)
 np.testing.assert_allclose(debye_intensity(r,q,12,source,q_chunk=1,pair_chunk=1).total,out.total,atol=1e-11)

@pytest.mark.parametrize('precision',['standard','high'])
def test_four_intensity_pair_closure_and_rigid_null(pair,precision):
 r,t=pair;q=np.array([0.,.2,2.,4.,6.]);d=double_difference(r,t,q,precision=precision)
 p=pair_analysis(r,t,q)
 np.testing.assert_allclose(d.table.D_e2,p['D_pair_e2'],rtol=1e-10,atol=1e-9)
 assert np.max(abs(d.table.self_delta_near))==0 and d.table.D_e2.iloc[0]==0
 a=.417;rotation=np.array([[np.cos(a),-np.sin(a),0],[np.sin(a),np.cos(a),0],[0,0,1]])
 moved=replace(r,coordinates_angstrom=r.coordinates_angstrom@rotation+[.3,-.7,.2])
 np.testing.assert_allclose(debye_intensity(r,q,12).total,debye_intensity(moved,q,12).total,atol=1e-9)
 assert max(abs(double_difference(r,moved,q,precision=precision).table.D_e2))<1e-9
 assert np.max(abs(double_difference(r,t,q,12,12,precision=precision).table.D_e2))==0


def test_additivity_real_nonbr_residual_and_ideal_cancellation():
 r=make_frame(['C','C'],[[0,0,0],[1.54,0,0]]);t=make_frame(['C','C'],[[0,0,0],[1.64,0,0]])
 q=np.linspace(.2,6,30)
 ds=[double_difference(r,t,q,en,ef,precision='high').table.D_e2.to_numpy() for en,ef in [(13.45,12),(13.24,12),(13.45,13.24)]]
 np.testing.assert_allclose(ds[0],ds[1]+ds[2],atol=1e-12)
 assert np.linalg.norm(ds[0])>1e-5
 def ideal(el,q,energy,source,**kwargs): return atomic_factor(el,q,12,source,**kwargs)
 np.testing.assert_array_equal(double_difference(r,t,q,factor_provider=ideal).table.D_e2,np.zeros(len(q)))


def test_geometry_and_mapping_validation(pair):
 r,t=pair
 with pytest.raises(GeometryError): make_frame(['C','C'],[[0,0,0],[0,0,0]])
 with pytest.raises(GeometryError): make_frame(['C'],[[np.nan,0,0]])
 perm=replace(t,elements=('C','Br','Br'),atomic_numbers=(6,35,35),coordinates_angstrom=t.coordinates_angstrom[[1,0,2]])
 with pytest.raises(GeometryError): align_frames(r,perm)
 np.testing.assert_array_equal(align_frames(r,perm,[1,0,2]).coordinates_angstrom,t.coordinates_angstrom)
 for mapping in [[0,0,2],[-1,0,1],[0.0,1.,2.],[0,1]]:
  with pytest.raises(GeometryError): align_frames(r,t,mapping)


def test_exports_and_path(pair):
 import json
 r,t=pair;q=np.array([.2,4,6]);result=double_difference(r,t,q,precision='high');frame,meta=package_result(result)
 payload=json.loads(json_export(frame,meta));assert payload['metadata']['primary_method']=='four-intensity subtraction'
 assert len(meta['high_precision_intensities'])==4 and meta['precision_dps']==65
 assert csv_export(frame).startswith(b'\xef\xbb\xbf')
 values,ids=path_evolution(r,[r,t],q)
 np.testing.assert_array_equal(values[0],np.zeros(len(q)));assert ids[1]['frame_id']==t.frame_id
 np.testing.assert_allclose(values[1],double_difference(r,t,q).table.D_e2)


def test_source_domain_and_budget_guards(pair):
 r,t=pair
 assert any('Outside Phase 1 validated q-range' in w for w in debye_intensity(r,[7.],12,mode='Extended').metadata['warnings'])
 from atrxl.validation import CalculationError
 for source in ['XrayDB','Henke','NIST']:
  assert double_difference(r,t,[4.],14.,12.,source,mode='Extended').metadata['energy_notice']
  with pytest.raises(CalculationError,match='no extrapolation'):
   double_difference(r,t,[4.],1000.,12.,source,mode='Extended')
  with pytest.raises(CalculationError): debye_intensity(r,[-1],12,source)
 for source,gap in [('Henke',13.4737),('NIST',13.47)]:
  with pytest.raises(CalculationError,match='forbidden interpolation gap'):
   double_difference(r,t,[4.],gap,12.,source,mode='Extended')
 with pytest.raises(CalculationError): debye_intensity(r,[4.],12,q_chunk=0)
 with np.errstate(over='ignore',invalid='ignore'):
  with pytest.raises(CalculationError): debye_intensity(r,[1e308],12,mode='Extended')
 with pytest.raises(CalculationError): pair_analysis(r,t,np.arange(10001),mode='Extended')
