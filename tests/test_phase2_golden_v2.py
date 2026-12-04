"""Actual new-engine comparison against immutable external Phase 2 artifacts."""
from pathlib import Path
import os,hashlib,json
METRICS=[]
import numpy as np
import pytest
import xarray as xr
from atrxl.gaussian_parser import parse_geometry
from atrxl.difference import double_difference
from atrxl.debye import debye_intensity
from atrxl.pair_analysis import pair_analysis,CLASSES
ROOT=Path(os.environ.get('ATRXL_PHASE2_REFERENCE_DIR','/workspace/atrxl-v2-testdata/phase2-frozen/ATRXL_Phase2_Precision_Refinement'))

class FrozenFactors:
 def __init__(self,ds,channel,scenario):
  self.ds=ds;self.channel=channel;self.scenario=scenario
  self.metadata={'factor_provider':'external immutable Phase 1 evaluated components; no interpolation','channel':channel,'scenario':scenario,'source_sha256':'c31596a60aaa9a985fa6895708a062eb65ea6c21a77374bd136323afd5577235'}
 def components(self,element,q,energy,source,**kwargs):
  grid=self.ds.q_Ainv.values;indices=np.searchsorted(grid,q)
  if np.any(indices>=len(grid)) or not np.array_equal(grid[indices],q): raise ValueError('Frozen factors require exact source q coordinates; no interpolation')
  e=12000 if self.scenario=='ideal_fixed_nonBr' and element!='Br' else float(energy)*1000
  row=self.ds.sel(source=self.channel,element=element,energy_eV=e)
  f0=self.ds.f0.sel(element=element).values[indices]
  return f0,np.full_like(q,float(row.fprime)),np.full_like(q,float(row.fdoubleprime))
 def __call__(self,el,q,e,source,**kwargs):
  a,b,c=self.components(el,q,e,source,**kwargs);return a+b+1j*c

@pytest.fixture(scope='module')
def golden():
 if not ROOT.exists(): pytest.skip('External frozen Phase 2 reference missing; never substitute generated data')
 for line in (ROOT/'SHA256SUMS.txt').read_text().splitlines():
  sha,name=line.split(maxsplit=1);assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==sha
 ds=xr.load_dataset(ROOT/'results/tables/high_precision_four_intensity_closure.nc')
 fac=xr.load_dataset(ROOT/'data/reference/step12_native_xraydb_4_5_8.nc')
 frames=parse_geometry(ROOT/'data/geometries/synthetic_structures_with_variants.xyz')
 geometries={dict(item.split('=',1) for item in f.metadata['title'].split() if '=' in item)['state_id']:f for f in frames}
 yield ds,fac,geometries
 path=Path(__file__).resolve().parents[1]/'results/v2.0/logs/golden_metrics.json'
 path.parent.mkdir(parents=True,exist_ok=True)
 path.write_text(json.dumps({'curves_compared':len(METRICS),'q_values_compared':len(METRICS)*292,'max_absolute_residual_e2':max((m['max_abs'] for m in METRICS),default=0.),'max_nonnull_L2_relative':max((m['relative'] for m in METRICS if m['relative'] is not None),default=0.),'near_zero_curves':sum(m['relative'] is None for m in METRICS),'nonnull_curves':sum(m['relative'] is not None for m in METRICS),'cases':METRICS},indent=2))

@pytest.mark.parametrize('scenario',['realistic_native','ideal_fixed_nonBr'])
@pytest.mark.parametrize('channel',['XrayDB_primary','Henke_Br_swap','NIST_Br_swap'])
@pytest.mark.parametrize('state_index',range(8))
@pytest.mark.parametrize('contrast_index',range(3))
def test_new_four_intensity_vs_frozen_mp65_full_curves(golden,scenario,channel,state_index,contrast_index):
 ds,fac,geometries=golden;sid=str(ds.state_id.values[state_index]);ref=geometries[sid.split('_VAR_')[0]+'_REF_v1'];target=geometries[sid]
 provider=FrozenFactors(fac,channel,scenario);source='XrayDB' if channel=='XrayDB_primary' else channel
 en=float(ds.near_energy_eV.values[contrast_index])/1000;ef=float(ds.far_energy_eV.values[contrast_index])/1000;q=ds.q_Ainv.values
 result=double_difference(ref,target,q,en,ef,source,precision='high',factor_provider=provider)
 expected=ds.D_four_intensity_mp65.sel(scenario=scenario,source=channel,state_id=sid).isel(contrast=contrast_index).values
 actual=result.table.D_e2.to_numpy(dtype=float)
 norm=np.linalg.norm(expected[1:]);res=np.linalg.norm((actual-expected)[1:])
 if norm<1e-8: assert np.max(abs(actual-expected))<=1e-9
 else: assert res/norm<=1e-10
 METRICS.append({'scenario':scenario,'source':channel,'state':sid,'contrast':contrast_index,'max_abs':float(np.max(abs(actual-expected))),'relative':float(res/norm) if norm>=1e-8 else None})
 assert actual[0]==0
 # Independent new-engine pair/class evaluation, distinct from primary four subtraction.
 p=pair_analysis(ref,target,q,en,ef,source,factor_provider=provider)
 np.testing.assert_allclose(p['D_pair_e2'],actual,atol=1e-9,rtol=1e-10)
 expected_classes=ds.D_high_precision_pair_class.sel(scenario=scenario,source=channel,state_id=sid).isel(contrast=contrast_index)
 for ours,old in zip(CLASSES,['Br-Br','Br-nonBr','nonBr-nonBr']):
  np.testing.assert_allclose(p['classes'][ours],expected_classes.sel(pair_class=old),atol=1e-9,rtol=1e-10)

@pytest.mark.parametrize('channel',['XrayDB_primary','Henke_Br_swap','NIST_Br_swap'])
@pytest.mark.parametrize('model',['A','B','C'])
def test_forward_static_frozen_original_float64(golden,channel,model):
 ds,fac,geometries=golden;frame=geometries[model+'_REF_v1'];provider=FrozenFactors(fac,channel,'realistic_native')
 source='XrayDB' if channel=='XrayDB_primary' else channel
 with xr.open_dataset(ROOT/'data/reference/step22_forward_intensity.nc') as original:
  for e in [12000.,13240.,13450.]:
   r=debye_intensity(frame,ds.q_Ainv.values,e/1000,source,factor_provider=provider)
   for field,variable in [('total','intensity'),('self_terms','self_intensity'),('pair_terms','pair_intensity')]:
    np.testing.assert_allclose(getattr(r,field),original[variable].sel(source=channel,model=model,energy_eV=e),atol=1e-9,rtol=1e-12)
