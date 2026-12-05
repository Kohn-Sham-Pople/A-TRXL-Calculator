import numpy as np
import pytest
from atrxl.geometry import make_frame
from atrxl.difference import double_difference
from atrxl.inverse import (Observation, CartesianMode, StructuralModel, pair_stretch,
                           InverseForward, candidate_search, refine, diagnostics)
from atrxl.validation import CalculationError

def provider(el,q,energy,source,*,mode):
    # Deliberately artificial factors, not native XrayDB validation.
    return (np.full_like(q,30. if el=='Br' else 6.) + (energy-12.)*(2 if el=='Br' else .01)
            + 1j*np.full_like(q,.4 if el=='Br' else .01))

@pytest.fixture
def setup():
    ref=make_frame(['Br','Br'],[[-1.15,0,0],[1.15,0,0]])
    model=StructuralModel(ref,(pair_stretch(ref,0,1,name='BB',lower=-.2,upper=.2),))
    q=np.arange(.2,6.001,.02)
    result=double_difference(ref,model.geometry([.1]),q,13.45,12.,factor_provider=provider)
    obs=Observation.from_difference(result,ref)
    return ref,model,obs,InverseForward(obs,ref,factor_provider=provider)

def test_recovery(setup):
    ref,model,obs,fwd=setup
    fit=refine(fwd,model,starts=[[0.],[-.1],[.15]])
    assert fit['success']
    assert abs(fit['parameters'][0]-.1)<1e-8
    assert fit['rms']<1e-8
    assert fit['diagnostics']['rank']==1

def test_population(setup):
    ref,model,obs,fwd=setup
    y=fwd.predict(model.geometry([.1]),.2)
    obs2=Observation(obs.q,y,'D',obs.energy_keV)
    fwd2=InverseForward(obs2,ref,factor_provider=provider)
    fit=refine(fwd2,model,population=.5,fit_population=True)
    np.testing.assert_allclose(fit['parameters'],[.1,.2],atol=1e-6)
    assert fit['diagnostics']['rank']==2

def test_analytic_derivative(setup):
    ref,model,obs,fwd=setup
    h=1e-4
    fun=lambda x:fwd.predict(model.geometry([x]),.3)
    fd=(-fun(.08+2*h)+8*fun(.08+h)-8*fun(.08-h)+fun(.08-2*h))/(12*h)
    np.testing.assert_allclose(fwd.jacobian(model,[.08],.3)[:,0],fd,rtol=1e-5,atol=1e-7)

def test_zero_population(setup):
    ref,model,obs,fwd=setup
    assert np.all(fwd.predict(model.geometry([.1]),0)==0)
    assert diagnostics(fwd.jacobian(model,[.1],0),model.scales)['rank']==0
    assert diagnostics(fwd.jacobian(model,[0.],1,free_population=True),[.1,1])['rank']==1

def test_candidates(setup):
    ref,model,obs,fwd=setup
    from dataclasses import replace
    candidates=[replace(model.geometry([v]),frame_id=str(v)) for v in [-.1,0,.1]]
    ranked=candidate_search(fwd,candidates)
    assert ranked[0]['frame_id']=='0.1'
    assert ranked[0]['rms']<1e-10

def test_single_energy(setup):
    ref,model,obs,fwd=setup
    result=double_difference(ref,model.geometry([.1]),obs.q,13.45,12.,factor_provider=provider)
    single=Observation.from_difference(result,ref,kind='far')
    pred=InverseForward(single,ref,factor_provider=provider)
    fit=refine(pred,model,starts=[[0.]])
    assert abs(fit['parameters'][0]-.1)<1e-8

def test_underdetermined_svd():
    d=diagnostics([[1,2,3]],[1,1,1])
    assert d['rank']==1 and np.isinf(d['condition_number'])
    assert d['right_singular_vectors'].shape==(3,3)
    assert d['singular_values'].shape==(3,)

def test_csv_and_q0():
    obs=Observation.from_csv('q_Ainv,D_e2\n0,0\n1,2\n2,3\n',kind='D',
                              energy_keV=(13.45,12),source='XrayDB')
    assert obs.q.tolist()==[1,2]
    with pytest.raises(CalculationError):
        Observation([1,1],[0,0],'D',(13.45,12))

def test_bounds_and_coupling():
    ref=make_frame(['Br','C','C','Br'],[[-2,-1,0],[-.75,0,0],[.75,0,0],[2,1,0]])
    model=StructuralModel(ref,(pair_stretch(ref,0,3,name='BB',lower=-.1,upper=.1),
                              pair_stretch(ref,0,1,name='BC',lower=-.1,upper=.1,move='i')))
    x=model.geometry([.04,.02]).coordinates_angstrom
    assert not np.isclose(np.linalg.norm(x[0]-x[2]),np.linalg.norm(ref.coordinates_angstrom[0]-ref.coordinates_angstrom[2]))
    with pytest.raises(CalculationError):
        model.geometry([.2,0])
