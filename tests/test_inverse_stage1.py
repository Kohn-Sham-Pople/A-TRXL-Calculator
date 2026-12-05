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


def test_molecular_workspace_payload_masks_only_declared_rows():
    from atrxl.molecular_results import evaluate
    ref = make_frame(["C", "O"], [[0, 0, 0], [1.5, 0, 0]])
    target = make_frame(["C", "O"], [[0, 0, 0], [1.6, 0, 0]])
    q = np.array([0., .1, .2, .4])
    workspace = evaluate(ref, target, q, .54, .35, "XrayDB", "Extended", "standard", True, "O", [])
    obs = Observation.from_molecular_result(workspace, ref)
    assert obs.origin == "molecular_workspace" and obs.precision == "standard"
    assert obs.reference_fingerprint == ref.fingerprint and obs.q0_signal == 0
    assert obs.q.tolist() == [.1, .2]
    assert "target" not in vars(obs)
    with pytest.raises(CalculationError, match="Reference geometry"):
        Observation.from_molecular_result(workspace, target)
    workspace["table"].loc[2, "D_e2"] = np.nan
    with pytest.raises(CalculationError, match="nonfinite"):
        Observation.from_molecular_result(workspace, ref)


@pytest.mark.parametrize("options,match", [
    ({"source": "unknown"}, "source"),
    ({"units": "percent"}, "normalization"),
    ({"energy_keV": (12., 12.)}, "distinct"),
    ({"energy_keV": (.2, .3)}, "backscattering"),
    ({"precision": ""}, "precision"),
])
def test_observation_validation(options, match):
    arguments = {"q": [.3, .4], "y": [0, 0], "kind": "D", "energy_keV": (13.45, 12.)}
    with pytest.raises(CalculationError, match=match):
        Observation(**(arguments | options))


def test_explicit_csv_energy_units_and_reference():
    ref = make_frame(["Br", "Br"], [[0., 0, 0], [2.3, 0, 0]])
    csv = "q_Ainv,delta_I_e2\n0,0\n0.2,1.2\n0.24,0.3\n"
    obs = Observation.from_csv(csv, kind="delta_I", source="XrayDB",
                               energy_eV=(12000,), precision="mp65-derived",
                               reference_fingerprint=ref.fingerprint)
    assert obs.energy_keV == (12.,) and obs.q0_signal == 0. and obs.precision == "mp65-derived"
    wrong_ref = make_frame(["Br", "Br"], [[0., 0, 0], [2.4, 0, 0]])
    with pytest.raises(CalculationError, match="fingerprint"):
        InverseForward(obs, wrong_ref)
    with pytest.raises(CalculationError, match="exactly one"):
        Observation.from_csv(csv, kind="delta_I", source="XrayDB", energy_eV=(12000,), energy_keV=(12.,))
    with pytest.raises(CalculationError, match="CSV requires"):
        Observation.from_csv(csv, kind="D", source="XrayDB", energy_keV=(13.45, 12.))
    with pytest.raises(CalculationError, match="header"):
        Observation.from_csv("q_Ainv,D_e2\n0.2,3,4", kind="D", source="XrayDB", energy_keV=(13.45, 12.))
    with pytest.raises(CalculationError, match="duplicate"):
        Observation.from_csv("q_Ainv,q_Ainv,D_e2\n.2,.2,0", kind="D", source="XrayDB", energy_keV=(13.45, 12.))


def test_modes_fixed_status_translation_degeneracy_and_collision():
    from atrxl.inverse import cartesian_displacement
    ref = make_frame(["Br", "C", "Br"], [[0, 0, 0], [2, 0, 0], [4., 0, 0]])
    original = ref.coordinates_angstrom.copy()
    atomic = cartesian_displacement(ref, [1], [0, 2., 0], name="atomic", lower=.03, upper=.03, initial=.03, fixed=True)
    group = cartesian_displacement(ref, [0, 1, 2], [0, 1., 0], name="translation", lower=-.05, upper=.05)
    nb = pair_stretch(ref, 0, 2, name="nonbonded", lower=-.1, upper=.1, nonbonded=True)
    model = StructuralModel(ref, (atomic, group, nb))
    np.testing.assert_allclose(model.geometry([.02, 0]).coordinates_angstrom[:, 1], [.02, .05, .02])
    np.testing.assert_array_equal(ref.coordinates_angstrom, original)
    assert atomic.record()["affected_atoms"] == (1,) and nb.parameter_type == "nonbonded_distance"
    assert model.names == ("translation", "nonbonded")
    obs = Observation([.2, .4, 1.], [1., 0, 0], "D", (13.45, 12.))
    forward = InverseForward(obs, ref, factor_provider=provider)
    np.testing.assert_array_equal(forward.jacobian(model, [.02, 0])[:, 0], 0.)
    assert diagnostics(forward.jacobian(model, [.02, 0]), model.scales)["rank"] == 1
    with pytest.raises(CalculationError, match="certify"):
        StructuralModel(ref, (pair_stretch(ref, 0, 1, name="unsafe", lower=-2, upper=0),))
    with pytest.raises(CalculationError, match="initial"):
        CartesianMode("bad", atomic.vectors, 1, 0)


def test_candidate_explicit_mapping_ties_and_zero_template():
    from dataclasses import replace
    from atrxl.inverse import synthetic_observation
    ref = make_frame(["C", "Br", "C"], [[0, 0, 0], [2, 0, 0], [4., 0, 0]])
    target = make_frame(["C", "Br", "C"], [[0, 0, 0], [2.12, 0, 0], [4., 0, 0]])
    swapped = make_frame(["C", "C", "Br"], target.coordinates_angstrom[[2, 0, 1]])
    q = [.2, 1., 2., 4.]
    obs = synthetic_observation(ref, target, q, kind="D", energy_keV=(13.45, 12.),
                                factor_provider=provider, population=.31)
    forward = InverseForward(obs, ref, factor_provider=provider)
    with pytest.raises(CalculationError, match="order"):
        candidate_search(forward, [swapped])
    with pytest.raises(CalculationError, match="bijection"):
        candidate_search(forward, [swapped], mappings={swapped.frame_id: [1, 1, 0]})
    other = replace(target, frame_id="equivalent")
    rows = candidate_search(forward, [swapped, other, ref], fit_population=True,
                            mappings={swapped.frame_id: [1, 2, 0]})
    assert rows[0]["tied_best_ids"] == (swapped.frame_id, other.frame_id)
    assert rows[0]["rank"] == rows[1]["rank"] == 1
    assert rows[0]["population"] == pytest.approx(.31)
    assert rows[2]["population"] is None and not rows[2]["population_identifiable_for_candidate"]
    np.testing.assert_array_equal(rows[0]["geometry"].coordinates_angstrom, target.coordinates_angstrom)
    with pytest.raises(CalculationError, match="workload"):
        candidate_search(forward, [ref], max_work=1)


@pytest.mark.parametrize("kind,energies", [("D", (13.45, 12.)), ("delta_I", (12.,)), ("D", (12., 13.45))])
def test_independent_ordered_debye_and_augmented_jacobian(kind, energies):
    from scripts.validate_inverse_stage1 import five_point, mixture_curves
    ref = make_frame(["C", "Br", "O"], [[0, .4, 0], [2., 0, .2], [2.2, 2., 0]])
    modes = (pair_stretch(ref, 0, 1, name="bond", lower=-.2, upper=.2),
             pair_stretch(ref, 0, 2, name="nonbonded", lower=-.15, upper=.15, nonbonded=True))
    model = StructuralModel(ref, modes)
    q = np.linspace(.2, 6., 30)
    obs = Observation(q, np.zeros(len(q)), kind, energies)
    forward = InverseForward(obs, ref, factor_provider=provider)
    f = [np.stack([provider(el, q, energy, "XrayDB", mode=obs.mode) for el in ref.elements])
         for energy in energies]
    coords = ref.coordinates_angstrom
    basis = np.stack([mode.vectors for mode in modes])

    def independent(x):
        return mixture_curves(coords, coords + np.einsum("k,kij->ij", x[:2], basis), q, f[0],
                              x[-1], f[1] if len(f) == 2 else None)

    at = np.array([.08, -.026, .43])
    np.testing.assert_allclose(forward.predict(model.geometry(at[:2]), at[-1]), independent(at),
                               atol=2e-12, rtol=0)
    np.testing.assert_allclose(forward.jacobian(model, at[:2], at[-1], free_population=True),
                               five_point(independent, at), rtol=0, atol=2e-7)


def test_svd_reconstruction_rank_sensitivity_and_null_vectors():
    j = np.array([[1., 2., 0.], [0., 1e-9, 0.]])
    d = diagnostics(j, [0.1, 1., 1.])
    u, s, vt = d["left_singular_vectors"], d["singular_values"], d["right_singular_vectors"]
    k = min(j.shape)
    np.testing.assert_allclose((u[:, :k] * s[:k]) @ vt[:k], d["scaled_jacobian"], atol=1e-14)
    assert d["rank_sensitivity"][1e-12] == 2 and d["rank_sensitivity"][1e-8] == 1
    assert np.isnan(d["column_cosine"][0, 2])
    np.testing.assert_allclose(d["scaled_jacobian"] @ d["null_directions"].T, 0, atol=1e-10)


def test_zero_signal_fits_remain_uninformative_and_multistart_is_repeatable(setup):
    ref, model, obs, _ = setup
    forward = InverseForward(Observation(obs.q, np.zeros_like(obs.q), "D", obs.energy_keV), ref,
                             factor_provider=provider)
    one = refine(forward, model, population=0)
    two = refine(forward, model, population=0)
    assert one["success"] and one["zero_signal"]
    assert one["diagnostics"]["rank"] == 0 and one["scientific_classification"] == "uninformative_zero_signal"
    assert one["distinct_near_equivalent_start_indices"]
    for x, y in zip(one["all_starts"], two["all_starts"]):
        np.testing.assert_array_equal(x["parameters"], y["parameters"])
        assert x["nfev"] == y["nfev"] and x["rms"] == y["rms"]


def test_reference_and_factors_are_evaluated_once(setup, monkeypatch):
    from atrxl import inverse
    ref, model, obs, _ = setup
    calls = []
    debye = inverse.debye_intensity

    def counted(frame, q, energy, *args, **kwargs):
        calls.append((frame.frame_id, energy))
        return debye(frame, q, energy, *args, **kwargs)

    factor_calls = []

    def factors(el, q, energy, *args, **kwargs):
        factor_calls.append((el, energy))
        return provider(el, q, energy, *args, **kwargs)

    monkeypatch.setattr(inverse, "debye_intensity", counted)
    forward = InverseForward(obs, ref, factor_provider=factors)
    frame = model.geometry([.1])
    np.testing.assert_array_equal(forward.predict(frame), obs.y)
    forward.jacobian(model, [.1], .3)
    assert factor_calls == [("Br", 13.45), ("Br", 12.)]
    assert calls == [(ref.frame_id, 13.45), (ref.frame_id, 12.), (frame.frame_id, 13.45), (frame.frame_id, 12.)]


def test_reference_specific_source_and_single_energy_wider_domain():
    from atrxl.inverse import synthetic_observation
    ref = make_frame(["N", "O"], [[0, 0, 0], [1.4, 0, 0]])
    excited = make_frame(["N", "O"], [[0, 0, 0], [1.5, 0, 0]])
    obs = synthetic_observation(ref, excited, [0, .1, .2], kind="delta_I", energy_keV=(.54,))
    assert obs.q0_signal == 0 and obs.q.tolist() == [.1, .2]
    assert np.any(obs.y != 0)
    outside_source = Observation([.2], [0.], "delta_I", (10000.,))
    with pytest.raises(CalculationError, match="no extrapolation"):
        InverseForward(outside_source, ref)


def test_external_frozen_phase3_recovery_and_svd():
    import os
    from pathlib import Path
    from scripts.validate_inverse_stage1 import run_benchmark

    original = os.environ.get("ATRXL_PHASE3_STEP34_DIR")
    if not original:
        pytest.skip("Set ATRXL_PHASE3_STEP34_DIR to the original extracted Step 3.4 bundle")
    result = run_benchmark(Path(original))
    assert result["status"] == "PASS" and result["counts"]["svd_evaluations"] == 56
