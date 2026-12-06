"""Stage 2 unit and integration checks using declared artificial atomic factors."""

import json
import os
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import block_diag

from atrxl.competing_models import ModelCandidate, alternating_q_holdout, compare_geometry, compare_models, weak_direction
from atrxl.geometry import make_frame
from atrxl.inverse import CartesianMode, InverseForward, Observation, StructuralModel, cartesian_displacement, pair_stretch, refine
from atrxl.model_mismatch import (ElectronicCorrection, GaussianBaseline, InverseConfiguration,
                                  TruthConfiguration, TruthForward, analyze_mismatch)
from atrxl.multi_energy import EnergyTransform, JointForward, MeasurementBudget, shared_reference
from atrxl.stage2_export import analysis_json
from atrxl.validation import CalculationError
from scripts.validate_inverse_stage1 import five_point, ordered_debye


def artificial(element, q, e, source, *, mode):
    is_br = element == "Br"
    return ((26. if is_br else 7.) - q/(2 if is_br else 5) +
            (e-12)*(-3. if is_br else .8) + 1j*(e/25 if is_br else .05))


@pytest.fixture
def example():
    reference = make_frame(["Br", "C", "Br"], [[0., .2, 0], [2., 0, 0], [3., 2., .3]])
    modes = (pair_stretch(reference, 0, 1, name="bond", move="i", lower=-.20, upper=.20),
             cartesian_displacement(reference, (2,), (0., 1., 0.), name="terminal", lower=-.20, upper=.20))
    model = StructuralModel(reference, modes)
    q = np.linspace(.2, 6., 49)
    energies = (12.0, 12.7, 13.45)
    return model, q, energies


def test_shared_reference_rank_and_whitening_from_independent_dense_blocks():
    a = np.array([[-1., 1., 0.], [-1., 0., 1.], [0., -1., 1.]])
    assert np.linalg.matrix_rank(a) == 2
    np.testing.assert_array_equal(shared_reference(3), a[:2])
    t = EnergyTransform(3, 4, contrasts=a)
    expected = np.array([[2., 1., -1.], [1., 2., 1.], [-1., 1., 2.]])
    np.testing.assert_array_equal(t.covariance, expected)
    assert t.rank == 2
    raw = np.arange(12., dtype=float).reshape(3, 4)**1.3
    observed = a @ raw
    z = t.whiten(observed)
    dense = np.kron(expected, np.eye(4))
    residual = observed.ravel()
    np.testing.assert_allclose(np.sum(z*z), residual @ np.linalg.pinv(dense) @ residual, atol=1e-12)
    corrupted = observed.copy()
    corrupted[2, 0] += .1
    with pytest.raises(CalculationError, match="deterministic row identity"):
        t.check_consistency(corrupted)
    with pytest.raises(CalculationError, match="hard constraints"):
        EnergyTransform(3, 4, contrasts=a, covariance=np.ones((3, 3)))
    # The kernel of a common-mode covariance here is the excluded raw common mode.
    contrast_only = np.eye(3) - np.ones((3, 3))/3
    np.testing.assert_allclose(EnergyTransform(3, 4, contrasts=a, covariance=contrast_only).covariance, expected)


def test_q_dependent_covariance_uses_energy_major_order_and_fixed_budget():
    a = shared_reference(3)
    raw_cov = np.array([np.diag([1., 2., 3.]), np.diag([2., 3., 4.])])
    t = EnergyTransform(3, 2, contrasts=a, covariance=raw_cov)
    actual = np.arange(4., dtype=float).reshape(2, 2)
    q_major = actual.T.ravel()
    expected = block_diag(*(a @ c @ a.T for c in raw_cov))
    np.testing.assert_allclose(np.sum(t.whiten(actual)**2), q_major @ np.linalg.solve(expected, q_major))
    np.testing.assert_allclose(MeasurementBudget(total=1).covariance(6)[0], np.eye(6)*6)
    np.testing.assert_allclose(MeasurementBudget(total=2, allocation=(.25, .75)).covariance(2)[0], np.diag([2., 2/3]))
    j = np.stack([np.ones((2, 1))*k for k in range(3)])
    result = t.information(j, [1.], baseline=2.)
    assert result["rms_normalization_q"] == 2
    assert result["relative_information_gain"] == pytest.approx((result["sigma_min"]/2)**2 - 1)


def test_joint_known_and_free_p_with_independent_jacobian(example):
    model, q, energies = example
    a = shared_reference(3)
    theta, p = np.array([.083, -.051]), .42
    reference = model.reference.coordinates_angstrom
    factors = [np.stack([artificial(el, q, e, None, mode=None) for el in model.reference.elements]) for e in energies]

    def independent(values):
        xyz = reference + np.einsum("k,kij->ij", values[:2], np.stack([m.vectors for m in model.modes]))
        result = [values[2]*(ordered_debye(xyz, q, f)-ordered_debye(reference, q, f)) for f in factors]
        return np.asarray(a @ np.stack(result), dtype=float).ravel()

    values = independent(np.r_[theta, p]).reshape(2, -1)
    forward = JointForward(model.reference, q, values, np.array(energies)*1000, energy_unit="eV",
                           contrasts=a, values_are_contrasts=True, factor_provider=artificial)
    np.testing.assert_allclose(forward.jacobian(model, theta, p, free_population=True),
                               five_point(independent, np.r_[theta, p]), atol=2e-7, rtol=0)
    for free in (False, True):
        callbacks = []
        fit = forward.fit(model, population=.6 if free else p, fit_population=free,
                          progress=lambda i, n: callbacks.append((i, n)))
        np.testing.assert_allclose(fit["parameters"], np.r_[theta, p] if free else theta, atol=2e-7, rtol=0)
        assert fit["rms"] < 1e-10 and fit["population"] == pytest.approx(p)
        assert callbacks[-1] == (len(fit["all_starts"]),)*2
        assert fit["energy_information"]["raw_energy_jacobian"].shape == (3, len(q), 3 if free else 2)
        assert "raw_covariance" in json.loads(analysis_json(fit))


def test_joint_consistent_with_single_observation_and_explicit_mask(example):
    model, q, energies = example
    reference = model.reference
    raw = InverseForward(Observation(q, np.zeros(len(q)), "delta_I", (energies[0],)), reference,
                         factor_provider=artificial)
    y = raw.predict(model.geometry([.04, -.07]), .6)
    obs = Observation(q, y, "delta_I", (energies[0],))
    single = InverseForward(obs, reference, factor_provider=artificial)
    joint = JointForward.from_observations([obs], reference, factor_provider=artificial)
    a = refine(single, model, population=.6)
    b = joint.fit(model, population=.6)
    np.testing.assert_allclose(a["parameters"], b["parameters"], atol=1e-12)
    np.testing.assert_allclose(a["prediction"], b["prediction"], atol=1e-12)
    q_extended = [0., .2, 1., 14.]
    feasible = JointForward(reference, q_extended, np.zeros((3, 4)), energies, factor_provider=artificial,
                            q_mask=[True, False, True, True])
    assert list(feasible.q) == [1.]
    np.testing.assert_array_equal(feasible.mask, [False, False, True, False])
    with pytest.raises(CalculationError, match="share"):
        JointForward.from_observations([obs, Observation(q[1:], y[1:], "delta_I", (13.45,))], reference)


def test_geometry_alignment_permutation_and_congruent_multiset_distinction():
    a = make_frame(["Br", "C", "Br", "C"], [[0, 1, 2], [1, 2, 1], [4, 1, 2], [2, -1, 1]])
    xy = a.coordinates_angstrom[[2, 1, 0, 3]] @ np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]]) + 10
    b = make_frame(a.elements, xy)
    match = compare_geometry(a, b)
    assert match["symmetry"] == "equivalent_atom_permutation_and_proper_rotation"
    assert match["equivalent_atom_mapping"] == (2, 1, 0, 3)
    assert np.linalg.det(match["best_alignment"]["rotation"]) == pytest.approx(1.)
    assert compare_geometry(a, b, max_permutations=1)["symmetry"] == "congruence_unresolved_permutation_budget"
    chiral = make_frame(["C", "N", "Br", "O"], [[0, 0, 0], [0, 0, 1], [0, 1, 0], [1, 0, 0]])
    reflection = make_frame(chiral.elements, chiral.coordinates_angstrom*np.array([-1, 1, 1]))
    reflected = compare_geometry(chiral, reflection)
    assert reflected["maximum_pair_multiset_gap_A"] == 0
    assert not reflected["congruent_under_proper_rotation"]


def test_nested_models_holdout_and_weak_direction(example):
    model, q, e = example
    ref = model.reference
    original = InverseForward(Observation(q, np.zeros(len(q)), "D", (e[2], e[0])), ref, factor_provider=artificial)
    y = original.predict(model.geometry([.08, 0.]))
    forward = InverseForward(Observation(q, y, "D", (e[2], e[0])), ref, factor_provider=artificial)
    restricted = StructuralModel(ref, model.modes[:1])
    zero = StructuralModel(ref, ())
    analysis = compare_models(forward, [ModelCandidate("full", model), ModelCandidate("one", restricted),
                                        ModelCandidate("no_change", zero)])
    assert {r["model_id"] for r in analysis["models"] if r["near_best"]} == {"full", "one"}
    assert analysis["models"][-1]["fit"]["success"] is None
    assert analysis["models"][-1]["fit"]["rms"] > 0
    assert alternating_q_holdout(forward, restricted)["holdout"]["rms"] < 1e-10
    result = weak_direction(forward, model, [.08, 0.], [0., 1.], [0., .02])
    assert result[0]["rms"] == 0 and result[1]["rms"] > 0


def test_electronic_mismatch_self_pair_four_intensities_and_null(example):
    model, q, e = example
    q = np.r_[0., q]
    f = TruthForward(model.reference, q, (e[2], e[0]), factor_provider=artificial)
    shift = ElectronicCorrection(.04, .02)
    electronic = f.generate(model, [0., 0.], TruthConfiguration(.5, shift))
    assert electronic.signal[0] != 0
    reference = model.reference.coordinates_angstrom
    independent = []
    for state in electronic.details["intensities"]:
        energy = state["energy_keV"]
        components = np.stack([artificial(el, q, energy, "", mode="") for el in model.reference.elements])
        on = components.copy()
        on[[0, 2]] += shift.at(energy)
        actual = state["excited"]
        full = ordered_debye(reference, q, on)
        self_terms = np.sum(on.real**2+on.imag**2, axis=0)
        np.testing.assert_allclose(actual.self_terms, self_terms, atol=2e-12, rtol=0)
        np.testing.assert_allclose(actual.pair_terms, full-self_terms, atol=2e-12, rtol=0)
        independent.append(.5*(full-ordered_debye(reference, q, components)))
    np.testing.assert_allclose(electronic.signal, independent[0]-independent[1], atol=2e-12, rtol=0)
    null = f.generate(model, [.1, .05], TruthConfiguration(0.))
    np.testing.assert_array_equal(null.signal, 0.)
    result = analyze_mismatch(null, model, InverseConfiguration(), factor_provider=artificial)
    assert result["fit"]["rms"] == 0 and result["zero_signal"]
    assert result["maximum_absolute_parameter_bias_A"] == .1


def test_missing_mode_couples_geometry_and_incompatible_modes_are_not_subtracted(example):
    model, q, e = example
    f = TruthForward(model.reference, q, (e[2], e[0]), factor_provider=artificial)
    extra = cartesian_displacement(model.reference, [0], [0., 0., 1.], name="omitted", lower=-.15, upper=.15)
    t = f.generate(model, [.08, -.05], TruthConfiguration(additive=GaussianBaseline(.05)),
                   omitted_modes=[(extra, .10)])
    assert np.count_nonzero(compare_geometry(model.geometry([.08, -.05]), t.geometry)["indexwise_pair_delta_A"]) == 2
    reversed_mode = CartesianMode("bond", -model.modes[0].vectors, -.20, .20)
    alternate = StructuralModel(model.reference, (reversed_mode,))
    result = analyze_mismatch(t, alternate, residual_cut=2., bias_cut_A=.001, factor_provider=artificial)
    assert result["shared_parameter_bias"] == {}
    assert result["geometry_comparison"]["maximum_pair_multiset_gap_A"] > 0


def test_frozen_stage2_end_to_end():
    from scripts.validate_advanced_stage2 import run
    root = os.environ.get("ATRXL_PHASE3_STEP37_DIR")
    if not root:
        pytest.skip("Set ATRXL_PHASE3_STEP37_DIR to the original extracted Step 3.7 bundle")
    result = run(Path(root))
    assert [result["steps"]["3.5"]["records"], result["steps"]["3.6"]["fits"],
            result["steps"]["3.7"]["cases"]] == [1680, 77, 23]


def test_double_difference_equivalence_and_joint_weighted_holdout(example):
    model, q, e = example
    ref = model.reference
    t = model.geometry([.08, -.06])
    single = InverseForward(Observation(q, np.zeros(len(q)), "D", (e[2], e[0])),
                            ref, factor_provider=artificial)
    y = single.predict(t, .7)
    single = InverseForward(Observation(q, y, "D", (e[2], e[0])), ref, factor_provider=artificial)
    blocks = np.array([np.diag([1.+x, 2.+x]) for x in q])
    joint = JointForward(ref, q, y[None, :], (e[0], e[2]), contrasts=shared_reference(2),
                         values_are_contrasts=True, covariance=blocks, factor_provider=artificial)
    np.testing.assert_allclose(joint.predict(t, .7), y, rtol=0, atol=1e-12)
    a = refine(single, model, population=.7)
    b = joint.fit(model, population=.7)
    np.testing.assert_allclose(a["parameters"], b["parameters"], rtol=0, atol=1e-10)
    validation = alternating_q_holdout(joint, model, population=.7)
    assert validation["train"]["rms"] < 1e-10 and validation["holdout"]["rms"] < 1e-10
    with pytest.raises(CalculationError, match="sum to zero"):
        EnergyTransform(2, len(q), contrasts=[[1., 1.]])
