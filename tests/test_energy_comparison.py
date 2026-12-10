"""Automatic energy combinations and covariance-aware comparison invariants."""
from dataclasses import replace

import numpy as np
import pytest

from atrxl.energy_comparison import combination_counts, compare_energy_subsets, comparison_summary, model_metadata
from atrxl.inverse import StructuralModel, pair_stretch
from atrxl.inverse_ui_inputs import synthetic_run
from atrxl.multi_energy import shared_reference
from atrxl.stage2_export import analysis_json


@pytest.mark.parametrize("count,expected", [(4, [4, 6, 4, 1]), (6, [6, 15, 20, 15, 6, 1]),
                                            (10, [10, 45, 120, 210, 252, 210, 120, 45, 10, 1])])
def test_combination_counts(count, expected):
    assert list(combination_counts(count, range(count, 0, -1)).values()) == expected
    assert sum(expected) == 2**count - 1


@pytest.mark.parametrize("covariance_kind", ["unit", "provided", "q dependent"])
def test_reference_basis_preserves_objective_and_local_identifiability(covariance_kind):
    dataset = synthetic_run()
    selected = [0, 2, 4, 5]
    count = len(dataset.energies)
    q = dataset.q
    unscaled = np.diag(np.linspace(0.8, 2.2, count)) + .2
    if covariance_kind == "unit":
        covariance = None
    elif covariance_kind == "provided":
        covariance = unscaled
    else:
        covariance = unscaled[None, :, :] * np.linspace(.7, 1.7, len(q))[:, None, None]
    dataset = replace(dataset, covariance=covariance)
    ref = dataset.reference
    model = StructuralModel(ref, [pair_stretch(ref, 0, 1, name="Stretch", lower=-.2, upper=.2)])
    position = [.073]
    population = .79
    values = []
    for matrix in (shared_reference(4), shared_reference(4, reference=3),
                   np.diff(np.eye(4), axis=0)):
        forward = dataset.joint(selected=selected, contrasts=matrix)
        residual = forward._fit_transform(forward.predict(model.geometry(position), population) - forward.obs.y)
        jacobian = forward.raw_jacobian(model, position, population, free_population=True)
        info = forward.transform.information(jacobian, [.1, .2])
        values.append((residual @ residual, info["rank"], info["singular_values"], info["condition_number"]))
    for actual in values[1:]:
        assert actual[1] == values[0][1] == 2
        for actual_value, expected in zip((actual[0], actual[2], actual[3]), (values[0][0], values[0][2], values[0][3])):
            np.testing.assert_allclose(actual_value, expected, rtol=1e-10, atol=1e-12)


def test_every_combination_reports_progress_and_failed_fit():
    dataset = synthetic_run()
    ref = dataset.reference
    model = StructuralModel(ref, [pair_stretch(ref, 0, 1, name="Stretch", lower=-.2, upper=.2)])
    unit = len(ref.elements)**2 * len(dataset.q)
    calls = []
    result = compare_energy_subsets(dataset, model, [5, 0, 3], [2, 1], unit,
                                    {"population": .65, "starts": [[.035]]},
                                    progress=lambda i, n: calls.append((i, n)))
    runs = result["runs"]
    assert calls == [(i, 6) for i in range(1, 7)]
    assert [r["status"] for r in runs] == ["completed"] * 3 + ["failed"] * 3
    assert all("configured per-fit limit" in r["error"] for r in runs[3:])
    assert all("configured per-fit limit" in r["Error"] for r in comparison_summary(runs)[3:])
    assert analysis_json(result)


def test_comparison_preserves_provided_covariance_and_full_model():
    dataset = synthetic_run()
    ref = dataset.reference
    covariance = np.diag(np.arange(1, 7, dtype=float))
    dataset = replace(dataset, covariance=covariance)
    modes = [pair_stretch(ref, 0, 1, name="Stretch", move="j", lower=-.16, upper=.19, initial=.02, scale=.11),
             pair_stretch(ref, 0, 1, name="Fixed", move="i", lower=.01, upper=.01, initial=.01, fixed=True)]
    model = StructuralModel(ref, modes)
    settings = {"population": .55, "fit_population": True, "population_scale": .23}
    assert model_metadata(model, settings)["parameter_registry"] == [mode.record() for mode in modes]
    result = compare_energy_subsets(dataset, model, [5, 0, 3], [3], 2_000_000,
                                   {**settings, "starts": [[.02, .55], [.05, .68]]})
    run = result["runs"][0]
    assert result["raw_covariance_provided"]
    np.testing.assert_array_equal(run["provenance"]["raw_covariance"], np.diag([1., 4., 6.]))
    np.testing.assert_array_equal(run["provenance"]["transformed_covariance"], [[5, 1], [1, 7]])
    assert run["fit"]["parameter_registry"][:-1] == [mode.record() for mode in modes]
    assert run["fit"]["parameter_registry"][-1]["scale"] == .23
    assert comparison_summary([run])[0]["Fixed (Å)"] == .01


def test_json_summary_distinguishes_infinite_and_undefined_condition():
    dataset = synthetic_run()
    ref = dataset.reference
    fixed = pair_stretch(ref, 0, 1, name="Fixed", lower=0, upper=0, initial=0, fixed=True)
    model = StructuralModel(ref, [fixed])
    fixed_result = compare_energy_subsets(dataset, model, [0, 5], [2], 2_000_000,
                                         {"population": .5, "starts": [[]]})
    deficient_result = compare_energy_subsets(dataset, model, [0, 5], [2], 2_000_000,
                                          {"fit_population": True, "starts": [[.5]]})
    summary = comparison_summary(fixed_result["runs"] + deficient_result["runs"])
    assert [row["Condition status"] for row in summary] == ["undefined", "infinite"]
    assert [row["Rank deficient"] for row in summary] == [False, True]
    assert '"Condition status": "infinite"' in analysis_json(summary)
