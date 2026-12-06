"""Reproduce Step 3.5–3.7 using immutable inputs; write validation summaries only."""

import argparse
from collections import Counter
from hashlib import file_digest
from importlib.metadata import version
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from atrxl.competing_models import (ModelCandidate, alternating_q_holdout, compare_geometry,
                                    compare_models, source_sensitivity, weak_direction)
from atrxl.inverse import CartesianMode, InverseForward, Observation, StructuralModel
from atrxl.model_mismatch import (ElectronicCorrection, GaussianBaseline, InverseConfiguration,
                                  TruthConfiguration, TruthForward, analyze_mismatch, inverse_context)
from atrxl.multi_energy import EnergyTransform, JointForward, MeasurementBudget, shared_reference
from scripts.validate_inverse_stage1 import (FILES, TRUTH, TRUTH_SHA, models_from_registry, ordered_debye, verify)

SOURCES = ("XrayDB_primary", "Henke_Br_swap", "NIST_Br_swap")
SCENARIOS = ("realistic_native", "ideal_fixed_nonBr")
ENERGIES = (12000., 12400.5, 12799.85, 12999.525, 13240., 13450.)
CONTRAST = "13450-12000"
PAIR = (13.45, 12.)
STEP37_MANIFEST_SHA = "88d0c25dc03a10d70eca3700060389f147ef1864304a29be14cc4d9313e4aaa2"


def json_file(root, filename):
    return json.loads((root / filename).read_text(encoding="utf-8"))


def load_dataset(path):
    return xr.load_dataset(path, engine="scipy")


def source_id(source):
    return "XrayDB" if source == SOURCES[0] else source


class ArchivedFactors:
    """Look up exact frozen q/E knots (including explicit non-Br energy freeze)."""

    def __init__(self, factors, source, scenario):
        self.grid = factors.q_Ainv.values
        self.source = source_id(source)
        selection = factors.sel(source=source)
        self.f0 = {str(el): selection.f0.sel(element=el).values for el in selection.element.values}
        self.anomalous = {}
        for e in ENERGIES:
            for el in self.f0:
                use = ENERGIES[0] if scenario == "ideal_fixed_nonBr" and el != "Br" else e
                row = selection.sel(energy_eV=use, element=el)
                self.anomalous[el, e/1000] = (float(row.fprime), float(row.fdoubleprime))
        self.metadata = {"frozen_factor_sha256": FILES["data/frozen/step12_native_xraydb_4_5_8.nc"],
                         "source": source, "scenario": scenario}

    def _indices(self, q):
        indices = np.searchsorted(self.grid, q)
        if np.any(indices >= len(self.grid)) or not np.array_equal(self.grid[indices], q):
            raise ValueError("Frozen q knots must agree exactly")
        return indices

    def __call__(self, element, q, energy, source, *, mode):
        if source != self.source or mode != "Default":
            raise ValueError("Frozen source policy mismatch")
        fp, fpp = self.anomalous[element, energy]
        return self.f0[element][self._indices(q)] + fp + 1j*fpp

    def independent(self, elements, q, energy, br_shift=0j):
        indices = self._indices(q)
        values = []
        for el in elements:
            fp, fpp = self.anomalous[el, energy]
            shift = np.clongdouble(br_shift if el == "Br" else 0j)
            values.append(self.f0[el][indices].astype(np.longdouble) +
                          np.longdouble(fp) + np.clongdouble(1j)*np.longdouble(fpp) + shift)
        return np.stack(values)


def check(errors, key, actual, archive, limit):
    discrepancy = float(np.max(np.abs(np.asarray(actual) - np.asarray(archive))))
    if not discrepancy < limit:
        raise AssertionError((key, discrepancy, limit))
    errors[key] = max(errors.get(key, 0.), discrepancy)


def coordinates(row, model):
    return np.array([row["parameters_A"][key] for key in model.names])


def original_inputs(root):
    with (root / "SHA256SUMS.txt").open("rb") as stream:
        assert file_digest(stream, "sha256").hexdigest() == STEP37_MANIFEST_SHA
    hashes = {filename: checksum for checksum, filename in
              (line.split(maxsplit=1) for line in (root / "SHA256SUMS.txt").read_text().splitlines())}
    verify(root, hashes)
    verify(root, {**{k: v for k, v in FILES.items() if k.startswith("data/frozen/")}, TRUTH: TRUTH_SHA})
    return hashes


def section35(root, models, truth, q, providers, observations):
    path = root / "results"
    rows = json_file(path, "energy_number_diagnostics_step35.json")
    matrices = load_dataset(path / "contrast_matrix_step35.nc")
    for name in matrices.energy_set.values:
        group = next(r for r in rows if r["set"] == name and r["method"] == "contrast")
        count = len(group["energy_eV"])
        frozen = matrices.sel(energy_set=name)
        np.testing.assert_array_equal(frozen.frozen_grid_energy_eV.values[:count], group["energy_eV"])
        b = shared_reference(count)
        transform = EnergyTransform(count, count, contrasts=b)
        w = transform.whiten(b)
        np.testing.assert_array_equal(b, frozen.shared_reference_B.values[:count-1, :count])
        np.testing.assert_allclose(w, frozen.unit_variance_whitened_W.values[:count-1, :count], atol=2e-14, rtol=0)
        np.testing.assert_allclose(w.T @ w, frozen.whitened_energy_projection_P.values[:count, :count], atol=2e-14, rtol=0)
    groups = {}
    for row in rows:
        groups.setdefault((row["case_id"], row["source"], row["scenario"]), []).append(row)
    errors, counts, anchors = {}, Counter(), {}
    energy_keV = tuple(e/1000 for e in ENERGIES)
    with np.load(path / "energy_sweep_raw_jacobians_step35.npz", allow_pickle=False) as saved:
        for key, group in groups.items():
            case_id, source, scenario = key
            case = truth[case_id]
            model = models[case["model"]]
            p = case["excitation_fraction"]
            provider = providers[source, scenario]
            forward = JointForward(model.reference, q, np.zeros((len(ENERGIES), len(q))), ENERGIES,
                                   energy_unit="eV", source=source_id(source), mode="Default", factor_provider=provider)
            theta = coordinates(case, model)
            frame = model.geometry(theta)
            response = p * forward.raw_response(frame)
            raw = forward.raw_jacobian(model, theta, p, free_population=True)
            archive = "__".join(key)
            check(errors, "raw_delta_I_e2", response, saved[archive + "__DeltaI"], 2e-11)
            check(errors, "raw_structure_jacobian", raw[:, :, :-1], saved[archive + "__J_struct"], 5e-10)
            check(errors, "raw_population_jacobian", raw[:, :, -1], saved[archive + "__J_p"], 2e-11)
            if p == 0:
                assert not np.any(response) and not np.any(raw[:, :, :-1])
            reference = model.reference.coordinates_angstrom
            for i, e in enumerate(energy_keV):
                f = provider.independent(model.reference.elements, q, e)
                off = ordered_debye(reference, q, f)
                on = (np.longdouble(1)-p)*off + np.longdouble(p)*ordered_debye(frame.coordinates_angstrom, q, f)
                check(errors, "independent_ordered_delta_I_e2", response[i], on-off, 2e-11)
                counts["ordered_intensities"] += 2
            for contrast in ("13450-12000", "13240-12000", "13450-13240"):
                near, far = map(float, contrast.split("-"))
                archived = observations.D_four.sel(case=case_id, source=source, scenario=scenario,
                                                      contrast=contrast).values[1:]
                check(errors, "mp65_D_closure_e2", response[ENERGIES.index(near)]-response[ENERGIES.index(far)],
                      archived, 8e-12)
            for expected in group:
                selection = [ENERGIES.index(e) for e in expected["energy_eV"]]
                m = len(selection)
                contrasts = shared_reference(m) if expected["method"] == "contrast" else None
                equal = EnergyTransform(m, len(q), contrasts=contrasts)
                fixed = EnergyTransform(m, len(q), contrasts=contrasts, budget=MeasurementBudget(total=1.))
                augmented = expected["param_mode"] == "free_p"
                j = raw[selection] if augmented else raw[selection, :, :-1]
                scales = np.r_[model.scales, 1.] if augmented else model.scales
                result = equal.information(j, scales)
                fair = fixed.information(j, scales)
                sv = result["singular_values"]
                check(errors, "equal_singular_values", sv, expected["singular_values_equal_per_energy_e2"], 2e-11)
                check(errors, "fixed_budget_sigma_min", fair["sigma_min"], expected["sigma_min_fixed_total_budget"], 2e-11)
                if expected["sigma_max_equal"] < 1e-13:
                    # Frozen dense whitening leaks roundoff in some analytically zero contrasts.
                    assert sv[0] < 1e-13
                    if result["rank"] != expected["rank"]:
                        assert (case["model"], scenario, expected["method"], result["rank"]) == (
                            "A", "ideal_fixed_nonBr", "contrast", 0)
                        counts["roundoff_only_rank_differences"] += 1
                else:
                    assert result["rank"] == expected["rank"]
                    if expected["condition_equal_per_energy"] is not None:
                        cond = expected["condition_equal_per_energy"]
                        check(errors, "relative_condition_difference", result["condition_number"]/cond, 1., 1e-5)
                assert result["independent_contrasts"] == expected["n_contrasts"]
                if contrasts is not None:
                    check(errors, "shared_reference_covariance", equal.covariance, np.eye(m-1)+1, 1e-14)
                    probe = np.zeros((m-1, len(q)))
                    probe[:, :m-1] = np.eye(m-1)
                    w = equal.whiten(probe)[:, :m-1]
                    check(errors, "whitening_identity", w @ equal.covariance @ w.T, np.eye(m-1), 2e-14)
                if (key == ("C_COMPOSITE_P1", SOURCES[0], SCENARIOS[0]) and not augmented
                        and expected["method"] == "contrast"):
                    anchors[expected["set"]] = {"equal_sigma_min": result["sigma_min"], "fixed_sigma_min": fair["sigma_min"]}
                counts["records"] += 1
    assert len(groups) == 84 and counts["records"] == 1680
    return {**counts, "states_source_scenarios": len(groups), "anchors": anchors, "max_errors": errors}


def contrast_context(model, q, observed, provider):
    return InverseForward(Observation(q, observed, "D", PAIR, provider.source, "Default", origin="frozen",
                                      precision="frozen reference"), model.reference, factor_provider=provider)


def starts36(model):
    patterns = {
        0: [[]], 1: [[-.12], [0.], [.12], [-.055], [.055]],
        2: [[0., 0.], [.09, -.07], [-.09, .07], [.08, .09], [-.08, -.09]],
        3: [[0., 0., 0.], [.07, -.06, .05], [-.07, .06, -.05], [.10, .08, -.08], [-.10, -.08, .08]],
    }
    return tuple(np.array(x) for x in patterns[len(model.free_modes)])


def families36(root, model):
    base = {m.name: m for m in model.modes}
    left = base["delta_BrC_A"]
    right = np.zeros_like(left.vectors)
    xyz = model.reference.coordinates_angstrom
    direction = xyz[3] - xyz[2]
    right[3] = direction / np.linalg.norm(direction)
    for label, vectors in (("delta_BrC_right_A", right), ("delta_BrC_symmetric_A", (left.vectors+right)/2)):
        base[label] = CartesianMode(label, vectors, left.lower, left.upper, scale=left.scale)
    registry = json_file(root / "results", "model_family_registry_step36.json")
    candidates = {}
    for name, info in registry.items():
        alternative = StructuralModel(model.reference, tuple(base[v] for v in info["fields"]))
        candidates[name] = ModelCandidate(name, alternative, starts36(alternative))
    return candidates


def section36(root, models, q, providers, truth, observations):
    path = root / "results"
    model = models["C"]
    family = families36(root, model)
    primary = providers[SOURCES[0], SCENARIOS[0]]
    held = {r["case_id"]: r["p_fixed"] for r in json_file(root / "data", "known_excitation_fraction_contract.json")}
    archive = json_file(path, "competing_model_metrics_step36.json")
    curves = load_dataset(path / "competing_model_curves_step36.nc")
    np.testing.assert_array_equal(q, curves.q_Ainv)
    errors, counts, anchor, fits, contexts = {}, Counter(), {}, {}, {}
    for key in dict.fromkeys(row["case_id"] for row in archive):
        y = observations.D_four.sel(case=key, source=SOURCES[0], scenario=SCENARIOS[0], contrast=CONTRAST).values[1:]
        p = held[key]  # structural truth is outside the fit input
        fwd = contexts[key] = contrast_context(model, q, y, primary)
        results = compare_models(fwd, family.values(), population=p, fit_options={"solver_tol": 2e-13})
        for row in results["models"]:
            fits[key, row["model_id"]] = row["fit"]
    for ref in archive:
        key, name = ref["case_id"], ref["candidate"]
        result = fits[key, name]
        check(errors, "model_rms_e2", result["rms"], ref["rms_residual_e2"], 5e-8)
        check(errors, "fitted_curve_e2", result["prediction"], curves.D_fit.sel(case=key, candidate=name), 2e-6)
        if len(result["parameters"]):
            assert result["success"]
            check(errors, "parameter_amplitudes_A", result["parameters"], ref["theta_fit_A"], 2e-6)
        fitted_geometry = result["geometry"]
        if key in ("C_BRC_PLUS_010", "C_COMPOSITE_P1"):
            mix = np.longdouble(held[key])
            independent = []
            for energy in PAIR:
                f = primary.independent(fitted_geometry.elements, q, energy)
                base = ordered_debye(model.reference.coordinates_angstrom, q, f)
                target = ordered_debye(fitted_geometry.coordinates_angstrom, q, f)
                independent.append((1-mix)*base+mix*target-base)
            check(errors, "independent_fitted_D_e2", result["prediction"], independent[0]-independent[1], 1.2e-11)
            counts["independent_fit_curves"] += 1
        fitted_gap = compare_geometry(model.geometry(coordinates(truth[key], model)), fitted_geometry)
        check(errors, "fitted_pair_multiset_gap_A", fitted_gap["maximum_pair_multiset_gap_A"],
              ref["max_element_class_pair_multiset_gap_A"], 2e-6)
        counts["fits"] += 1
        counts["multistart_and_direct"] += len(result["all_starts"])
        if key == "C_COMPOSITE_P1":
            anchor[name] = result["rms"]
    for ref in json_file(path, "q_holdout_step36.json"):
        key, name = ref["case_id"], ref["candidate"]
        c = family[name]
        result = alternating_q_holdout(contexts[key], c.model, population=held[key], starts=c.starts, solver_tol=2e-13)
        check(errors, "holdout_rms_e2", result["holdout"]["rms"], ref["holdout_rms_e2"], 5e-8)
        counts["holdout"] += 1
    fwd = contexts["C_COMPOSITE_P1"]
    for s in json_file(path, "terminal_br_symmetry_step36.json"):
        a, b = (family[m].model.geometry(s["theta_A"]) for m in ("FULL_L", "FULL_R"))
        assert compare_geometry(a, b)["congruent_under_proper_rotation"]
        check(errors, "terminal_Br_signal_gap_e2", fwd.predict(a), fwd.predict(b), 5e-11)
        counts["terminal_Br_symmetry"] += 1
    with np.load(path / "jacobians_svd_step34.npz", allow_pickle=False) as svd:
        direction = svd["C_COMPOSITE_P1__truth__known_p__VT"][-1]
    if direction[0] < 0.:
        direction = -direction
    stress = json_file(path, "weak_direction_stress_step36.json")
    result = weak_direction(fwd, model, coordinates(truth["C_COMPOSITE_P1"], model), direction,
                            [s["amplitude_A"] for s in stress])
    for a, b in zip(result, stress):
        check(errors, "weak_direction_rms_e2", a["rms"], b["D_rms_change_e2"], 2e-11)
        d = a["geometry_comparison"]["indexwise_pair_delta_A"]
        check(errors, "weak_direction_pair_change_A", np.max(abs(d)), b["max_pair_distance_change_A"], 1e-12)
        if a["amplitude_A"]:
            assert not a["geometry_comparison"]["congruent_under_proper_rotation"] and a["rms"] > 0.
        counts["weak_direction"] += 1
    for frozen in json_file(path, "br_source_sensitivity_step36.json"):
        key, source, name = frozen["case_id"], frozen["source"], frozen["candidate"]
        p = providers[source, SCENARIOS[0]]
        y = observations.D_four.sel(case=key, source=source, scenario=SCENARIOS[0], contrast=CONTRAST).values[1:]
        fitted = source_sensitivity(fits[key, name], contrast_context(model, q, y, p))
        check(errors, "source_sensitivity_rms_e2", fitted["rms"], frozen["no_refit_RMS_e2"], 5e-8)
        counts["source_sensitivity"] += 1
    assert (counts["fits"], counts["multistart_and_direct"], counts["holdout"]) == (77, 357, 22)
    return {**counts, "models": len(family), "cases": len(contexts), "composite_rms_e2": anchor, "max_errors": errors}


def starts37(model):
    if len(model.modes) == 1:
        return ([0.], [-.11], [.11], [-.045], [.045])
    return ([0., 0., 0.], [.07, -.06, .04], [-.07, .06, -.04], [-.10, -.10, .10],
            [.10, .10, -.10], [0., .10, 0.], [0., 0., -.10], [.10, 0., 0.], [-.10, 0., 0.])


def mismatch_truth(row, model):
    electronic = (ElectronicCorrection(row["alpha_e"], row["beta_e"], row["profile"])
                  if row["kind"] == "electronic" else None)
    additive = GaussianBaseline(row["baseline_e2"]) if "baseline_e2" in row else None
    extra = ()
    if row["kind"] in ("missing_angular_mode", "missing_z_mode"):
        vector = np.zeros_like(model.reference.coordinates_angstrom)
        bond = model.reference.coordinates_angstrom[0] - model.reference.coordinates_angstrom[1]
        vector[0] = np.array([-bond[1], bond[0], 0.]) / np.linalg.norm(bond) if "angle_A" in row else [0., 0., 1.]
        extra = ((CartesianMode("omitted_cartesian", vector, -.15, .15), row.get("angle_A", row.get("z_A"))),)
    return TruthConfiguration(row["p_truth"], electronic, additive), extra


def check_independent_truth(errors, simulation, provider, correction, kernel_audit):
    geometry = simulation.geometry
    reference = simulation.model.reference
    changes = []
    q = simulation.q
    population = np.longdouble(simulation.population)
    for record in simulation.details["intensities"]:
        energy = record["energy_keV"]
        native = provider.independent(geometry.elements, q, energy)
        adjusted = provider.independent(geometry.elements, q, energy, correction.at(energy) if correction else 0j)
        off = ordered_debye(reference.coordinates_angstrom, q, native)
        excited = ordered_debye(geometry.coordinates_angstrom, q, adjusted)
        self_terms = np.sum(adjusted.real**2 + adjusted.imag**2, axis=0)
        changes.append((1-population)*off + population*excited - off)
        check(errors, "independent_off_intensity_e2", record["off"].total, off, 2e-11)
        check(errors, "independent_excited_intensity_e2", record["excited"].total, excited, 2e-11)
        check(errors, "independent_excited_self_e2", record["excited"].self_terms, self_terms, 2e-11)
        check(errors, "independent_excited_pair_e2", record["excited"].pair_terms, excited-self_terms, 2e-11)
        kernel_audit["independent_intensities"] += 2
    check(errors, "independent_four_intensity_D_e2", simulation.signal,
          changes[0]-changes[1]+simulation.details["additive_d_e2"], 2e-11)


def section37(root, models, q, providers, truth, observations, factors):
    path = root / "results"
    primary = providers[SOURCES[0], SCENARIOS[0]]
    archive = json_file(path, "model_mismatch_results_step37.json")["cases"]
    holds = {r["case_id"]: r for r in json_file(path, "holdout_step37.json")}
    q0_archive = {r["case_id"]: r["D_electronic_q0_e2"]
                  for r in json_file(path, "independent_audit_step37.json")["electronic_q0_diagnostics"]}
    frozen = load_dataset(path / "model_mismatch_curves_step37.nc")
    np.testing.assert_array_equal(q, frozen.q_Ainv)
    errors, counts, summaries, contexts = {}, Counter(), {}, {}
    q_with_zero = factors.q_Ainv.values
    for row in archive:
        case_id, label, source = row["id"], row["model"], row["source_truth"]
        model = models[label]
        provider = providers[source, SCENARIOS[0]]
        if (label, source) not in contexts:
            contexts[label, source] = TruthForward(model.reference, q_with_zero, PAIR, source=provider.source,
                                                   mode="Default", factor_provider=provider)
        configuration, extras = mismatch_truth(row, model)
        theta = coordinates(truth[row["truth"]], model)
        simulation = contexts[label, source].generate(model, theta, configuration, omitted_modes=extras)
        check_independent_truth(errors, simulation, provider, configuration.electronic, counts)
        if case_id in q0_archive:
            check(errors, "electronic_q0_e2", simulation.signal[0], q0_archive[case_id], 2e-11)
            counts["q0_diagnostics"] += 1
        y = simulation.signal[1:]
        check(errors, "frozen_truth_curve_e2", y, frozen.D_truth.sel(case=case_id), 2e-11)
        if row["kind"] == "matched":
            archived = observations.D_four.sel(case=row["truth"], source=SOURCES[0], scenario=SCENARIOS[0],
                                                contrast=CONTRAST).values[1:]
            check(errors, "matched_mp65_D_e2", y, archived, 1e-11)
        inverse = InverseConfiguration(population=row["p_fit"], mode="Default")
        options = {"starts": starts37(model), "solver_tol": 2e-13}
        result = analyze_mismatch(simulation, model, inverse, factor_provider=primary, fit_options=options)
        fit = result["fit"]
        bias, residual = result["maximum_absolute_parameter_bias_A"], fit["relative_l2"]
        assert fit["success"]
        check(errors, "mismatch_bias_A", bias, row["max_abs_parameter_bias_A"], 2e-6)
        check(errors, "mismatch_rms_e2", fit["rms"], row["rms_fit_residual_e2"], 5e-8)
        check(errors, "mismatch_fitted_curve_e2", fit["prediction"], frozen.D_wrong_fit.sel(case=case_id), 2e-6)
        check(errors, "mismatch_relative_residual", 0. if residual is None else residual, row["relative_l2_residual"], 2e-6)
        assert result["small_residual_high_bias"] == bool(row["biased_geometry_gt_0p001A"] and
                                                           row["small_residual_vs_truth_1pct"] and np.any(y))
        if row["p_truth"] == 0:
            assert result["zero_signal"] and fit["rms"] == 0. and not np.any(y)
        if case_id in holds:
            forward = inverse_context(simulation, model, inverse, factor_provider=primary)
            result_hold = alternating_q_holdout(forward, model, population=inverse.population, **options)
            check(errors, "holdout_rms_e2", result_hold["holdout"]["rms"], holds[case_id]["holdout_rms_e2"], 5e-8)
            counts["holdout"] += 1
        summaries[case_id] = {"bias_A": bias, "relative_residual": residual, "rms_e2": fit["rms"],
                              "zero_signal": result["zero_signal"],
                              "small_residual_high_bias": result["small_residual_high_bias"]}
        counts["cases"] += 1
        counts["multistart"] += len(fit["all_starts"])
    assert (counts["cases"], counts["multistart"], counts["holdout"], counts["q0_diagnostics"]) == (23, 175, 7, 9)
    return {**counts, "scenarios": summaries, "max_errors": errors}


def run(root):
    hashes = original_inputs(root)
    factors = load_dataset(root / "data/frozen/step12_native_xraydb_4_5_8.nc")
    observations = load_dataset(root / "data/frozen/synthetic_observations_step32_mp65_float64_view.nc")
    np.testing.assert_array_equal(factors.q_Ainv, observations.q_Ainv)
    q = factors.q_Ainv.values[1:]
    assert len(q) == 291 and factors.q_Ainv.values[0] == 0
    models = models_from_registry(root)
    truth = {r["case_id"]: r for r in json_file(root, TRUTH)}
    providers = {(source, scenario): ArchivedFactors(factors, source, scenario)
                 for source in SOURCES for scenario in SCENARIOS}
    summary = {"verified_archive_members": len(hashes), "benchmark_q_count": len(q), "steps": {}}
    for name, function, extra in (
        ("3.5", section35, (models, truth, q, providers, observations)),
        ("3.6", section36, (models, q, providers, truth, observations)),
        ("3.7", section37, (models, q, providers, truth, observations, factors)),
    ):
        started = perf_counter()
        result = function(root, *extra)
        summary["steps"][name] = {**result, "elapsed_seconds": perf_counter()-started}
        counts = {k: v for k, v in result.items() if isinstance(v, int)}
        print(f"Step {name}: {json.dumps(counts)}, errors {json.dumps(result['max_errors'])}", flush=True)
    summary["runtime"] = {key: version(key) for key in ("numpy", "scipy", "xarray", "xraydb")}
    return summary


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_root", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.archive_root)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
