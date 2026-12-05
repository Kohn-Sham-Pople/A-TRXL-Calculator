"""Run Stage 1 on byte-verified external Step 3.4 inputs. No archive code is executed."""

import argparse
from hashlib import file_digest
from importlib.metadata import version
import json
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
from scipy.linalg import svdvals
import xarray as xr

from atrxl.factors import factor_components
from atrxl.gaussian_parser import parse_geometry
from atrxl.inverse import (
    CartesianMode, InverseForward, Observation, StructuralModel, candidate_search, diagnostics, refine,
)

SOURCE = "XrayDB_primary"
SCENARIO = "realistic_native"
ENERGIES = (13.45, 12.0)
CONTRAST = "13450-12000"
FACTOR_FILE = "data/frozen/step12_native_xraydb_4_5_8.nc"
FILES = {
    FACTOR_FILE: "c31596a60aaa9a985fa6895708a062eb65ea6c21a77374bd136323afd5577235",
    "data/frozen/structural_parameter_registry.json": "af1f677eff1e7dfb976314cbced0b87c743742060a3cba34e178098bd47d77ba",
    "data/frozen/synthetic_structures.xyz": "989a6ed288156d875e18020f49f706282b3c901247037ad9e422bb5f092dd028",
    "data/frozen/synthetic_structures_with_variants.xyz": "b4feec503f9fd63fa954b9ad62a5b759d96be46f3c44e76f6d28bb42a4b42cfc",
    "data/frozen/synthetic_observations_step32.nc": "ee6e4aa9853d2b745a1bd7e630cc19d48f85b1ccb02d212f022978af3cf1442b",
    "data/frozen/synthetic_observations_step32_mp65_float64_view.nc": "29d998fdf5172e23e850b3004960c14d2dac9c632d8ad1b73a02768b577d7148",
    "data/frozen/high_precision_four_intensity_mp65.csv.gz": "e3ea35266986c8e27614906203a057e4a73a2778d5a318a9ee62f16256b10e60",
    "data/known_excitation_fraction_contract.json": "a0a8d3831ee8ed1c82f467f7172a861d624555e087f6fb2b89ba75c27f0f8288",
    "data/upstream_step33/recovery_results_step33.json": "28091f86cb1e1f0613d2853d9c4eb4f678e292c888ec3bf355e41526f3bbac6a",
    "results/jacobians_svd_step34.npz": "3e3afaada6758d43dd38161e59553a2fc2e96b463c316ce5ca933087f2a02f4d",
    "results/svd_diagnostics_step34.json": "e2846f40d1360c378801a11ad2dba212d7bb412bb970b33e86f37eaad42d3908",
}
TRUTH = "data/frozen/ground_truth_cases_FOR_SCORING_ONLY.json"
TRUTH_SHA = "ffa616df74e9b6fcd53101c98adeee76358e78398a2ade2d98939cce5251c069"


def verify(root, checks):
    failures = []
    for filename, expected in checks.items():
        try:
            with (root / filename).open("rb") as handle:
                actual = file_digest(handle, "sha256").hexdigest()
        except FileNotFoundError:
            failures.append(f"Missing original file {filename}")
            continue
        if expected != actual:
            failures.append(f"SHA-256 mismatch for {filename}")
    if failures:
        raise ValueError("\n".join(failures))


def read_json(root, filename):
    return json.loads((root / filename).read_text(encoding="utf-8"))


def models_from_registry(root):
    raw = read_json(root, "data/frozen/structural_parameter_registry.json")["models"]
    xyz = root / "data/frozen/synthetic_structures.xyz"
    references = parse_geometry(xyz.read_bytes(), xyz.name)
    assert len(references) == len(raw)
    models = {}
    for (label, spec), frame in zip(raw.items(), references):
        assert tuple(spec["elements"]) == frame.elements
        np.testing.assert_array_equal(spec["ref_coordinates_angstrom"], frame.coordinates_angstrom)
        modes = tuple(CartesianMode(
            param["name"], param["basis_vectors_unitless_per_A"], *param["bounds_inclusive"],
            scale=param["scale_for_future_fitting"], initial=param["reference_value"],
            definition=param["mode_definition"],
        ) for param in spec["parameters"])
        models[label] = StructuralModel(frame, modes)
        assert models[label].names == tuple(spec["structure_only_unknown_vector"])
    return models


class FrozenFactors:
    """Exact q/energy lookup of original native components. No interpolation."""

    def __init__(self, dataset, q, *, fixed_nonbr=False):
        self.q = q
        self.metadata = {"native_source": "XrayDB/Chantler 4.5.8", "frozen_sha256": FILES[FACTOR_FILE],
                         "factor_scenario": "ideal_fixed_nonBr" if fixed_nonbr else SCENARIO}
        native = dataset.sel(source=SOURCE, q_Ainv=q)
        self._components = {}
        for energy in ENERGIES:
            for value in native.element.values:
                el = str(value)
                en = ENERGIES[-1] if fixed_nonbr and el != "Br" else energy
                factors = native.sel(element=el, energy_eV=1000 * en)
                self._components[el, energy] = (np.array(factors.f0), float(factors.fprime), float(factors.fdoubleprime))

    def __call__(self, el, q, energy, source, *, mode):
        if source != "XrayDB" or mode != "Default" or not np.array_equal(q, self.q):
            raise ValueError("Frozen provider requires the original source and q coordinates")
        f0, fp, fpp = self._components[el, energy]
        return f0 + fp + 1j * fpp

    def independent_factors(self, elements, energy):
        rows = [self._components[el, energy] for el in elements]
        # Promote separate frozen binary64 components before summing f0 and f′.
        return np.stack([f0.astype(np.longdouble) + np.longdouble(fp) +
                         np.clongdouble(1j) * np.longdouble(fpp) for f0, fp, fpp in rows])


def ordered_debye(xyz, q, factors):
    """Independent ordered complex double sum with diagonal included in the kernel."""
    xyz = np.asarray(xyz, dtype=np.longdouble)
    q = np.asarray(q, dtype=np.longdouble)
    total = np.zeros(len(q), dtype=np.clongdouble)
    for i, a in enumerate(xyz):
        for j, b in enumerate(xyz):
            z = q * np.sqrt(np.sum((a - b)**2))
            kernel = np.divide(np.sin(z), z, out=np.ones_like(z), where=z != 0)
            total += factors[i] * factors[j].conj() * kernel
    return total.real


def mixture_curves(reference, target, q, near_factors, p, far_factors=None):
    """Explicit I_on = (1-p) I_off + p I_exc, using independent intensities."""
    changes = []
    for factors in (near_factors,) if far_factors is None else (near_factors, far_factors):
        off = ordered_debye(reference, q, factors)
        excited = ordered_debye(target, q, factors)
        changes.append((np.longdouble(1) - p) * off + p * excited - off)
    return np.asarray(changes[0] if far_factors is None else changes[0] - changes[1], dtype=float)


def five_point(function, x, step=1e-5):
    """Numerical derivative independent of production's Jacobian and kernel."""
    return np.column_stack([
        (-function(x + 2 * offset) + 8 * function(x + offset) -
         8 * function(x - offset) + function(x - 2 * offset)) / (12 * step)
        for offset in np.eye(len(x)) * step
    ])


def run_benchmark(root):
    tic = perf_counter()
    verify(root, FILES)
    models = models_from_registry(root)
    dataset = xr.load_dataset(root / "data/frozen/synthetic_observations_step32_mp65_float64_view.nc", engine="scipy")
    original = xr.load_dataset(root / "data/frozen/synthetic_observations_step32.nc", engine="scipy")
    factors = xr.load_dataset(root / FACTOR_FILE, engine="scipy")
    assert dataset.attrs["data_kind"] == "canonical_mp65_serialized_float64"
    assert dataset.attrs["input_factor_sha256"] == FILES[FACTOR_FILE]
    assert original.attrs["data_kind"] == "canonical"
    assert dataset.q_Ainv.values[0] == 0
    np.testing.assert_array_equal(dataset.q_Ainv, factors.q_Ainv)
    np.testing.assert_array_equal(dataset.q_Ainv, original.q_Ainv)
    q = dataset.q_Ainv.values[1:]
    np.testing.assert_allclose(q, np.linspace(.2, 6., 291), rtol=0, atol=1e-12)
    frozen = FrozenFactors(factors, q)
    for el in ("Br", "C"):
        for energy in ENERGIES:
            live = factor_components(el, q, energy, "XrayDB", mode="Default")
            archived = frozen._components[el, energy]
            for live_component, frozen_component in zip(live, archived):
                np.testing.assert_allclose(live_component, frozen_component, rtol=0, atol=1e-12)
    start_contract = read_json(root, "data/known_excitation_fraction_contract.json")
    assert len(start_contract) == len(dataset.case) == 14
    forwards, fitted, augmented = {}, {}, {}
    for case in start_contract:
        case_id, label, known_p = case["case_id"], case["model"], case["p_fixed"]
        model = models[label]
        y = dataset.D_four.sel(source=SOURCE, scenario=SCENARIO, contrast=CONTRAST, case=case_id).values
        obs = Observation(dataset.q_Ainv, y, "D", ENERGIES, mode="Default",
                          origin="Step 3.2 frozen", precision="mp65 serialized Float64",
                          reference_fingerprint=model.reference.fingerprint)
        forward = InverseForward(obs, model.reference, factor_provider=frozen)
        forwards[case_id] = forward
        fitted[case_id] = refine(forward, model, population=known_p)
        # Same simulation family, with p withheld as a separate known/unknown experiment.
        if case_id in ("A_CC_PLUS_010", "B_BRBR_PLUS_010", "C_COMPOSITE_P020", "C_COMPOSITE_P1", "B_BRBR_PZERO"):
            augmented[case_id] = refine(forward, model, population=.5, fit_population=True)

    # Open scoring truth and previous fitted amplitudes only after every solve.
    candidates = check_frozen_candidates(root, forwards["C_BRC_PLUS_010"])
    verify(root, {TRUTH: TRUTH_SHA})
    truth = read_json(root, TRUTH)
    prior = {x["case_id"]: x for x in read_json(root, "data/upstream_step33/recovery_results_step33.json")}
    svd_rows = read_json(root, "results/svd_diagnostics_step34.json")
    expected = {(x["case_id"], x["location"], x["mode"]): x for x in svd_rows}
    counts = {"known_p_full_rank": 0, "free_p_full_rank": 0, "recovered": 0,
              "zero_signal_controls": 0, "free_p_recovered": 0, "svd_evaluations": 0}
    max_errors = dict.fromkeys(("parameter_A", "relative_l2", "rms_e2", "standard_vs_frozen_e2",
                               "frozen_float64_vs_mp65_e2", "ordered_vs_frozen_e2", "standard_vs_ordered_e2",
                               "frozen_raw_jacobian", "five_point_jacobian", "singular_value", "svd_reconstruction",
                               "weak_direction_sign_invariant"), 0.)
    case_results = []
    with np.load(root / "results/jacobians_svd_step34.npz", allow_pickle=False) as arrays:
        for case in truth:
            case_id = case["case_id"]
            model = models[case["model"]]
            forward, fit = forwards[case_id], fitted[case_id]
            p = case["excitation_fraction"]
            assert p == next(x["p_fixed"] for x in start_contract if x["case_id"] == case_id)
            theta = np.array([case["parameters_A"][name] for name in model.names])
            record = {"case_id": case_id, "p_fixed": p, "known_p_fit": fit_summary(fit)}
            if fit["zero_signal"]:
                assert np.max(np.abs(forward.obs.y)) < 1e-14
                assert fit["scientific_classification"] == "uninformative_zero_signal"
                counts["zero_signal_controls"] += 1
            else:
                assert np.max(np.abs(forward.obs.y)) >= 1e-14 and p > 0
                error = float(np.max(np.abs(theta - fit["parameters"])))
                assert fit["success"] and error < 1e-5 and fit["relative_l2"] < 1e-8, case_id
                record["known_p_parameter_error_A"] = error
                counts["recovered"] += 1
                max_errors["parameter_A"] = max(max_errors["parameter_A"], error)
                max_errors["relative_l2"] = max(max_errors["relative_l2"], fit["relative_l2"])
                max_errors["rms_e2"] = max(max_errors["rms_e2"], fit["rms"])
            if case_id in augmented:
                aug = augmented[case_id]
                record["free_p_fit"] = fit_summary(aug)
                if fit["zero_signal"]:
                    assert aug["zero_signal"] and aug["scientific_classification"] == "uninformative_zero_signal"
                else:
                    error = np.abs(aug["parameters"] - np.r_[theta, p])
                    assert aug["success"] and aug["local_full_rank"] and aug["relative_l2"] < 1e-8
                    assert np.max(error) < 1e-5, (case_id, error)
                    record["free_p_abs_parameter_errors"] = error.tolist()
                    counts["free_p_recovered"] += 1

            ref = model.reference.coordinates_angstrom
            basis = np.stack([m.vectors for m in model.modes])
            f = [frozen.independent_factors(model.reference.elements, energy) for energy in ENERGIES]

            def independent(x, population):
                coords = ref + np.einsum("k,kij->ij", x, basis)
                return mixture_curves(ref, coords, q, f[0], population, f[1])

            prediction = forward.predict(model.geometry(theta), p)
            ordered = independent(theta, p)
            compare_error(max_errors, "standard_vs_frozen_e2", prediction, forward.obs.y, 2e-11)
            compare_error(max_errors, "ordered_vs_frozen_e2", ordered, forward.obs.y, 2e-11)
            compare_error(max_errors, "standard_vs_ordered_e2", prediction, ordered, 2e-11)
            original_y = original.D_four.sel(source=SOURCE, scenario=SCENARIO, contrast=CONTRAST, case=case_id)
            compare_error(max_errors, "frozen_float64_vs_mp65_e2", original_y.values[1:], forward.obs.y, 2e-11)

            record["svd"] = {}
            for location, x in (("truth", theta), ("step33_fitted", np.array(prior[case_id]["fit_theta_A"]))):
                augmented_j = forward.jacobian(model, x, p, free_population=True)
                j_fd = five_point(lambda t: independent(t, p), x)
                compare_error(max_errors, "five_point_jacobian", augmented_j[:, :-1], j_fd, 2e-7)
                compare_error(max_errors, "standard_vs_ordered_e2", augmented_j[:, -1], independent(x, 1.), 2e-11)
                for mode in ("known_p", "free_p"):
                    free = mode == "free_p"
                    jac = augmented_j if free else augmented_j[:, :-1]
                    result = diagnostics(jac, np.r_[model.scales, 1.] if free else model.scales)
                    key = "__".join((case_id, location, mode))
                    checkpoint = expected[case_id, location, mode]
                    compare_spectrum(max_errors, arrays, key, result, checkpoint)
                    counts["svd_evaluations"] += 1
                    if location == "truth" and result["rank"] == result["n_parameters"]:
                        counts[f"{mode}_full_rank"] += 1
                    condition = result["condition_number"]
                    record["svd"][f"{location}_{mode}"] = {
                        "rank": result["rank"], "condition": condition if np.isfinite(condition) else None,
                        "singular_values": result["singular_values"].tolist(),
                    }
            case_results.append(record)

    model = models["A"]
    ideal = InverseForward(forwards["A_CC_PLUS_010"].obs, model.reference,
                           factor_provider=FrozenFactors(factors, q, fixed_nonbr=True))
    assert np.array_equal(ideal.predict(model.geometry([.08])), np.zeros(len(q)))
    assert np.array_equal(ideal.jacobian(model, [.08], free_population=True), np.zeros((len(q), 2)))
    assert counts == {"known_p_full_rank": 13, "free_p_full_rank": 10, "recovered": 10,
                      "zero_signal_controls": 4, "free_p_recovered": 4, "svd_evaluations": 56}, counts
    condition = next(c for c in case_results if c["case_id"] == "C_COMPOSITE_P1")["svd"]["truth_known_p"]["condition"]
    assert abs(condition - 119.02) < .01
    return {"status": "PASS", "source": SOURCE, "scenario": SCENARIO, "energies_keV": ENERGIES,
            "q_points": len(q), "counts": counts, "composite_condition": condition, "max_errors": max_errors,
            "sha256": {**FILES, TRUTH: TRUTH_SHA}, "cases": case_results, "candidate_check": candidates,
            "elapsed_seconds": perf_counter() - tic,
            "python": platform.python_version(),
            "versions": {name: version(name) for name in ("numpy", "scipy", "xarray", "xraydb")}}


def check_frozen_candidates(root, forward):
    """Rank the original Model C variant XYZ library against its frozen observation."""
    frames = parse_geometry(root / "data/frozen/synthetic_structures_with_variants.xyz")
    library = [frame for frame in frames if frame.metadata["title"].startswith("model_id=C ")]
    assert len(library) == 5
    rows = candidate_search(forward, library, population=1.)
    free = candidate_search(forward, library, fit_population=True)
    for results in (rows, free):
        best = results[0]
        assert "state_id=C_VAR_BrC_LOCAL_v1 " in best["geometry"].metadata["title"]
        assert best["rms"] < 2e-11 and abs(best["population"] - 1.) < 1e-8
    controls = [row for row in free if row["rank"] == 4]
    assert len(controls) == 2 and all(row["population"] is None for row in controls)
    return [{"state": row["geometry"].metadata["title"].split()[1].split("=", 1)[1],
             "rank": row["rank"], "rms_e2": row["rms"], "population": row["population"]} for row in free]


def compare_error(errors, key, a, b, threshold):
    error = float(np.max(np.abs(np.asarray(a) - np.asarray(b))))
    assert error < threshold, (key, error, threshold)
    errors[key] = max(errors[key], error)


def compare_spectrum(errors, arrays, key, result, expected):
    compare_error(errors, "frozen_raw_jacobian", result["raw_jacobian"], arrays[key + "__raw"], 2e-11)
    s = result["singular_values"]
    scaled = result["scaled_jacobian"]
    compare_error(errors, "singular_value", s, arrays[key + "__s"], 5e-12)
    compare_error(errors, "singular_value", s, svdvals(scaled), 5e-12)
    recon = (result["left_singular_vectors"] * s) @ result["right_singular_vectors"]
    compare_error(errors, "svd_reconstruction", recon, scaled, 1e-12)
    assert result["rank"] == expected["rank_rtol_1e-10"]
    assert {f"{tol:.0e}": value for tol, value in result["rank_sensitivity"].items()} == expected["rank_sensitivity"]
    condition = expected["condition_number_scaled"]
    if condition is None:
        assert np.isinf(result["condition_number"])
    else:
        np.testing.assert_allclose(result["condition_number"], condition, rtol=1e-8, atol=1e-10)
    if len(s) == 1 or s[-2] - s[-1] > 1e-10 * s[0]:
        wanted = arrays[key + "__VT"][-1]
        got = result["weakest_direction"]
        compare_error(errors, "weak_direction_sign_invariant", got, wanted * np.sign(got @ wanted), 1e-8)


def fit_summary(result):
    fields = ("start", "parameters", "success", "status", "nfev", "njev", "rms", "relative_l2", "active_mask")
    starts = [{name: run[name].tolist() if isinstance(run[name], np.ndarray) else run[name] for name in fields}
              for run in result["all_starts"]]
    return {"best": starts[result["best_start_index"]], "all_starts": starts,
            "scientific_classification": result["scientific_classification"],
            "near_equivalent_start_indices": result["near_equivalent_start_indices"],
            "distinct_near_equivalent_start_indices": result["distinct_near_equivalent_start_indices"]}


def main():
    if not __debug__:
        raise SystemExit("Run the benchmark with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step34_dir", type=Path, help="Path to the extracted original Step 3.4 directory")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    summary = run_benchmark(args.step34_dir)
    args.output.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({k: summary[k] for k in ("status", "counts", "composite_condition", "max_errors", "elapsed_seconds")},
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
