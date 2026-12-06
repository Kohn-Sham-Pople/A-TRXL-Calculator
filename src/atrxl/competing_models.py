"""Deterministic comparison of Cartesian structural model families."""

from dataclasses import dataclass
from itertools import permutations, product
from math import factorial, prod

import numpy as np

from .geometry import align_frames, pair_distances
from .inverse import CANDIDATE_BUDGET, StructuralModel, _array, _metrics, _tie_width, refine
from .validation import CalculationError


@dataclass(frozen=True)
class ModelCandidate:
    model_id: str
    model: StructuralModel
    starts: tuple | None = None


def _proper_alignment(x, y):
    xc, yc = x - x.mean(axis=0), y - y.mean(axis=0)
    u, _, vt = np.linalg.svd(yc.T @ xc)
    u[:, -1] *= 1 if np.linalg.det(u @ vt) > 0 else -1
    rotation = u @ vt
    residual = yc @ rotation - xc
    return {"rotation": rotation, "translation": x.mean(axis=0) - y.mean(axis=0) @ rotation,
            "rms_A": float(np.sqrt(np.mean(np.sum(residual**2, axis=1)))),
            "maximum_A": float(np.max(np.linalg.norm(residual, axis=1)))}


def compare_geometry(reference, target, *, mapping=None, atol_A=1e-8, max_permutations=720):
    """Align by proper rotation and test explicit or bounded same-element correspondences."""
    atol_A = float(_array(atol_A, ()))
    if atol_A <= 0 or not isinstance(max_permutations, int) or max_permutations < 1:
        raise CalculationError("Geometry tolerance and permutation limit must be positive")
    target = align_frames(reference, target, mapping)
    x, y = reference.coordinates_angstrom, target.coordinates_angstrom
    indices_i, indices_j, r = pair_distances(reference)
    _, _, d = pair_distances(target)
    groups = {}
    for k, (i, j) in enumerate(zip(indices_i, indices_j)):
        key = tuple(sorted((reference.elements[i], reference.elements[j])))
        groups.setdefault(key, []).append(k)
    gaps = {"-".join(key): np.sort(d[indices]) - np.sort(r[indices]) for key, indices in groups.items()}
    maximum_gap = max((float(np.max(abs(v))) for v in gaps.values()), default=0.)
    identity = tuple(range(len(x)))
    indexed = _proper_alignment(x, y)
    best, best_map = indexed, identity
    element_indices = [tuple(i for i, el in enumerate(reference.elements) if el == symbol)
                       for symbol in dict.fromkeys(reference.elements)]
    possible = prod(factorial(len(g)) for g in element_indices)
    complete = possible <= max_permutations
    tried = 1
    # A pair multiset mismatch rules out congruence without trying permutations.
    if indexed["maximum_A"] > atol_A and maximum_gap <= 2 * atol_A and complete:
        for sets in product(*(permutations(g) for g in element_indices)):
            order = list(identity)
            for group, mapped in zip(element_indices, sets):
                for i, j in zip(group, mapped):
                    order[i] = j
            order = tuple(order)
            if order == identity:
                continue
            tried += 1
            result = _proper_alignment(x, y[list(order)])
            if result["maximum_A"] < best["maximum_A"]:
                best, best_map = result, order
    if best["maximum_A"] <= atol_A:
        symmetry = "proper_rigid_alignment" if best_map == identity else "equivalent_atom_permutation_and_proper_rotation"
    elif maximum_gap <= 2 * atol_A and not complete:
        symmetry = "congruence_unresolved_permutation_budget"
    else:
        symmetry = "distinct_under_proper_rotation"
    return {"indexwise_cartesian_delta_A": y - x, "indexed_pair_indices": np.column_stack((indices_i, indices_j)),
            "indexwise_pair_delta_A": d-r, "element_pair_multiset_deltas_A": gaps,
            "maximum_pair_multiset_gap_A": maximum_gap, "indexed_alignment": indexed,
            "best_alignment": best, "equivalent_atom_mapping": best_map,
            "permutations_evaluated": tried, "symmetry": symmetry,
            "congruent_under_proper_rotation": best["maximum_A"] <= atol_A}


def compare_models(forward, candidates, *, population=1., fit_population=False, fit_options=None,
                   near_atol=1e-9, near_rtol=1e-6, max_work=CANDIDATE_BUDGET, progress=None):
    """Fit each model against one observation and one population/weighting contract."""
    models = tuple(candidates)
    ids = {entry.model_id for entry in models}
    if not models or "" in ids or len(ids) != len(models):
        raise CalculationError("Provide unique nonempty candidate IDs")
    if not isinstance(max_work, int) or max_work < 1 or len(models)*forward.work > max_work:
        raise CalculationError("Model comparison exceeds the configured nominal fit workload")
    _tie_width(0., near_atol, near_rtol)
    options = {} if fit_options is None else dict(fit_options)
    if {"population", "fit_population", "starts"}.intersection(options):
        raise CalculationError("Population and starts belong to the shared contract or the model registry")
    # Check every reference before doing any work.
    for entry in models:
        forward._check_model(entry.model)
    evaluated = []
    for index, entry in enumerate(models, 1):
        result = refine(forward, entry.model, population=population, fit_population=fit_population,
                        starts=entry.starts, **options)
        evaluated.append({"model_id": entry.model_id, "parameter_count": len(result["parameters"]),
                          "fit": result, "reference_geometry_comparison": compare_geometry(forward.reference, result["geometry"])})
        if progress is not None:
            progress(index, len(models), entry.model_id)
    evaluated.sort(key=lambda row: row["fit"]["objective_rms"])
    best = evaluated[0]["fit"]
    radius = _tie_width(best["objective_rms"], near_atol, near_rtol)
    for rank, row in enumerate(evaluated, 1):
        result = row["fit"]
        row.update(
            rank=rank,
            near_best=result["objective_rms"] - best["objective_rms"] <= radius,
            zero_residual=bool(np.all(result["residual"] == 0.)),
            within_numerical_residual_tolerance=result["rms"] <= near_atol,
            geometry_comparison_to_best=compare_geometry(best["geometry"], result["geometry"]),
            rms_signal_difference_to_best=float(np.sqrt(np.mean((result["prediction"] - best["prediction"])**2))),
        )
    return {"models": evaluated, "rank_metric": "objective_rms", "near_rms_atol": near_atol,
            "near_rms_rtol": near_rtol, "observation": forward.obs.y, "provenance": forward.provenance(),
            "interpretation": "Numerical fit comparison; a nested fit alone cannot establish a required physical mode."}


def alternating_q_holdout(forward, model, **fit_options):
    """Fit even grid indices only, then evaluate both splits on the same curve."""
    mask = np.arange(len(forward.obs.q)) % 2 == 0
    if mask.all():
        raise CalculationError("Alternating-q holdout requires at least two physical q points")
    fit = refine(forward.select_q(mask), model, **fit_options)
    prediction = forward.predict(fit["geometry"], fit["population"])
    shape = (-1, len(mask))
    y, z = forward.obs.y.reshape(shape), prediction.reshape(shape)
    return {"fit": fit, "train_q_mask": mask, "prediction": prediction,
            "train": _metrics(y[:, mask].ravel(), z[:, mask].ravel()),
            "holdout": _metrics(y[:, ~mask].ravel(), z[:, ~mask].ravel()),
            "interpretation": "Alternate samples of the same curve; no independent experimental replicate."}


def weak_direction(forward, model, theta, direction, amplitudes_A, *, population=1.):
    """Score finite displacements along a declared direction in structural parameter space."""
    theta = _array(theta, (len(model.free_modes),))
    unit = _array(direction, theta.shape)
    norm = np.linalg.norm(unit)
    if not norm:
        raise CalculationError("Weak direction must be nonzero")
    unit = unit / norm
    forward._check_model(model)
    origin = model.geometry(theta)
    baseline = forward.predict(origin, population)
    results = []
    for amplitude in _array(amplitudes_A):
        frame = model.geometry(theta + amplitude * unit)
        results.append({"amplitude_A": float(amplitude), "geometry": frame,
                        "geometry_comparison": compare_geometry(origin, frame),
                        **_metrics(baseline, forward.predict(frame, population))})
    return results


def source_sensitivity(fitted, comparison_forward):
    """Evaluate fitted geometry with a declared source while holding its coefficients fixed."""
    provenance = comparison_forward.provenance()
    keys = ("reference_fingerprint", "energy_keV", "domain_mode", "units", "observable")
    if (not np.array_equal(fitted["q_Ainv"], provenance["q_Ainv"])
            or any(fitted[key] != provenance[key] for key in keys)
            or (provenance.get("contrast_matrix") is not None
                and not np.array_equal(fitted.get("contrast_matrix"), provenance["contrast_matrix"]))):
        raise CalculationError("Source comparison requires the fitted reference, q, energies and observable")
    prediction = comparison_forward.predict(fitted["geometry"], fitted["population"])
    return {"prediction": prediction, **_metrics(comparison_forward.obs.y, prediction), "provenance": provenance}
