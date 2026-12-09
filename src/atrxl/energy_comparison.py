"""Automated combinations of observed photon energies using the Phase 3 fitter."""
from itertools import combinations
from math import comb
from numbers import Integral

import numpy as np

from .feasibility import accessible
from .inverse import CANDIDATE_BUDGET
from .inverse_session import ERRORS
from .multi_energy import shared_reference
from .validation import CalculationError


def combination_counts(count, sizes):
    return {size: comb(count, size) for size in sorted(set(sizes)) if 1 <= size <= count}


def comparison_grid(dataset, indices):
    if dataset.contrasts is not None or dataset.values.shape != (len(dataset.energies), len(dataset.q)):
        raise CalculationError("Energy combinations require observed ΔI at each selected energy.")
    energies = [dataset.energies[i] for i in indices]
    common = (dataset.q > 0) & accessible(dataset.q, *energies)
    common &= np.isfinite(dataset.values[list(indices)]).all(axis=0)
    if not common.any():
        raise CalculationError("The selected energies have no common physically accessible q > 0.")
    return common


def comparison_work(dataset, q_count, counts):
    unit_work = len(dataset.reference.elements)**2 * q_count
    return unit_work, unit_work * sum(size * count for size, count in counts.items())


def ensure_batch_work(work):
    # Use the existing inverse batch ceiling in atom² × q × energy evaluations.
    if work > CANDIDATE_BUDGET:
        raise CalculationError(f"All selected combinations require {work:,} atom² × q × energy work, "
                               f"above the {CANDIDATE_BUDGET:,} batch limit. Select fewer energies or sizes.")


def model_metadata(model, settings):
    reference = model.reference
    return {
        "reference": {"source_file": reference.source_file, "job_index": reference.job_index,
                      "frame_index": reference.frame_index, "fingerprint": reference.fingerprint},
        "parameter_registry": [mode.record() for mode in model.modes],
        "minimum_pair_separation_A": model.minimum_distance_A,
        "excitation_fraction": {"optimized": settings["fit_population"], "initial_or_fixed": settings["population"],
                                "scale": settings["population_scale"]},
    }


def compare_energy_subsets(dataset, model, selected, sizes, max_work, options, *, progress=None):
    """Fit each unordered subset independently on one common physical q grid."""
    selected, sizes = tuple(selected), tuple(sizes)
    if (not selected or len(set(selected)) != len(selected)
            or any(not isinstance(i, Integral) or not 0 <= i < len(dataset.energies) for i in selected)):
        raise CalculationError("Select distinct available photon energies.")
    if not sizes or any(not isinstance(k, Integral) or not 1 <= k <= len(selected) for k in sizes):
        raise CalculationError("Select at least one valid number of energies to compare.")
    selected = tuple(sorted(selected, key=dataset.energies.__getitem__))
    counts = combination_counts(len(selected), sizes)
    common = comparison_grid(dataset, selected)
    unit_work, work = comparison_work(dataset, int(common.sum()), counts)
    ensure_batch_work(work)
    total = sum(counts.values())
    runs = []
    for size in counts:
        for indices in combinations(selected, size):
            energies = tuple(dataset.energies[i] for i in indices)
            reference = energies[0] if size > 1 else None
            contrasts = shared_reference(size) if size > 1 else None
            labels = ([f"ΔI · {energies[0]:g} keV"] if reference is None else
                      [f"ΔI({energy:g}) − ΔI({reference:g}) keV" for energy in energies[1:]])
            run = {"energies_keV": energies, "labels": labels, "reference_energy_keV": reference,
                   "contrast_matrix": contrasts}
            try:
                if unit_work * size > max_work:
                    raise CalculationError(f"This combination requires {unit_work * size:,} atom² × q × energy work, "
                                           f"above the configured per-fit limit of {max_work:,}.")
                # JointForward retains its established unit numerical covariance
                # convention when no covariance has been supplied.
                forward = dataset.joint(selected=list(indices), contrasts=contrasts, q_mask=common, max_work=max_work)
                fit = forward.fit(model, **options)
                run.update(status="completed" if fit["success"] is not False else "not_converged",
                           fit=fit, q=forward.obs.q, observed=forward.obs.y, provenance=forward.provenance())
            except ERRORS as exc:
                run.update(status="failed", error=str(exc))
            runs.append(run)
            if progress is not None:
                progress(len(runs), total)
    return {"runs": runs, "combination_counts": counts, "common_q_mask": common, "requested_q_Ainv": dataset.q,
            "reference_fingerprint": dataset.reference.fingerprint, "observation_metadata": dataset.metadata,
            "covariance_source": "provided raw covariance" if dataset.covariance is not None
            else "Phase 3 unit raw covariance for numerical weighting",
            "raw_covariance_provided": dataset.covariance is not None}


def energy_label(energies):
    return ", ".join(str(float(e)).removesuffix(".0") for e in energies)


def comparison_summary(runs):
    rows = []
    for run in runs:
        energies = run["energies_keV"]
        row = {"Energy count": len(energies), "Energies (keV)": energy_label(energies),
               "Observable": "Single-energy ΔI" if len(energies) == 1 else "Energy contrasts",
               "Reference (keV)": run["reference_energy_keV"], "Status": run["status"],
               "Error": run.get("error")}
        fit = run.get("fit")
        if fit is not None:
            info = fit["energy_information"]
            condition = info["condition_number"]
            row.update({f"{m['name']} (Å)": fit["geometry"].metadata["inverse_mode_amplitudes_A"][m["id"]]
                        for m in fit["parameter_registry"] if m["id"] != "p"})
            row.update({"Excitation fraction": fit["population"], "Converged": fit["success"],
                        "Optimizer message": fit["message"], "Numerical rank": info["rank"],
                        "Free parameters": info["n_parameters"], "Minimum singular value": info["sigma_min"],
                        "Condition number": condition, "Condition status": (
                            "undefined" if condition is None else "infinite" if np.isinf(condition) else "finite"),
                        "Rank deficient": info["rank"] < info["n_parameters"],
                        "Identifiability": fit["scientific_classification"].replace("_", " "),
                        "Independent contrasts": info["independent_contrasts"], "RMS residual (e²)": fit["rms"],
                        "Relative L2 residual": fit["relative_l2"], "Whitened objective RMS": fit["objective_rms"]})
        rows.append(row)
    return rows
