"""Compare energy subsets with fixed model, q grid and budget assumptions."""
import numpy as np
import streamlit as st

from .feasibility import accessible
from .inverse_session import run_result, signature
from .inverse_ui_results import diagnostic_panel, download_json, fmt, plot_curves
from .multi_energy import MeasurementBudget, shared_reference
from .validation import CalculationError


def compare_energy_subsets(dataset, model, configurations, budget, max_work, options_for):
    """Fit declared raw or shared-reference data on one common, physical q grid."""
    if dataset.contrasts is not None or dataset.values.shape != (len(dataset.energies), len(dataset.q)):
        raise CalculationError("Energy subset comparisons require measured raw ΔI at every available energy.")
    indices = sorted({i for selected, _ in configurations for i in selected})
    common = (dataset.q > 0) & accessible(dataset.q, *(dataset.energies[i] for i in indices))
    common &= np.isfinite(dataset.values[indices]).all(axis=0)
    if not common.any():
        raise CalculationError("The selected energies have no common physically accessible q > 0.")
    runs = []
    for selected, reference in configurations:
        if not selected or len(set(selected)) != len(selected) or (reference is not None and reference not in selected):
            raise CalculationError("Each comparison needs distinct energies and its declared reference energy.")
        contrasts = shared_reference(len(selected), selected.index(reference)) if reference is not None else None
        forward = dataset.joint(selected=selected, contrasts=contrasts, q_mask=common, budget=budget,
                                max_work=max_work)
        fit = forward.fit(model, **options_for())
        energies = tuple(dataset.energies[i] for i in selected)
        labels = ([f"ΔI · {energy:g} keV" for energy in energies] if reference is None else
                  [f"ΔI({dataset.energies[i]:g}) − ΔI({dataset.energies[reference]:g}) keV"
                   for i in selected if i != reference])
        runs.append({"fit": fit, "observed": forward.obs.y, "q": forward.obs.q,
                     "energies_keV": energies, "labels": labels, "provenance": forward.provenance(),
                     "reference_energy_keV": None if reference is None else dataset.energies[reference]})
    first = runs[0]["fit"]["diagnostics"]
    baseline = first["singular_values"][-1] if first["rank"] == first["n_parameters"] and first["n_parameters"] else 0.
    for run in runs:
        singular = run["fit"]["energy_information"]["sigma_min"]
        run["relative_information_change"] = (singular / baseline)**2 - 1 if baseline and singular is not None else None
    return {"runs": runs, "common_q_mask": common, "requested_q_Ainv": dataset.q,
            "reference_fingerprint": dataset.reference.fingerprint, "observation_metadata": dataset.metadata}


def energy_panel(dataset, model, model_key, settings, count, max_work, options_for, problem):
    st.subheader("Multi-energy Comparison")
    n = len(dataset.energies)
    if dataset.contrasts is not None or n < 2 or dataset.values.shape != (n, len(dataset.q)):
        st.caption("Load raw ΔI at two or more energies to compare energy subsets.")
        return
    order = sorted(range(n), key=dataset.energies.__getitem__)
    label = lambda i: f"{dataset.energies[i]:g} keV"
    sizes = st.multiselect("Configurations to compare", range(1, n + 1),
                           default=list(range(1, min(n, 4) + 1)), format_func=lambda size: f"{size}E",
                           key="inv_pref_energy_sizes")
    method = st.radio("Observable for two or more energies", ["Shared-reference contrasts", "Raw ΔI"],
                      horizontal=True, key="inv_pref_energy_estimand")
    shared = method == "Shared-reference contrasts"
    reference = (st.selectbox("Shared reference energy", order, format_func=label, key="inv_pref_energy_reference")
                 if shared and any(size > 1 for size in sizes) else order[0])
    remaining = [i for i in reversed(order) if i != reference]
    configs = []
    for size in sorted(sizes):
        default = [order[0]] if size == 1 else sorted([reference, *remaining[:size-1]], key=order.index)
        selected = st.multiselect(f"{size}E photon energies", order, default=default, max_selections=size,
                                  format_func=label, key=f"inv_pref_energy_subset_{size}")
        configs.append((sorted(selected, key=order.index), reference if shared and size > 1 else None))
    budget_name = st.radio("Measurement budget", ["Equal precision per energy", "Fixed total budget"],
                           horizontal=True, key="inv_pref_energy_budget")
    total = 1.
    if budget_name == "Fixed total budget":
        with st.expander("Advanced measurement settings"):
            total = st.number_input("Total measurement proxy", min_value=.0001, value=1., key="inv_pref_energy_total")
    st.caption("Fixed total distributes the same proxy equally across each subset. Both options describe numerical sensitivity, with experimental uncertainty unspecified.")
    error = problem
    if not error and (not configs or any(len(selected) != size or (ref is not None and ref not in selected)
                       for size, (selected, ref) in zip(sorted(sizes), configs))):
        error = "Select the required number of photon energies for each configuration, including the shared reference."
    if error:
        st.caption(error)
    trigger = st.button("Run Multi-energy Comparison", key="inv_run_energy", disabled=bool(error))
    if error:
        if "inv_result_energy" in st.session_state:
            st.info("Inputs changed. Resolve the current inputs to view matching results.")
        return
    seal = signature(dataset.fingerprint, model_key, configs, budget_name, total, settings, count, max_work)
    budget = MeasurementBudget(total=total) if budget_name == "Fixed total budget" else MeasurementBudget()

    result = run_result("energy", seal, trigger, lambda: {
        **compare_energy_subsets(dataset, model, configs, budget, max_work, lambda: options_for(model, settings, count)),
        "configuration_signature": seal, "optimizer_settings": settings, "requested_starts": count,
    })
    if result is None:
        return
    runs = result["runs"]
    summary = []
    for run in runs:
        fit, info = run["fit"], run["fit"]["energy_information"]
        summary.append({"Configuration": f"{len(run['energies_keV'])}E", "Energies (keV)": ", ".join(map(str, run["energies_keV"])),
                        "Observable": "Shared-reference contrasts" if run["reference_energy_keV"] is not None else "Raw ΔI",
                        **{f"{name} fitted": value for name, value in zip(fit["parameter_names"], fit["parameters"])
                           if name != "p"},
                        "Excitation fraction": fit["population"], "RMS residual (e²)": fit["rms"],
                        "Numerical rank": info["rank"], "Scaled singular values": info["singular_values"].tolist(),
                        "Condition number": fmt(info["condition_number"]), "Independent contrasts": info["independent_contrasts"],
                        "Relative information change": run["relative_information_change"]})
    st.dataframe(summary, hide_index=True)
    st.caption(f"Common q · {len(runs[0]['q'])} points · {runs[0]['q'][0]:g}–{runs[0]['q'][-1]:g} Å⁻¹. Information change uses the squared minimum singular value relative to the first configuration.")
    selected = st.selectbox("Inspect comparison", range(len(runs)), format_func=lambda i: summary[i]["Configuration"],
                            key="inv_pref_energy_inspect")
    run = runs[selected]
    fit, info = run["fit"], run["fit"]["energy_information"]
    plot_curves(run["q"], run["observed"], {"Fitted": fit["prediction"]}, "inv_energy_curves", labels=run["labels"])
    diagnostic = st.expander("Comparison covariance and identifiability", key="inv_pref_diagnostics_energy", on_change="rerun")
    if diagnostic.open:
        with diagnostic:
            st.write("Raw energy covariance")
            st.dataframe(info["raw_covariance"])
            st.write("Covariance of fitted signal")
            st.dataframe(info["transformed_covariance"])
            diagnostic_panel(fit, run["q"], "inv_energy")
    download_json("Download multi-energy results", result, "multi_energy")
