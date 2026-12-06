"""Streamlit adapters for the validated Stage 2 analysis methods."""

from dataclasses import replace
import json

import numpy as np
import streamlit as st

from .competing_models import ModelCandidate, alternating_q_holdout, compare_models, source_sensitivity, weak_direction
from .inverse import InverseForward, StructuralModel
from .inverse_session import ERRORS, context_for, run_result, signature
from .inverse_ui_inputs import SOURCE_OPTIONS, build_mode, mode_editor, parse_list
from .inverse_ui_results import diagnostic_panel, download_json, fmt, geometry_panels, plot_curves
from .model_mismatch import (ElectronicCorrection, GaussianBaseline, InverseConfiguration, TruthConfiguration,
                              TruthForward, analyze_mismatch)
from .multi_energy import EnergyTransform, MeasurementBudget, shared_reference
from .validation import CalculationError


def energy_preset(energies):
    n = len(energies)
    options = [k for k in (1, 2, 3, 4, 6) if k <= n]
    labels = [f"{k}E" for k in options] + ["Custom"]
    preset = st.selectbox("Energy configuration", labels, index=len(labels)-2 if options else 0,
                          key="inv_pref_energy_preset")
    if preset == "Custom":
        return sorted(st.multiselect("Energy values (keV)", range(n), default=list(range(n)),
                                     format_func=lambda i: f"{energies[i]:g} keV", key="inv_pref_custom_energies"))
    k = int(preset[:-1])
    if n == 6:
        return {1: [0], 2: [0, 5], 3: [0, 4, 5], 4: [0, 2, 4, 5], 6: list(range(6))}[k]
    return np.linspace(0, n-1, k, dtype=int).tolist()


def energy_panel(dataset, model, model_key, settings, count, max_work, options_for):
    st.subheader("Multi-energy information analysis")
    st.caption("Shared-reference covariance and budget assumptions describe numerical sensitivity.")
    if dataset.active is not None and len(dataset.values) != len(dataset.energies):
        st.info("Load raw multi-energy or contrast-only CSV, a Molecular handoff, or the synthetic benchmark.")
        return
    selected = list(range(len(dataset.energies))) if dataset.contrasts is not None else energy_preset(dataset.energies)
    energies = [dataset.energies[i] for i in selected]
    st.caption("Measured energies (keV) · " + " / ".join(f"{e:g}" for e in energies))
    estimand = "Declared contrast matrix"
    reference_index, matrix = 0, ""
    if dataset.contrasts is None:
        estimand = st.selectbox("Analysis observable", ["Raw ΔI"] + (["Shared-reference contrasts", "Custom contrasts"]
                                if len(energies) > 1 else []), key="inv_pref_energy_estimand")
        if estimand == "Shared-reference contrasts":
            reference_index = st.selectbox("Reference energy", range(len(energies)),
                                           format_func=lambda i: f"{energies[i]:g} keV", key="inv_pref_energy_reference")
        elif estimand == "Custom contrasts":
            suggested = json.dumps(shared_reference(len(energies)).tolist())
            matrix = st.text_area("Analysis contrast matrix (JSON)", suggested, key="inv_pref_custom_contrast")
    else:
        st.caption("The uploaded contrast matrix and energy order are fixed by the observations.")

    budget = st.selectbox("Measurement budget", ["Equal precision per energy", "Fixed total budget", "Declared covariance"],
                          key="inv_pref_energy_budget")
    covariance_input = fractions_input = ""
    total = 1.
    if budget == "Fixed total budget":
        total = st.number_input("Total measurement proxy", min_value=.0001, value=1., key="inv_pref_energy_total")
        fractions_input = st.text_input("Allocation fractions (blank for uniform)", key="inv_pref_energy_fractions")
    elif budget == "Declared covariance":
        st.caption("Supply an M×M matrix or Nq blocks of M×M values on the requested q grid.")
        covariance_input = st.text_area("Raw covariance (JSON)", json.dumps(np.eye(len(energies)).tolist()),
                                        key="inv_pref_energy_covariance")
    baseline = st.number_input("Comparable baseline σmin (0 omits gain/loss)", min_value=0., value=0.,
                               format="%.7g", key="inv_pref_baseline_sigma")
    st.caption("The same population and solver settings from Refinement & identifiability apply.")
    trigger = st.button("Run multi-energy analysis", disabled=not energies, type="primary", key="inv_run_energy")
    seal = signature(dataset.fingerprint, model_key, selected, estimand, reference_index, matrix, budget,
                     total, fractions_input, covariance_input, baseline, settings, count, max_work)

    def operation():
        contrasts = None
        if estimand == "Shared-reference contrasts":
            contrasts = shared_reference(len(energies), reference_index)
        elif estimand == "Custom contrasts":
            contrasts = np.asarray(json.loads(matrix), dtype=float)
        fractions = parse_list(fractions_input, "Allocation fractions") if fractions_input.strip() else None
        covariance = json.loads(covariance_input) if budget == "Declared covariance" else None
        allocation = (MeasurementBudget(total=total, allocation=fractions) if budget == "Fixed total budget"
                      else MeasurementBudget() if covariance is None else None)
        forward = dataset.joint(selected=selected, contrasts=contrasts, budget=allocation, covariance=covariance,
                                max_work=max_work)
        fit = forward.fit(model, **options_for(model, settings, count))
        info = fit["energy_information"]
        raw = info["raw_energy_jacobian"]
        scales = info["parameter_scales"]
        # Compare budget proxies at the same fitted geometry and population.
        comparisons = []
        for name, choice in [("Equal precision per energy", MeasurementBudget()),
                             ("Fixed total budget", MeasurementBudget(total=total, allocation=fractions))]:
            transform = EnergyTransform(len(energies), len(forward.obs.q),
                                        contrasts=info["contrast_matrix"], budget=choice)
            details = transform.information(raw, scales, rtol=settings["rank_rtol"])
            comparisons.append({"budget": name, "sigma_min": details["sigma_min"], "rank": details["rank"],
                                "condition": details["condition_number"]})
        gain = (info["sigma_min"]/baseline)**2 - 1 if baseline and info["sigma_min"] is not None else None
        return {"fit": fit, "q": forward.obs.q, "observed": forward.obs.y, "comparison": comparisons,
                "provenance": forward.provenance(), "relative_gain": gain, "baseline_sigma_min": baseline,
                "configuration_signature": seal, "optimizer_settings": settings, "requested_starts": count,
                "max_work": max_work, "collision_guard_A": model.minimum_distance_A,
                "observation_metadata": dataset.metadata}

    result = run_result("energy", seal, trigger, operation)
    if result is None:
        return
    fit, q, info = result["fit"], result["q"], result["fit"]["energy_information"]
    a, b, c = st.columns(3)
    a.metric("Independent contrasts", info["independent_contrasts"])
    b.metric("Minimum singular value", fmt(info["sigma_min"]))
    c.metric("Relative information change", fmt(result["relative_gain"]))
    st.dataframe(result["comparison"], hide_index=True)
    st.caption(f"Fitted p · {fmt(fit['population'])} · {'Free p' if settings['fit_population'] else 'Known p'} · {fit['message']}")
    st.dataframe({"Parameter": fit["parameter_names"], "Fitted value": fit["parameters"],
                  "Active bound": fit["active_mask"]}, hide_index=True)
    plot_curves(q, result["observed"], {"Joint fit": fit["prediction"]}, "inv_energy_curves")
    with st.expander("Contrast, q mask and covariance"):
        st.write(f"Transform rank · {info['transform_rank']}")
        if info["contrast_matrix"] is not None:
            st.dataframe(info["contrast_matrix"])
        raw, transformed = info["raw_covariance"], info["transformed_covariance"]
        if raw.ndim == 3:
            i = st.selectbox("Covariance q block", range(len(q)), format_func=lambda i: f"{q[i]:.8g} Å⁻¹",
                             key="inv_pref_q_covariance")
            raw, transformed = raw[i], transformed[i]
        st.write("Raw covariance")
        st.dataframe(raw)
        st.write("Transformed covariance")
        st.dataframe(transformed)
        provenance = result["provenance"]
        st.dataframe({"Requested physical q": provenance["requested_q_Ainv"],
                      "Common physical mask": provenance["common_q_mask"]}, hide_index=True)
        for warning in provenance["numerical_warnings"]:
            st.caption(warning)
    diagnostics_tab = st.expander("Joint identifiability", key="inv_pref_diagnostics_energy", on_change="rerun")
    if diagnostics_tab.open:
        with diagnostics_tab:
            diagnostic_panel(fit, q, "inv_energy")
    download_json("Download multi-energy results", result, "multi_energy")


def competing_panel(dataset, model, model_key, settings, count, max_work, options_for):
    st.subheader("Competing structural models")
    mode_ids = [m.parameter_id for m in model.modes]
    restricted = st.multiselect("Restricted model parameters", mode_ids, default=mode_ids[:-1],
                                key="inv_pref_restricted_modes")
    alternatives = [s.strip() for s in st.text_input("Alternative registry IDs (comma separated)",
                                                     key="inv_pref_alt_model_ids").split(",") if s.strip()]
    if len(set(alternatives)) != len(alternatives) or set(alternatives) & {"Full model", "Restricted model", "No change"}:
        st.error("Use unique alternative IDs distinct from the built-in model names.")
        return
    if alternatives:
        choice = st.selectbox("Edit alternative registry", alternatives, key="inv_pref_alt_edit")
        mode_editor(dataset.reference, scope=f"alt_{choice}")
    registries = st.session_state.get("inv_registries", {})
    alternative_rows = {label: registries.get((dataset.reference.fingerprint, f"alt_{label}"), {})
                        for label in alternatives}
    a, b, c = st.columns(3)
    hold = a.checkbox("Alternating-q holdout", value=True, key="inv_pref_compare_holdout")
    step = b.number_input("Weak-direction perturbation (Å)", min_value=0., value=0., step=.01,
                          key="inv_pref_weak_amplitude")
    sources = [s for s in ("Henke_Br_swap", "NIST_Br_swap") if s != dataset.source]
    source = c.selectbox("Br-source sensitivity", [None, *sources], format_func=lambda v: v or "Off",
                         disabled=dataset.active is None, key="inv_pref_compare_source")
    cap = st.number_input("Model comparison work limit", min_value=1, value=100_000_000, step=100_000,
                          key="inv_pref_compare_limit")
    trigger = st.button("Compare structural models", type="primary", key="inv_run_competing")
    seal = signature(dataset.fingerprint, model_key, settings, count, max_work, restricted,
                     alternative_rows, hold, step, source, cap)

    def operation():
        forward = context_for(dataset, max_work)
        empty = StructuralModel(dataset.reference, (), model.minimum_distance_A)
        families = {"Full model": model, "No change": empty}
        if restricted:
            nested = tuple(mode for mode in model.modes if mode.parameter_id in restricted)
            families["Restricted model"] = StructuralModel(model.reference, nested, model.minimum_distance_A)
        for label, rows in alternative_rows.items():
            families[label] = StructuralModel(model.reference, tuple(build_mode(model.reference, v) for v in rows.values()),
                                              model.minimum_distance_A)
        candidates = []
        solver = None
        for label, entry in families.items():
            # One deterministic start generator for refinement, candidates and holdout.
            config = options_for(entry, settings, count, with_progress=False)
            starts = config.pop("starts")
            solver = {k: v for k, v in config.items() if k not in ("population", "fit_population")}
            candidates.append(ModelCandidate(label, entry, tuple(starts)))
        bar = st.progress(0., text="Starting model comparison")
        result = compare_models(forward, candidates, population=settings["population"],
                                fit_population=settings["fit_population"], fit_options=solver, max_work=cap,
                                progress=lambda k, n, label: bar.progress(k/n, text=f"Models {k} / {n} · {label}"))
        best = next(row["fit"] for row in result["models"] if row["model_id"] == "Full model")
        extra = {}
        if hold:
            holdout = {}
            for index, entry in enumerate(candidates, 1):
                holdout[entry.model_id] = alternating_q_holdout(forward, entry.model, starts=entry.starts, **settings)
                bar.progress(index/len(candidates), text=f"Holdout models {index} / {len(candidates)}")
            extra["holdout"] = holdout
        if step and model.free_modes:
            scales = best["diagnostics"]["parameter_scales"][:len(model.free_modes)]
            direction = best["diagnostics"]["weakest_direction"][:len(model.free_modes)]*scales
            extra["weak_direction"] = weak_direction(forward, model, best["parameters"][:len(model.free_modes)],
                                                      direction, [0, step], population=best["population"])
        if source is not None and dataset.active is not None:
            alternate = InverseForward(replace(dataset.active, source=source), dataset.reference, max_work=max_work)
            extra["source_sensitivity"] = source_sensitivity(best, alternate)
        return {**result, **extra, "q": forward.obs.q, "configuration_signature": seal,
                "optimizer_settings": settings, "requested_starts": count, "max_work": max_work,
                "comparison_work_limit": cap, "collision_guard_A": model.minimum_distance_A,
                "observation_metadata": dataset.metadata}

    result = run_result("competing", seal, trigger, operation)
    if result is None:
        return
    rows = result["models"]
    st.dataframe([{"Rank": r["rank"], "Model": r["model_id"], "Parameters": r["parameter_count"],
                   "RMS (e²)": r["fit"]["rms"], "Relative L2": r["fit"]["relative_l2"],
                   "Objective RMS": r["fit"]["objective_rms"], "Near best": r["near_best"],
                   "Exact zero residual": r["zero_residual"],
                   "Symmetry": r["geometry_comparison_to_best"]["symmetry"]} for r in rows], hide_index=True)
    st.caption("Proper rotation and same-element correspondence are checked separately from pair-distance multisets.")
    selected = st.selectbox("Inspect model", range(len(rows)), format_func=lambda i: rows[i]["model_id"],
                            key="inv_pref_inspect_model")
    fit = rows[selected]["fit"]
    st.dataframe({"Parameter": fit["parameter_names"], "Fitted value": fit["parameters"],
                  "Active bound": fit["active_mask"]}, hide_index=True)
    with st.expander("Optimizer starts and symmetry details"):
        st.dataframe([{"Start": i+1, "Converged": r["success"], "Evaluations": r["nfev"], "RMS": r["rms"],
                       "Active bounds": r["active_mask"].tolist()} for i, r in enumerate(fit["all_starts"])], hide_index=True)
        download_json("Download geometric comparison", rows[selected]["geometry_comparison_to_best"], "competing_geometry")
    chosen = list(dict.fromkeys([selected, *range(min(3, len(rows)))]))
    plot_curves(result["q"], result["observation"], {rows[i]["model_id"]: rows[i]["fit"]["prediction"] for i in chosen},
                "inv_competing_curves")
    geometry_panels(dataset.reference, fit["geometry"], "inv_competing_geometry")
    gap = rows[selected]["geometry_comparison_to_best"]["element_pair_multiset_deltas_A"]
    st.dataframe([{"Element pair": key, "Sorted distance differences (Å)": value.tolist()} for key, value in gap.items()],
                 hide_index=True)
    if "holdout" in result:
        st.write("Alternating-q holdout")
        st.dataframe([{"Model": name, "Training RMS (e²)": values["train"]["rms"],
                       "Holdout RMS (e²)": values["holdout"]["rms"]}
                      for name, values in result["holdout"].items()], hide_index=True)
    if "weak_direction" in result:
        tail = result["weak_direction"][-1]
        st.caption(f"Weak direction · {fmt(tail['amplitude_A'])} Å amplitude · RMS change {fmt(tail['rms'])} e²")
    if "source_sensitivity" in result:
        st.caption(f"Br-source sensitivity · fixed geometry RMS {fmt(result['source_sensitivity']['rms'])} e²")
    download_json("Download competing-model results", result, "competing_models")


def mismatch_panel(dataset, model, model_key, settings, count, max_work, options_for):
    st.subheader("Model mismatch")
    st.caption("Controlled synthetic truth and a geometry-only inverse fit share the reference geometry.")
    truth_tab, inverse_tab = st.tabs(["Synthetic truth", "Inverse configuration"])
    with truth_tab:
        a, b, c = st.columns(3)
        near = a.number_input("Truth near energy (keV)", min_value=.001, value=13.45, key="inv_pref_truth_near")
        far = b.number_input("Truth far energy (keV)", min_value=.001, value=12., key="inv_pref_truth_far")
        pop = c.number_input("True population", min_value=0., max_value=1., value=.65, key="inv_pref_truth_p")
        truth_source = st.selectbox("Truth factor source", SOURCE_OPTIONS, key="inv_pref_truth_source")
        truth_theta = [st.number_input(f"Truth {m.name} (Å)", min_value=m.lower, max_value=m.upper,
                                       value=m.initial, format="%.6f", key=f"inv_pref_truth_theta_{m.parameter_id}")
                       for m in model.free_modes]
        electronic = st.checkbox("Apply synthetic electronic-state correction", key="inv_pref_truth_electronic")
        correction = None
        if electronic:
            a, b, c = st.columns(3)
            profile = a.selectbox("Br correction profile", ("gaussian", "flat"), key="inv_pref_truth_profile")
            real = b.number_input("Br Δf′ (electrons)", value=.05, format="%.6f", key="inv_pref_truth_real")
            imag = c.number_input("Br Δf″ (electrons)", value=.01, format="%.6f", key="inv_pref_truth_imag")
            correction = ElectronicCorrection(real, imag, profile)
        missing = st.checkbox("Add truth-only Cartesian displacement", key="inv_pref_truth_omitted")
        extras = ()
        if missing:
            modes = mode_editor(dataset.reference, "truth_omitted")
            extras = tuple((m, m.initial) for m in modes)
        additive = st.checkbox("Add synthetic Gaussian baseline", key="inv_pref_truth_additive")
        baseline = None
        if additive:
            amplitude = st.number_input("Baseline amplitude (e²)", value=.05, format="%.6f", key="inv_pref_baseline_amp")
            baseline = GaussianBaseline(amplitude)
    with inverse_tab:
        a, b = st.columns(2)
        inverse_source = a.selectbox("Assumed inverse factor source", SOURCE_OPTIONS, key="inv_pref_mismatch_source")
        p = b.number_input("Assumed inverse population", min_value=0., max_value=1., value=1.,
                           key="inv_pref_mismatch_p")
        free = b.checkbox("Fit inverse population", key="inv_pref_mismatch_free")
        cut = a.number_input("Relative residual cut", min_value=1e-6, value=.01, format="%.6f",
                             key="inv_pref_bias_relative")
        bias = b.number_input("Absolute bias cut (Å)", min_value=1e-6, value=.001, format="%.6f",
                              key="inv_pref_bias_absolute")
        st.caption("These cuts flag descriptive numerical sensitivity. The Br correction is a synthetic factor perturbation.")
    trigger = st.button("Run mismatch analysis", type="primary", key="inv_run_mismatch")
    seal = signature(dataset.fingerprint, model_key, near, far, pop, truth_source, truth_theta, correction,
                     [(m.record(), a) for m, a in extras], baseline, inverse_source, p, free, cut, bias,
                     settings, count, max_work)

    def operation():
        q = dataset.q[dataset.q > 0]
        forward = TruthForward(dataset.reference, q, (near, far), source=truth_source, max_work=max_work)
        generated = forward.generate(model, truth_theta, TruthConfiguration(pop, correction, baseline),
                                     omitted_modes=extras)
        inverse = InverseConfiguration(source=inverse_source, population=p, fit_population=free)
        config = options_for(model, settings | {"population": p, "fit_population": free}, count)
        config.pop("population")
        config.pop("fit_population")
        result = analyze_mismatch(generated, model, inverse, residual_cut=cut, bias_cut_A=bias,
                                  fit_options=config, max_work=max_work)
        return {**result, "configuration_signature": seal, "requested_starts": count,
                "collision_guard_A": model.minimum_distance_A}

    result = run_result("mismatch", seal, trigger, operation)
    if result is None:
        return
    truth, fit = result["truth"], result["fit"]
    a, b, c = st.columns(3)
    a.metric("Maximum parameter bias (Å)", fmt(result["maximum_absolute_parameter_bias_A"]))
    b.metric("Relative residual", fmt(fit["relative_l2"]))
    c.metric("Population bias", fmt(result["population_bias"]))
    st.caption(f"{fit['scientific_classification'].replace('_', ' ')} · {fit['message']}")
    if result["small_residual_high_bias"]:
        st.warning("Small residual with a high structural bias under the declared cuts.")
    st.dataframe([{"Parameter": k, **v} for k, v in result["shared_parameter_bias"].items()], hide_index=True)
    plot_curves(fit["q_Ainv"], result["fitted_observation"], {"Inverse fit": fit["prediction"]}, "inv_mismatch_curves")
    geometry_panels(truth["geometry"], fit["geometry"], "inv_mismatch_geometry",
                    reference_title="Synthetic truth", result_title="Recovered geometry")
    st.dataframe([{"Pair class": k, "Sorted distance difference (Å)": v.tolist()} for k, v in
                  result["geometry_comparison"]["element_pair_multiset_deltas_A"].items()], hide_index=True)
    download_json("Download model-mismatch results", result, "model_mismatch")


def advanced_workspace(dataset, model, model_key, settings, count, max_work, options_for):
    mode = st.radio("Advanced workflow", ["Multi-energy", "Competing models", "Model mismatch"], horizontal=True,
                    key="inv_pref_advanced")
    panel = {"Multi-energy": energy_panel, "Competing models": competing_panel,
             "Model mismatch": mismatch_panel}[mode]
    try:
        panel(dataset, model, model_key, settings, count, max_work, options_for)
    except ERRORS as exc:
        st.error(str(exc))
