"""Streamlit interface for comparing all selected energy combinations."""
from dataclasses import replace

import streamlit as st

from .energy_comparison import (
    combination_counts, compare_energy_subsets, comparison_grid, comparison_summary,
    comparison_work, energy_label, ensure_batch_work, model_metadata,
)
from .inverse_session import run_result, signature
from .inverse_ui_results import (
    diagnostic_panel, download_csv, download_json, fit_summary, fmt, geometry_panels,
    parameters_table, plot_curves,
)
from .validation import CalculationError


def show_model(dataset, model, settings):
    st.markdown("**Current structural fitting model**")
    ref = dataset.reference
    st.write(f"Pump-off reference · {ref.source_file} · job {ref.job_index + 1} · frame {ref.frame_index + 1}")
    behavior = "Optimize" if settings["fit_population"] else "Fix"
    st.write(f"Excitation fraction · {behavior} · {settings['population']:g}")
    if model is None:
        st.caption("Define valid displacement modes above to enable comparison.")
        return
    st.dataframe([{
        "Motion": m.name,
        "Affected atoms": ", ".join(f"{i} · {ref.elements[i]}" for i in m.affected_atoms),
        "Displacement definition": m.definition,
        "Behavior": "Fix" if m.fixed else "Optimize",
        "Initial or fixed (Å)": m.initial,
        "Minimum (Å)": m.lower,
        "Maximum (Å)": m.upper,
        "Scale (Å)": m.scale,
    } for m in model.modes], hide_index=True)


def show_results(result, dataset):
    runs = result["runs"]
    summary = comparison_summary(runs)
    for size in result["combination_counts"]:
        group = [row for row in summary if row["Energy count"] == size]
        visible = [{**row, "Condition number": fmt(row.get("Condition number"))} for row in group]
        st.markdown(f"**{size}E · {len(group)} combinations**")
        st.dataframe(visible, hide_index=True)
        converged = [row for row in group if row.get("Converged") and row["Free parameters"]
                     and row["Numerical rank"] == row["Free parameters"]]
        if converged:
            largest = max(row["Minimum singular value"] for row in converged)
            leaders = " / ".join(row["Energies (keV)"] for row in converged if row["Minimum singular value"] == largest)
            st.caption(f"Largest minimum singular value among converged full-rank fits · {leaders} keV ({fmt(largest)})")
    st.caption("Identifiability is local to each fitted parameter point. Numerical sensitivity alone cannot establish "
               "recovery accuracy, uniqueness, or experimental performance. Residuals use each combination’s observable.")
    q = result["requested_q_Ainv"][result["common_q_mask"]]
    st.caption(f"Common q · {len(q)} points · {q[0]:g}–{q[-1]:g} Å⁻¹")
    download_csv("Download multi-energy summary CSV", summary, "multi_energy_summary")
    download_json("Download multi-energy results", {**result, "summary": summary}, "multi_energy")

    selected = st.selectbox("Inspect energy combination", range(len(runs)),
                            format_func=lambda i: f"{len(runs[i]['energies_keV'])}E · {energy_label(runs[i]['energies_keV'])} keV",
                            key="inv_pref_energy_inspect")
    run = runs[selected]
    if run["status"] == "failed":
        st.error(run["error"])
        return
    fit, info = run["fit"], run["fit"]["energy_information"]
    fit_summary(fit)
    st.dataframe(parameters_table(fit), hide_index=True)
    st.caption(f"Fitted or fixed displacements (Å) · " + ", ".join(
        f"{mode['name']} {fmt(value)}" for mode in fit["parameter_registry"]
        if (value := fit["geometry"].metadata["inverse_mode_amplitudes_A"].get(mode["id"])) is not None))
    plot_curves(run["q"], run["observed"], {"Fitted": fit["prediction"]}, "inv_energy_curves", labels=run["labels"])
    geometry_panels(dataset.reference, fit["geometry"], "inv_energy_geometry", fit["parameter_registry"],
                    result_title="Recovered geometry")
    diagnostic = st.expander("Comparison covariance and identifiability", key="inv_pref_diagnostics_energy", on_change="rerun")
    if diagnostic.open:
        with diagnostic:
            st.caption(f"{result['covariance_source']} · independent contrasts {info['independent_contrasts']}")
            if run["reference_energy_keV"] is not None:
                st.write(f"Internal reference · {run['reference_energy_keV']:g} keV")
                st.dataframe(run["contrast_matrix"])
            for name, matrix in (("Raw energy covariance", info["raw_covariance"]),
                                 ("Covariance of fitted signal", info["transformed_covariance"])):
                st.write(name)
                st.dataframe(matrix if matrix.ndim == 2 else matrix[0])
                if matrix.ndim == 3:
                    st.caption("First q block shown. All blocks are in the JSON export.")
            diagnostic_panel(fit, run["q"], "inv_energy")


def energy_panel(dataset, model, model_key, settings, count, max_work, options_for, problem):
    st.subheader("Multi-energy Comparison")
    st.caption("Compare the recovery and identifiability of the current structural modes across photon-energy combinations.")
    with st.container(key="inv_energy_model"):
        show_model(dataset, model, settings)
    n = len(dataset.energies)
    if dataset.contrasts is not None or not n or dataset.values.shape != (n, len(dataset.q)):
        st.caption("Load energy-resolved ΔI observations to compare photon energies.")
        return
    st.caption("Single energies use ΔI. Larger combinations use independent differences against their lowest energy.")
    if dataset.covariance is None:
        st.caption("Numerical weighting follows the Phase 3 unit covariance convention. Experimental covariance is unspecified.")
    with st.container(key="inv_energy_controls"):
        energies = sorted(dataset.energies)
        chosen = st.multiselect("Photon energies to compare", energies, default=energies,
                                format_func=lambda energy: f"{energy_label((energy,))} keV", key="inv_pref_compare_photons")
        sizes = st.multiselect("Number of energies to compare", range(1, len(chosen) + 1),
                               default=list(range(1, len(chosen) + 1)), format_func=lambda size: f"{size}E",
                               key="inv_pref_compare_sizes")
        counts = combination_counts(len(chosen), sizes)
        total = sum(counts.values())
        st.caption("Combination counts · " + " · ".join(f"{size}E: {amount:,}" for size, amount in counts.items())
                   if counts else "Combination counts · none")
        st.write(f"Total configurations · {total:,}")
        selected = [dataset.energies.index(energy) for energy in sorted(chosen)]
        error = problem or (None if total else "Select photon energies and at least one energy count.")
        if not error:
            try:
                common = comparison_grid(dataset, selected)
                unit_work, work = comparison_work(dataset, int(common.sum()), counts)
                ensure_batch_work(work)
                if unit_work * max(counts) > max_work:
                    st.warning("Some combinations exceed the current per-fit work limit. They will be recorded as failed.")
            except CalculationError as exc:
                error = str(exc)
        if error:
            st.caption(error)
        trigger = st.button("Run Multi-energy Comparison", key="inv_run_energy", disabled=bool(error))
    if error:
        if "inv_result_energy" in st.session_state:
            st.info("Inputs changed. Resolve the current inputs to view matching results.")
        return

    seal = signature("automated energy comparison", replace(dataset, active=None).fingerprint, model_key,
                     selected, list(counts), settings, count, max_work)

    def operation():
        options = options_for(model, settings, count, with_progress=False)
        bar = st.progress(0., text=f"Completed 0 / {total} energy combinations")

        def progress(done, total):
            bar.progress(done / total, text=f"Completed {done} / {total} energy combinations")

        result = compare_energy_subsets(dataset, model, selected, counts, max_work, options, progress=progress)
        return {**result, "configuration_signature": seal, "optimizer_settings": settings, "requested_starts": count,
                "multistart_initial_guesses": options["starts"], "structure_model": model_metadata(model, settings)}

    result = run_result("energy", seal, trigger, operation)
    if result is not None:
        show_results(result, dataset)
