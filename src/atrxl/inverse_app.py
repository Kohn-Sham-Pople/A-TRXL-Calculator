"""Streamlit workspace for structural recovery and advanced diagnostics."""

import json

import numpy as np
import streamlit as st

from .geometry import make_frame
from .energy_profile import is_endpoint
from .inverse import candidate_search, refine
from .inverse_session import ERRORS, INVERSE_PAGE, context_for, parse_uploads, run_result, runtime_info, signature
from .inverse_ui_advanced import energy_panel
from .inverse_ui_inputs import GEOMETRY_EXT, frame_label, motion_controls, observations_input, structure_model, uploader
from .inverse_ui_results import download_csv, download_json, fmt, geometry_panels, plot_curves, render_fit, xyz_text
from .validation import CalculationError


def population_controls(key):
    st.markdown("**Excitation fraction**")
    a, b = st.columns(2)
    fitted = a.checkbox("Fit excitation fraction", key=f"inv_pref_free_{key}")
    value = b.number_input("Initial p" if fitted else "Fixed p", min_value=0., max_value=1., value=1.,
                           step=.05, key=f"inv_pref_p_{key}")
    return value, fitted


def optimizer_controls(rows, reference, p, free):
    with st.expander("Advanced optimizer settings"):
        a, b, c = st.columns(3)
        count = a.number_input("Multistarts", min_value=1, max_value=32, value=9, step=1, key="inv_pref_starts",
                               help="Number of starting guesses tried by the bounded optimizer.")
        steps = b.number_input("Maximum function evaluations", min_value=1, max_value=5000, value=700, step=1,
                               key="inv_pref_steps", help="Maximum residual evaluations allowed per optimization run.")
        tol = c.number_input("Solver tolerance", min_value=1e-15, max_value=1e-2, value=1e-12,
                             format="%.2e", key="inv_pref_tol", help="Convergence tolerance for the least-squares solver.")
        max_work = a.number_input("Maximum work (atoms² × q × energies)", min_value=1, value=2_000_000,
                                  step=100_000, key="inv_pref_work", help="Limits the size of each forward fitting context.")
        p_scale = (b.number_input("Population scale", min_value=1e-8, value=1., key="inv_pref_pscale",
                                  help="Dimensionless scale for fitted excitation fraction and its sensitivity.")
                   if free else 1.)
        rank = c.number_input("Relative rank tolerance", min_value=1e-15, max_value=.1, value=1e-10,
                              format="%.2e", key="inv_pref_rank_tol",
                              help="Singular values below this fraction of the largest are treated as numerically zero.")
        guard = a.number_input("Minimum pair separation (Å)", min_value=.01, value=.75, step=.05,
                               key="inv_pref_guard_model", help="All pair distances must exceed this value throughout the bounds.")
        for pid, row in rows.items():
            if not row["fixed"]:
                row["scale"] = st.number_input(f"Parameter scale · {row['name'] or 'Unnamed displacement'} (Å)",
                                               min_value=1e-8, value=row["scale"], format="%.6f",
                                               key=f"inv_pref_scale_{reference.fingerprint[:12]}_{pid}",
                                               help="Characteristic amplitude for optimization and scaled identifiability.")
        st.download_button("Download runtime diagnostics", json.dumps(runtime_info(), indent=2), "atrxl-runtime.json",
                           on_click="ignore", mime="application/json")
    return {"population": p, "fit_population": free, "max_nfev": steps,
            "solver_tol": tol, "rank_rtol": rank, "population_scale": p_scale}, count, max_work, guard


def fit_options(model, settings, count, *, with_progress=True):
    lo, hi = model.bounds
    initial = np.asarray([m.initial for m in model.free_modes])
    if settings["fit_population"]:
        initial = np.r_[initial, settings["population"]]
        lo, hi = np.r_[lo, 0.], np.r_[hi, 1.]
    starts = [initial]
    if initial.size:
        fractions = np.random.default_rng(314159).uniform(.15, .85, (count-1, len(initial)))
        starts.extend((1-fractions)*lo + fractions*hi)
    options = {**settings, "starts": starts}
    if with_progress:
        bar = st.progress(0., text="Starting refinement")
        options["progress"] = lambda done, total: bar.progress(done/total, text=f"Completed starts {done} / {total}")
    return options


def fit_payload(forward, reference, fit, dataset):
    return {"reference": reference, "q": forward.obs.q, "observed": forward.obs.y, "fit": fit,
            "observation_origin": dataset.origin, "observation_metadata": dataset.metadata,
            "configuration_signature": dataset.fingerprint}


def refinement(dataset, model, model_key, settings, count, max_work, problem):
    if problem:
        st.warning(problem)
    trigger = st.button("Run Structure Fitting", type="primary", key="inv_run_refine", disabled=bool(problem))
    if problem:
        if "inv_result_refinement" in st.session_state:
            st.info("Inputs changed. Resolve the current inputs to view matching results.")
        return
    seal = signature(dataset.fingerprint, model_key, settings, count, max_work)

    def operation():
        forward = context_for(dataset, max_work)
        options = fit_options(model, settings, count)
        fit = forward.fit(model, **options) if dataset.active is None else refine(forward, model, **options)
        return {**fit_payload(forward, dataset.reference, fit, dataset),
                "configuration_signature": seal, "optimizer_settings": settings,
                "requested_starts": count, "max_work": max_work,
                "collision_guard_A": model.minimum_distance_A}

    result = run_result("refinement", seal, trigger, operation)
    if result is not None:
        render_fit(result, "inv_refine")
    return result


def demo_candidates(reference):
    xyz = reference.coordinates_angstrom
    result = []
    for name, displacement, origin in (("Reference", 0., 0.), ("Stretch A", .1, 0.),
                                       ("Stretch B · translated", .1, 1.), ("Compression", -.1, 0.)):
        coords = xyz + [0, origin, 0]
        coords[:, 0] += [-displacement/2, displacement/2]
        result.append(make_frame(reference.elements, coords, name=name))
    return result


def candidate_panel(dataset):
    st.subheader("Candidate search")
    uploaded = uploader("Candidate Gaussian / XYZ library", "candidates", GEOMETRY_EXT, multiple=True)
    reference = dataset.reference
    frames = []
    try:
        if uploaded:
            frames.extend(parse_uploads("candidates", uploaded))
        if len({f.frame_id for f in frames}) != len(frames):
            raise CalculationError("Candidate frame identities repeat. Remove duplicate files.")
    except ERRORS as exc:
        st.error(str(exc))
        return
    if not frames:
        st.info("Load a library to choose candidate frames.")
        return
    endpoints = [frame for frame in frames if is_endpoint(frame)]
    if len(endpoints) != len(frames):
        include = st.checkbox("Include intermediate geometries", key="inv_pref_candidate_intermediates")
        if not include:
            frames = endpoints
    if not frames:
        st.info("This library has no accepted endpoints. Enable intermediate geometries to inspect the available frames.")
        return
    by_id = {f.frame_id: f for f in frames}
    ids = st.multiselect("Candidate frames", list(by_id), default=list(by_id) if len(by_id) <= 15 else [],
                         format_func=lambda i: frame_label(by_id[i]), key="inv_pref_candidate_frames")
    with st.expander("Explicit atom mapping and limits"):
        st.caption("For reordered atoms, enter each candidate's target index in reference order. Indices start at zero. Same-element correspondence is user-declared.")
        chosen = st.selectbox("Candidate mapping to edit", [None, *ids],
                              format_func=lambda i: "Select a candidate" if i is None else frame_label(by_id[i]),
                              key="inv_pref_edit_mapping")
        if chosen is not None:
            st.text_input("Candidate mapping · JSON index list", key=f"inv_pref_mapping_{chosen}")
        cap = st.number_input("Candidate work limit (atoms² × q × frames)", min_value=1, value=100_000_000,
                              step=100_000, key="inv_pref_candidate_cap")
    mapping = {i: st.session_state.get(f"inv_pref_mapping_{i}") for i in ids
               if st.session_state.get(f"inv_pref_mapping_{i}", "").strip()}
    p, free = population_controls("candidates")
    trigger = st.button("Run Candidate Search", type="primary", disabled=not ids, key="inv_run_candidates")
    seal = signature(dataset.fingerprint, [(i, by_id[i].fingerprint) for i in ids], mapping, cap, p, free)

    def operation():
        forward = context_for(dataset, 2_000_000)
        resolved = {i: json.loads(text) for i, text in mapping.items()}
        result = candidate_search(forward, [by_id[i] for i in ids], population=p, fit_population=free,
                                  mappings=resolved, max_work=cap)
        return {"rows": result, "q": forward.obs.q, "observed": forward.obs.y,
                "configuration_signature": seal, "observation_metadata": dataset.metadata,
                "configuration": {"population": p, "fit_population": free, "work_limit": cap,
                                  "explicit_mappings": resolved}}

    result = run_result("candidates", seal, trigger, operation)
    if result is None:
        return
    rows = result["rows"]
    summary = [{"rank": r["rank"], "frame_id": r["frame_id"], "candidate": by_id[r["frame_id"]].source_file,
                "rms_e2": r["rms"], "objective_rms": r["objective_rms"], "relative_l2": r["relative_l2"],
                "population": r["population"], "near_best": r["near_best"]} for r in rows]
    st.dataframe(summary, hide_index=True)
    tied = [by_id[i].source_file for i in rows[0]["tied_best_ids"]]
    st.caption("Best-fit group · " + ", ".join(tied))
    selected = st.selectbox("Inspect candidate", range(len(rows)), format_func=lambda i: frame_label(by_id[rows[i]["frame_id"]]),
                            key="inv_pref_inspect_candidate")
    compare = st.multiselect("Overlay additional predictions", [i for i in range(len(rows)) if i != selected],
                             format_func=lambda i: frame_label(by_id[rows[i]["frame_id"]]), max_selections=3,
                             key="inv_pref_overlay_candidates")
    row = rows[selected]
    st.metric("Candidate p", fmt(row["population"]))
    if row["population"] is None:
        st.caption("Population is unidentifiable at the numerical response tolerance.")
    plot_curves(result["q"], result["observed"],
                {f"{i+1} · {by_id[rows[i]['frame_id']].source_file}": rows[i]["prediction"] for i in [selected, *compare]},
                "inv_candidate_curves")
    geometry_panels(reference, row["geometry"], "inv_candidate_geometry", result_title="Candidate geometry", expanded=True)
    st.download_button("Download candidate XYZ", xyz_text(row["geometry"]), "candidate.xyz",
                       mime="chemical/x-xyz", on_click="ignore")
    download_csv("Download candidate ranking CSV", summary, "candidate_ranking")
    download_json("Download candidate analysis JSON", {**result, "selected_candidate_id": row["frame_id"]}, "candidates")


def render_inverse():
    st.header(INVERSE_PAGE)
    st.caption("Fit Cartesian structure and excitation fraction to molecular scattering observations.")
    data_tab, search_tab, fit_tab = st.tabs(
        ["Observation & Reference", "Candidate Search", "Structure Fitting"],
        key="inv_pref_workspace_tab", on_change="rerun",
    )
    with data_tab:
        dataset = observations_input()
    if dataset is None:
        for panel in (search_tab, fit_tab):
            with panel:
                st.info("Load an observation and reference structure in Observation & Reference.")
        return
    with search_tab:
        candidate_panel(dataset)
    with fit_tab:
        rows = motion_controls(dataset.reference)
        p, free = population_controls("fit")
        settings, count, max_work, guard = optimizer_controls(rows, dataset.reference, p, free)
        model, model_key = None, None
        problem = None if rows else "Add at least one displacement to define the structure being fitted."
        if rows:
            try:
                model, model_key = structure_model(dataset.reference, rows, guard)
            except ERRORS as exc:
                problem = str(exc)
        refinement(dataset, model, model_key, settings, count, max_work, problem)
        st.divider()
        energy_panel(dataset, model, model_key, settings, count, max_work, fit_options, problem)
