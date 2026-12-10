"""Streamlit workflow for geometry-based Debye scattering."""
import hashlib
import json
from dataclasses import dataclass

import streamlit as st
import xraydb

from .calculator import SOURCE_LABELS, edge_label, edge_offset
from .debye import molecular_domain
from .feasibility import RESTRICTION_LABEL
from .feasibility_app import show_accessibility, show_q_range
from .inverse_session import transfer_and_open
from .gaussian_parser import parse_geometry
from .geometry import align_frames, GeometryError, GeometryFrame
from .geometry_explorer import explore
from .molecular_path import render_path
from .molecular_energies import energy_inputs, evaluate_energies
from .molecular_export import csv_export, json_export
from .molecular_results import evaluate, plot, render
from .molecular_viewers import show_viewers
from .sources import SOURCES, pair_edges
from .validation import CalculationError, WORKSPACE_DOMAIN, q_grid
from .workspace_state import MOLECULAR_UPLOAD_REVISION

PRECISIONS = {"standard": "Fast", "high": "High precision"}


@dataclass(frozen=True)
class ParsedUpload:
    name: str
    frames: tuple[GeometryFrame, ...] = ()
    error: str | None = None


def add_uploads(widget):
    stored = st.session_state.setdefault("molecular_uploads", {})
    for upload in st.session_state[widget]:
        raw = upload.getvalue()
        sha = hashlib.sha256(raw).hexdigest()
        if sha in stored:
            continue
        try:
            stored[sha] = ParsedUpload(upload.name, tuple(parse_geometry(raw, upload.name)))
        except (GeometryError, ValueError) as exc:
            stored[sha] = ParsedUpload(upload.name, error=str(exc))


def remove_upload(sha):
    removed = st.session_state["molecular_uploads"].pop(sha)
    ids = {frame.frame_id for frame in removed.frames}
    result = st.session_state.get("molecular_result")
    if result and ids.intersection((result["reference"].frame_id, result["target"].frame_id)):
        st.session_state.pop("molecular_result")
    path = st.session_state.get("molecular_path")
    if path and (path[0][0] in ids or ids.intersection(path[0][2])):
        st.session_state.pop("molecular_path")
    # Empty the transient upload control so removed files can be selected again.
    st.session_state[MOLECULAR_UPLOAD_REVISION] = st.session_state.get(MOLECULAR_UPLOAD_REVISION, 0) + 1


def uploads():
    revision = st.session_state.get(MOLECULAR_UPLOAD_REVISION, 0)
    widget = f"molecular_files_{revision}" if revision else "molecular_files"
    st.file_uploader("Gaussian / XYZ files (one or more)", type=["gjf", "com", "out", "log", "xyz"],
                     accept_multiple_files=True, key=widget, on_change=add_uploads, args=(widget,))
    frames = list(st.session_state.get("molecular_test_frames", []))
    stored = st.session_state.get("molecular_uploads", {})
    if stored:
        st.markdown("**Workspace files**")
    for sha, item in stored.items():
        info, action = st.columns([3, 1])
        if item.error:
            info.error(f"{item.name} · {item.error}")
        else:
            info.caption(f"{item.name} · {len(item.frames)} structures · SHA-256 {sha}")
            frames.extend(item.frames)
        action.button(f"Remove {item.name}", key=f"molecular_remove_{sha}", on_click=remove_upload, args=(sha,))
    if len({f.frame_id for f in frames}) != len(frames):
        st.error("Duplicate frame identities. Remove repeated inputs.")
        return []
    return frames


def edges_for_structure(frame, selection, target_element, source):
    all_elements = tuple(dict.fromkeys(frame.elements))
    preferred = tuple(dict.fromkeys((target_element, *(frame.elements[i] for i in selection))))
    edges = pair_edges(all_elements, "XrayDB")
    for element in preferred:
        major = [f"{e['shell']} {e['energy_keV']:.8g} keV" for e in edges
                 if e["element"] == element and e["shell"] in ("K", "L1", "L2", "L3")]
        if major:
            st.caption(f"{element} nominal edges · " + " · ".join(major))
    target = [e for e in edges if e["element"] == target_element]
    with st.expander("Absorption edges and source domains"):
        st.caption("Nominal atomic energies from XrayDB 4.5.8. Source-specific boundaries govern evaluation.")
        st.dataframe([{ "Element": e["element"], "Shell": e["shell"], "Energy (keV)": e["energy_keV"]}
                      for e in edges], hide_index=True)
        options = [None, *range(len(target))]
        index = st.selectbox("Enear offset reference", options,
                             format_func=lambda i: "Nearest target-element edge" if i is None else edge_label(target[i]),
                             key=f"molecular_offset_{target_element}")
        try:
            domain = molecular_domain(frame, source)
            st.caption(f"Source energy envelope · {domain['min_keV']:.10g}–{domain['max_keV']:.10g} keV")
            st.json(domain, expanded=False)
        except CalculationError as exc:
            st.caption(str(exc))
    return target if index is None else [target[index]]


def render_energies(series, calculation):
    st.subheader("Energy-resolved scattering")
    table = series.table
    q = table.q_Ainv.to_numpy()
    curves = {f"{energy:g} keV": table[f"delta_I_{i}_e2"].to_numpy(dtype=float)
              for i, energy in enumerate(series.energies, 1)}
    plot(q, curves, "Single-energy differences", "ΔI (relative electrons²)", None, "molecular_energy_series")
    if series.contrast_matrix is not None:
        curves = {f"Contrast {i}": table[f"contrast_{i}_e2"].to_numpy(dtype=float)
                  for i in range(1, len(series.contrast_matrix) + 1)}
        plot(q, curves, "Energy contrasts", "Contrast (relative electrons²)", None, "molecular_energy_contrasts")
    metadata = {**series.provenance(), **{key: calculation[key] for key in (
        "calculation_id", "calculator_version", "source", "source_provenance", "precision", "domain_mode",
    )}}
    st.download_button("Download energy-resolved CSV", csv_export(table), "molecular_energies.csv", on_click="ignore")
    st.download_button("Download energy-resolved JSON", json_export(table, metadata), "molecular_energies.json",
                       on_click="ignore")


def render_workspace():
    st.header("Molecular Scattering & Contrast")
    st.caption("Simulate molecular scattering and double-difference signals from atomic structures.")
    frames = uploads()
    if not frames:
        st.caption("Upload Gaussian or XYZ structures to compare pump-off and pump-on geometries.")
        return
    geometry = explore(frames)
    if geometry is None:
        return
    reference, target, eligible, profile = geometry
    try:
        align_frames(reference, target)
    except GeometryError:
        st.error("The selected structures must have the same atom count and element ordering.")
        return
    selection = show_viewers(reference, target)
    st.subheader("Scattering Conditions")
    source = st.selectbox("Molecular scattering source", SOURCES, format_func=SOURCE_LABELS.get, key="molecular_source")
    elements = sorted(set(reference.elements), key=xraydb.atomic_number)
    previous = st.session_state.get("molecular_target_element")
    if previous not in elements:
        st.session_state["molecular_target_element"] = "Br" if "Br" in elements else elements[0]
        st.caption(f"Default target element · {st.session_state['molecular_target_element']}")
    target_element = st.selectbox("Target anomalous element", elements, key="molecular_target_element")
    st.caption("The target element sets the pair classes. All atoms contribute to total D(q).")
    edges = edges_for_structure(reference, selection, target_element, source)
    a, b = st.columns(2)
    near = a.number_input("Molecular Enear (keV)", value=13.45, format="%.6f", key="molecular_near")
    far = b.number_input("Molecular Efar (keV)", value=12., format="%.6f", key="molecular_far")
    extra = st.text_input("Additional photon energies (keV)", placeholder="13.00, 13.40",
                          help="Separate energies with commas. Remove a value to exclude it.",
                          key="molecular_extra_energies")
    contrast_text = ""
    with st.expander("Custom energy contrasts"):
        st.caption("Enter JSON rows with one coefficient per energy. Column order is far, near, then additional energies.")
        contrast_text = st.text_area("Contrast matrix (JSON)", key="molecular_energy_matrix", placeholder="[[-1, 1]]")
    energy_error = None
    series_energies, matrix = (), None
    if extra.strip() or contrast_text.strip():
        try:
            additions = tuple(float(value.strip()) for value in extra.split(",")) if extra.strip() else ()
            matrix = json.loads(contrast_text) if contrast_text.strip() else None
            if contrast_text.strip() and matrix is None:
                raise CalculationError("Enter an array of contrast rows.")
            series_energies, matrix = energy_inputs((far, near, *additions), matrix)
        except (ValueError, TypeError) as exc:
            energy_error = str(exc)
    offset = edge_offset(near, edges)
    if offset:
        a.caption(offset)
    with st.expander("Advanced settings"):
        precision = st.selectbox("Calculation precision", tuple(PRECISIONS), format_func=PRECISIONS.get,
                                 key="molecular_precision")
        st.caption("Fast · recommended for routine calculations and structure exploration."
                   if precision == "standard" else "High precision · reduces numerical cancellation error using 65-digit arithmetic.")
        comparisons = st.multiselect("Molecular source comparison", SOURCES, format_func=SOURCE_LABELS.get,
                                     key="molecular_comparisons")
    st.subheader("q Scan")
    a, b, c = st.columns(3)
    qlo = a.number_input("qmin (Å⁻¹)", value=.2, key="molecular_qlo")
    qhi = b.number_input("qmax (Å⁻¹)", value=6., key="molecular_qhi")
    step = c.number_input("q step (Å⁻¹)", value=.02, format="%.6f", key="molecular_qstep")
    energies = {"Enear": near, "Efar": far}
    if series_energies:
        energies.update({f"E{i}": energy for i, energy in enumerate(series_energies[2:], 3)})
    if near is not None and far is not None:
        st.caption(f"Fixed Enear {near:.6g} keV · Efar {far:.6g} keV")
    show_accessibility(None, energies)
    show_q_range(qlo, qhi, energies, key="molecular_qhi")
    restriction = st.checkbox(RESTRICTION_LABEL, value=True, key="molecular_restrict_physical")
    signature = (reference.frame_id, target.frame_id, reference.fingerprint,
                 target.fingerprint, source, near, far, qlo, qhi, step, precision, restriction,
                 target_element, tuple(comparisons), series_energies, contrast_text if contrast_text.strip() else "")
    if energy_error:
        st.error(f"Photon energies or contrasts · {energy_error}")
    if st.button("Calculate molecular scattering", type="primary", key="molecular_calculate", disabled=bool(energy_error)):
        st.session_state.pop("molecular_result", None)
        try:
            q = q_grid(qlo, qhi, step)
            result = evaluate(reference, target, q, near, far, source, WORKSPACE_DOMAIN, precision, restriction,
                              target_element, comparisons)
            if series_energies:
                result["energy_series"] = evaluate_energies(reference, target, q, series_energies, source,
                                                             WORKSPACE_DOMAIN, precision, restriction, matrix)
            st.session_state["molecular_result"] = {**result, "signature": signature}
        except (ValueError, ArithmeticError) as exc:
            st.error(str(exc))
    saved = st.session_state.get("molecular_result")
    if saved and not energy_error and saved["signature"] == signature:
        series = saved.get("energy_series")
        transferable = bool(saved["metadata"]["physical_feasibility"]["evaluated_indices"])
        if series is not None:
            transferable = bool(((series.physical & series.evaluated).all(axis=0)
                                 & (series.table.q_Ainv.to_numpy() > 0)).any())
        if not transferable:
            st.caption("Inverse analysis requires at least one common physically accessible q > 0.")
        st.button("Send to Inverse Analysis", key="molecular_send_inverse",
                  on_click=transfer_and_open, args=(saved,), disabled=not transferable)
        if message := st.session_state.get("inv_transfer_error"):
            st.error(message)
        render(saved, profile, selection)
        if series is not None:
            render_energies(series, saved["metadata"])
    elif saved:
        st.info("Scattering inputs changed. Calculate again; old results are hidden.")
    render_path(reference, eligible, frames, (qlo, qhi, step), near, far, source, WORKSPACE_DOMAIN, precision, restriction, profile, selection)
