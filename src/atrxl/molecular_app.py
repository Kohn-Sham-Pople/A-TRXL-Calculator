"""Streamlit workflow for geometry-based Debye scattering."""
import hashlib

import streamlit as st
import xraydb

from .calculator import SOURCE_LABELS, edge_label, edge_offset
from .debye import molecular_domain
from .feasibility import RESTRICTION_LABEL
from .feasibility_app import show_accessibility, show_q_range
from .inverse_session import parse_uploaded, transfer_and_open
from .geometry import align_frames, GeometryError
from .geometry_explorer import explore
from .molecular_path import render_path
from .molecular_results import evaluate, render
from .molecular_viewers import show_viewers
from .sources import SOURCES, pair_edges
from .validation import CalculationError, WORKSPACE_DOMAIN, q_grid

PRECISIONS = {"standard": "Fast", "high": "High precision"}


def uploads():
    files = st.file_uploader("Gaussian / XYZ files (one or more)", type=["gjf", "com", "out", "log", "xyz"],
                             accept_multiple_files=True, key="molecular_files")
    frames = list(st.session_state.get("molecular_test_frames", []))
    seen = set()
    for upload in files or ():
        raw = upload.getvalue()
        sha = hashlib.sha256(raw).hexdigest()
        if sha in seen:
            st.caption(f"{upload.name} · duplicate upload omitted")
            continue
        seen.add(sha)
        try:
            frames.extend(parse_uploaded(raw, upload.name))
        except (GeometryError, ValueError) as exc:
            st.error(f"{upload.name} · {exc}")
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
    if near is not None and far is not None:
        st.caption(f"Fixed Enear {near:.6g} keV · Efar {far:.6g} keV")
    show_accessibility(None, energies)
    show_q_range(qlo, qhi, energies, key="molecular_qhi")
    restriction = st.checkbox(RESTRICTION_LABEL, value=True, key="molecular_restrict_physical")
    signature = (tuple((f.frame_id, f.source_file) for f in frames), reference.frame_id, target.frame_id, reference.fingerprint,
                 target.fingerprint, source, near, far, qlo, qhi, step, precision, restriction,
                 target_element, tuple(comparisons))
    if st.button("Calculate molecular scattering", type="primary", key="molecular_calculate"):
        st.session_state.pop("molecular_result", None)
        try:
            q = q_grid(qlo, qhi, step)
            result = evaluate(reference, target, q, near, far, source, WORKSPACE_DOMAIN, precision, restriction,
                              target_element, comparisons)
            st.session_state["molecular_result"] = {**result, "signature": signature}
        except (ValueError, ArithmeticError) as exc:
            st.error(str(exc))
    saved = st.session_state.get("molecular_result")
    if saved and saved["signature"] == signature:
        st.button("Send to Inverse Analysis", key="molecular_send_inverse",
                  on_click=transfer_and_open, args=(saved,),
                  disabled=not saved["metadata"]["physical_feasibility"]["evaluated_indices"])
        if message := st.session_state.get("inv_transfer_error"):
            st.error(message)
        render(saved, profile, selection)
    elif saved:
        st.info("Scattering inputs changed. Calculate again; old results are hidden.")
    render_path(reference, eligible, frames, (qlo, qhi, step), near, far, source, WORKSPACE_DOMAIN, precision, restriction, profile, selection)
