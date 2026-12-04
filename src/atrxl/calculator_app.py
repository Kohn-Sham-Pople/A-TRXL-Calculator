"""Streamlit controls and results for the atomic Calculator workspace."""
import pandas as pd
import streamlit as st

from .calculator import (
    SCAN_COLUMNS, SOURCE_LABELS, Y_COLUMNS, edge_label, edge_offset, run_calculation,
)
from .element_selector import element_selector
from .feasibility import RESTRICTION_LABEL, accessible, minimum_energy
from .feasibility_app import good, show_accessibility, show_q_range
from .export import csv_bytes, json_bytes, results_json
from .plotting import interactive, png
from .sources import SOURCES, pair_domain, pair_edges, source_availability
from .validation import CalculationError

MAJOR_SHELLS = ("K", "L1", "L2", "L3")
SCAN_LABELS = {
    "E": ("Energy Scan", "Photon energy E (keV)", "energy_scan"),
    "Efar": ("Efar Scan", "Efar (keV)", "efar_scan"),
    "Enear": ("Enear Scan", "Enear (keV)", "enear_scan"),
    "q": ("q Scan", "Physical q (Å⁻¹)", "q_scan"),
}
SOURCE_STYLES = {
    "XrayDB": ("#1f77b4", "solid"),
    "Henke": ("#d55e00", "dash"),
    "NIST": ("#007f5f", "dot"),
    "Henke_Br_swap": ("#9a4f96", "dashdot"),
    "NIST_Br_swap": ("#684c32", "longdash"),
}
CONDITIONS = {
    "q_Ainv": ("q", "Å⁻¹"),
    "energy_keV": ("E", "keV"),
    "energy_far_keV": ("Efar", "keV"),
    "energy_near_keV": ("Enear", "keV"),
}


def fixed_conditions(values, variable=None):
    return " · ".join(
        f"{CONDITIONS[key][0]} = {value:.8g} {CONDITIONS[key][1]}"
        for key, value in values.items() if key != SCAN_COLUMNS.get(variable) and value is not None
    )


def show_absorption_edges(pair, edges):
    for atom in dict.fromkeys(pair):
        major = [
            f"{shell} {edge['energy_keV']:.8g} keV"
            for shell in MAJOR_SHELLS for edge in edges
            if edge["element"] == atom and edge["shell"] == shell
        ]
        if major:
            st.caption(f"{atom} nominal edges · " + " · ".join(major))
    with st.expander("Show all absorption edges"):
        st.caption("Nominal atomic energies from XrayDB 4.5.8. See Domain details for source-specific calculation boundaries.")
        st.dataframe(
            [{"Element": e["element"], "Shell": e["shell"], "Energy (keV)": e["energy_keV"]} for e in edges],
            hide_index=True,
        )
        index = st.selectbox(
            "Energy offset reference", [None, *range(len(edges))],
            format_func=lambda i: "Nearest nominal edge" if i is None else edge_label(edges[i]),
            key=f"offset_edge_{'_'.join(pair)}",
        )
    return edges if index is None else [edges[index]]


def show_domain_details(pair, sources):
    with st.expander("Domain details"):
        st.caption(
            "Phase 1 validation covers Br, C, O and H at 11.83–13.46 keV and physical q of "
            "0.20–6.00 Å⁻¹. q = 0 is an analytical diagnostic. Extended mode permits numerical exploration."
        )
        st.caption(
            "Scans use separate source bands. Fixed contrast energies are validated independently. "
            "Henke brackets locate interpolation boundaries. "
            "NIST tabulated edges and XrayDB nominal edges have separate provenance."
        )
        for source in sources:
            try:
                domain = pair_domain(pair, source)
            except CalculationError as exc:
                st.caption(f"{SOURCE_LABELS[source]} · {exc}")
                continue
            st.markdown(f"**{SOURCE_LABELS[source]}**")
            st.caption(f"Common energy-domain envelope · {domain['min_keV']:.10g}–{domain['max_keV']:.10g} keV")
            st.json(domain, expanded=False)


def energy_bounds(variable, enabled):
    labels = ("Energy", "emin", "emax") if variable in ("E", "Enear") else ("Efar", "efar_min", "efar_max")
    label, low_key, high_key = labels
    if variable == "Enear" and enabled:
        label = "Enear"
    low, high = st.columns(2)
    return (
        low.number_input(f"{label} min (keV)", value=11.83, format="%.6f", disabled=not enabled, key=low_key),
        high.number_input(f"{label} max (keV)", value=13.46, format="%.6f", disabled=not enabled, key=high_key),
    )


def downloads(frame, metadata, prefix):
    if not frame.empty:
        st.download_button(
            f"{prefix} CSV", csv_bytes(frame), f"{prefix}.csv", "text/csv", key=f"{prefix}_csv", on_click="ignore"
        )
        st.download_button(
            f"{prefix} JSON", results_json(frame, metadata), f"{prefix}.json", "application/json",
            key=f"{prefix}_json", on_click="ignore",
        )
    st.download_button(
        f"{prefix} metadata", json_bytes(metadata), f"{prefix}_metadata.json", "application/json",
        key=f"{prefix}_metadata", on_click="ignore",
    )


def show_notes(metadata):
    calculations = metadata.get("calculations", [metadata])
    for notice in dict.fromkeys(item["energy_notice"] for item in calculations if "energy_notice" in item):
        st.caption(notice)
    for item in calculations:
        if "scan_segments" in item:
            source = SOURCE_LABELS[item["source"]["source"]]
            missing = len(item["invalid_scan_points"])
            bands = len(item["scan_segments"])
            if missing or bands > 1:
                st.caption(f"{source} · {bands} evaluated segment(s) · {missing} unsupported grid point(s)")
    warnings = list(dict.fromkeys(warning for item in calculations for warning in item.get("warnings", ())))
    for warning in warnings:
        if warning.startswith(("Outside Phase 1", "Expanded species", "q=0")):
            st.caption(warning)
    with st.expander("Calculation notes and metadata"):
        for warning in warnings:
            st.write(warning)
        st.json(metadata, expanded=False)


def show_point(frame, metadata):
    output = metadata["calculation_mode"]
    if metadata["comparison_enabled"]:
        columns = ["W_e2"] if output == "W" else [
            "W_far_e2", "W_near_e2", "delta_W_e2", "relative_change_percent"
        ]
        table = frame[["source", *columns]].copy()
        primary = metadata["primary_source"]
        table["source"] = [
            SOURCE_LABELS[source] + (" (primary)" if source == primary else "") for source in table["source"]
        ]
        st.dataframe(table.rename(columns={
            "source": "Source", "W_e2": "W (e²)", "W_far_e2": "W_far (e²)", "W_near_e2": "W_near (e²)",
            "delta_W_e2": "ΔW (e²)", "relative_change_percent": "Relative change (%)",
        }), hide_index=True)
        return

    columns = [("W_e2", "W(q,E)")] if output == "W" else [
        ("W_far_e2", "W far"), ("W_near_e2", "W near"), ("delta_W_e2", "ΔW near − far")
    ]
    for display, (key, label) in zip(st.columns(len(columns)), columns):
        display.metric(f"{label} (e²)", f"{frame[key].iloc[0]:.10f}")
    st.dataframe(frame, hide_index=True)


def show_scan(frame, metadata, title, xlabel, prefix, conditions):
    output = metadata["calculation_mode"]
    variable = metadata["scan_variable"]
    grid = metadata["scan_grid"]
    primary = metadata["primary_source"]
    plot_title = f"{title} · {'–'.join(metadata['pair'])}"
    y_column = Y_COLUMNS[output]
    series, styles, segments = {}, {}, {}
    if not frame.empty:
        if metadata["comparison_enabled"]:
            source_frames = frame.groupby("source", sort=False)
        else:
            source_frames = [(primary, frame)]
        for source, rows in source_frames:
            values = rows[y_column].to_numpy()
            if not rows[y_column].notna().any():
                continue
            is_primary = source == primary
            if metadata["comparison_enabled"]:
                label = SOURCE_LABELS[source] + (" (primary)" if is_primary else "")
            else:
                label = f"{output} · {SOURCE_LABELS[source]}"
            series[label] = values
            color, dash = SOURCE_STYLES[source]
            styles[label] = {"color": color, "dash": dash, "width": 3 if is_primary else 1.7}
            if "scan_segment" in rows:
                segments[label] = rows.scan_segment.to_numpy(dtype=float, na_value=float("nan"))
    markers = [
        (edge["energy_keV"], f"{edge_label(edge)} · {edge['energy_keV']:.8g} keV")
        for edge in metadata["nominal_absorption_edges"]
        if variable != "q" and grid[0] <= edge["energy_keV"] <= grid[-1]
    ]
    if series or markers or "scan_status" in frame or metadata.get("physical_shading"):
        options = {
            "ylabel": f"{output} (electrons²)", "styles": styles, "markers": markers, "subtitle": conditions,
            "segments": segments, "shade": metadata.get("physical_shading"),
            "x_limits": (grid[0], grid[-1]) if variable != "q" else None,
        }
        st.plotly_chart(interactive(grid, series, xlabel, plot_title, **options), width="stretch", key=f"{prefix}_plot")
        st.download_button(
            f"{title} PNG", png(grid, series, xlabel, plot_title, **options), f"{prefix}.png", "image/png",
            key=f"{prefix}_png", on_click="ignore",
        )
    if markers:
        st.caption("Dashed vertical lines mark nominal XrayDB edges. Source-specific boundaries are listed in Domain details.")


def show_result(frame, metadata):
    variable = metadata["scan_variable"]
    title, xlabel, prefix = SCAN_LABELS[variable] if variable else ("Single-point result", None, "single_point")
    st.subheader(f"{title} · {metadata['calculation_mode']}")
    conditions = fixed_conditions(metadata["fixed_variables"])
    if conditions:
        st.caption(conditions)
    if "request_error" in metadata:
        st.error(metadata["request_error"])
    for source, error in metadata["source_failures"].items():
        st.error(f"{SOURCE_LABELS[source]} · {error}")
    if variable and metadata["scan_grid"] is not None:
        show_scan(frame, metadata, title, xlabel, prefix, conditions)
    elif variable is None and not frame.empty:
        show_point(frame, metadata)
    physical = metadata.get("physical_feasibility")
    if physical and physical["inaccessible_indices"]:
        status = "excluded" if physical["restrict_physical"] else "evaluated where source-supported"
        st.caption(f"Outside the theoretical physical limit · {len(physical['inaccessible_indices'])} point(s) · {status}")
    downloads(frame, metadata, prefix)
    show_notes(metadata)


def retain_hidden_values(*keys):
    # Streamlit normally removes state for widgets that were not rendered.
    for key in keys:
        if key in st.session_state:
            st.session_state[key] = st.session_state[key]


def render_calculator():
    st.header("1 — Single-point Calculation")
    a, b, c, d = st.columns(4)
    source = c.selectbox("Data source", SOURCES, format_func=SOURCE_LABELS.get, key="data_source")
    try:
        availability = source_availability(source)
        elements = tuple(availability["supported"])
        if not elements:
            raise CalculationError("No verified source factors available locally")
    except CalculationError as exc:
        st.error(str(exc))
        return

    atoms = []
    for column, label, key in [(a, "Element A", "element_a"), (b, "Element B", "element_b")]:
        with column:
            atoms.append(element_selector(label, elements, key=key))
    pair = tuple(atoms)
    domain_mode = d.selectbox("Domain mode", ["Default", "Extended"], key="domain_mode")
    edges = pair_edges(pair, "XrayDB")
    offset_edges = show_absorption_edges(pair, edges)
    with st.expander("Data source details"):
        st.caption(f"{SOURCE_LABELS[source]} · {len(elements)} verified neutral species")
        st.caption("Both atoms use the common XrayDB/Waasmaier–Kirfel neutral-atom f0.")
        missing = availability["unavailable"]
        if missing:
            st.write("Unavailable factors")
            st.table(pd.DataFrame(missing.items(), columns=["Element", "Reason"]))
    output = st.radio("Calculation mode", ["ΔW", "W"], horizontal=True, key="calculation_mode")
    a, b, c = st.columns(3)
    q = a.number_input("Physical q (Å⁻¹)", value=4., format="%.6f", key="q")
    if output == "W":
        energy = b.number_input("E (keV)", value=13.45, format="%.6f", key="energy")
        offset_column = b
        point = {"q_Ainv": q, "energy_keV": energy}
    else:
        far = b.number_input("Efar (keV)", value=12., format="%.6f", key="far")
        energy = c.number_input("Enear (keV)", value=13.45, format="%.6f", key="near")
        offset_column = c
        point = {"q_Ainv": q, "energy_far_keV": far, "energy_near_keV": energy}
    offset = edge_offset(energy, offset_edges)
    if offset:
        offset_column.caption(offset)

    conditions = {"E": energy} if output == "W" else {"Enear": energy, "Efar": far}
    show_accessibility(q, conditions)
    restrict = st.checkbox(RESTRICTION_LABEL, value=True, key="atomic_restrict_physical")
    compare = st.checkbox("Enable Source Comparison", key="enable_comparison")
    comparisons = ()
    if compare:
        comparisons = tuple(st.multiselect(
            "Comparison sources", tuple(SOURCE_LABELS), default=list(SOURCES), format_func=SOURCE_LABELS.get,
            key="comparison_sources",
        ))
    else:
        retain_hidden_values("comparison_sources")
    show_domain_details(pair, dict.fromkeys((source, *comparisons)))

    st.divider()
    st.header("2 — Energy Scan")
    enable_energy = st.checkbox("Enable Energy Scan", key="enable_energy")
    if output == "ΔW" and enable_energy:
        selection = st.selectbox("Scan variable", ["Efar", "Enear", "Both"], index=1, key="scan_variable")
        variables = ("Efar", "Enear") if selection == "Both" else (selection,)
    else:
        variables = ("E",) if output == "W" else ("Enear",)
        retain_hidden_values("scan_variable")
    if "Efar" not in variables:
        retain_hidden_values("efar_min", "efar_max")
    elif variables == ("Efar",):
        retain_hidden_values("emin", "emax")
    scans = {}
    if enable_energy and q is not None and q >= 0:
        st.caption(f"Minimum energy at fixed q: {minimum_energy(q):.6g} keV")
    for variable in variables:
        bounds = energy_bounds(variable, enable_energy)
        if enable_energy:
            scans[variable] = bounds
            st.caption(f"Fixed {fixed_conditions(point, variable)}")
            fixed_energy = far if variable == "Enear" else energy if variable == "Efar" else None
            if good(fixed_energy) and q is not None and not accessible(q, fixed_energy):
                st.caption(f"{variable} Scan · fixed energy is outside the physical limit for this q.")

    st.divider()
    st.header("3 — q Scan")
    enable_q = st.checkbox("Enable q Scan", key="enable_q")
    a, b, c = st.columns(3)
    qlo = a.number_input("qmin (Å⁻¹)", value=.2, disabled=not enable_q, key="qlo")
    qhi = b.number_input("qmax (Å⁻¹)", value=6., disabled=not enable_q, key="qhi")
    qstep = c.number_input("q step (Å⁻¹)", value=.02, format="%.6f", disabled=not enable_q, key="qstep")
    if enable_q:
        scans["q"] = (qlo, qhi, qstep)
        st.caption(f"Fixed {fixed_conditions(point, 'q')}")

    show_q_range(qlo, qhi, conditions, domain_mode, key="qhi", enabled=enable_q)
    signature = (pair, source, domain_mode, output, tuple(point.items()), compare, comparisons, tuple(scans.items()), restrict)
    if st.button("Calculate", type="primary", key="calculate"):
        results = {
            variable: run_calculation(
                pair, domain_mode, output, point, source, comparisons, variable=variable, bounds=bounds, compare=compare, restrict_physical=restrict
            )
            for variable, bounds in {None: (), **scans}.items()
        }
        st.session_state["result"] = {"signature": signature, "calculations": results}

    result = st.session_state.get("result")
    if result and result["signature"] != signature:
        st.info("Inputs changed. Click Calculate to generate results for these settings.")
    elif result:
        st.divider()
        for frame, metadata in result["calculations"].values():
            show_result(frame, metadata)
