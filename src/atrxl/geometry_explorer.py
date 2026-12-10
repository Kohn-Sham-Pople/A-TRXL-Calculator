"""Geometry selection and potential-energy display."""
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from .energy_profile import (
    IRC_EVIDENCE, TS_REFERENCE, coordinate_options, energy_profile, group_label, groups_by_job,
    is_endpoint, point_label, profile_axis, profile_evidence,
)
from .molecular_export import csv_export, json_export, normal
from .plot_click import clicked

OFF_KEY, ON_KEY = "molecular_ref", "molecular_target"
OFF, ON = "Pump-off (Reference)", "Pump-on (Target)"
STATE_COLORS = {"OFF": "#2575cc", "ON": "#d36620"}


def concise_label(frame, *, file=False):
    text = point_label(frame)
    if frame.irc_direction:
        text += f" · {frame.irc_direction}"
    return f"{text} · {frame.source_file} / Job {frame.job_index + 1}" if file else text


def select_job(groups, label, key):
    return st.selectbox(label, list(groups), format_func=lambda k: group_label(groups[k][0]), key=key)


def choose_coordinate(frames, key):
    names = coordinate_options(frames)
    if len(names) > 1:
        return st.selectbox("Scan coordinate", range(len(names)), format_func=names.__getitem__, key=key)
    return 0


def describe_point(frame, x, xlabel, energy=None, unit=None):
    text = concise_label(frame)
    if x is not None and xlabel not in ("File frame index", "Optimization step"):
        text += f" · {xlabel} = {x:.6g}"
    if energy is not None and unit:
        text += f" · {energy:.6g} {unit}"
    return text


def profile_figure(frames, x, y, xlabel, ylabel, off, on, revision=None):
    ids = [f.frame_id for f in frames]
    labels = [point_label(f) for f in frames]
    # Break across excluded endpoint numbers while retaining repeated coordinate identities.
    xs, ys, keys, names = [], [], [], []
    for i, (a, b, fid, label) in enumerate(zip(x, y, ids, labels)):
        skipped = i and any(
            k in frames[i].metadata and k in frames[i-1].metadata
            and abs(frames[i].metadata[k] - frames[i-1].metadata[k]) > 1
            for k in ("scan_point_index", "irc_point_number")
        )
        wrapped = (i and xlabel.startswith("Dihedral angle") and a is not None and x[i-1] is not None
                   and abs(a - x[i-1]) > 180)
        if skipped or wrapped:
            xs.append(None); ys.append(None); keys.append(None); names.append(None)
        xs.append(a); ys.append(b); keys.append(fid); names.append(label)
    fig = go.Figure(go.Scatter(
        x=xs, y=ys, customdata=keys, text=names, meta="geometry", mode="lines+markers",
        name="Energy", showlegend=False, connectgaps=False,
        hovertemplate="%{text}<br>%{x:.6g}<br>%{y:.7g}<extra></extra>",
    ))
    marked = [(label, ids.index(fid)) for label, fid in (("OFF", off), ("ON", on))
              if fid in ids and y[ids.index(fid)] is not None and x[ids.index(fid)] is not None]
    for label, i in marked:
        fig.add_trace(go.Scatter(
            x=[x[i]], y=[y[i]], customdata=[ids[i]], meta="geometry",
            text=[label], mode="markers+text", textposition="top center" if label == "OFF" else "bottom center",
            marker={"color": STATE_COLORS[label], "size": 18 if label == "OFF" else 10,
                    "symbol": "circle-open" if label == "OFF" else "diamond"},
            name=label, hovertemplate=f"{labels[i]} · {label}<extra></extra>",
        ))
    fig.update_layout(xaxis_title=xlabel, yaxis_title=ylabel, height=420, template="plotly_white",
                      clickmode="event", uirevision=revision or f"{xlabel}:{ylabel}", margin={"t": 20})
    fig.update_yaxes(tickformat=".7~g", exponentformat="none")
    return fig


def explore(frames):
    st.header("Scan / IRC Explorer")
    include = st.checkbox("Include intermediate and unconverged structures", key="molecular_include_all")
    eligible = [f for f in frames if is_endpoint(f)]
    available = frames if include else eligible
    with st.expander("Advanced metadata & parsing warnings"):
        notices = list(dict.fromkeys(w for f in frames for w in f.metadata.get("warnings", ())))
        for notice in notices:
            st.caption(notice)
        st.json(normal([f.record() for f in frames]), expanded=False)
        raw = pd.DataFrame([{"Point": point_label(f), "Native coordinate": str(f.scan_coordinate),
                             "Unverified IRC raw energy": f.metadata.get("corrected_endpoint_energy_raw")}
                            for f in frames if f.scan_coordinate is not None or
                            f.metadata.get("corrected_endpoint_energy_raw") is not None])
        if not raw.empty:
            st.dataframe(raw, hide_index=True)
    if not available:
        st.caption("No eligible endpoint is available. Enable intermediate and unconverged structures to inspect other frames.")
        return None
    groups = groups_by_job(available)
    group = select_job(groups, "File / job / branch", "molecular_explorer_group")
    shown = groups[group]
    coordinate = choose_coordinate(shown, "molecular_profile_coordinate")
    x, xlabel = profile_axis(shown, coordinate)
    records = []
    for frame, value in zip(shown, x):
        row = {"Point": point_label(frame)}
        if xlabel not in ("File frame index", "Optimization step"):
            row[xlabel] = value
        if frame.irc_direction:
            row["Direction"] = frame.irc_direction.title()
        if frame.calculation_type in ("XYZ", "Cartesian", "Gaussian Cartesian input"):
            row["Atoms"] = len(frame.elements)
        else:
            row["Status"] = frame.convergence_status.replace("_", " ").title()
        records.append(row)

    a, b = st.columns(2)
    unit = a.selectbox("Energy unit", ["kcal/mol", "Hartree", "eV", "kJ/mol"], key="molecular_profile_unit")
    representation = b.radio("Energy representation", ["Relative", "Absolute"], horizontal=True, key="molecular_representation")
    evidence_groups = profile_evidence(shown)
    evidence = evidence_groups[0] if evidence_groups else None
    if len(evidence_groups) > 1:
        with st.expander("Advanced energy evidence"):
            evidence = st.selectbox("Verified energy group", evidence_groups, key="molecular_profile_evidence",
                                    format_func=lambda group: f"{group[0]} · group {evidence_groups.index(group)+1}")
    reference, selected = None, None
    if representation == "Relative":
        options = ["Lowest-energy geometry", "First geometry", "User-selected geometry"]
        if evidence and evidence[0] == IRC_EVIDENCE:
            options.append(TS_REFERENCE)
        reference = st.selectbox("Relative energy reference", options, key="molecular_profile_reference")
        if reference == "User-selected geometry":
            selected = st.selectbox("Reference geometry for energy", [f.frame_id for f in shown],
                                    format_func={f.frame_id: point_label(f) for f in shown}.get,
                                    key="molecular_profile_reference_frame")
    y, metadata = energy_profile(shown, unit, reference, selected, evidence=evidence)
    for record, value in zip(records, y):
        if evidence_groups or shown[0].calculation_type not in ("XYZ", "Cartesian", "Gaussian Cartesian input"):
            record[f"{representation} energy ({unit})"] = value
    common = [key for record in records for key in record]
    st.dataframe(pd.DataFrame(records, columns=list(dict.fromkeys(common))), hide_index=True)
    metadata.update({"source_file": shown[0].source_file, "job_index": shown[0].job_index,
                     "coordinate_axis": xlabel, "coordinate_parameter": coordinate,
                     "energy_evidence": evidence[0] if evidence else None,
                     "frame_mapping": [{"frame_id": f.frame_id, "coordinate": c, "energy": e,
                                        "source_sha256": f.source_sha256, "direction": f.irc_direction,
                                        "original_energy": f.energy_value, "original_energy_unit": f.energy_unit,
                                        **f.metadata.get("irc_summary_energy", {})}
                                       for f, c, e in zip(shown, x, y)]})
    lookup = {f.frame_id: f for f in available}
    for key, default in ((OFF_KEY, available[0].frame_id), (ON_KEY, available[-1].frame_id)):
        if st.session_state.get(key) not in lookup:
            st.session_state[key] = default
    st.subheader("Potential Energy Profile")
    mode = st.radio("Select structure", [OFF, ON], horizontal=True, key="molecular_profile_role")
    selectable = {f.frame_id for f, vx, vy in zip(shown, x, y) if vx is not None and vy is not None}
    revision = f"{group}:{coordinate}:{unit}:{representation}:{reference}:{selected}:{evidence}"
    token = f"{mode}:{revision}"
    event = clicked(["molecular_energy_panel"], "geometry", token, key="molecular_profile_click")
    if isinstance(event, str) and event in selectable:
        st.session_state[OFF_KEY if mode == OFF else ON_KEY] = event

    if selectable:
        figure = profile_figure(shown, x, y, xlabel, f"{representation} energy ({unit})",
                                st.session_state[OFF_KEY], st.session_state[ON_KEY], revision)
        with st.container(key="molecular_energy_panel"):
            st.plotly_chart(figure, key="molecular_profile")
        if metadata["reference_frame_id"]:
            st.caption(f"Energy reference · {point_label(lookup[metadata['reference_frame_id']])} · {reference}")
        elif reference == TS_REFERENCE:
            st.caption("Energy reference · Gaussian summary TS energy")
        if len(selectable) < len(shown):
            st.warning(f"{len(shown) - len(selectable)} point(s) lack a verified coordinate or energy for this profile.")
    else:
        st.caption("No verified energy profile for the selected reference and structures. Select geometries from the lists below.")

    def swap():
        st.session_state[OFF_KEY], st.session_state[ON_KEY] = st.session_state[ON_KEY], st.session_state[OFF_KEY]

    st.subheader("Pump-off / Pump-on Selection")
    a, b = st.columns(2)
    multiple = len(groups) > 1
    labels = {f.frame_id: concise_label(f, file=multiple) for f in available}
    rid = a.selectbox(OFF, list(lookup), format_func=labels.get, key=OFF_KEY)
    tid = b.selectbox(ON, list(lookup), format_func=labels.get, key=ON_KEY)
    st.button("Swap Pump-off / Pump-on", on_click=swap)
    for column, tag, fid in ((a, "OFF", rid), (b, "ON", tid)):
        if fid in {f.frame_id for f in shown}:
            i = next(i for i, f in enumerate(shown) if f.frame_id == fid)
            column.caption(f"{tag} · {describe_point(lookup[fid], x[i], xlabel, y[i], unit)}")
    with st.expander("Energy profile exports"):
        table = pd.DataFrame(metadata["frame_mapping"])
        st.download_button("Energy profile CSV", csv_export(table), "energy_profile.csv", on_click="ignore")
        st.download_button("Energy profile JSON", json_export(table, metadata), "energy_profile.json", on_click="ignore")
    return lookup[rid], lookup[tid], eligible, metadata
