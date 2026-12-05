"""Path selection, per-frame evaluation, and reaction-coordinate exports."""
from html import escape

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from . import __version__
from .difference import double_difference
from .energy_profile import coordinate_ready, frame_group, groups_by_job, point_label, profile_axis
from .geometry import align_frames
from .geometry_explorer import choose_coordinate, describe_point, select_job, concise_label
from .molecular_export import csv_export, json_export
from .molecular_results import plot, prepared_grid
from .molecular_viewers import valid_pair
from .sources import source_metadata
from .validation import CalculationError, q_grid


def evaluate_path(reference, frames, q, near, far, source, mode, precision, restriction, excluded_ids=()):
    mask, columns, physical, shade = prepared_grid(reference, q, near, far, source, mode, restriction)
    if not frames or len(frames) > 1000 or len({f.frame_id for f in frames}) != len(frames):
        raise CalculationError("Select 1–1000 distinct path structures.")
    if len(frames) * mask.sum() * len(reference.elements)**2 > 100_000_000:
        raise CalculationError("Path workload exceeds the atom² × q × frame budget.")
    curves = np.full((len(frames), len(q)), np.nan)
    records = []
    for k, frame in enumerate(frames):
        record = {"frame_id": frame.frame_id, "source_file": frame.source_file, "source_sha256": frame.source_sha256,
                  "scan_coordinate": frame.scan_coordinate, "irc_direction": frame.irc_direction,
                  "point": concise_label(frame), "metadata": frame.metadata, "status": "Evaluated"}
        if frame.frame_id in excluded_ids:
            record.update(status="Excluded", reason="Unconverged scan endpoint")
            records.append(record)
            continue
        try:
            align_frames(reference, frame)
            if mask.any():
                result = double_difference(reference, frame, q[mask], near, far, source, mode=mode, precision=precision)
                curves[k, mask] = result.table.D_e2.to_numpy(dtype=float)
                record["warnings"] = list(dict.fromkeys(
                    warning for detail in result.metadata["calculation_details"].values()
                    for warning in detail["warnings"]
                ))
                for field in ("energy_notice", "intervening_energy_boundaries"):
                    if field in result.metadata:
                        record[field] = result.metadata[field]
            else:
                record.update(status="Excluded", reason=physical["exclusion_reason"])
        except (ValueError, ArithmeticError) as exc:
            record.update(status="Failed", reason=str(exc))
        records.append(record)
    return curves, records, physical, columns, shade


def select_frames(frames):
    labels = [concise_label(frame) for frame in frames]
    duplicate = {label for label in labels if labels.count(label) > 1}
    labels = [f"{label} · frame {f.frame_index}" if label in duplicate else label for label, f in zip(labels, frames)]
    options = list(range(len(frames)))
    mode = st.radio("Pump-on structures", ["All points", "Selected range", "Custom points"],
                    horizontal=True, key="molecular_path_selection")
    if mode == "Selected range":
        a, b = st.columns(2)
        start = a.selectbox("Start point", options, format_func=labels.__getitem__, key="molecular_path_start")
        end = b.selectbox("End point", options, index=len(options)-1, format_func=labels.__getitem__, key="molecular_path_end")
        if start > end:
            st.error("Choose an end point at or after the start point.")
        return frames[start:end+1]
    if mode == "Custom points":
        chosen = st.multiselect("Path points", options, format_func=labels.__getitem__, key="molecular_path_custom")
        return [frames[i] for i in sorted(chosen)]
    return frames


def annotate_frames(records, frames, reference, selection, coordinate, original_values, original_axis):
    """Resolve cached rows by frame ID and derive display-only pair measurements."""
    original_unit = original_axis.rsplit(" (", 1)[-1][:-1] if original_axis.endswith(")") else None
    frames_by_id = {f.frame_id: (f, value) for f, value in zip(frames, original_values)}
    pair = None
    if len(selection) == 2 and valid_pair(*selection, len(reference.elements)):
        i, j = selection
        pair = {
            "selected_pair_indices": [i, j],
            "selected_pair_elements": [reference.elements[i], reference.elements[j]],
            "reference_pair_distance_A": _pair_distance(reference, i, j),
            "distance_unit": "Å",
        }
    selection_fields = pair or {
        "selected_pair_indices": None, "selected_pair_elements": None,
        "reference_pair_distance_A": None, "distance_unit": "Å",
    }

    annotated = []
    for record in records:
        frame, coordinate_value = frames_by_id[record["frame_id"]]
        is_path = frame.calculation_type.endswith("Scan") or frame.calculation_type == "IRC"
        id_key = "irc_point_number" if frame.calculation_type == "IRC" else "scan_point_index"
        if is_path and id_key not in frame.metadata:
            point = f"Frame index {frame.frame_index}"
            if frame.irc_direction:
                point += f" · {frame.irc_direction}"
        else:
            point = concise_label(frame) if frame.irc_direction else point_label(frame)
        path = frame.metadata.get("irc_path_number")
        if frame.calculation_type == "IRC" and not frame.irc_direction and path is not None:
            point += f" · Path {path}"
        if original_unit is None:
            coordinate_value = frame.scan_coordinate
            if isinstance(coordinate_value, (tuple, list)):
                coordinate_value = coordinate_value[coordinate] if coordinate < len(coordinate_value) else None
        if not isinstance(coordinate_value, (int, float, np.integer, np.floating)) or not np.isfinite(coordinate_value):
            coordinate_value = None

        distance = None
        if pair and frame.atomic_numbers == reference.atomic_numbers and record["status"] == "Evaluated":
            distance = _pair_distance(frame, *selection)
        delta = distance - pair["reference_pair_distance_A"] if distance is not None else None
        annotated.append({
            **record, **selection_fields,
            "path_pair_distance_A": distance,
            "pair_distance_change_A": delta,
            "original_point_identifier": point,
            "original_coordinate": coordinate_value,
            "original_coordinate_label": ("Reaction coordinate" if frame.calculation_type == "IRC" else
                                          "Scan coordinate" if is_path else "Original coordinate"),
            "original_coordinate_unit": original_unit if coordinate_value is not None else None,
        })
    return annotated, pair


def _pair_distance(frame, i, j):
    return float(np.linalg.norm(frame.coordinates_angstrom[i] - frame.coordinates_angstrom[j]))


def heatmap_hover_rows(mapping, curves):
    """Build one tooltip per geometry and attach it to each evaluated cell."""
    values = []
    for item, row in zip(mapping, curves):
        point = escape(item["original_point_identifier"])
        coordinate = item["original_coordinate"]
        unit = item["original_coordinate_unit"]
        axis_label = item["original_coordinate_label"]
        coordinate_label = ("Unavailable" if coordinate is None else
                            f"{coordinate:.6g} {escape(unit) if unit else '(unit unverified)'}")
        pair = item["selected_pair_indices"]
        if pair:
            i, j = pair
            a, b = item["selected_pair_elements"]
            pair_label = f"{a}({i})–{b}({j})"
        else:
            pair_label = "Unavailable"
        distance = item["path_pair_distance_A"]
        delta = item["pair_distance_change_A"]
        summary = (
            f"<b>{point}</b><br>{axis_label}: {coordinate_label}<br>Selected pair: {pair_label}"
            f"<br>Pair distance: {f'{distance:.6g} Å' if distance is not None else 'Unavailable'}"
            f"<br>Δr: {f'{delta:+.6g} Å' if delta is not None else 'Unavailable'}"
        )
        values.append([summary if valid else None for valid in np.isfinite(row)])
    return values


def render_path(reference, eligible, uploaded, q_bounds, near, far, source, mode, precision, restriction, profile, selection):
    st.header("Path Evolution — Double Difference along Reaction Path")
    st.caption("Keep the pump-off structure fixed and calculate D(q) for multiple pump-on structures along the reaction path.")
    if not st.checkbox("Enable Path Evolution", key="molecular_enable_path"):
        return
    groups = groups_by_job(eligible)
    if not groups:
        st.caption("No eligible endpoints are available for a path.")
        return
    group = select_job(groups, "Reaction path", "molecular_path_group")
    frames = groups[group]
    coordinate = choose_coordinate(frames, "molecular_path_coordinate")
    reference_x, reference_axis = profile_axis([reference], coordinate)
    st.caption("Fixed reference · " + describe_point(reference, reference_x[0], reference_axis)
               + (f" · {reference.source_file}" if len(groups) > 1 else ""))
    chosen = select_frames(frames)
    excluded_ids = set()
    if chosen and st.session_state["molecular_path_selection"] != "Custom points":
        start, end = chosen[0].frame_index, chosen[-1].frame_index
        all_points = st.session_state["molecular_path_selection"] == "All points"
        excluded = [f for f in uploaded if frame_group(f) == group and
                    f.metadata.get("role") == "scan_failed_endpoint" and
                    (all_points or start <= f.frame_index <= end)]
        excluded_ids = {f.frame_id for f in excluded}
        chosen = sorted([*chosen, *excluded], key=lambda f: f.frame_index)
    signature = (tuple((f.frame_id, f.source_file) for f in uploaded), reference.frame_id,
                 reference.fingerprint, tuple(f.frame_id for f in chosen),
                 q_bounds, near, far, source, mode, precision, restriction)
    if st.button("Calculate Path Evolution", key="molecular_batch", disabled=not chosen):
        st.session_state.pop("molecular_path", None)
        try:
            q = q_grid(*q_bounds)
            value = evaluate_path(reference, chosen, q, near, far, source, mode, precision, restriction, excluded_ids)
            st.session_state["molecular_path"] = signature, q, value
        except (ValueError, ArithmeticError) as exc:
            st.error(str(exc))
    saved = st.session_state.get("molecular_path")
    if not saved or saved[0] != signature:
        if saved:
            st.caption("Path inputs changed. Calculate again to display the new path.")
        return

    _, q, (curves, records, physical, columns, shade) = saved
    values, axis = profile_axis(chosen, coordinate)
    mapping, selected_pair = annotate_frames(records, chosen, reference, selection, coordinate, values, axis)
    if axis.startswith("Dihedral angle") and all(v is not None for v in values):
        continuous = np.unwrap(values, period=360)
        if not np.allclose(continuous, values, rtol=0, atol=1e-10):
            values = continuous.tolist()
            axis += " · unwrapped"
    if not coordinate_ready(values):
        values, axis = [f.frame_index for f in chosen], "File frame index"
    mapping = [{**record, "coordinate": x, "coordinate_axis": axis} for record, x in zip(mapping, values)]
    failures = [record for record in mapping if record["status"] != "Evaluated"]
    if failures:
        st.error(f"{len(failures)} path structure(s) failed or were excluded. Their requested rows remain in the heatmap and exports.")
        with st.expander("Path calculation details"):
            st.dataframe(pd.DataFrame([{key: row[key] for key in ("point", "status", "reason")} for row in failures]))
    for notice in dict.fromkeys(row["energy_notice"] for row in mapping if "energy_notice" in row):
        st.caption(notice)
    if physical["inaccessible_indices"]:
        status = "excluded" if restriction else "evaluated for mathematical exploration"
        st.caption(f"Outside the physical limit · {len(physical['inaccessible_indices'])} q point(s) · {status}")
    labels = [item["point"] for item in mapping]
    if len(set(labels)) != len(labels):
        labels = [f"{label} · frame {f.frame_index}" for label, f in zip(labels, chosen)]
    plot(q, dict(zip(labels, curves)), "Path Double Difference", "D (relative electrons²)", shade, "molecular_path_curves")
    z = curves.tolist()
    heatmap = go.Figure(go.Heatmap(x=q, y=values, z=z, colorbar={"title": "D (e²)"},
                                  customdata=heatmap_hover_rows(mapping, curves), hoverongaps=False,
                                  hovertemplate="%{customdata}<br>q: %{x:.6g} Å⁻¹<br>D: %{z:.6g} e²<extra></extra>"))
    heatmap.update_layout(xaxis_title="Physical q (Å⁻¹)", yaxis_title=axis)
    if shade:
        heatmap.add_vrect(x0=shade[0], x1=shade[1], fillcolor="#8d98aa", opacity=.2, line_width=0)
    st.plotly_chart(heatmap, key="molecular_heatmap")
    frames_csv = []
    for item, row in zip(mapping, curves):
        frame = pd.DataFrame({"frame_id": item["frame_id"], "q_Ainv": q, "D_e2": row,
                              "coordinate": item["coordinate"], "frame_status": item["status"], **columns})
        indices = item["selected_pair_indices"] or [None, None]
        elements = item["selected_pair_elements"] or [None, None]
        frame["selected_atom_i"], frame["selected_atom_j"] = indices
        frame["selected_element_i"], frame["selected_element_j"] = elements
        for field in ("original_point_identifier", "original_coordinate", "original_coordinate_unit",
                      "reference_pair_distance_A", "path_pair_distance_A", "pair_distance_change_A", "distance_unit"):
            frame[field] = item[field]
        frame["missing_point_reason"] = np.where(np.isfinite(row), None,
                                                 item.get("reason", physical["exclusion_reason"]))
        frames_csv.append(frame)
    table = pd.concat(frames_csv, ignore_index=True)
    meta = {"calculator_version": __version__, "frames": mapping, "reference": reference.record(),
            "reference_frame_id": reference.frame_id, "energies_keV": [near, far], "source": source,
            "source_provenance": source_metadata(source, reference.elements), "precision": precision,
            "domain_mode": mode, "selected_pair": selected_pair,
            "physical_feasibility": physical, "energy_profile": profile,
            "coordinate_axis": axis, "interpretation": "Static geometry path coordinate"}
    st.download_button("Path results CSV", csv_export(table), "molecular_path.csv", on_click="ignore")
    st.download_button("Path results + frame mapping JSON", json_export(table, meta), "molecular_path.json",
                       on_click="ignore")
