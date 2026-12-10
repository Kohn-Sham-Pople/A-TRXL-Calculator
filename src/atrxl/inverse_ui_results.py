"""Result panels and precision-preserving downloads for inverse analysis."""

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st

from .geometry import pair_distances
from .geometry_visualization import molecule_figure
from .molecular_export import csv_export
from .stage2_export import analysis_json

OBSERVED = "#2563eb"
FITTED = "#c66a2b"
RESIDUAL = "#7356ad"


def fmt(value):
    if value is None or np.isnan(value):
        return "Undefined"
    return f"{value:.6g}" if np.isfinite(value) else "∞"


def xyz_text(frame):
    rows = [f"{el} " + " ".join(f"{v:.17g}" for v in xyz)
            for el, xyz in zip(frame.elements, frame.coordinates_angstrom)]
    return "\n".join([str(len(rows)), "A-TRXL Cartesian geometry (Å); original atom order", *rows]) + "\n"


def download_json(label, value, key):
    st.download_button(label, data=analysis_json(value), file_name=f"{key}.json", mime="application/json",
                       on_click="ignore", key=f"download_{key}")


def download_csv(label, table, key):
    st.download_button(label, data=csv_export(pd.DataFrame(table)), file_name=f"{key}.csv", mime="text/csv",
                       on_click="ignore", key=f"download_{key}")


def curve_table(q, observed, predicted):
    observed, predicted = (np.asarray(v).reshape(-1, len(q)) for v in (observed, predicted))
    return pd.DataFrame({"channel": np.repeat(np.arange(1, len(observed)+1), len(q)),
                         "q_Ainv": np.tile(q, len(observed)), "observed_e2": observed.ravel(),
                         "predicted_e2": predicted.ravel(), "residual_e2": (predicted-observed).ravel()})


def plot_curves(q, observed, predictions, key, *, labels=None):
    channels = np.asarray(observed).reshape(-1, len(q))
    labels = labels or [f"Channel {i+1}" for i in range(len(channels))]
    if len(channels) > 1:
        channel = st.selectbox("Signal channel", range(len(channels)), format_func=lambda i: labels[i],
                               key=f"inv_pref_channel_{key}")
    else:
        channel = 0
    y = channels[channel]
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[.7, .3], vertical_spacing=.10)
    fig.add_trace(go.Scatter(x=q, y=y, name="Observed", line={"color": OBSERVED, "width": 3}), row=1, col=1)
    for i, (name, values) in enumerate(predictions.items()):
        z = np.asarray(values).reshape(-1, len(q))[channel]
        color = (FITTED, RESIDUAL, "#368776", "#ac5868")[i % 4]
        fig.add_trace(go.Scatter(x=q, y=z, name=name, line={"color": color, "dash": "dash"}),
                      row=1, col=1)
        fig.add_trace(go.Scatter(x=q, y=z-y, name=f"{name} residual", showlegend=False,
                                 line={"color": color}), row=2, col=1)
    fig.update_yaxes(title_text="Signal (e²)", row=1, col=1)
    fig.update_yaxes(title_text="Residual (e²)", row=2, col=1, zeroline=True)
    fig.update_xaxes(title_text="Physical q (Å⁻¹)", row=2, col=1)
    fig.update_layout(height=470, legend={"orientation": "h", "y": 1.1}, margin={"t": 44, "b": 30})
    st.plotly_chart(fig, key=key)


def geometry_panels(ref, result, key, registry=(), *, reference_title="Reference", result_title="Selected geometry",
                    expanded=False):
    n = len(ref.elements)
    selected = None
    if n > 1:
        a, b, c = st.columns([1, 1, 2])
        index = list(range(n))

        def label(i):
            return f"{i} · {ref.elements[i]}"

        i = a.selectbox("Distance atom i", index, format_func=label, key=f"inv_pref_atom_i_{key}")
        j = b.selectbox("Distance atom j", index, index=1, format_func=label, key=f"inv_pref_atom_j_{key}")
        if i != j:
            selected = (i, j)
            before = np.linalg.norm(ref.coordinates_angstrom[i]-ref.coordinates_angstrom[j])
            after = np.linalg.norm(result.coordinates_angstrom[i]-result.coordinates_angstrom[j])
            c.metric("Selected pair change (Å)", fmt(after-before))
            c.caption(f"{fmt(before)} Å → {fmt(after)} Å")
    views = st.expander(f"{reference_title} and {result_title.lower()} · 3D", expanded=expanded,
                        key=f"inv_pref_views_{key}", on_change="rerun")
    if views.open:
        with views:
            col1, col2 = st.columns(2)
            col1.plotly_chart(molecule_figure(ref, selected, title=reference_title), key=f"{key}_ref")
            col2.plotly_chart(molecule_figure(result, selected, title=result_title), key=f"{key}_target")
    overlay = st.expander("Overlay, displacement vectors and pair distances",
                          key=f"inv_pref_overlay_{key}", on_change="rerun")
    if not overlay.open:
        return
    with overlay:
        fig = molecule_figure(ref, selected, title=f"{reference_title} and {result_title.lower()}")
        x, y = ref.coordinates_angstrom, result.coordinates_angstrom
        fig.add_trace(go.Scatter3d(x=y[:, 0], y=y[:, 1], z=y[:, 2], mode="markers",
                                   marker={"color": FITTED, "size": 7}, name="Selected"))
        vectors = y-x
        vector_origin = x
        modes = [r for r in registry if "vectors" in r]
        if modes:
            names = ["Net displacement", *[row["id"] for row in modes]]
            selected_mode = st.selectbox("Displacement vectors", names, key=f"inv_pref_vec_{key}")
            if selected_mode != names[0]:
                row = next(r for r in modes if r["id"] == selected_mode)
                amplitudes = result.metadata.get("inverse_mode_amplitudes_A", {})
                vectors = np.asarray(row["vectors"]) * amplitudes.get(selected_mode, row["initial"])
        segments = np.asarray([p for a, b in zip(vector_origin, vectors) for p in (a, a+b, [np.nan]*3)])
        fig.add_trace(go.Scatter3d(x=segments[:, 0], y=segments[:, 1], z=segments[:, 2], mode="lines",
                                   line={"width": 5, "color": RESIDUAL}, name="Displacement vectors"))
        for axis in "xyz":
            fig.update_layout(scene={axis + "axis": {"autorange": True, "range": None}})
        fig.update_layout(showlegend=True)
        st.plotly_chart(fig, key=f"{key}_overlay")
        i, j, before = pair_distances(ref)
        _, _, after = pair_distances(result)
        st.dataframe({"i": i, "j": j, f"{reference_title} (Å)": before, f"{result_title} (Å)": after,
                      "Change (Å)": after-before}, hide_index=True)


def diagnostic_panel(fit, q, key, *, show_export=True):
    info = fit["diagnostics"]
    names = list(fit["parameter_names"])
    a, b, c = st.columns(3)
    a.metric("Numerical rank", f"{info['rank']} / {info['n_parameters']}")
    b.metric("Condition number", fmt(info["condition_number"]))
    c.metric("Relative rank tolerance", fmt(info["rank_rtol"]))
    st.caption("Local identifiability depends on the model and parameter scales. Equivalent structures and active bounds can affect the result.")
    st.write("Active bounds", fit["active_bounds"] or "None")
    if names:
        st.dataframe({"Parameter": names, "Scale": info["parameter_scales"]}, hide_index=True)
        sv = info["singular_values"]
        fig = go.Figure(go.Scatter(x=list(range(1, len(sv)+1)), y=sv, mode="lines+markers"))
        fig.update_layout(xaxis_title="Singular index", yaxis_title="Scaled singular value", height=315)
        st.plotly_chart(fig, key=f"{key}_singular")
        st.dataframe({"Singular index": list(range(1, len(sv)+1)), "Scaled singular value": sv}, hide_index=True)
        jac = info["raw_jacobian"]
        # The joint optimizer diagnostic is whitened and channel-major.
        joint = len(jac) != len(q) or "estimand" in fit
        n_channels = len(jac) // len(q)
        channel = (st.selectbox("Jacobian channel", range(n_channels), key=f"inv_pref_jchannel_{key}",
                                format_func=lambda i: f"Whitened row {i+1}") if n_channels > 1 else 0)
        rows = jac.reshape(n_channels, len(q), len(names))[channel]
        x, y = st.columns(2)
        for box, suffix, z, horizontal, vertical, x_label, y_label in [
            (x, "jacobian", rows, names, q, "Parameter", "Physical q (Å⁻¹)"),
            (y, "cosine", info["column_cosine"], names, names, "Parameter", "Parameter"),
        ]:
            image = go.Figure(go.Heatmap(z=z, x=horizontal, y=vertical, colorscale="RdBu", zmid=0,
                                         colorbar={"title": "Cosine" if suffix == "cosine" else "Derivative"}))
            image.update_layout(title="Jacobian" if suffix == "jacobian" else "Column cosine similarity",
                                xaxis_title=x_label, yaxis_title=y_label, height=330)
            box.plotly_chart(image, key=f"{key}_{suffix}")
        curves = go.Figure([go.Scatter(x=q, y=rows[:, i], name=name) for i, name in enumerate(names)])
        curves.update_layout(title="Parameter sensitivity", xaxis_title="Physical q (Å⁻¹)", height=330,
                             yaxis_title="Whitened derivative" if joint else "Signal derivative")
        st.plotly_chart(curves, key=f"{key}_sensitivity")
        weakest = info["weakest_direction"]
        st.write("Weakest singular direction")
        st.dataframe({"Parameter": names, "Scaled component": weakest,
                      "Amplitude component": weakest*info["parameter_scales"]}, hide_index=True)
        st.write("Null-space directions")
        if len(info["null_directions"]):
            st.dataframe(pd.DataFrame(info["null_directions"], columns=names))
        else:
            st.caption("No null directions at the chosen tolerance.")
    st.dataframe([{"Relative tolerance": t, "Rank": r} for t, r in info["rank_sensitivity"].items()], hide_index=True)
    if show_export:
        download_json("Download Jacobian and SVD", info, f"{key}_diagnostics")


def fit_summary(fit):
    a, b, c = st.columns(3)
    a.metric("RMS residual (e²)", fmt(fit["rms"]))
    b.metric("Relative L2", fmt(fit["relative_l2"]))
    c.metric("Excitation fraction", fmt(fit["population"]))
    st.caption("Optimizer · " + (fit["message"] if fit["success"] is None else
                                  ("Converged" if fit["success"] else "Stopped") + f" · {fit['message']}"))
    st.caption("Scientific classification · " + fit["scientific_classification"].replace("_", " "))


def parameters_table(fit, run=None):
    run = fit if run is None else run
    return pd.DataFrame({"parameter": fit["parameter_names"], "fitted_value": run["parameters"],
                         "active_bound": run["active_mask"]})


def render_fit(result, key):
    fit, reference, q, observed = (result[k] for k in ("fit", "reference", "q", "observed"))
    fit_summary(fit)
    indices = list(range(len(fit["all_starts"])))
    options = st.selectbox("Solution to display", indices, index=fit["best_start_index"],
                           format_func=lambda i: f"Start {i+1}" + (" · best" if i == fit["best_start_index"] else ""),
                           key=f"inv_pref_solution_{key}")
    run = fit["all_starts"][options]
    st.dataframe(parameters_table(fit, run), hide_index=True)
    st.caption(f"Selected solution · objective RMS {fmt(run['objective_rms'])} · p {fmt(run['population'])}")
    plot_curves(q, observed, {"Selected prediction": run["prediction"]}, f"{key}_curves", labels=result.get("labels"))
    with st.expander("All multistarts and near-equivalent solutions"):
        st.dataframe([{"Start": i+1, "Initial": r["start"].tolist(), "Recovered": r["parameters"].tolist(),
                       "Converged": r["success"], "Evaluations": r["nfev"], "RMS (e²)": r["rms"],
                       "Objective RMS": r["objective_rms"], "Active bounds": r["active_mask"].tolist(),
                       "Near-equivalent": i in fit["near_equivalent_start_indices"],
                       "Distinct near-equivalent": i in fit["distinct_near_equivalent_start_indices"]}
                      for i, r in enumerate(fit["all_starts"])], hide_index=True)
    geometry_panels(reference, run["geometry"], f"{key}_geometry", fit["parameter_registry"],
                    result_title="Recovered geometry", expanded=True)
    diagnostics_tab = st.expander("Identifiability · best fit", key=f"inv_pref_diagnostics_{key}", on_change="rerun")
    if diagnostics_tab.open:
        with diagnostics_tab:
            diagnostic_panel(fit, q, key)
    st.download_button("Download recovered XYZ", xyz_text(run["geometry"]), f"{key}_recovered.xyz",
                       mime="chemical/x-xyz", on_click="ignore", key=f"{key}_xyz")
    download_json("Download complete analysis JSON", {**result, "selected_start": options}, f"{key}_analysis")
    with st.expander("Additional fitting exports"):
        download_csv("Download observation, prediction and residual CSV",
                     curve_table(q, observed, run["prediction"]), f"{key}_curves")
        download_csv("Download fitted parameters CSV", parameters_table(fit, run), f"{key}_parameters")
        download_json("Download parameter registry JSON", fit["parameter_registry"], f"{key}_registry")
