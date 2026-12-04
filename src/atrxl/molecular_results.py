"""Molecular evaluation and presentation with the original four-intensity engine."""
import numpy as np
import pandas as pd
import streamlit as st

from .calculator import SOURCE_LABELS
from .difference import double_difference
from .feasibility import INACCESSIBLE, physical_grid, shade_limits
from .geometry import pair_distances
from .molecular_export import package_result, csv_export, json_export, normal
from .pair_analysis import pair_analysis, CLASSES
from .plotting import interactive, png
from .sources import ensure_energy, source_metadata
from .validation import validate

INTENSITIES = {
    "Pump-off / Near": "I_off_near", "Pump-on / Near": "I_on_near",
    "Pump-off / Far": "I_off_far", "Pump-on / Far": "I_on_far",
}
CONTRASTS = {"Near-edge Difference": "delta_I_near", "Far-edge Difference": "delta_I_far"}
COLUMNS = ("q_Ainv", *INTENSITIES.values(), *CONTRASTS.values(), "D_e2", "self_delta_near", "self_delta_far")
PAIR_LABELS = {
    "atom_i": "Atom i", "atom_j": "Atom j", "element_pair": "Element pair",
    "reference_distance_A": "Pump-off distance (Å)", "target_distance_A": "Pump-on distance (Å)",
    "delta_r_A": "Δr (Å)", "pair_class": "Pair class",
}


def prepared_grid(frame, q, near, far, source, mode, restriction):
    for energy in (near, far):
        validate(q, energy, mode)
        for element in dict.fromkeys(frame.elements):
            ensure_energy(element, energy, source)
    energies = {"Enear": near, "Efar": far}
    accessible, columns, details = physical_grid(q, energies, restriction)
    mask = accessible if restriction else np.ones_like(accessible)
    details.update({"requested_q_Ainv": q.tolist(), "evaluated_q_Ainv": q[mask].tolist(),
                    "evaluated_indices": np.flatnonzero(mask).tolist(),
                    "exclusion_reason": INACCESSIBLE if restriction and not accessible.all() else None})
    return mask, columns, details, shade_limits(q, "q", None, energies)


def full_q_table(table, q, mask):
    table = table.copy()
    table.index = np.flatnonzero(mask)
    table = table.reindex(np.arange(len(q)))
    table["q_Ainv"] = q
    return table


def pair_distances_table(reference, target, target_element):
    i, j, r0 = pair_distances(reference)
    _, _, r1 = pair_distances(target)
    elements = np.asarray(reference.elements)
    a, b = elements[i], elements[j]
    count = (a == target_element).astype(int) + (b == target_element)
    return pd.DataFrame({
        "atom_i": i, "atom_j": j, "element_pair": np.char.add(np.char.add(a, "-"), b),
        "reference_distance_A": r0, "target_distance_A": r1, "delta_r_A": r1 - r0,
        "pair_class": np.asarray(CLASSES)[2-count],
    })


def closure_metadata(table, analysis, q, precision):
    if analysis is None:
        return {"status": "Not evaluated", "reason": "No evaluated q points", "precision": precision}
    primary = table.D_e2.to_numpy(dtype=float)
    pair = analysis["D_pair_e2"]
    residue = np.abs(primary - pair)
    norm = float(np.linalg.norm(primary[q > 0]))
    relative = float(np.linalg.norm(residue[q > 0]) / norm) if norm >= 1e-8 else None
    absolute = float(np.max(residue))
    passes = (relative <= 1e-10) if relative is not None else absolute <= 1e-9
    return {
        "status": "PASS" if passes else "FAIL", "precision": precision,
        "primary_method": "four-intensity subtraction", "comparison": "Independent pair identity",
        "max_absolute_discrepancy_e2": absolute, "relative_discrepancy": relative,
        "relative_threshold": 1e-10, "near_zero_absolute_threshold_e2": 1e-9, "near_zero_norm_e2": 1e-8,
        "criterion": "L2 relative for q > 0" if relative is not None else "Absolute for near-zero curves",
        "failed_or_contributing_points": [] if passes else [
            {"q_Ainv": float(q[k]), "absolute_discrepancy_e2": float(residue[k]),
             "reason": "Contributes to failed relative norm" if relative is not None else "Above absolute tolerance"}
            for k in np.flatnonzero((q > 0) & (residue > 0) if relative is not None else residue > 1e-9)
        ],
    }


def evaluate(reference, target, q, near, far, source, mode, precision, restriction, target_element, comparisons):
    mask, columns, physical, shade = prepared_grid(reference, q, near, far, source, mode, restriction)
    evaluated = q[mask]
    analysis = None
    if mask.any():
        result = double_difference(reference, target, evaluated, near, far, source, mode=mode, precision=precision)
        table, meta = package_result(result)
        # The backend still provides individual pair curves to API callers.
        analysis = pair_analysis(reference, target, evaluated, near, far, source, target_element=target_element,
                                 mode=mode, include_pairs=False)
    else:
        from . import __version__
        from uuid import uuid4
        table = pd.DataFrame(columns=COLUMNS, dtype=float)
        meta = {"calculator_version": __version__, "calculation_id": str(uuid4()), "source": source,
                "reference": reference.record(), "target": target.record(), "domain_mode": mode,
                "precision": precision, "energy_near_keV": near, "energy_far_keV": far,
                "source_provenance": source_metadata(source, reference.elements)}
    closure = closure_metadata(table, analysis, evaluated, precision)
    table = full_q_table(table, q, mask)
    table["calculation_id"] = meta["calculation_id"]
    for name, values in columns.items():
        table[name] = values
    table["source_available"] = True
    table["missing_point_reason"] = np.where(mask, None, INACCESSIBLE)
    meta.update(physical_feasibility=physical, target_anomalous_element=target_element,
                numerical_validation=closure, pair_identity_max_residual_e2=closure.get("max_absolute_discrepancy_e2"),
                pair_identity_L2_relative=closure.get("relative_discrepancy"),
                pair_identity_criterion_pass=closure["status"] == "PASS")
    classes = {}
    if analysis is not None:
        for label, series in analysis["classes"].items():
            classes[label] = full_q_table(pd.DataFrame({"v": series}), q, mask).v.to_numpy(dtype=float)
            table[label] = classes[label]
    comparisons_out, comparisons_meta, failures = {}, {}, {}
    for other in dict.fromkeys(comparisons):
        if other == source:
            continue
        try:
            prepared_grid(reference, q, near, far, other, mode, restriction)
            if mask.any():
                other_result = double_difference(reference, target, evaluated, near, far, other, mode=mode, precision=precision)
                comparisons_out[other] = full_q_table(other_result.table, q, mask).D_e2.to_numpy(dtype=float)
                comparisons_meta[other] = other_result.metadata
            else:
                comparisons_meta[other] = {"source_provenance": source_metadata(other, reference.elements),
                                           "evaluated_indices": []}
        except (ValueError, ArithmeticError) as exc:
            failures[other] = str(exc)
    meta.update(source_comparison_metadata=comparisons_meta, source_failures=failures)
    return {"table": table, "metadata": meta, "classes": classes, "comparisons": comparisons_out,
            "shade": shade, "reference": reference, "target": target}


def plot(q, series, title, ylabel, shade, key):
    options = {"ylabel": ylabel, "shade": shade, "x_limits": (q[0], q[-1]) if q[0] != q[-1] else None}
    if len(q) > 1:
        # Keep a lone evaluated point visible when the rest of the scan is masked.
        options["segments"] = {name: np.where(np.isfinite(y), 1., np.nan) for name, y in series.items()}
    st.plotly_chart(interactive(q, series, "Physical q (Å⁻¹)", title, **options), key=key)
    st.download_button(title + " PNG", png(q, series, "Physical q (Å⁻¹)", title, **options),
                       key + ".png", "image/png", on_click="ignore")


def show_pairs(result, target_element):
    with st.expander("Atomic Pair Analysis"):
        table = pair_distances_table(result["reference"], result["target"], target_element)
        a, b, c = st.columns(3)
        scope = a.selectbox("Pair class", ["All pairs", "Target-related pairs", *CLASSES], key="molecular_pair_class")
        pair = b.selectbox("Element pair", ["All element pairs", *sorted(table.element_pair.unique())],
                           key="molecular_pair_element")
        rank = c.checkbox("Sort by |Δr|", key="molecular_pair_sort")
        view = table
        if scope == "Target-related pairs":
            view = view[view.pair_class != CLASSES[-1]]
        elif scope != "All pairs":
            view = view[view.pair_class == scope]
        if pair != "All element pairs":
            view = view[view.element_pair == pair]
        if rank:
            view = view.sort_values("delta_r_A", key=abs, ascending=False, kind="stable")
        st.dataframe(view.rename(columns=PAIR_LABELS), hide_index=True)
        st.caption(f"{len(view)} of {len(table)} pairs · distance change and scattering contribution are separate quantities")
        st.download_button("Pair distance / class CSV", csv_export(table), "molecular_pairs.csv", on_click="ignore")


def render(result, profile, selection):
    table, meta = result["table"], {**result["metadata"], "energy_profile": profile,
                                    "selected_atom_indices_zero_based": list(selection)}
    q, shade = table.q_Ainv.to_numpy(), result["shade"]
    physical = meta["physical_feasibility"]
    st.header("Double Difference Results")
    st.caption("Primary calculation · four-intensity subtraction")
    if not physical["evaluated_indices"]:
        st.error("No physically accessible q points on the requested grid.")
    if physical["inaccessible_indices"]:
        policy = "excluded" if physical["restrict_physical"] else "evaluated for mathematical exploration"
        st.caption(f"Outside the physical limit · {len(physical['inaccessible_indices'])} q point(s) · {policy}")
    if meta.get("energy_notice"):
        st.caption(meta["energy_notice"])
    plot(q, {"Double Difference": table.D_e2.to_numpy(dtype=float)}, "Double Difference",
         "D (relative electrons²)", shade, "molecular_D")
    if result["classes"]:
        plot(q, result["classes"], "Pair-class Double Difference", "D (relative electrons²)", shade, "molecular_classes")
        st.download_button("Pair-class contribution CSV", csv_export(pd.DataFrame({"q_Ainv": q, **result["classes"]})),
                           "molecular_classes.csv", on_click="ignore")
    st.download_button("Molecular result CSV", csv_export(table), "molecular_results.csv", on_click="ignore")
    st.download_button("Molecular result JSON + metadata", json_export(table, meta), "molecular_results.json",
                       on_click="ignore")
    for source, reason in meta["source_failures"].items():
        st.error(f"{SOURCE_LABELS[source]} · {reason}")
    if result["comparisons"]:
        series = {SOURCE_LABELS[meta["source"]] + " (primary)": table.D_e2.to_numpy(dtype=float),
                  **{SOURCE_LABELS[k]: v for k, v in result["comparisons"].items()}}
        plot(q, series, "Molecular Source Comparison", "D (relative electrons²)", shade, "molecular_comparison")
        st.download_button("Molecular source comparison CSV",
                           csv_export(pd.DataFrame({"q_Ainv": q, **series, "physically_accessible": table.physically_accessible})),
                           "molecular_source_comparison.csv", on_click="ignore")
    closure = meta["numerical_validation"]
    st.subheader("Numerical Validation — " + closure["status"])
    if closure["status"] == "FAIL":
        st.error("Independent pair closure failed at the current precision. Use High precision and recalculate.")
    with st.expander("Validation details"):
        st.json(normal(closure), expanded=False)
    with st.expander("Intensity and contrast curves"):
        for quantities, title, ylabel in ((INTENSITIES, "Four Intensities", "I (relative electrons²)"),
                                           (CONTRASTS, "Single-energy Differences", "ΔI (relative electrons²)")):
            plot(q, {label: table[col].to_numpy(dtype=float) for label, col in quantities.items()}, title,
                 ylabel, shade, f"molecular_{title}")
    warnings = dict.fromkeys(w for info in meta.get("calculation_details", {}).values() for w in info.get("warnings", []))
    for warning in warnings:
        if warning.startswith(("Outside Phase 1", "Expanded species")):
            st.caption(warning)
    with st.expander("Calculation notes"):
        for warning in warnings:
            st.caption(warning)
        st.json(normal({"physical_feasibility": physical, "precision": meta["precision"],
                        "source": meta["source"], "energy_profile": profile}), expanded=False)
    show_pairs(result, meta["target_anomalous_element"])
