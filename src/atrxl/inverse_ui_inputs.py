"""Observation loading and Cartesian model editing for the inverse workspace."""

from dataclasses import replace
from io import StringIO
from hashlib import sha256
import json

import numpy as np
import pandas as pd
import streamlit as st

from .difference import double_difference
from .feasibility import accessible
from .geometry import make_frame
from .geometry_visualization import molecule_figure
from .inverse import CartesianMode, Observation, StructuralModel, UNITS, cartesian_displacement, pair_stretch, synthetic_observation
from .inverse_session import Dataset, ERRORS, TRANSFER, capture_upload, clear_upload, parse_uploads, run_result, signature
from .plotting import interactive
from .sources import LEGACY_SOURCES, SOURCES
from .validation import CalculationError, WORKSPACE_DOMAIN, q_grid

PAIR = "Pair Distance Displacement"
KINDS = (PAIR, "Atomic displacement", "Group displacement", "Cartesian vectors")
LEGACY_PAIRS = {"Bond stretch", "Nonbonded distance", "bond_stretch", "nonbonded_distance"}
GEOMETRY_EXT = ["out", "log", "gjf", "com", "xyz"]
SOURCE_OPTIONS = tuple(dict.fromkeys((*SOURCES, *LEGACY_SOURCES)))


def uploader(label, slot, extensions, *, multiple=False):
    storage = f"inv_upload_{slot}"
    key = f"inv_file_{slot}"
    st.file_uploader(label, type=extensions, accept_multiple_files=multiple,
                     key=key, on_change=capture_upload, args=(key, slot))
    saved = st.session_state.get(storage)
    if saved:
        names = ", ".join(name for name, _ in saved) if multiple else saved[0]
        st.caption(f"Workspace upload · {names}")
        st.button(f"Remove {label.lower()}", key=f"inv_clear_{slot}", on_click=clear_upload, args=(key, slot))
    return saved


def frame_label(frame):
    return f"{frame.source_file} · job {frame.job_index + 1} · frame {frame.frame_index + 1} · {frame.calculation_type}"


def reference_input():
    upload = uploader("Reference geometry", "reference", GEOMETRY_EXT)
    if not upload:
        return None
    try:
        frames = parse_uploads("reference", (upload,))
        by_id = {frame.frame_id: frame for frame in frames}
        selected = st.selectbox("Reference frame", list(by_id), format_func=lambda fid: frame_label(by_id[fid]),
                                key="inv_pref_reference_frame")
        return by_id[selected]
    except ERRORS as exc:
        st.error(str(exc))
        return None


def parse_list(text, label):
    try:
        return tuple(float(x.strip()) for x in text.split(","))
    except (ValueError, AttributeError) as exc:
        raise CalculationError(f"{label} requires comma-separated numbers") from exc


def input_csv(upload, reference, kind, energies, energy_unit, source, units, precision, matrix):
    body = upload[1].decode("utf-8-sig")
    if kind in ("Double difference", "Single energy"):
        obs = Observation.from_csv(body, kind="D" if kind == "Double difference" else "delta_I",
                                   source=source, units=units, precision=precision,
                                   reference_fingerprint=reference.fingerprint,
                                   **{f"energy_{energy_unit}": energies})
        return Dataset(reference, obs.q, obs.y[None, :], obs.energy_keV, source, obs.mode, precision,
                       "External CSV", active=obs)
    if units != UNITS:
        raise CalculationError("Signal units must be relative electrons²")
    array = None if kind == "Raw multi-energy ΔI" else np.asarray(json.loads(matrix), dtype=float)
    if array is not None and (array.ndim != 2 or not array.shape[0]):
        raise CalculationError("Contrast matrix must be a nonempty two-dimensional JSON array")
    prefix = "delta_I" if array is None else "contrast"
    channels = [f"{prefix}_{i+1}_e2" for i in range(len(energies) if array is None else len(array))]
    table = pd.read_csv(StringIO(body))
    if not isinstance(table.index, pd.RangeIndex) or set(table) != {"q_Ainv", *channels}:
        raise CalculationError("CSV must contain exactly q_Ainv and the numbered signal columns")
    e_keV = tuple(e / 1000 if energy_unit == "eV" else e for e in energies)
    return Dataset(reference, table.q_Ainv.to_numpy(float), table[channels].to_numpy(float).T, e_keV,
                   source, WORKSPACE_DOMAIN, precision, "External CSV", contrasts=array)


def csv_input():
    st.subheader("External observation")
    st.caption("Use q_Ainv in Å⁻¹. Signal columns use relative electrons². The selected geometry defines atom ordering.")
    upload = uploader("Scattering CSV", "observation", ["csv"])
    reference = reference_input()
    c1, c2, c3 = st.columns([2, 1, 1.4])
    kind = c1.selectbox("Observable", ["Double difference", "Single energy", "Raw multi-energy ΔI", "Contrast-only"],
                        key="inv_pref_csv_kind")
    unit = c2.selectbox("Energy units", ["keV", "eV"], key="inv_pref_csv_energy_unit")
    source = c3.selectbox("Atomic-factor source", SOURCE_OPTIONS, key="inv_pref_csv_source")
    units = c1.text_input("Signal units", UNITS, key="inv_pref_csv_units")
    precision = c3.text_input("Precision provenance", "Uploaded numerical data", key="inv_pref_csv_precision")
    label = "Enear, Efar" if kind == "Double difference" else "Measurement energies in CSV column order"
    energies = st.text_input(label, "13.45, 12", key="inv_pref_csv_energies")
    matrix = None
    if kind == "Contrast-only":
        matrix = st.text_area("CSV contrast matrix (JSON)", "[[-1, 1]]", key="inv_pref_csv_matrix")
    column = {"Double difference": "D_e2", "Single energy": "delta_I_e2",
              "Raw multi-energy ΔI": "delta_I_1_e2,delta_I_2_e2,…", "Contrast-only": "contrast_1_e2,contrast_2_e2,…"}[kind]
    st.code(f"q_Ainv,{column}", language=None)
    # A short exact synthetic observation is useful for validating the upload path.
    st.download_button("Download example CSV", b"q_Ainv,D_e2\n0.2,0\n1,0\n2,0\n",
                       "inverse_observation_example.csv", on_click="ignore")
    ready = bool(reference is not None and upload)
    run = st.button("Validate observation", disabled=not ready, key="inv_validate_csv")
    if not ready:
        return None
    seal = signature(upload[0], sha256(upload[1]).hexdigest(), reference.fingerprint, kind, energies, unit, source,
                     units, precision, matrix)

    def prepare():
        dataset = input_csv(upload, reference, kind, parse_list(energies, "Energy list"), unit,
                            source, units, precision, matrix)
        from .inverse_session import context_for
        context_for(dataset, 2_000_000)
        return dataset

    return run_result("csv_input", seal, run, prepare)


def with_channels(reference, observations, *, active="D", origin, metadata=None):
    near, far = (observations[k] for k in ("near", "far"))
    primary = observations[active]
    return Dataset(reference, primary.q, np.stack((far.y, near.y)),
                   (far.energy_keV[0], near.energy_keV[0]), primary.source, primary.mode, primary.precision,
                   origin, active=primary, metadata=metadata)


def synthetic_run():
    reference = make_frame(("Br", "Br"), [[-1.1405, 0, 0], [1.1405, 0, 0]], name="Synthetic Br₂ reference")
    target = make_frame(reference.elements, [[-1.1905, 0, 0], [1.1905, 0, 0]], name="Synthetic excited state")
    result = double_difference(reference, target, q_grid(.2, 6., .08), 13.45, 12.)
    observations = {kind: replace(Observation.from_difference(result, reference, kind=kind, population=.65),
                                  origin="synthetic_benchmark") for kind in ("D", "near", "far")}
    dataset = with_channels(reference, observations, origin="Synthetic benchmark",
                            metadata={"scoring_reference": "Prescribed values remain outside the fit configuration."})
    energies = (12., 12.4005, 12.79985, 12.999525, 13.24, 13.45)
    raw = np.stack([synthetic_observation(reference, target, dataset.q, kind="delta_I",
                                         energy_keV=(energy,), population=.65).y for energy in energies])
    return replace(dataset, values=raw, energies=energies)


def observations_input():
    mode = st.radio("Observation source", ["Molecular Workspace", "External CSV"],
                    horizontal=True, key="inv_pref_input")
    if mode == "Molecular Workspace":
        saved = st.session_state.get(TRANSFER)
        if saved is None:
            st.info("Calculate a molecular result and select Send to Inverse Analysis.")
            return None
        _, observations, _, spectrum = saved
        labels = {key: f"Single-energy ΔI · {obs.energy_keV[0]:g} keV"
                  for key, obs in observations.items() if key.startswith("energy_")}
        if not labels:
            labels = {key: f"Single-energy ΔI · {observations[key].energy_keV[0]:g} keV" for key in ("near", "far")}
        options = {"D": "Double difference · near minus far", **labels}
        choose = st.selectbox("Signal to fit", list(options), format_func=options.__getitem__, key="inv_pref_transfer_curve")
        dataset = replace(spectrum, active=observations[choose])
    else:
        dataset = csv_input()
        if dataset is not None and dataset.active is None and dataset.contrasts is None:
            channel = st.selectbox("Signal to fit", range(len(dataset.energies)),
                                   format_func=lambda i: f"Single-energy ΔI · {dataset.energies[i]:g} keV",
                                   key="inv_pref_csv_curve")
            common = (dataset.q > 0) & accessible(dataset.q, *dataset.energies)
            active = Observation(dataset.q[common], dataset.values[channel, common], "delta_I",
                                 (dataset.energies[channel],), dataset.source, dataset.mode,
                                 origin="external_csv", reference_fingerprint=dataset.reference.fingerprint,
                                 precision=dataset.precision)
            dataset = replace(dataset, active=active)
    if dataset is not None:
        show_observation(dataset)
    return dataset


def show_observation(dataset):
    st.subheader("Validated observation")
    observable = (("Double difference" if dataset.active.kind == "D" else "Single-energy ΔI") if dataset.active
                  else ("Contrast-only" if dataset.contrasts is not None else "Raw multi-energy ΔI"))
    a, b, c = st.columns(3)
    a.metric("Signal", observable)
    b.metric("Requested q points", len(dataset.q))
    c.metric("Factor source", dataset.source)
    st.caption(f"{dataset.origin} · {dataset.precision} · {' / '.join(f'{e:g}' for e in dataset.energies)} keV · {UNITS}")
    st.caption("q=0 is retained as a diagnostic where available. Inverse calculations use common physical q > 0.")
    with st.expander("Reference identity and observation provenance"):
        st.write(frame_label(dataset.reference))
        st.code(dataset.reference.fingerprint, language=None)
        st.json(dataset.metadata or {}, expanded=False)
    st.plotly_chart(molecule_figure(dataset.reference, title="Reference geometry · zero-based atom indices"),
                    key="inv_reference_3d")
    if dataset.active:
        q, curves = dataset.active.q, {observable: dataset.active.y}
    else:
        q = dataset.q
        labels = ([f"Contrast {i}" for i in range(1, len(dataset.values) + 1)] if dataset.contrasts is not None
                  else [f"ΔI · {energy:g} keV" for energy in dataset.energies])
        curves = dict(zip(labels, dataset.values))
    st.plotly_chart(interactive(q, curves, "Physical q (Å⁻¹)", "Observation", ylabel=UNITS),
                    key="inv_observation_plot")


def build_mode(reference, entry):
    name, parameter_type = entry["name"], entry["type"]
    lower, upper = entry["lower"], entry["upper"]
    if not name:
        raise CalculationError("Enter a name for each displacement.")
    if not entry["fixed"] and lower >= upper:
        raise CalculationError(f"{name} requires a minimum displacement below its maximum.")
    if not lower <= entry["initial"] <= upper:
        raise CalculationError(f"{name} requires an initial displacement within its bounds.")
    properties = {"name": name, "lower": lower, "upper": upper, "scale": entry["scale"],
                  "initial": entry["initial"], "fixed": entry["fixed"], "parameter_id": entry["id"]}
    if parameter_type == "Cartesian vectors":
        return CartesianMode(vectors=json.loads(entry["direction"]), **properties)
    atoms = entry["atoms"]
    if parameter_type == PAIR or parameter_type in LEGACY_PAIRS:
        if len(atoms) != 2:
            raise CalculationError("A fixed-reference pair mode requires two distinct atom indices")
        mode = pair_stretch(reference, *atoms, nonbonded=parameter_type in ("Nonbonded distance", "nonbonded_distance"),
                            move=entry["move"], **properties)
        return replace(mode, parameter_type="pair_distance_displacement") if parameter_type == PAIR else mode
    if (parameter_type == "Atomic displacement" and len(atoms) != 1
            or parameter_type == "Group displacement" and len(atoms) < 2):
        raise CalculationError("Select one atom for an atomic mode or multiple atoms for a group mode")
    return cartesian_displacement(reference, atoms, parse_list(entry["direction"], "Direction"), **properties)


def add_motion(rows, atom_count):
    number = st.session_state.get("inv_motion_number", 0) + 1
    while f"motion_{number}" in rows:
        number += 1
    st.session_state["inv_motion_number"] = number
    pid = f"motion_{number}"
    rows[pid] = {"id": pid, "name": f"Motion {number}", "type": PAIR if atom_count > 1 else "Atomic displacement",
                 "atoms": list(range(min(2, atom_count))), "move": "both", "direction": "1, 0, 0",
                 "initial": 0., "lower": -.2, "upper": .2, "scale": .1, "fixed": False}


def motion_controls(reference):
    st.subheader("Atomic motions to fit")
    st.caption("Add a displacement and set its bounds. Changes apply directly to the next fit.")
    registries = st.session_state.setdefault("inv_registries", {})
    rows = registries.setdefault((reference.fingerprint, "model"), {})
    st.button("Add displacement", key="inv_add_motion", on_click=add_motion, args=(rows, len(reference.elements)))
    for pid, entry in tuple(rows.items()):
        prefix = f"inv_edit_{reference.fingerprint[:12]}_{pid}"
        kind = PAIR if entry["type"] in LEGACY_PAIRS else entry["type"]
        with st.container(border=True):
            a, b = st.columns(2)
            name = a.text_input("Displacement name", entry["name"], key=f"{prefix}_name")
            kind = b.selectbox("Displacement type", KINDS, index=KINDS.index(kind), key=f"{prefix}_kind")
            behavior = st.radio("Parameter behavior", ["Optimize displacement", "Fix displacement"],
                                index=int(entry["fixed"]), horizontal=True, key=f"{prefix}_behavior")
            fixed = behavior == "Fix displacement"
            atoms, move, direction = entry["atoms"], entry["move"], entry["direction"]
            atom_options = list(range(len(reference.elements)))
            label = lambda i: f"{i} · {reference.elements[i]}"
            if kind == PAIR and len(atom_options) >= 2:
                a, b, c = st.columns(3)
                default_pair = atoms if len(atoms) == 2 else [0, 1]
                i = a.selectbox("Reference atom i", atom_options, index=default_pair[0],
                                format_func=label, key=f"{prefix}_pair_i")
                j = b.selectbox("Reference atom j", atom_options, index=default_pair[1],
                                format_func=label, key=f"{prefix}_pair_j")
                atoms = [i, j]
                move = c.selectbox("Moving endpoint", ["both", "i", "j"], index=["both", "i", "j"].index(move),
                                   key=f"{prefix}_move")
                st.caption("Displacement follows the reference pair axis. Other motions can also change this distance.")
            elif kind == PAIR:
                atoms = []
            elif kind == "Cartesian vectors":
                default = direction if direction.startswith("[") else json.dumps(
                    [[1., 0., 0.] if i in atoms else [0., 0., 0.] for i in atom_options])
                direction = st.text_area("Displacement vectors (JSON, N×3)", default, key=f"{prefix}_vectors")
            else:
                default = direction if not direction.startswith("[") else "1, 0, 0"
                if kind == "Atomic displacement":
                    atom = st.selectbox("Affected atom", atom_options, index=atoms[0] if atoms else 0,
                                        format_func=label, key=f"{prefix}_atom")
                    atoms = [atom]
                else:
                    atoms = st.multiselect("Affected atoms", atom_options, default=atoms,
                                           format_func=label, key=f"{prefix}_atoms")
                direction = st.text_input("Cartesian direction (x, y, z)", default, key=f"{prefix}_direction")
            if fixed:
                initial = st.number_input("Fixed displacement value (Å)", value=entry["initial"], format="%.6f",
                                          key=f"{prefix}_fixed_value")
                lower = upper = initial
                st.caption("This amplitude stays fixed and is excluded from the fit. Zero applies no displacement from this mode.")
            else:
                a, b, c = st.columns(3)
                low_default, high_default = ((-.2, .2) if entry["fixed"] else (entry["lower"], entry["upper"]))
                initial = a.number_input("Initial displacement (Å)", value=entry["initial"], format="%.6f",
                                         key=f"{prefix}_initial")
                lower = b.number_input("Minimum displacement (Å)", value=low_default, format="%.6f",
                                       key=f"{prefix}_lower")
                upper = c.number_input("Maximum displacement (Å)", value=high_default, format="%.6f",
                                       key=f"{prefix}_upper")
            st.button("Remove displacement", key=f"inv_remove_{prefix}", on_click=rows.pop, args=(pid,))
        rows[pid] = {**entry, "id": pid, "name": name.strip(), "type": kind, "atoms": atoms, "move": move,
                     "direction": direction, "initial": initial, "lower": lower, "upper": upper, "fixed": fixed}
    return rows


def structure_model(reference, rows, guard):
    modes = tuple(build_mode(reference, row) for row in rows.values())
    seal = signature(reference.fingerprint, guard, [mode.record() for mode in modes])
    cache = st.session_state.setdefault("inv_model_cache", {})
    saved = cache.get("model")
    if saved is None or saved[0] != seal:
        saved = seal, StructuralModel(reference, modes, minimum_distance_A=guard)
        cache["model"] = saved
    return saved[1], seal
