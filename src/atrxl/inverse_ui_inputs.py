"""Observation loading and Cartesian model editing for the inverse workspace."""

from dataclasses import replace
from io import StringIO
from hashlib import sha256
import json

import numpy as np
import pandas as pd
import streamlit as st

from .difference import double_difference
from .geometry import make_frame
from .geometry_visualization import molecule_figure
from .inverse import CartesianMode, Observation, StructuralModel, UNITS, cartesian_displacement, pair_stretch, synthetic_observation
from .inverse_session import Dataset, ERRORS, TRANSFER, capture_upload, clear_upload, parse_uploads, run_result, signature
from .sources import LEGACY_SOURCES, SOURCES
from .validation import CalculationError, WORKSPACE_DOMAIN, q_grid

KINDS = ("Atomic displacement", "Group displacement", "Bond stretch", "Nonbonded distance", "Cartesian vectors")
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
    mode = st.radio("Observation source", ["Synthetic Benchmark", "Molecular Workspace", "External CSV"],
                    horizontal=True, key="inv_pref_input")
    if mode == "Molecular Workspace":
        saved = st.session_state.get(TRANSFER)
        if saved is None:
            st.info("Calculate a molecular result and select Send to Inverse Analysis.")
            return None
        ref, observations, info = saved
        choose = st.selectbox("Signal to fit", ("D", "near", "far"),
                              format_func={"D": "D(q) · near minus far", "near": "ΔI(q) · near energy", "far": "ΔI(q) · far energy"}.get,
                              key="inv_pref_transfer_curve")
        dataset = with_channels(ref, observations, active=choose, origin="Molecular handoff", metadata=info)
    elif mode == "Synthetic Benchmark":
        st.info("Br₂ benchmark with a fixed reference and a synthetic near-minus-far observation.")
        if st.button("Load synthetic benchmark", type="primary", key="inv_load_demo"):
            st.session_state["inv_demo"] = synthetic_run()
        dataset = st.session_state.get("inv_demo")
    else:
        dataset = csv_input()
    if dataset is not None:
        show_observation(dataset)
    return dataset


def show_observation(dataset):
    st.subheader("Validated observation")
    observable = dataset.active.kind if dataset.active else ("Contrast-only" if dataset.contrasts is not None else "Raw ΔI")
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


def build_mode(reference, entry):
    name, parameter_type = entry["name"], entry["type"]
    lower, upper = entry["lower"], entry["upper"]
    properties = {"name": name, "lower": lower, "upper": upper, "scale": entry["scale"],
                  "initial": entry["initial"], "fixed": entry["fixed"], "parameter_id": entry["id"]}
    if parameter_type == "Cartesian vectors":
        return CartesianMode(vectors=json.loads(entry["direction"]), **properties)
    atoms = entry["atoms"]
    if parameter_type in ("Bond stretch", "Nonbonded distance"):
        if len(atoms) != 2:
            raise CalculationError("A fixed-reference pair mode requires two distinct atom indices")
        return pair_stretch(reference, *atoms, nonbonded=parameter_type == "Nonbonded distance",
                            move=entry["move"], **properties)
    if (parameter_type == "Atomic displacement" and len(atoms) != 1
            or parameter_type == "Group displacement" and len(atoms) < 2):
        raise CalculationError("Select one atom for an atomic mode or multiple atoms for a group mode")
    return cartesian_displacement(reference, atoms, parse_list(entry["direction"], "Direction"), **properties)


def mode_editor(reference, scope="model"):
    registries = st.session_state.setdefault("inv_registries", {})
    identity = (reference.fingerprint, scope)
    rows = registries.setdefault(identity, {})
    rev = st.session_state.get(f"inv_revision_{scope}", 0)
    prefix = f"inv_edit_{scope}_{reference.fingerprint[:10]}_{rev}"
    with st.expander("Add or edit Cartesian parameter"):
        pid = st.selectbox("Parameter to edit", [None, *rows], format_func=lambda v: "Add new parameter" if v is None else v,
                           key=prefix + "_which")
        row = rows.get(pid, {})
        kind = st.selectbox("Parameter type", KINDS, index=KINDS.index(row.get("type", "Bond stretch")),
                            key=f"{prefix}_{pid}_type")
        with st.form(f"{prefix}_{pid}_{kind}_form"):
            a, b = st.columns(2)
            new_pid = a.text_input("Parameter ID", row.get("id", f"mode_{len(rows) + 1}"))
            name = b.text_input("Parameter name", row.get("name", "Bond stretch" if "stretch" in kind else kind))
            default_atoms = list(range(min(2 if kind != "Atomic displacement" else 1, len(reference.elements))))
            atoms = st.multiselect("Affected atoms / reference pair", range(len(reference.elements)),
                                   default=row.get("atoms", default_atoms),
                                   format_func=lambda i: f"{i} · {reference.elements[i]}")
            move = "both"
            direction = row.get("direction", "1, 0, 0")
            if kind in ("Bond stretch", "Nonbonded distance"):
                move = st.selectbox("Moving endpoint", ["both", "i", "j"],
                                    index=["both", "i", "j"].index(row.get("move", "both")))
                st.caption("Amplitude acts along the fixed reference pair axis. Cartesian geometry determines every distance.")
            elif kind == "Cartesian vectors":
                default = json.dumps([[1., 0., 0.] if i in atoms else [0., 0., 0.] for i in range(len(reference.elements))])
                direction = st.text_area("Displacement vectors · JSON N×3 in atom index order",
                                         direction if direction.startswith("[") else default)
            else:
                direction = st.text_input("Cartesian direction (x, y, z)", direction)
            a, b, c, d = st.columns(4)
            initial = a.number_input("Initial (Å)", value=row.get("initial", 0.), format="%.6f")
            lower = b.number_input("Lower bound (Å)", value=row.get("lower", -.2), format="%.6f")
            upper = c.number_input("Upper bound (Å)", value=row.get("upper", .2), format="%.6f")
            scale = d.number_input("Scale (Å)", value=row.get("scale", .1), format="%.6f")
            fixed = st.checkbox("Fixed parameter", value=row.get("fixed", False))
            st.caption("Units · Å displacement amplitude")
            save = st.form_submit_button("Save parameter", key=prefix + "_save")
            delete = st.form_submit_button("Delete parameter", disabled=pid is None, key=prefix + "_delete")
        if save or delete:
            try:
                if delete:
                    del rows[pid]
                else:
                    new_pid = new_pid.strip()
                    if not new_pid or (new_pid in rows and new_pid != pid):
                        raise CalculationError("Specify a unique, nonempty parameter ID")
                    updated = dict(id=new_pid, type=kind, name=name.strip(), atoms=atoms, direction=direction,
                                   move=move, initial=initial, lower=lower, upper=upper, scale=scale, fixed=fixed)
                    build_mode(reference, updated)
                    if pid is not None and pid != new_pid:
                        del rows[pid]
                    rows[new_pid] = updated
                st.session_state[f"inv_revision_{scope}"] = rev + 1
                st.rerun()
            except ERRORS as exc:
                st.error(str(exc))
    return tuple(build_mode(reference, row) for row in rows.values())


def model_controls(reference, scope="model", *, preview=True):
    guard = st.number_input("Minimum pair separation (Å)", min_value=.01, value=.75, step=.05,
                            key=f"inv_pref_guard_{scope}")
    st.caption("The collision guard verifies separation throughout the declared Cartesian parameter box.")
    try:
        modes = mode_editor(reference, scope)
        seal = signature(reference.fingerprint, guard, [mode.record() for mode in modes])
        cache = st.session_state.setdefault("inv_model_cache", {})
        saved = cache.get(scope)
        if saved is None or saved[0] != seal:
            saved = (seal, StructuralModel(reference, modes, minimum_distance_A=guard))
            cache[scope] = saved
        model = saved[1]
        if modes:
            st.dataframe([{key: value for key, value in m.record().items() if key != "vectors"} for m in modes],
                         hide_index=True)
        else:
            st.info("Add a parameter to fit a structural displacement.")
        if preview and modes:
            frame = model.geometry([mode.initial for mode in model.free_modes])
            st.plotly_chart(molecule_figure(frame, title="Initial model geometry"), key=f"inv_model_plot_{scope}")
        return model, seal
    except ERRORS as exc:
        st.error(str(exc))
        return None, None
