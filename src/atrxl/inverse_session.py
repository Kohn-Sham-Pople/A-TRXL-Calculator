"""Session-local inputs, safe handoff and provenance for the inverse workspace."""

from dataclasses import dataclass, replace
from hashlib import sha256
from functools import cached_property

import numpy as np
import streamlit as st

from .gaussian_parser import parse_geometry
from .geometry import GeometryFrame
from .inverse import InverseForward, Observation
from .multi_energy import JointForward
from .stage2_export import analysis_json

INVERSE_PAGE = "Structural Recovery & Inverse Analysis"
TRANSFER = "inv_transfer"
ERRORS = (ValueError, ArithmeticError, TypeError)


def signature(*parts):
    return sha256(analysis_json(parts).encode()).hexdigest()


def preserve_preferences():
    # Streamlit clears inactive widgets. These plain-value controls are safe to
    # retain across workspaces. Upload widgets and buttons use separate keys.
    advancing = st.session_state.get("inv_pref_advanced", "Multi-energy")
    mode = st.session_state.get("inv_pref_input", "Synthetic Benchmark")
    away = st.session_state.get("page") != INVERSE_PAGE
    for key in tuple(st.session_state):
        if not key.startswith("inv_pref_"):
            continue
        hidden = (
            (key.startswith("inv_pref_truth_") or key.startswith("inv_pref_mismatch_")) and advancing != "Model mismatch"
            or key.startswith("inv_pref_compare_") and advancing != "Competing models"
            or key.startswith("inv_pref_energy_") and advancing != "Multi-energy"
            or key.startswith("inv_pref_csv_") and mode != "External CSV"
        )
        if away or hidden:
            st.session_state[key] = st.session_state[key]


def parse_uploaded(raw, name):
    """Small per-session cache, including forward workspace uploads."""
    cache = st.session_state.setdefault("private_geometry_cache", {})
    key = (sha256(raw).hexdigest(), name)
    if key not in cache:
        result = parse_geometry(raw, name)
        if len(cache) >= 8:
            del cache[next(iter(cache))]
        cache[key] = result
    return cache[key]


def capture_upload(widget, storage):
    value = st.session_state[widget]
    st.session_state[storage] = (
        tuple((item.name, item.getvalue()) for item in value) if isinstance(value, list)
        else (value.name, value.getvalue()) if value else None
    )


@dataclass(frozen=True, eq=False)
class Dataset:
    reference: GeometryFrame
    q: np.ndarray
    values: np.ndarray
    energies: tuple
    source: str
    mode: str
    precision: str
    origin: str
    active: Observation | None = None
    contrasts: np.ndarray | None = None
    metadata: dict | None = None

    @cached_property
    def fingerprint(self):
        return signature(self.reference.fingerprint, self.q, self.values, self.energies, self.source,
                         self.mode, self.precision, self.origin, self.active, self.contrasts, self.metadata)

    def context(self, max_work):
        if self.active is not None:
            return InverseForward(self.active, self.reference, max_work=max_work)
        return self.joint(max_work=max_work)

    def joint(self, *, selected=None, contrasts=None, **options):
        if self.contrasts is not None:
            return JointForward(self.reference, self.q, self.values, self.energies, source=self.source,
                                mode=self.mode, precision=self.precision, contrasts=self.contrasts,
                                values_are_contrasts=True, **options)
        indices = list(range(len(self.energies))) if selected is None else selected
        return JointForward(self.reference, self.q, self.values[indices],
                            [self.energies[i] for i in indices], source=self.source, mode=self.mode,
                            precision=self.precision, contrasts=contrasts, **options)


def molecular_transfer(result):
    """Strip target geometry entirely and retain only jointly accessible rows."""
    meta = result["metadata"]
    physical = meta["physical_feasibility"]
    evaluated = np.asarray(physical["evaluated_indices"], dtype=int)
    keep = np.asarray(physical["physically_accessible"], dtype=bool)[evaluated]
    indices = evaluated[keep]
    filtered = {**physical, "evaluated_indices": indices.tolist(),
                "evaluated_q_Ainv": result["table"].q_Ainv.iloc[indices].tolist()}
    payload = {"table": result["table"], "metadata": {**meta, "physical_feasibility": filtered}}
    ref = result["reference"]
    # Whitelist provenance so no target-bearing report or session signature crosses.
    info = {key: meta[key] for key in ("calculation_id", "calculator_version", "source", "source_provenance",
                                       "precision", "domain_mode", "numerical_validation") if key in meta}
    info["physical_feasibility"] = physical
    info["inverse_row_indices"] = indices.tolist()
    # The reference can originate in a path file. Its Cartesian identity is the
    # only geometry passed into the inverse session.
    reference = replace(ref, metadata={})
    observations = {kind: Observation.from_molecular_result(payload, reference, kind=kind)
                    for kind in ("D", "near", "far")}
    return reference, observations, info


def transfer_and_open(result):
    try:
        st.session_state[TRANSFER] = molecular_transfer(result)
    except ERRORS as exc:
        st.session_state["inv_transfer_error"] = str(exc)
        return
    st.session_state.pop("inv_transfer_error", None)
    st.session_state["inv_pref_input"] = "Molecular Workspace"
    st.session_state["page"] = INVERSE_PAGE


def run_result(slot, seal, trigger, operation):
    """Only explicit actions execute work. Changing provenance hides old results."""
    key = f"inv_result_{slot}"
    if trigger:
        st.session_state.pop(key, None)
        try:
            with st.spinner("Calculating…"):
                result = operation()
            st.session_state[key] = (seal, result)
        except ERRORS as exc:
            st.error(str(exc))
    saved = st.session_state.get(key)
    if saved is not None:
        if saved[0] == seal:
            return saved[1]
        st.info("Inputs changed. Run again to view results for this configuration.")
    return None


def context_for(dataset, max_work):
    key = signature(dataset.fingerprint, max_work)
    cached = st.session_state.get("inv_forward")
    if cached is None or cached[0] != key:
        cached = (key, dataset.context(max_work))
        st.session_state["inv_forward"] = cached
    return cached[1]
