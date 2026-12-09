"""Session-local inputs, safe handoff and provenance for the inverse workspace."""

from dataclasses import dataclass, replace
from hashlib import sha256
from functools import cached_property
import logging
import sys

import numpy as np
import scipy
import streamlit as st

from .gaussian_parser import parse_geometry
from .geometry import GeometryFrame
from .inverse import InverseForward, Observation
from .multi_energy import JointForward
from .stage2_export import analysis_json
from .workspace_state import INVERSE as INVERSE_PAGE

TRANSFER = "inv_transfer"
ERRORS = (ValueError, ArithmeticError, TypeError, np.linalg.LinAlgError)


def runtime_info():
    result = {"python": sys.executable, "numpy": [np.__version__, np.__file__],
              "scipy": [scipy.__version__, scipy.__file__]}
    for name, scalar in (("float64", np.float64), ("longdouble", np.longdouble)):
        array = np.empty((), dtype=scalar)
        dtype = array.dtype
        result[name] = {"array": type(array).__name__, "name": dtype.name, "type": dtype.type.__name__,
                        "num": dtype.num, "itemsize": dtype.itemsize}
    return result


def signature(*parts):
    return sha256(analysis_json(parts).encode()).hexdigest()


def parse_uploads(slot, uploads):
    """Parse the currently attached library once and release replaced libraries."""
    key = f"inv_parsed_{slot}"
    saved = st.session_state.get(key)
    if saved is None or saved[0] != uploads:
        previous = {} if saved is None else dict(zip(saved[0], saved[1]))
        parsed = [previous[item] if item in previous else parse_geometry(item[1], item[0]) for item in uploads]
        saved = uploads, parsed
        st.session_state[key] = saved
    return [frame for frames in saved[1] for frame in frames]


def capture_upload(widget, slot):
    value = st.session_state[widget]
    st.session_state[f"inv_upload_{slot}"] = (
        tuple((item.name, item.getvalue()) for item in value) if isinstance(value, list)
        else (value.name, value.getvalue()) if value else None
    )
    if not value:
        st.session_state.pop(f"inv_parsed_{slot}", None)


def clear_upload(widget, slot):
    st.session_state.pop(widget, None)
    st.session_state.pop(f"inv_upload_{slot}", None)
    st.session_state.pop(f"inv_parsed_{slot}", None)
    result_slot = "candidates" if slot == "candidates" else "csv_input"
    st.session_state.pop(f"inv_result_{result_slot}", None)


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
    covariance: np.ndarray | None = None

    @cached_property
    def fingerprint(self):
        return signature(self.reference.fingerprint, self.q, self.values, self.energies, self.source,
                         self.mode, self.precision, self.origin, self.active, self.contrasts, self.metadata,
                         self.covariance)

    def context(self, max_work):
        if self.active is not None:
            return InverseForward(self.active, self.reference, max_work=max_work)
        return self.joint(max_work=max_work)

    def joint(self, *, selected=None, contrasts=None, **options):
        if self.covariance is not None and "covariance" not in options:
            covariance = np.asarray(self.covariance)
            if selected is not None:
                covariance = np.take(np.take(covariance, selected, axis=-2), selected, axis=-1)
            options["covariance"] = covariance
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
    energies = (observations["far"].energy_keV[0], observations["near"].energy_keV[0])
    q = observations["D"].q
    values = np.stack((observations["far"].y, observations["near"].y))
    if (series := result.get("energy_series")) is not None:
        full_q = series.table.q_Ainv.to_numpy(dtype=float)
        common = (series.physical & series.evaluated).all(axis=0) & (full_q > 0)
        if not common.any():
            raise ValueError("No common physically accessible q > 0 for the selected photon energies.")
        info["energy_series"] = {"energies_keV": series.energies, "requested_q_Ainv": full_q,
                                 "physically_accessible": series.physical, "evaluated": series.evaluated,
                                 "common_q_mask": common}
        energies, q, values = series.energies, full_q[common], series.signals[:, common]
        for kind, observation in observations.items():
            select = np.isin(observation.q, q)
            if not np.array_equal(observation.q[select], q):
                raise ValueError("The paired difference and energy series use different q grids.")
            observations[kind] = replace(observation, q=q, y=observation.y[select])
        for i, (energy, signal) in enumerate(zip(energies, values)):
            observations[f"energy_{i}"] = replace(observations["near"], y=signal, energy_keV=(energy,), q0_signal=None)
    dataset = Dataset(reference, q, values, energies, meta["source"], meta["domain_mode"],
                      meta["precision"], "Molecular handoff", metadata=info)
    return reference, observations, info, dataset


def transfer_and_open(result):
    try:
        st.session_state[TRANSFER] = molecular_transfer(result)
    except ERRORS as exc:
        st.session_state["inv_transfer_error"] = str(exc)
        return
    st.session_state.pop("inv_transfer_error", None)
    st.session_state["inv_pref_input"] = "Molecular Workspace"
    st.session_state["inv_pref_workspace_tab"] = "Observation & Reference"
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
            if isinstance(exc, (TypeError, np.linalg.LinAlgError)):
                logging.getLogger(__name__).exception("Inverse operation %s failed. Runtime %s", slot, runtime_info())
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
