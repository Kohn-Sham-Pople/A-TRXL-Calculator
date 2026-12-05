"""Full precision values linked to calculation metadata by UUID."""
from datetime import datetime, timezone
from uuid import uuid4
import json

import numpy as np
import pandas as pd
import xraydb

from . import __version__
from .factors import factor_components
from .sources import (
    contrast_energy_metadata, crosses_boundary, energy_issues, ensure_energy, pair_domain,
    source_boundaries, source_metadata,
)
from .validation import CalculationError, numeric, parse_pair, validate
from .weights import _contrast_weights, pair_weight

FACTOR_COLUMNS = ("f0", "fprime", "fdoubleprime", "f_real", "f_imag")
CONTRAST_COLUMNS = ("W_far_e2", "W_near_e2", "delta_W_e2", "relative_change_percent")


def json_bytes(value):
    return json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False).encode("utf-8")


def _add_factors(data, atoms, q, energy, source, mode, suffix=""):
    shape = data["q_Ainv"].shape
    for atom in dict.fromkeys(atoms):
        f0, fp, fpp = factor_components(atom, q, energy, source, mode=mode)
        for name, values in zip(FACTOR_COLUMNS, (f0, fp, fpp, f0 + fp, fpp)):
            data[f"{atom}{suffix}_{name}_e"] = np.broadcast_to(values, shape).ravel()


def _contrast_frame(atoms, q, e_near, e_far, source, mode):
    near, far = _contrast_weights(atoms, q, e_near, e_far, source, mode)
    delta = near - far
    relative = np.full(np.shape(delta), np.nan)
    np.divide(100 * delta, far, out=relative, where=np.abs(far) > 1e-12)
    q_broadcast = np.broadcast_to(q, np.shape(delta))
    data = {"q_Ainv": q_broadcast}
    data.update({
        column: np.broadcast_to(values, np.shape(delta)).ravel()
        for column, values in zip(CONTRAST_COLUMNS, (far, near, delta, relative))
    })
    _add_factors(data, atoms, q, e_far, source, mode, "_far")
    _add_factors(data, atoms, q, e_near, source, mode, "_near")
    data["q_Ainv"] = q_broadcast.ravel()
    return pd.DataFrame(data)


def _w_frame(atoms, q, energy, source, mode):
    q, e = np.broadcast_arrays(q, energy)
    values = pair_weight(atoms, q, e, source, mode=mode)
    data = {"q_Ainv": q, "energy_keV": e.ravel(), "W_e2": values.ravel()}
    _add_factors(data, atoms, q, e, source, mode)
    data["q_Ainv"] = q.ravel()
    return pd.DataFrame(data)


def _metadata(frame, atoms, q, source, mode, output, warnings):
    contrast = output == "ΔW"
    if contrast and source.endswith("_Br_swap") and "Br" not in atoms:
        warnings.append("Br-only source swap does not change a non-Br pair.")
    if any(atom not in ("Br", "C", "O", "H") for atom in atoms):
        warnings.append("Expanded species: source-level numerical validation only; not Phase 1 research validation.")
    if contrast:
        warnings.append("Neutral-atom near-edge predictions do not model chemical-state spectra or experimental uncertainty.")
    else:
        warnings.append("Neutral-atom coefficients; near-edge chemical-state and experimental validity are not established.")
    uid = str(uuid4())
    frame.insert(0, "calculation_id", uid)
    return {
        "calculation_id": uid, "calculator_version": __version__,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "pair": list(atoms), "q_Ainv": np.asarray(q).tolist(), "mode": mode,
        "source": source_metadata(source, atoms), "energy_domain": pair_domain(atoms, source),
        "calculation_mode": output, "xraydb_version": xraydb.__version__,
        "database_version": xraydb.get_xraydb().get_version(),
        "units": {"f": "electrons", "W": "electrons²", "q": "Å⁻¹", "energy": "keV"},
        "warnings": list(dict.fromkeys(warnings)),
        "convention": ("near-minus-far; " if contrast else "") + "one unordered pair; no multiplicity or geometry",
    }


def _contrast_metadata(atoms, near, far, source, boundaries=None):
    return {
        "energy_near_keV": np.asarray(near).tolist(), "energy_far_keV": np.asarray(far).tolist(),
        "Br_K_edge_eV": xraydb.xray_edge("Br", "K").energy,
        **contrast_energy_metadata(atoms, near, far, source, boundaries=boundaries),
    }


def calculate(pair, q, e_near, e_far, source="XrayDB", mode="Default"):
    atoms = parse_pair(pair)
    q, near, wn = validate(q, e_near, mode)
    _, far, wf = validate(q, e_far, mode)
    frame = _contrast_frame(atoms, q, near, far, source, mode)
    meta = _metadata(frame, atoms, q, source, mode, "ΔW", wn + wf)
    return frame, {**meta, **_contrast_metadata(atoms, near, far, source)}


def calculate_w(pair, q, energy, source="XrayDB", mode="Default"):
    """Single-energy W results with no near/far inputs."""
    atoms = parse_pair(pair)
    q, e, warnings = validate(q, energy, mode)
    q, e = np.broadcast_arrays(q, e)
    frame = _w_frame(atoms, q, e, source, mode)
    meta = _metadata(frame, atoms, q, source, mode, "W", warnings)
    return frame, {**meta, "energy_keV": e.tolist()}


def _scan_segments(atoms, energies, source, boundaries, physical_mask):
    issues = np.full(energies.shape, None, dtype=object)
    for atom in dict.fromkeys(atoms):
        for invalid, reason in energy_issues(atom, energies, source):
            issues[invalid & pd.isna(issues)] = reason

    source_available = pd.isna(issues)
    if physical_mask is not None:
        from .feasibility import INACCESSIBLE
        issues[~physical_mask & source_available] = INACCESSIBLE
    valid = pd.isna(issues)
    lo = np.minimum(energies[:-1], energies[1:])
    hi = np.maximum(energies[:-1], energies[1:])
    breaks = ~valid[:-1] | ~valid[1:]
    for boundary in boundaries:
        breaks |= crosses_boundary(boundary, lo, hi)
    runs = np.split(np.arange(len(energies)), np.flatnonzero(breaks) + 1)
    return [indices for indices in runs if valid[indices[0]]], issues, source_available


def energy_scan(pair, q, energies, source="XrayDB", mode="Default", *,
                calculation_mode="W", e_far=None, e_near=None, physical_mask=None):
    """Evaluate each supported band of the original grid without bridging gaps."""
    atoms = parse_pair(pair)
    q, energies, warnings = validate(q, energies, mode)
    if q.ndim or energies.ndim != 1:
        raise CalculationError("Energy scan requires fixed scalar q and a one-dimensional energy grid")
    if calculation_mode not in ("W", "ΔW"):
        raise CalculationError("Calculation mode must be W or ΔW")
    contrast = calculation_mode == "ΔW"
    if contrast and (e_far is None) == (e_near is None):
        raise CalculationError("ΔW energy scan requires exactly one fixed energy (Efar or Enear)")

    variable = "E"
    fixed = None
    if contrast:
        variable = "Efar" if e_far is None else "Enear"
        fixed = numeric(e_near if e_far is None else e_far, "fixed energy")
        if fixed.ndim:
            raise CalculationError("Fixed energy must be scalar")
        _, _, fixed_warnings = validate(q, fixed, mode)
        for atom in dict.fromkeys(atoms):
            ensure_energy(atom, fixed, source)
        warnings.extend(fixed_warnings)

    boundaries = source_boundaries(atoms, source)
    segments, issues, source_available = _scan_segments(atoms, energies, source, boundaries, physical_mask)
    primary_columns = CONTRAST_COLUMNS if contrast else ("W_e2",)
    frame = pd.DataFrame(np.nan, index=range(len(energies)), columns=primary_columns)
    suffixes = ("_far", "_near") if contrast else ("",)
    for atom in dict.fromkeys(atoms):
        for suffix in suffixes:
            for factor in FACTOR_COLUMNS:
                frame[f"{atom}{suffix}_{factor}_e"] = np.nan

    segment_numbers = pd.array([pd.NA] * len(energies), dtype="Int64")
    segment_metadata = []
    for number, indices in enumerate(segments, start=1):
        values = energies[indices]
        if contrast:
            near, far = (fixed, values) if variable == "Efar" else (values, fixed)
            part = _contrast_frame(atoms, np.full_like(values, q), near, far, source, mode)
        else:
            part = _w_frame(atoms, q, values, source, mode)
        columns = frame.columns
        finite = np.isfinite(part[list(primary_columns[:3])]).all(axis=1).to_numpy()
        if not finite.all():
            raise CalculationError("Nonfinite pair-weight calculation in a supported energy segment")
        frame.loc[indices, columns] = part[columns].to_numpy()
        segment_numbers[indices] = number
        segment_metadata.append({
            "segment": number, "first_index": int(indices[0]), "last_index": int(indices[-1]),
            "min_keV": float(values.min()), "max_keV": float(values.max()),
        })

    q_values = np.full_like(energies, q)
    frame.insert(0, "q_Ainv", q_values)
    energy_column = {"E": "energy_keV", "Efar": "energy_far_keV", "Enear": "energy_near_keV"}[variable]
    frame.insert(1, energy_column, energies)
    frame["scan_index"] = np.arange(len(energies))
    frame["scan_segment"] = segment_numbers
    frame["scan_status"] = np.where(pd.isna(issues), "valid", "missing")
    frame["scan_issue"] = issues
    if physical_mask is not None:
        frame["source_available"] = source_available

    meta = _metadata(frame, atoms, q_values, source, mode, calculation_mode, warnings)
    if contrast:
        e_near, e_far = (fixed, energies) if variable == "Efar" else (energies, fixed)
        valid = pd.isna(issues)
        near_valid = fixed if variable == "Efar" else energies[valid]
        far_valid = energies[valid] if variable == "Efar" else fixed
        meta.update(_contrast_metadata(atoms, near_valid, far_valid, source, boundaries))
        meta.update(energy_near_keV=e_near.tolist(), energy_far_keV=e_far.tolist())
    else:
        meta["energy_keV"] = energies.tolist()
    meta.update(
        curve_kind="energy_scan", scan_variable=variable, scan_grid=energies.tolist(),
        scan_segments=segment_metadata,
        scan_boundaries=[
            b for b in boundaries if crosses_boundary(b, float(energies.min()), float(energies.max()))
        ],
        invalid_scan_points=[
            {"index": i, "energy_keV": float(energies[i]), "reason": issue}
            for i, issue in enumerate(issues) if issue is not None
        ],
    )
    return frame, meta


def csv_bytes(frame):
    return frame.to_csv(index=False, float_format="%.17g").encode("utf-8-sig")


def results_json(frame, metadata):
    return json_bytes({"metadata": metadata, "results": [
        {k: (None if isinstance(v, float) and not np.isfinite(v) else v) for k, v in row.items()}
        for row in frame.to_dict(orient="records")
    ]})
