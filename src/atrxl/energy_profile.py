"""Presentation of parser-verified energies and coordinates without altering frames."""
import re

import numpy as np
from cclib.parser.utils import convertor

ENERGY_UNITS = {"Hartree": "hartree", "eV": "eV", "kcal/mol": "kcal/mol", "kJ/mol": "kJ/mol"}
SCAN_COORDINATES = {"R": ("Distance", "Å"), "B": ("Distance", "Å"),
                    "A": ("Bond angle", "°"), "D": ("Dihedral angle", "°")}
ENDPOINTS = {"scan_endpoint", "irc_endpoint", "optimized_endpoint", "single_point"}
IRC_EVIDENCE = "Gaussian IRC reaction-path summary"
TS_REFERENCE = "Transition state (TS)"


def is_endpoint(frame):
    if frame.convergence_status == "unconverged":
        return False
    role = frame.metadata.get("role")
    return role in ENDPOINTS or frame.calculation_type in ("Cartesian", "XYZ", "Gaussian Cartesian input")


def point_label(frame):
    meta = frame.metadata
    if "scan_point_index" in meta:
        return f"Scan point {meta['scan_point_index'] + 1}"
    if "irc_point_number" in meta:
        return f"IRC point {meta['irc_point_number']}"
    if frame.calculation_type == "Optimization":
        return f"Optimization step {meta.get('cclib_frame_index', frame.frame_index) + 1}"
    return f"Structure {frame.frame_index + 1}"


def frame_group(frame):
    meta = frame.metadata
    return (frame.source_sha256 or frame.source_file, frame.job_index,
            frame.irc_direction, meta.get("irc_path_number"))


def group_label(frame):
    label = f"{frame.source_file} · Job {frame.job_index + 1} · {frame.calculation_type}"
    if frame.irc_direction:
        label += f" · {frame.irc_direction.title()}"
    if frame.metadata.get("irc_path_number") is not None:
        label += f" · Path {frame.metadata['irc_path_number']}"
    return label


def groups_by_job(frames):
    groups = {}
    for frame in frames:
        groups.setdefault(frame_group(frame), []).append(frame)
    return groups


def coordinate_options(frames):
    names = next((f.metadata["scannames"] for f in frames if f.metadata.get("scannames")), [])
    return tuple(str(name).strip() for name in names)


def profile_axis(frames, coordinate=0):
    first = frames[0]
    if first.calculation_type.endswith("Scan"):
        options = coordinate_options(frames)
        if coordinate < len(options):
            name = options[coordinate]
            match = re.search(r"\b([RBAD])\s*\(", name, re.I)
            kind = match.group(1).upper() if match else first.metadata.get("scan_coordinate_kinds", {}).get(name)
            if kind in SCAN_COORDINATES:
                label, unit = SCAN_COORDINATES[kind]
                values = [f.scan_coordinate[coordinate] if f.metadata.get("scannames")
                          and coordinate < len(f.metadata["scannames"])
                          and str(f.metadata["scannames"][coordinate]).strip() == name
                          and isinstance(f.scan_coordinate, (list, tuple))
                          and coordinate < len(f.scan_coordinate) else None for f in frames]
                if any(v is not None for v in values):
                    return values, f"{label} {name} ({unit})"
    if first.calculation_type == "IRC":
        known = {f.metadata.get("reaction_coordinate_unit") for f in frames if f.scan_coordinate is not None}
        if len(known) == 1 and (unit := next(iter(known))) not in (None, "", "unstated Gaussian reaction coordinate"):
            return [f.scan_coordinate for f in frames], f"Reaction coordinate ({unit})"
        if known:
            return [f.scan_coordinate for f in frames], "Reaction coordinate (Gaussian units unstated)"
    if first.calculation_type == "Optimization":
        return [f.metadata.get("cclib_frame_index", f.frame_index) + 1 for f in frames], "Optimization step"
    return [f.frame_index for f in frames], "File frame index"


def verified_energy_ev(frame):
    # Parser energy_value is assigned only after geometry correspondence is established.
    if frame.energy_value is None:
        return None
    unit = ENERGY_UNITS.get(frame.energy_unit, frame.energy_unit)
    if unit not in ENERGY_UNITS.values():
        return None
    if unit == "eV":
        return frame.energy_value
    return float(convertor(frame.energy_value, unit, "eV"))


def evidence_group(frame):
    if native := frame.metadata.get("irc_summary_energy"):
        return IRC_EVIDENCE, native["summary_line_1based"]
    if verified_energy_ev(frame) is None:
        return None
    meta = frame.metadata
    if meta.get("energy_evidence") or meta.get("role") == "irc_endpoint":
        method = "Verified SCF"
    elif meta.get("scan_energy_mapping"):
        method = "Verified scan-summary energy"
    else:
        method = meta.get("energy_method", "Declared electronic energy")
    identity = (frame.atomic_numbers, meta.get("molecular_charge"), meta.get("multiplicity"), meta.get("route"))
    return method, identity


def energy_profile(frames, unit="kcal/mol", reference="Lowest-energy geometry", selected=None, *, evidence=None):
    if evidence is None:
        evidence = next(iter(profile_evidence(frames)), None)
    job = frame_group(frames[0])
    matching = [frame_group(f) == job and evidence_group(f) == evidence for f in frames]
    native = evidence is not None and evidence[0] == IRC_EVIDENCE
    if native:
        records = [f.metadata["irc_summary_energy"] if match else None for f, match in zip(frames, matching)]
        ts = next((r["ts_absolute_hartree"] for r in records if r), None)
        field = "ts_relative_hartree" if reference else "absolute_hartree"
        original = [r[field] if r else None for r in records]
        original_unit = "hartree"
    else:
        original = [verified_energy_ev(f) if match else None for f, match in zip(frames, matching)]
        original_unit = "eV"
    candidates = [i for i, value in enumerate(original) if value is not None]
    if reference == "First geometry":
        i = 0
    elif reference == "Lowest-energy geometry":
        i = min(candidates, key=original.__getitem__) if candidates else None
    elif reference == "User-selected geometry":
        i = next((i for i, frame in enumerate(frames) if frame.frame_id == selected), None)
    else:
        i = None
    origin = 0.0 if native and reference == TS_REFERENCE and ts is not None else original[i] if i is not None else None
    conversion = ENERGY_UNITS[unit]
    values = []
    for energy in original:
        if energy is None or (reference is not None and origin is None):
            values.append(None)
        else:
            delta = energy - (origin if reference else 0.)
            values.append(delta if conversion == original_unit else float(convertor(delta, original_unit, conversion)))
    absolute_origin_ev = origin
    if native and origin is not None:
        absolute_origin_ev = float(convertor(ts if i is None else records[i]["absolute_hartree"], "hartree", "eV"))
    return values, {
        "unit": unit, "representation": "Relative" if reference else "Absolute",
        "reference_method": reference, "reference_frame_id": frames[i].frame_id if i is not None else None,
        "reference_energy_eV": absolute_origin_ev,
    }


def profile_evidence(frames):
    evidence = dict.fromkeys(group for f in frames if (group := evidence_group(f)) is not None)
    return sorted(evidence, key=lambda group: group[0] != IRC_EVIDENCE)


def coordinate_ready(values):
    """A heatmap needs one distinct, finite coordinate for each row."""
    return bool(values) and all(v is not None and np.isfinite(v) for v in values) and len(set(values)) == len(values)
