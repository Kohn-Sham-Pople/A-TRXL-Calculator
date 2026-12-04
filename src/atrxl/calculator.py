"""Calculator requests, evaluated independently for each selected source."""
import numpy as np
import pandas as pd

from . import __version__
from .export import calculate, calculate_w, energy_scan
from .feasibility import INACCESSIBLE, physical_grid, shade_limits
from .sources import ensure_energy, pair_domain, pair_edges, source_metadata
from .validation import CalculationError, numeric, q_grid, validate

SCAN_COLUMNS = {
    "E": "energy_keV",
    "Efar": "energy_far_keV",
    "Enear": "energy_near_keV",
    "q": "q_Ainv",
}
Y_COLUMNS = {"W": "W_e2", "ΔW": "delta_W_e2"}
SOURCE_LABELS = {
    "XrayDB": "XrayDB/Chantler 4.5.8",
    "Henke": "CXRO/Henke — both elements",
    "NIST": "NIST/Chantler archived — both elements",
    "Henke_Br_swap": "Phase 1 legacy: Henke Br-only swap",
    "NIST_Br_swap": "Phase 1 legacy: NIST Br-only swap",
}
ENERGY_SAMPLES = 160
CALCULATION_ERRORS = (ValueError, ArithmeticError)


def edge_label(edge):
    return f"{edge['element']} {edge['shell']}-edge"


def edge_offset(energy, edges):
    """Describe the offset in eV to the nearest supplied nominal edge."""
    if energy is None or not np.isfinite(energy) or not edges:
        return None
    edge = min(edges, key=lambda item: abs(item["energy_keV"] - energy))
    difference = (energy - edge["energy_keV"]) * 1000
    label = edge_label(edge)
    if abs(difference) < 1e-9:
        return f"At nominal {label}"
    direction = "above" if difference > 0 else "below"
    return f"{abs(difference):.6g} eV {direction} nominal {label}"


def scan_grid(variable, bounds):
    if variable == "q":
        return q_grid(*bounds)
    low, high = (float(numeric(value, f"{variable} scan bound")) for value in bounds)
    if low <= 0 or high <= low:
        raise CalculationError(f"{variable} scan requires 0 < Energy min < Energy max")
    return np.linspace(low, high, ENERGY_SAMPLES)


def run_calculation(pair, domain_mode, output, point, primary, comparisons=(), *,
                    variable=None, bounds=(), compare=False, restrict_physical=None):
    """Run one point or scan. Every source receives the same requested inputs."""
    sources = list(dict.fromkeys((primary, *comparisons))) if compare else [primary]
    scan_column = SCAN_COLUMNS.get(variable)
    fixed = {key: value for key, value in point.items() if key != scan_column}
    metadata = {
        "calculator_version": __version__,
        "pair": list(pair),
        "calculation_mode": output,
        "mode": domain_mode,
        "scan_variable": variable,
        "primary_source": primary,
        "comparison_enabled": compare,
        "comparison_sources": sources[1:],
        "fixed_variables": {
            key: value if value is not None and np.isfinite(value) else None
            for key, value in fixed.items()
        },
        "scan_grid": None,
        "nominal_absorption_edges": pair_edges(pair, "XrayDB"),
        "source_failures": {},
        "failed_source_details": {},
    }
    if variable is not None:
        try:
            grid = scan_grid(variable, bounds)
        except CALCULATION_ERRORS as exc:
            metadata["request_error"] = str(exc)
            return pd.DataFrame(), metadata
        metadata["scan_grid"] = grid.tolist()
        metadata["curve_kind"] = "q_scan" if variable == "q" else "energy_scan"

    physical = physical_columns = None
    if restrict_physical is not None:
        requested = dict(point)
        if variable is not None:
            requested[scan_column] = grid
        qs = requested.pop("q_Ainv")
        energies = {(column.removeprefix("energy_").removesuffix("_keV") if output == "ΔW" else "E"): value
                    for column, value in requested.items()}
        try:
            for energy in energies.values():
                validate(qs, energy, domain_mode)
        except CALCULATION_ERRORS as exc:
            metadata["request_error"] = str(exc)
            return pd.DataFrame(), metadata
        physical, physical_columns, details = physical_grid(qs, energies, restrict_physical)
        metadata["physical_feasibility"] = details
        if variable is not None:
            fixed_energies = {name: value for name, value in energies.items() if np.ndim(value) == 0}
            metadata["physical_shading"] = shade_limits(grid, variable, point["q_Ainv"], fixed_energies)
        elif restrict_physical and not physical:
            metadata["request_error"] = INACCESSIBLE
            return pd.DataFrame(), metadata

    frames = []
    calculations = []
    weight_columns = ["W_e2"] if output == "W" else ["W_far_e2", "W_near_e2", "delta_W_e2"]
    for source in sources:
        try:
            if variable in ("E", "Efar", "Enear"):
                frame, source_meta = energy_scan(
                    pair, point["q_Ainv"], grid, source, domain_mode,
                    calculation_mode=output,
                    e_far=fixed.get("energy_far_keV"), e_near=fixed.get("energy_near_keV"),
                    physical_mask=(physical if restrict_physical else
                                   np.ones_like(physical) if physical is not None else None),
                )
            else:
                q = point["q_Ainv"] if variable is None else grid
                mask = physical if variable == "q" and restrict_physical else None
                if mask is not None:
                    for atom in dict.fromkeys(pair):
                        for energy in energies.values():
                            ensure_energy(atom, energy, source)
                    q = q[mask]
                if mask is not None and not mask.any():
                    frame = pd.DataFrame({column: [] for column in weight_columns})
                    source_meta = {"source": source_metadata(source, pair), "energy_domain": pair_domain(pair, source)}
                elif output == "W":
                    frame, source_meta = calculate_w(pair, q, point["energy_keV"], source, domain_mode)
                else:
                    frame, source_meta = calculate(
                        pair, q, point["energy_near_keV"], point["energy_far_keV"], source, domain_mode
                    )
                if mask is not None:
                    frame.index = np.flatnonzero(mask)
                    frame = frame.reindex(np.arange(len(grid)))
                    frame["q_Ainv"] = grid
                    frame["scan_status"] = np.where(mask, "valid", "missing")
                    frame["scan_issue"] = np.where(mask, None, INACCESSIBLE)
                    if "calculation_id" in source_meta:
                        frame["calculation_id"] = source_meta["calculation_id"]
                if physical is not None:
                    frame["source_available"] = True
            valid_rows = frame if "scan_status" not in frame else frame[frame.scan_status == "valid"]
            if not np.isfinite(valid_rows[weight_columns].to_numpy()).all():
                raise CalculationError("Nonfinite pair-weight calculation")
            if physical_columns is not None:
                for column, values in physical_columns.items():
                    frame[column] = values
                source_meta["evaluated_indices"] = valid_rows.index.tolist()
        except CALCULATION_ERRORS as exc:
            metadata["source_failures"][source] = str(exc)
            try:
                metadata["failed_source_details"][source] = {
                    "source": source_metadata(source, pair),
                    "energy_domain": pair_domain(pair, source),
                }
            except CalculationError as detail_error:
                metadata["failed_source_details"][source] = {"detail_error": str(detail_error)}
            continue

        if source == primary:
            metadata = {**source_meta, **metadata}
        if valid_rows.empty:
            metadata["source_failures"][source] = ("No physically accessible points on the requested grid."
                                                   if restrict_physical and not physical.any()
                                                   else "No supported points on the requested scan grid.")
        if compare:
            frame.insert(1, "source", source)
            calculations.append(source_meta)
        frames.append(frame)

    if compare:
        metadata["calculations"] = calculations
    if not frames:
        return pd.DataFrame(), metadata
    return (pd.concat(frames, ignore_index=True) if compare else frames[0]), metadata
