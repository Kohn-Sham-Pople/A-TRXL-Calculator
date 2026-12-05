"""Elastic backscattering kinematics, independent of factor-source domains."""
import numpy as np

HC_KEV_ANGSTROM = 12.39841984
Q_PER_KEV = 4 * np.pi / HC_KEV_ANGSTROM
RESTRICTION_LABEL = "Restrict to physically accessible q–E combinations"
LIMIT_NOTE = "Theoretical 180° elastic backscattering limit. Detector acceptance is instrument-specific."
INACCESSIBLE = "Outside the theoretical elastic q–E limit"


def q_max(energy):
    return Q_PER_KEV * np.asarray(energy, dtype=float)


def minimum_energy(q):
    return np.asarray(q, dtype=float) / Q_PER_KEV


def accessible(q, *energies):
    limit = np.minimum.reduce(np.broadcast_arrays(*(q_max(e) for e in energies)))
    q = np.asarray(q, dtype=float)
    # A relative allowance covers round-trip keV/Å operations at the boundary.
    return (q >= 0) & (limit > 0) & (q <= limit * (1 + 8 * np.finfo(float).eps))


def physical_grid(q, energies, restrict):
    """Return per-row feasibility and reproducible energy and q limits."""
    rows = np.broadcast_arrays(np.asarray(q, dtype=float), *(np.asarray(e, dtype=float) for e in energies.values()))
    qs = rows[0]
    limits = {f"q_max_{name}_Ainv": q_max(e) for name, e in zip(energies, rows[1:])}
    possible = accessible(qs, *rows[1:])
    columns = {
        "physically_accessible": possible, **limits,
        "q_max_common_Ainv": np.minimum.reduce(list(limits.values())),
        "minimum_energy_keV": minimum_energy(qs),
        "restrict_physical": np.full(qs.shape, restrict, dtype=bool),
    }
    metadata = {
        "restrict_physical": restrict, "hc_keV_A": HC_KEV_ANGSTROM, "model": LIMIT_NOTE,
        **{key: values.tolist() for key, values in columns.items()},
        "inaccessible_indices": np.flatnonzero(~possible).tolist(),
    }
    return possible, columns, metadata


def shade_limits(grid, variable, q, energies):
    """Return the physically inaccessible interval of a monotonic plot."""
    lo, hi = grid[0], grid[-1]
    if variable == "q":
        start = max(lo, min(float(q_max(e)) for e in energies.values()))
        return (start, hi) if hi > start else None
    if any(not accessible(q, e) for e in energies.values()):
        return lo, hi
    end = min(hi, float(minimum_energy(q)))
    return (lo, end) if end > lo else None
