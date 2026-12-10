"""Energy-resolved molecular signals on the requested physical q grid."""
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .debye import debye_intensity
from .difference import _MP_LOCK, high_precision_intensities
from .feasibility import accessible
from .geometry import align_frames
from .sources import ensure_energy
from .validation import CalculationError, validate


@dataclass(frozen=True)
class EnergySignals:
    energies: tuple
    table: pd.DataFrame
    physical: np.ndarray
    evaluated: np.ndarray
    contrast_matrix: np.ndarray | None
    high_precision_intensities: dict

    @property
    def signals(self):
        return self.table[[f"delta_I_{i}_e2" for i in range(1, len(self.energies) + 1)]].to_numpy(dtype=float).T

    def provenance(self):
        return {"energies_keV": self.energies, "units": "relative electrons²",
                "physically_accessible": self.physical.tolist(), "evaluated": self.evaluated.tolist(),
                "contrast_matrix": self.contrast_matrix.tolist() if self.contrast_matrix is not None else None,
                "precision_dps": 65 if self.high_precision_intensities else None,
                "high_precision_intensities": self.high_precision_intensities}


def energy_inputs(energies, contrasts=None):
    energies = tuple(float(e) for e in energies)
    if not energies or any(not np.isfinite(e) or e <= 0 for e in energies) or len(set(energies)) != len(energies):
        raise CalculationError("Use distinct, finite positive photon energies in keV.")
    if contrasts is not None:
        contrasts = np.asarray(contrasts, dtype=float)
        if (contrasts.ndim != 2 or not len(contrasts) or contrasts.shape[1] != len(energies)
                or not np.isfinite(contrasts).all() or np.any(~np.any(contrasts != 0, axis=1))
                or not np.allclose(contrasts.sum(axis=1), 0., atol=1e-12 * np.max(abs(contrasts)), rtol=0)):
            raise CalculationError("Each contrast must have one coefficient per energy, with a nonzero row that sums to zero.")
    return energies, contrasts


def evaluate_energies(reference, target, q, energies, source, mode, precision, restrict, contrasts=None):
    """Evaluate both geometries independently at each eligible energy/q point."""
    energies, contrasts = energy_inputs(energies, contrasts)
    if precision not in ("standard", "high"):
        raise CalculationError("Precision must be standard or high.")
    target = align_frames(reference, target)
    q = np.asarray(q, dtype=float)
    if q.ndim != 1 or not q.size or not np.isfinite(q).all() or np.any(np.diff(q) <= 0):
        raise CalculationError("Use a nonempty, strictly increasing q grid.")
    physical = np.stack([accessible(q, energy) for energy in energies])
    evaluated = physical if restrict else np.ones_like(physical)
    limit = 2_000_000 if precision == "high" else 100_000_000
    if len(reference.elements)**2 * np.count_nonzero(evaluated) > limit:
        raise CalculationError(f"Energy-series workload exceeds the {limit:,} atom² × evaluated q × energy budget.")
    columns = {"q_Ainv": q}
    raw = []
    exact = {}
    for i, (energy, mask) in enumerate(zip(energies, evaluated), 1):
        validate(q, energy, mode)
        for element in set(reference.elements):
            ensure_energy(element, energy, source)
        off, on, delta = (np.full(len(q), np.nan, dtype=np.longdouble) for _ in range(3))
        exact_delta = {}
        if mask.any() and precision == "high":
            import mpmath as mp

            with _MP_LOCK, mp.workdps(65):
                a = high_precision_intensities(reference, q[mask], energy, source, mode)
                b = high_precision_intensities(target, q[mask], energy, source, mode)
                diffs = [right - left for left, right in zip(a, b)]
                exact_delta = dict(zip(np.flatnonzero(mask), diffs))
                exact[str(i)] = {
                    "evaluated_indices": np.flatnonzero(mask).tolist(),
                    "I_off": [mp.nstr(v, 67) for v in a], "I_on": [mp.nstr(v, 67) for v in b],
                }
                for array, values in ((off, a), (on, b), (delta, diffs)):
                    array[mask] = [np.longdouble(mp.nstr(v, 40)) for v in values]
        elif mask.any():
            off[mask] = debye_intensity(reference, q[mask], energy, source, mode=mode).total
            on[mask] = debye_intensity(target, q[mask], energy, source, mode=mode).total
            delta[mask] = on[mask] - off[mask]
        raw.append((delta, exact_delta))
        columns.update({f"I_off_{i}_e2": off, f"I_on_{i}_e2": on, f"delta_I_{i}_e2": delta,
                        f"physically_accessible_{i}": physical[i-1], f"evaluated_{i}": mask})
    if contrasts is not None:
        for i, row in enumerate(contrasts, 1):
            used = np.flatnonzero(row)
            mask = evaluated[used].all(axis=0)
            values = np.full(len(q), np.nan, dtype=np.longdouble)
            if mask.any() and precision == "high":
                import mpmath as mp

                with _MP_LOCK, mp.workdps(65):
                    values[mask] = [np.longdouble(mp.nstr(mp.fsum(
                        mp.mpf(float(row[k])) * raw[k][1][j] for k in used), 40))
                        for j in np.flatnonzero(mask)]
            elif mask.any():
                values[mask] = sum(row[k] * raw[k][0][mask] for k in used)
            columns[f"contrast_{i}_e2"] = values
    return EnergySignals(energies, pd.DataFrame(columns), physical, evaluated, contrasts, exact)
