"""Geometry-only inverse analysis using the Phase 1–2 Debye intensity engine."""

from collections.abc import Mapping
from dataclasses import dataclass, replace
from io import StringIO

import numpy as np
import pandas as pd
from scipy.linalg import norm
from scipy.optimize import least_squares

from .debye import debye_intensity, factor_table
from .difference import DifferenceResult
from .feasibility import accessible
from .geometry import GeometryFrame, align_frames, pair_distances
from .sources import LEGACY_SOURCES, SOURCES, contrast_energy_metadata, source_metadata
from .validation import CalculationError, WORKSPACE_DOMAIN, validate

UNITS = "relative electrons²"
WARNING = ("Local, model-conditional diagnostics. Small residuals and full local rank "
           "cannot establish a unique structure. Experimental covariance is unavailable.")
RANK_TOLERANCES = (1e-12, 1e-10, 1e-8, 1e-6, 1e-4)
PREDICTION_BUDGET = 2_000_000
CANDIDATE_BUDGET = 100_000_000


def _array(value, shape=None):
    try:
        if np.iscomplexobj(value):
            raise ValueError("complex input")
        array = np.array(value, dtype=np.float64, copy=True)
        # Equal-width dtypes can have different scalar identities. LAPACK's
        # NumPy dispatch checks dtype.type, including on Windows x64.
        if array.dtype.type is not np.float64:
            native = np.empty(array.shape, dtype=np.float64)
            np.copyto(native, array)
            array = native
    except (TypeError, ValueError, OverflowError) as exc:
        raise CalculationError("Expected a real numeric array") from exc
    if (shape is not None and array.shape != shape) or not np.isfinite(array).all():
        raise CalculationError("Invalid array shape or nonfinite value")
    array.setflags(write=False)
    return array


def _population(value):
    p = float(_array(value, ()))
    if not 0 <= p <= 1:
        raise CalculationError("Excitation fraction must be in [0, 1]")
    return p


@dataclass(frozen=True, eq=False)
class Observation:
    """A single, unweighted contrast on physical q, with no target geometry."""
    q: np.ndarray
    y: np.ndarray
    kind: str
    energy_keV: tuple
    source: str = "XrayDB"
    mode: str = WORKSPACE_DOMAIN
    units: str = UNITS
    origin: str = "external"
    reference_fingerprint: str | None = None
    precision: str = "unspecified"
    q0_signal: float | None = None

    def __post_init__(self):
        q, y = _array(self.q), _array(self.y)
        energies = _array(self.energy_keV)
        if (q.ndim != 1 or y.shape != q.shape or not q.size
                or np.any(q < 0) or np.any(np.diff(q) <= 0)):
            raise CalculationError("Require strictly increasing nonnegative q and a matched finite signal")
        if self.kind not in ("D", "delta_I") or energies.shape != ((2,) if self.kind == "D" else (1,)):
            raise CalculationError("D requires ordered (near, far) energies; delta_I requires one energy")
        if len(energies) == 2 and energies[0] == energies[1]:
            raise CalculationError("Near and far energies must be distinct")
        if self.source not in SOURCES + LEGACY_SOURCES:
            raise CalculationError(f"Unknown atomic-factor source {self.source}")
        if self.units != UNITS:
            raise CalculationError("Only explicit relative electrons² supported; no normalization conversion")
        if not isinstance(self.precision, str) or not self.precision.strip():
            raise CalculationError("Observation precision provenance must be a nonempty label")
        for energy in energies:
            validate(q, energy, self.mode)
        if not accessible(q, *energies).all():
            raise CalculationError("Observation contains q outside the elastic backscattering limit")
        mask = q > 0
        if not mask.any():
            raise CalculationError("At least one physical q > 0 is required")
        if not mask.all():
            object.__setattr__(self, "q0_signal", float(y[0]))
        elif self.q0_signal is not None:
            object.__setattr__(self, "q0_signal", float(_array(self.q0_signal, ())))
        object.__setattr__(self, "q", _array(q[mask]))
        object.__setattr__(self, "y", _array(y[mask]))
        object.__setattr__(self, "energy_keV", tuple(float(e) for e in energies))

    @classmethod
    def from_difference(cls, result, reference, *, kind="D", population=1.0):
        """Convert a Phase 2 DifferenceResult without retaining its target."""
        if not isinstance(result, DifferenceResult):
            raise CalculationError("Expected a DifferenceResult")
        return cls._from_molecular_table(result.table, result.metadata, reference, kind, population)

    @classmethod
    def from_molecular_result(cls, result, reference, *, kind="D", population=1.0):
        """Import evaluated q rows from the v2.0.4 molecular workspace payload."""
        if isinstance(result, DifferenceResult):
            return cls.from_difference(result, reference, kind=kind, population=population)
        if not isinstance(result, Mapping) or not {"table", "metadata"} <= result.keys():
            raise CalculationError("Expected a molecular workspace result")
        table, meta = result["table"], result["metadata"]
        physical = meta["physical_feasibility"]
        if not np.array_equal(table["q_Ainv"], physical["requested_q_Ainv"]):
            raise CalculationError("Molecular result q grid differs from feasibility metadata")
        indices = np.asarray(physical["evaluated_indices"])
        if not indices.size:
            raise CalculationError("Molecular result has no evaluated q")
        if (indices.ndim != 1 or indices.dtype.kind not in "iu" or np.any(indices < 0)
                or np.any(indices >= len(table)) or np.any(np.diff(indices) <= 0)):
            raise CalculationError("Invalid molecular result evaluated-row mapping")
        evaluated = table.iloc[indices]
        if not np.array_equal(evaluated["q_Ainv"], physical["evaluated_q_Ainv"]):
            raise CalculationError("Molecular result evaluated q grid differs from the metadata")
        return cls._from_molecular_table(evaluated, meta, reference, kind, population)

    @classmethod
    def _from_molecular_table(cls, table, meta, reference, kind, population):
        recorded = meta["reference"]
        if (tuple(recorded["elements"]) != reference.elements
                or tuple(recorded["atomic_numbers"]) != reference.atomic_numbers
                or not np.array_equal(recorded["coordinates_angstrom"], reference.coordinates_angstrom)):
            raise CalculationError("Reference geometry differs from observation")
        near, far = meta["energy_near_keV"], meta["energy_far_keV"]
        choices = {"D": ("D_e2", "D", (near, far)),
                   "near": ("delta_I_near", "delta_I", (near,)),
                   "far": ("delta_I_far", "delta_I", (far,))}
        if kind not in choices:
            raise CalculationError("kind must be D, near, or far")
        column, observable, energies = choices[kind]
        return cls(table["q_Ainv"], _population(population) * table[column], observable,
                   energies, meta["source"], meta["domain_mode"], meta["units"],
                   "molecular_workspace", reference.fingerprint, meta["precision"])

    @classmethod
    def from_csv(cls, csv_text, *, kind, source, energy_keV=None, energy_eV=None,
                 mode=WORKSPACE_DOMAIN, units=UNITS, reference_fingerprint=None,
                 precision="unspecified"):
        """Import CSV text with exactly one explicitly named energy unit."""
        if (energy_keV is None) == (energy_eV is None):
            raise CalculationError("Specify exactly one of energy_keV and energy_eV")
        energies = energy_keV if energy_eV is None else _array(energy_eV) / 1000.0
        try:
            table = pd.read_csv(StringIO(csv_text))
        except (ValueError, TypeError) as exc:
            raise CalculationError("Invalid observation CSV") from exc
        column = "D_e2" if kind == "D" else "delta_I_e2"
        if not isinstance(table.index, pd.RangeIndex):
            raise CalculationError("CSV data rows must match the header")
        if not {"q_Ainv", column} <= set(table.columns):
            raise CalculationError(f"CSV requires q_Ainv and {column}")
        if any(name.startswith(("q_Ainv.", column + ".")) for name in table.columns):
            raise CalculationError("Ambiguous duplicate q or signal column")
        return cls(table["q_Ainv"], table[column], kind, energies, source, mode, units,
                   "external_csv", reference_fingerprint, precision)


@dataclass(frozen=True, eq=False)
class CartesianMode:
    """Parameter registry entry. Mode vectors are in Å per unit Å amplitude."""
    name: str
    vectors: np.ndarray
    lower: float
    upper: float
    scale: float = 0.1
    initial: float = 0.0
    fixed: bool = False
    parameter_id: str | None = None
    parameter_type: str = "user_displacement"
    definition: str = "Add amplitude times the supplied Cartesian vectors."
    unit: str = "Å"

    def __post_init__(self):
        vectors = _array(self.vectors)
        lower, upper, scale, initial = _array([self.lower, self.upper, self.scale, self.initial], (4,))
        identifier = self.name if self.parameter_id is None else self.parameter_id
        if (not self.name or not identifier or identifier == "p" or self.name == "p"
                or vectors.ndim != 2 or vectors.shape[1] != 3 or not np.any(vectors)
                or self.unit != "Å" or scale <= 0 or not lower <= initial <= upper
                or (not self.fixed and lower == upper)):
            raise CalculationError("Invalid Cartesian mode, initial value, bounds or scale")
        object.__setattr__(self, "vectors", vectors)
        object.__setattr__(self, "parameter_id", identifier)
        for key, value in zip(("lower", "upper", "scale", "initial"), (lower, upper, scale, initial)):
            object.__setattr__(self, key, float(value))

    @property
    def affected_atoms(self):
        return tuple(np.flatnonzero(np.any(self.vectors != 0, axis=1)).tolist())

    def record(self):
        return {"id": self.parameter_id, "name": self.name, "type": self.parameter_type,
                "unit": self.unit, "initial": self.initial, "lower": self.lower, "upper": self.upper,
                "scale": self.scale, "fixed": self.fixed, "affected_atoms": self.affected_atoms,
                "definition": self.definition, "vectors": self.vectors.tolist()}


def cartesian_displacement(reference, atoms, direction, *, name, lower, upper, **options):
    """Translate one atom or a group along a normalized Cartesian direction."""
    indices = np.asarray(tuple(atoms))
    unit = _array(direction, (3,))
    length = norm(unit)
    if (not indices.size or indices.ndim != 1 or indices.dtype.kind not in "iu"
            or len(set(indices.tolist())) != len(indices)
            or np.any(indices < 0) or np.any(indices >= len(reference.elements))
            or length == 0 or not np.isfinite(length)):
        raise CalculationError("Require unique valid atom indices and a finite nonzero direction")
    vectors = np.zeros_like(reference.coordinates_angstrom)
    vectors[indices] = unit / length
    mode_type = "atomic_cartesian" if len(indices) == 1 else "group_cartesian"
    return CartesianMode(name, vectors, lower, upper, parameter_type=mode_type, **options)


def pair_stretch(reference, i, j, *, name, lower, upper, move="both", scale=0.1,
                 nonbonded=False, **options):
    """Use a fixed reference direction for a bonded or nonbonded pair."""
    n = len(reference.elements)
    if (not all(isinstance(index, (int, np.integer)) for index in (i, j))
            or not (0 <= i < n and 0 <= j < n and i != j) or move not in ("both", "i", "j")):
        raise CalculationError("Invalid pair or moving endpoint")
    xyz = reference.coordinates_angstrom
    direction = xyz[j] - xyz[i]
    direction /= norm(direction)
    vectors = np.zeros_like(xyz)
    if move == "both":
        vectors[i], vectors[j] = -direction / 2, direction / 2
    elif move == "i":
        vectors[i] = -direction
    else:
        vectors[j] = direction
    return CartesianMode(name, vectors, lower, upper, scale,
                         parameter_type="nonbonded_distance" if nonbonded else "bond_stretch",
                         definition=f"Reference axis {i} → {j}; moving endpoint: {move}.", **options)


@dataclass(frozen=True, eq=False)
class StructuralModel:
    reference: GeometryFrame
    modes: tuple
    minimum_distance_A: float = 0.75

    def __post_init__(self):
        modes = tuple(self.modes)
        n = len(self.reference.elements)
        if (not np.isfinite(self.minimum_distance_A) or self.minimum_distance_A <= 0
                or any(not isinstance(m, CartesianMode) or m.vectors.shape != (n, 3) for m in modes)):
            raise CalculationError("Invalid structural mode registry or collision guard")
        if len({m.parameter_id for m in modes}) != len(modes) or len({m.name for m in modes}) != len(modes):
            raise CalculationError("Structural modes need unique IDs and names")
        object.__setattr__(self, "modes", modes)
        # Certify the entire fit box using the triangle inequality about its center.
        i, j, _ = pair_distances(self.reference)
        center = self.reference.coordinates_angstrom.copy()
        reach = np.zeros(len(i))
        for mode in modes:
            midpoint = mode.initial if mode.fixed else mode.lower / 2 + mode.upper / 2
            center += midpoint * mode.vectors
            if not mode.fixed:
                radius = max(midpoint - mode.lower, mode.upper - midpoint)
                reach += radius * np.linalg.norm(mode.vectors[j] - mode.vectors[i], axis=1)
        lower_distance = np.linalg.norm(center[j] - center[i], axis=1) - reach
        if not np.isfinite(center).all() or not np.isfinite(lower_distance).all() or np.any(lower_distance <= self.minimum_distance_A):
            raise CalculationError("Cannot certify pair separation over mode bounds; narrow the box or revise the guard")

    @property
    def free_modes(self):
        return tuple(mode for mode in self.modes if not mode.fixed)

    @property
    def names(self):
        return tuple(mode.name for mode in self.free_modes)

    @property
    def bounds(self):
        return tuple(np.array([getattr(mode, key) for mode in self.free_modes]) for key in ("lower", "upper"))

    @property
    def scales(self):
        return np.array([mode.scale for mode in self.free_modes])

    def geometry(self, theta):
        theta = _array(theta, (len(self.free_modes),))
        lo, hi = self.bounds
        if np.any(theta < lo) or np.any(theta > hi):
            raise CalculationError("Mode amplitude outside bounds")
        xyz = self.reference.coordinates_angstrom.copy()
        amplitudes = {mode.parameter_id: float(value) for mode, value in zip(self.free_modes, theta)}
        for mode in self.modes:
            amplitude = amplitudes.setdefault(mode.parameter_id, mode.initial)
            xyz += amplitude * mode.vectors
        return replace(self.reference, frame_id=self.reference.frame_id + ":inverse",
                       calculation_type="Cartesian", coordinates_angstrom=xyz,
                       energy_value=None, energy_unit=None, convergence_status="unknown",
                       scan_coordinate=None, irc_direction=None,
                       metadata={"inverse_mode_amplitudes_A": amplitudes,
                                 "reference_fingerprint": self.reference.fingerprint})


class InverseForward:
    """Cache factors and reference intensities for one immutable q/E/source context."""

    def __init__(self, observation, reference, *, factor_provider=None, max_work=PREDICTION_BUDGET):
        if observation.reference_fingerprint not in (None, reference.fingerprint):
            raise CalculationError("Observation/reference fingerprint mismatch")
        self.obs = replace(observation, reference_fingerprint=reference.fingerprint)
        self.reference = reference
        self.work = len(reference.elements) ** 2 * len(observation.q)
        if not isinstance(max_work, int) or max_work < 1 or self.work > max_work:
            raise CalculationError("Inverse workload exceeds the configured atom² × q budget")
        self.custom_provider = factor_provider is not None
        self.provider_metadata = (getattr(factor_provider, "metadata", {"custom_provider": True})
                                  if self.custom_provider else source_metadata(observation.source, reference.elements))
        self._tables = {
            energy: {key: np.array(val, copy=True) for key, val in
                     factor_table(reference, self.obs.q, energy, self.obs.source, self.obs.mode, factor_provider).items()}
            for energy in self.obs.energy_keV
        }
        for table in self._tables.values():
            for values in table.values():
                values.setflags(write=False)
        self._off = {energy: self._intensity(reference, energy, report=True) for energy in self.obs.energy_keV}
        self.warnings = tuple(dict.fromkeys(w for result in self._off.values() for w in result.metadata["warnings"]))
        self.energy_details = (contrast_energy_metadata(reference.elements, *self.obs.energy_keV, self.obs.source)
                               if self.obs.kind == "D" else {})

    def provenance(self):
        return {"source": self.obs.source, "source_provenance": self.provider_metadata,
                "custom_factor_provider": self.custom_provider, "domain_mode": self.obs.mode,
                "energy_keV": self.obs.energy_keV, "observable": self.obs.kind, "units": self.obs.units,
                "q_Ainv": self.obs.q, "q0_signal": self.obs.q0_signal,
                "reference_fingerprint": self.obs.reference_fingerprint,
                "observation_origin": self.obs.origin, "observation_precision": self.obs.precision,
                "forward_precision": "standard", "numerical_warnings": self.warnings,
                "accumulator_mantissa_bits": next(iter(self._off.values())).metadata["accumulator_mantissa_bits"],
                **self.energy_details}

    def _provider(self, element, q, energy, source, *, mode):
        if (source != self.obs.source or mode != self.obs.mode or not np.array_equal(q, self.obs.q)
                or energy not in self._tables):
            raise CalculationError("Cached factor context mismatch")
        return self._tables[energy][element]

    def _intensity(self, frame, energy, *, report=False):
        result = debye_intensity(frame, self.obs.q, energy, self.obs.source,
                                 mode=self.obs.mode, factor_provider=self._provider)
        return result if report else result.total

    def _aligned_response(self, frame):
        near, *far = self.obs.energy_keV
        delta_near = self._intensity(frame, near) - self._off[near].total
        if far:
            energy = far[0]
            delta_near -= self._intensity(frame, energy) - self._off[energy].total
        return _array(delta_near)

    def unit_response(self, frame, mapping=None):
        return self._aligned_response(align_frames(self.reference, frame, mapping))

    def predict(self, frame, population=1.0, mapping=None):
        return _population(population) * self.unit_response(frame, mapping)

    def select_q(self, mask):
        """Create a Stage 1 context on an explicit subset using cached factors."""
        mask = np.asarray(mask)
        if mask.dtype.kind != "b" or mask.shape != self.obs.q.shape or not mask.any():
            raise CalculationError("Select a nonempty Boolean subset of the fitted q grid")
        observation = replace(self.obs, q=self.obs.q[mask], y=self.obs.y[mask], q0_signal=None)

        def selected_provider(element, q, energy, source, *, mode):
            if not np.array_equal(q, observation.q):
                raise CalculationError("Cached factor subset mismatch")
            return self._provider(element, self.obs.q, energy, source, mode=mode)[mask]

        selected_provider.metadata = self.provider_metadata
        selected = InverseForward(observation, self.reference, factor_provider=selected_provider, max_work=self.work)
        selected.custom_provider = self.custom_provider
        return selected

    def _fit_transform(self, values):
        return values

    def _fit_diagnostics(self, jacobian, scales, rtol):
        return diagnostics(jacobian, scales, rtol=rtol)

    def _check_model(self, model):
        if model.reference.fingerprint != self.obs.reference_fingerprint:
            raise CalculationError("Structural model/reference mismatch")

    def jacobian(self, model, theta, population=1.0, *, free_population=False):
        self._check_model(model)
        p = _population(population)
        frame = model.geometry(theta)
        unit = self._aligned_response(frame) if free_population else None
        return self._differentiate(model.free_modes, frame, p, unit)

    def _differentiate(self, modes, frame, p, unit):
        q = self.obs.q
        out = np.zeros((len(q), len(modes)), dtype=float)
        if modes and p > 0:
            i, j, r = pair_distances(frame)
            vectors = frame.coordinates_angstrom[j] - frame.coordinates_angstrom[i]
            elements = np.asarray(frame.elements)
            for start in range(0, len(r), 512):
                section = slice(start, start + 512)
                a, b = i[section], j[section]
                # Distances and their derivatives are computed from the same Cartesian state.
                geometric = np.column_stack([
                    np.einsum("ij,ij->i", vectors[section], mode.vectors[b] - mode.vectors[a]) / r[section]
                    for mode in modes
                ])
                weights = [self._pair_weights(energy, elements[a], elements[b]) for energy in self.obs.energy_keV]
                contrast = weights[0] if len(weights) == 1 else weights[0] - weights[1]
                kernel = _sinc_derivative(r[section, None] * q[None, :]) * q
                out += (2 * p * contrast.astype(float) * kernel).T @ geometric
        return _array(out if unit is None else np.column_stack([out, unit]))

    def _pair_weights(self, energy, elements_a, elements_b):
        factors = self._tables[energy]
        a, b = (np.stack([factors[el] for el in labels]) for labels in (elements_a, elements_b))
        return a.real.astype(np.longdouble) * b.real + a.imag.astype(np.longdouble) * b.imag


def _sinc_derivative(z):
    derivative = np.empty_like(z)
    small = np.abs(z) < 1e-3
    x = z[small]
    derivative[small] = -x / 3 + x**3 / 30 - x**5 / 840
    x = z[~small]
    derivative[~small] = (np.cos(x) - np.sin(x) / x) / x
    return derivative


def synthetic_observation(reference, target, q, *, kind, energy_keV, source="XrayDB",
                          mode=WORKSPACE_DOMAIN, population=1.0, mapping=None, factor_provider=None):
    """Generate a standard-precision observation. The target stays with the caller."""
    template = Observation(q, np.zeros(np.shape(q)), kind, energy_keV, source, mode,
                           origin="synthetic", reference_fingerprint=reference.fingerprint, precision="standard")
    forward = InverseForward(template, reference, factor_provider=factor_provider)
    return replace(template, y=forward.predict(target, population, mapping))


def diagnostics(jacobian, scales, *, rtol=1e-10, rank_tolerances=RANK_TOLERANCES, n_q=None):
    """Return U, S, Vᵀ and directions in RMS-normalized scaled parameter coordinates."""
    j = _array(jacobian)
    if j.ndim != 2 or not j.shape[0]:
        raise CalculationError("Need a nonempty q axis in a 2D Jacobian")
    scales = _array(scales, (j.shape[1],))
    tolerances = tuple(sorted({*rank_tolerances, rtol}))
    if np.any(scales <= 0) or any(not 0 < tol < 1 for tol in tolerances):
        raise CalculationError("Invalid positive parameter scales or rank tolerance")
    if n_q is not None and (not isinstance(n_q, int) or not 0 < n_q <= len(j)):
        raise CalculationError("RMS normalization requires a positive q count")
    a = _array(j * (scales / np.sqrt(len(j) if n_q is None else n_q)))
    rows, columns = a.shape
    try:
        u, singular, vt = np.linalg.svd(a, full_matrices=rows < columns)
    except (TypeError, np.linalg.LinAlgError) as exc:
        dtype = a.dtype
        exc.add_note(f"Scaled inverse Jacobian {a.shape}: {type(a).__name__}, "
                     f"dtype.type={dtype.type.__name__}, dtype.num={dtype.num}, itemsize={dtype.itemsize}")
        raise
    singular_values = np.pad(singular, (0, columns - len(singular)))
    largest = singular[0] if len(singular) else 0.0
    ranks = {tol: int(np.count_nonzero(singular > tol * largest)) for tol in tolerances}
    rank = ranks[rtol]
    norms = np.linalg.norm(a, axis=0)
    normalized = np.divide(a, norms, out=np.zeros_like(a), where=norms > 0)
    column_cosine = np.where((norms > 0)[:, None] & (norms > 0), normalized.T @ normalized, np.nan)
    condition = None if not columns else float(largest / singular[-1]) if rank == columns else float("inf")
    return {"raw_jacobian": j, "scaled_jacobian": a, "left_singular_vectors": u,
            "singular_values": singular_values, "right_singular_vectors": vt,
            "rank": rank, "n_parameters": columns, "condition_number": condition,
            "weakest_direction": vt[-1] if columns else None, "null_directions": vt[rank:],
            "column_cosine": column_cosine, "column_norms": norms,
            "rank_rtol": rtol, "rank_sensitivity": ranks, "parameter_scales": scales, "warning": WARNING}


def _metrics(y, prediction):
    residual = prediction - y
    signal_norm = norm(y)
    residual_norm = norm(residual)
    return {"residual": residual, "rms": float(residual_norm / np.sqrt(len(y))),
            "relative_l2": float(residual_norm / signal_norm) if signal_norm > 0 else None}


def _tie_width(rms, atol, rtol):
    limits = _array([atol, rtol], (2,))
    if np.any(limits < 0):
        raise CalculationError("Residual tie tolerances must be nonnegative")
    return atol + rtol * rms


def candidate_search(forward, candidates, *, population=1.0, fit_population=False,
                     mappings=None, tie_atol=1e-12, tie_rtol=1e-6,
                     zero_response_rms_atol=1e-12, max_work=CANDIDATE_BUDGET):
    """Rank candidate frames by RMS, preserving ties and explicit atom mappings."""
    p = _population(population)
    frames = tuple(candidates)
    ids = {frame.frame_id for frame in frames}
    if not frames or len(ids) != len(frames):
        raise CalculationError("Need nonempty candidate library with unique frame IDs")
    if not isinstance(max_work, int) or max_work < 1 or len(frames) * forward.work > max_work:
        raise CalculationError("Candidate workload exceeds the configured atom² × q × frame budget")
    mappings = {} if mappings is None else mappings
    if set(mappings) - ids:
        raise CalculationError("Mapping supplied for unknown candidate")
    _tie_width(0, tie_atol, tie_rtol)
    zero_response_rms_atol = float(_array(zero_response_rms_atol, ()))
    if zero_response_rms_atol < 0:
        raise CalculationError("Zero-response tolerance must be nonnegative")
    y = forward.obs.y
    rows = []
    provenance = forward.provenance()
    objective_y = forward._fit_transform(y)
    for candidate in frames:
        frame = align_frames(forward.reference, candidate, mappings.get(candidate.frame_id))
        unit = forward._aligned_response(frame)
        weighted_unit = forward._fit_transform(unit)
        unit_norm = norm(weighted_unit)
        identifiable = bool(unit_norm / np.sqrt(len(objective_y)) > zero_response_rms_atol)
        pop = p
        if fit_population:
            pop = float(np.clip(((weighted_unit / unit_norm) @ objective_y) / unit_norm, 0, 1)) if identifiable else None
        prediction = (0.0 if pop is None else pop) * unit
        warnings = tuple(provenance.get("numerical_warnings", ())) + (() if identifiable else ("Candidate response is at or below the numerical zero-response tolerance.",))
        rows.append({"frame_id": candidate.frame_id, "geometry": frame, "population": pop,
                     "population_identifiable_for_candidate": identifiable, "prediction": prediction,
                     "objective_rms": float(norm(forward._fit_transform(prediction-y))/np.sqrt(len(objective_y))),
                     "numerical_warnings": warnings, "warning": WARNING, "provenance": provenance,
                     **_metrics(y, prediction)})
    rows.sort(key=lambda row: row["objective_rms"])
    minimum = rows[0]["objective_rms"]
    width = _tie_width(minimum, tie_atol, tie_rtol)
    tied = tuple(row["frame_id"] for row in rows if row["objective_rms"] - minimum <= width)
    rank = 1
    anchor = minimum
    for index, row in enumerate(rows, 1):
        if row["objective_rms"] - anchor > _tie_width(anchor, tie_atol, tie_rtol):
            rank, anchor = index, row["objective_rms"]
        row.update(rank=rank, tied_best_ids=tied, near_best=row["frame_id"] in tied)
    return rows


def refine(forward, model, *, population=1.0, fit_population=False, population_scale=1.0,
           starts=None, max_nfev=700, rank_rtol=1e-10, zero_signal_atol=1e-14,
           tie_atol=1e-12, tie_rtol=1e-6, solver_tol=1e-12, progress=None):
    """Bounded TRF fit from declared or deterministic starts independent of ground truth."""
    p = _population(population)
    population_scale = float(_array(population_scale, ()))
    zero_signal_atol = float(_array(zero_signal_atol, ()))
    if population_scale <= 0 or zero_signal_atol < 0 or not 0 < rank_rtol < 1:
        raise CalculationError("Invalid population scale, zero-signal tolerance or rank tolerance")
    _tie_width(0, tie_atol, tie_rtol)
    if not np.finfo(float).eps < solver_tol < 1:
        raise CalculationError("Invalid solver tolerance")
    if not isinstance(max_nfev, int) or max_nfev < 1:
        raise CalculationError("max_nfev must be a positive integer")
    forward._check_model(model)
    lo, hi = model.bounds
    scales = model.scales
    initial = np.array([mode.initial for mode in model.free_modes])
    if fit_population:
        lo, hi, scales, initial = np.r_[lo, 0.], np.r_[hi, 1.], np.r_[scales, population_scale], np.r_[initial, p]
    if starts is None:
        rng = np.random.default_rng(314159)
        starts = [initial]
        if initial.size:
            for fraction in rng.uniform(.15, .85, (8, len(initial))):
                starts.append((1 - fraction) * lo + fraction * hi)
    starts = tuple(_array(start, initial.shape) for start in starts)
    if not starts or any(np.any(start < lo) or np.any(start > hi) for start in starts):
        raise CalculationError("Require nonempty initial guesses within bounds")
    y = forward.obs.y
    objective_y = forward._fit_transform(y)
    normalizer = max(norm(objective_y) / np.sqrt(len(objective_y)), 1e-8)

    def evaluate(x):
        nonlocal last
        if last is None or not np.array_equal(x, last[0]):
            theta, pop = (x[:-1], float(x[-1])) if fit_population else (x, p)
            frame = model.geometry(theta)
            unit = forward._aligned_response(frame)
            last = (x.copy(), frame, unit, pop)
        return last[1:]

    def fun(x):
        _, unit, pop = evaluate(x)
        return forward._fit_transform(pop * unit - y) / normalizer

    def jac(x):
        frame, unit, pop = evaluate(x)
        return forward._fit_transform(
            forward._differentiate(model.free_modes, frame, pop, unit if fit_population else None)) / normalizer

    last = None
    runs = []
    for start in starts:
        if len(start):
            opt = least_squares(fun, start, jac=jac, bounds=(lo, hi), method="trf", x_scale=scales,
                                ftol=solver_tol, xtol=solver_tol, gtol=solver_tol, max_nfev=max_nfev)
            optimizer = {"success": bool(opt.success), "status": int(opt.status), "message": str(opt.message),
                         "nfev": int(opt.nfev), "njev": int(opt.njev), "active_mask": opt.active_mask.copy()}
            x = opt.x.copy()
        else:
            x = start
            optimizer = {"success": None, "status": None, "message": "No free parameters.",
                         "nfev": 0, "njev": 0, "active_mask": np.array([], dtype=int)}
        frame, unit, pop = evaluate(x)
        prediction = pop * unit
        objective = _metrics(objective_y, forward._fit_transform(prediction))
        runs.append({"parameters": x, "start": start, "population": pop, "geometry": frame,
                     "prediction": prediction, "objective_rms": objective["rms"],
                     **optimizer, **_metrics(y, prediction)})
        if progress is not None:
            progress(len(runs), len(starts))
    best_index = min(range(len(runs)), key=lambda i: runs[i]["objective_rms"])
    best = runs[best_index]
    best_x = best["parameters"]
    frame, unit, pop = evaluate(best_x)
    raw_jacobian = forward._differentiate(model.free_modes, frame, pop, unit if fit_population else None)
    info = forward._fit_diagnostics(raw_jacobian, scales, rank_rtol)
    names = model.names + (("p",) if fit_population else ())
    width = _tie_width(best["objective_rms"], tie_atol, tie_rtol)
    equivalent = [index for index, run in enumerate(runs) if run["objective_rms"] - best["objective_rms"] <= width]
    distinct = [index for index in equivalent if np.any(np.abs((runs[index]["parameters"] - best_x) / scales) > 1e-5)]
    zero_signal = bool(np.max(np.abs(y)) <= zero_signal_atol)
    local_full_rank = bool(len(names) and info["rank"] == len(names))
    interpretation = ("uninformative_zero_signal" if zero_signal else
                      "no_free_parameters" if not names else
                      "rank_deficient" if not local_full_rank else "local_full_rank")
    registry = [mode.record() for mode in model.modes]
    registry.append({"id": "p", "name": "Excitation fraction", "type": "binary_population",
                     "unit": "dimensionless", "initial": p, "lower": 0., "upper": 1.,
                     "scale": population_scale, "fixed": not fit_population, "affected_atoms": (),
                     "definition": "Intensity mixture with the unchanged reference geometry."})
    return {**best, "parameter_names": names, "parameter_registry": registry, "diagnostics": info,
            "all_starts": runs, "best_start_index": best_index, "near_equivalent_start_indices": equivalent,
            "distinct_near_equivalent_start_indices": distinct,
            "active_bounds": {name: int(side) for name, side in zip(names, best["active_mask"]) if side},
            "local_full_rank": local_full_rank, "zero_signal": zero_signal, "zero_signal_atol_e2": zero_signal_atol,
            "scientific_classification": interpretation, **forward.provenance(), "warning": WARNING}
