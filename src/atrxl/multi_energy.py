"""Joint energy analysis with explicit estimands and structured covariance."""

from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np
from scipy.linalg import solve_triangular

from .feasibility import accessible
from .geometry import align_frames
from .inverse import InverseForward, Observation, UNITS, _array, _population, diagnostics, refine
from .validation import CalculationError, WORKSPACE_DOMAIN

COVARIANCE_NOTE = "Assumed covariance for numerical sensitivity; experimental covariance is unspecified."


def shared_reference(count, reference=0):
    """Return E_i − E_reference rows in original energy order."""
    if not isinstance(count, int) or count < 2 or not 0 <= reference < count:
        raise CalculationError("A contrast needs at least two energies and a valid reference index")
    eye = np.eye(count)
    return np.delete(eye, reference, axis=0) - eye[reference]


@dataclass(frozen=True)
class MeasurementBudget:
    """Dimensionless allocation proxy for relative single-energy variances."""

    total: float | None = None
    allocation: tuple | None = None
    base_variance: float = 1.

    def covariance(self, count):
        variance = float(_array(self.base_variance, ()))
        if variance <= 0:
            raise CalculationError("Base variance must be positive")
        if self.total is None:
            if self.allocation is not None:
                raise CalculationError("Supply a fixed total with allocation fractions")
            return variance * np.eye(count), {"kind": "equal_precision_per_energy", "base_variance": variance}
        total = float(_array(self.total, ()))
        fractions = np.full(count, 1/count) if self.allocation is None else _array(self.allocation, (count,))
        if total <= 0 or np.any(fractions <= 0) or not np.isclose(fractions.sum(), 1., atol=1e-12, rtol=0):
            raise CalculationError("Positive allocation fractions must sum to one for a positive fixed total")
        return np.diag(variance / total / fractions), {
            "kind": "fixed_total", "total": total, "fractions": fractions, "base_variance": variance,
        }


class EnergyTransform:
    """Transform M raw energy rows to reported rows and independent whitened rows.

    Covariance may be (M,M) or (Nq,M,M), with zero cross-q covariance.
    All signals and Jacobians use energy-major stacking.
    """

    def __init__(self, count, n_q, *, contrasts=None, covariance=None, budget=None):
        if count < 1 or n_q < 1:
            raise CalculationError("An energy transform requires measured energies and physical q points")
        self.count, self.n_q = count, n_q
        self.estimand = "raw_delta_I" if contrasts is None else "energy_contrasts"
        matrix = _array(np.eye(count) if contrasts is None else contrasts)
        if matrix.ndim != 2 or matrix.shape[1] != count or not matrix.shape[0]:
            raise CalculationError("Contrast matrix must have nonempty rows and one column per energy")
        if contrasts is not None and not np.allclose(matrix.sum(axis=1), 0., rtol=0, atol=1e-12*np.max(abs(matrix))):
            raise CalculationError("Each energy contrast row must sum to zero")
        u, s, _ = np.linalg.svd(matrix, full_matrices=False)
        rank = int(np.count_nonzero(s > s[0] * max(matrix.shape) * np.finfo(float).eps))
        if not rank or (contrasts is not None and rank >= count):
            raise CalculationError("Energy contrasts must span between one and M−1 independent rows")
        self.matrix, self.rank = matrix, rank
        self.basis = _array(np.eye(rank) if rank == len(matrix) else u[:, :rank].T)
        self.independent_matrix = _array(self.basis @ matrix)
        if covariance is not None and budget is not None:
            raise CalculationError("Supply covariance or a measurement budget, not both")
        if covariance is None:
            covariance, self.budget = (budget or MeasurementBudget()).covariance(count)
        else:
            self.budget = {"kind": "user_covariance"}
        raw = _array(covariance)
        if raw.shape not in ((count, count), (n_q, count, count)):
            raise CalculationError("Covariance must be energy-only or one energy block per q")
        if not np.allclose(raw, raw.swapaxes(-1, -2), rtol=1e-12, atol=0):
            raise CalculationError("Raw covariance must be symmetric")
        raw = _array((raw + raw.swapaxes(-1, -2)) / 2)
        eigenvalues = np.linalg.eigvalsh(raw)
        floor = np.max(np.abs(eigenvalues), axis=-1) * np.finfo(float).eps * count
        if np.any(eigenvalues[..., 0] < -floor):
            raise CalculationError("Raw covariance must be positive semidefinite")
        notes = []
        if len(matrix) > rank:
            notes.append("Redundant contrasts use an independent row basis; exact row identities are verified.")
        if np.any(eigenvalues[..., 0] <= floor):
            notes.append("Raw covariance is singular; deterministic directions lie outside the measured subspace.")
        self.warnings = tuple(notes)
        self.raw_covariance = raw
        self.covariance = _array(matrix @ raw @ matrix.T)
        independent = self.independent_matrix @ raw @ self.independent_matrix.T
        eig = np.linalg.eigvalsh(independent)
        if np.any(eig[..., 0] <= np.max(eig, axis=-1) * np.finfo(float).eps * rank):
            raise CalculationError("Deterministic covariance directions in the measured space require hard constraints")
        self._cholesky = np.linalg.cholesky(independent)

    def transform(self, raw):
        a = np.asarray(raw)
        if a.ndim not in (2, 3) or a.shape[:2] != (self.count, self.n_q):
            raise CalculationError("Expected energy-major raw signal or Jacobian")
        return np.tensordot(self.matrix, a, axes=1)

    def independent(self, reported):
        a = np.asarray(reported)
        if a.ndim not in (2, 3) or a.shape[:2] != (len(self.matrix), self.n_q):
            raise CalculationError("Invalid reported energy-major shape")
        return np.tensordot(self.basis, a, axes=1)

    def whiten(self, reported):
        independent = self.independent(reported)
        if independent.size == 0:
            return independent
        if self._cholesky.ndim == 2:
            return solve_triangular(self._cholesky, independent.reshape(self.rank, -1),
                                    lower=True).reshape(independent.shape)
        rhs = independent.swapaxes(0, 1).reshape(self.n_q, self.rank, -1)
        if not rhs.shape[-1]:
            return independent
        return solve_triangular(self._cholesky, rhs, lower=True).reshape(
            (self.n_q, self.rank, *independent.shape[2:])).swapaxes(0, 1)

    def check_consistency(self, reported):
        independent = self.independent(reported)
        reconstructed = self.basis.T @ independent
        if len(self.matrix) > self.rank and not np.allclose(reported, reconstructed, rtol=1e-11, atol=1e-12):
            raise CalculationError("Redundant observed contrasts violate a deterministic row identity")

    def information(self, raw_jacobian, scales, *, rtol=1e-10, baseline=None):
        """Stage 3.5 scales by sqrt(Nq) once, regardless of number of channels."""
        j = np.asarray(raw_jacobian)
        reported = self.transform(j)
        whitened = self.whiten(reported).reshape(self.rank * self.n_q, j.shape[-1])
        result = self.diagnostics(reported, scales, rtol)
        minimum = float(result["singular_values"][-1]) if result["n_parameters"] else None
        gain = None
        if baseline is not None:
            base = float(_array(baseline, ()))
            if base < 0:
                raise CalculationError("Baseline minimum singular value must be nonnegative")
            if base and minimum is not None:
                gain = (minimum / base)**2 - 1
        return {**result, **self.provenance(), "raw_energy_jacobian": j, "contrast_jacobian": reported,
                "whitened_jacobian": whitened, "sigma_min": minimum, "relative_information_gain": gain}

    def diagnostics(self, reported, scales, rtol):
        rows = self.rank * self.n_q
        whitened = self.whiten(reported).reshape(rows, reported.shape[-1])
        return diagnostics(whitened, scales, rtol=rtol, n_q=self.n_q)

    def provenance(self):
        return {"estimand": self.estimand, "measured_energies": self.count,
                "independent_contrasts": self.rank if self.estimand == "energy_contrasts" else 0,
                "contrast_matrix": self.matrix if self.estimand == "energy_contrasts" else None,
                "transform_rank": self.rank, "independent_energy_matrix": self.independent_matrix,
                "raw_covariance": self.raw_covariance, "transformed_covariance": self.covariance,
                "independence_basis": self.basis, "budget": self.budget,
                "covariance_note": COVARIANCE_NOTE, "rms_normalization_q": self.n_q,
                "numerical_warnings": self.warnings}


class JointForward:
    """Shared Cartesian model over consistent Stage 1 single-energy contexts."""

    def __init__(self, reference, q, values, energies, *, energy_unit="keV", source="XrayDB",
                 mode=WORKSPACE_DOMAIN, units=UNITS, precision="unspecified",
                 reference_fingerprint=None, contrasts=None, values_are_contrasts=False,
                 q_mask=None, covariance=None, budget=None, factor_provider=None, max_work=10_000_000):
        if reference_fingerprint not in (None, reference.fingerprint):
            raise CalculationError("Observation/reference fingerprint mismatch")
        q = _array(q)
        energy = _array(energies)
        if energy_unit not in ("keV", "eV"):
            raise CalculationError("Specify energy units as keV or eV")
        energy = energy / 1000 if energy_unit == "eV" else energy
        if (q.ndim != 1 or not q.size or np.any(q < 0) or np.any(np.diff(q) <= 0) or energy.ndim != 1
                or not energy.size or np.any(energy <= 0) or len(np.unique(energy)) != len(energy)):
            raise CalculationError("Require distinct positive energies and a strictly increasing q grid")
        supplied = np.ones(len(q), dtype=bool) if q_mask is None else np.asarray(q_mask)
        if supplied.dtype.kind != "b" or supplied.shape != q.shape:
            raise CalculationError("q_mask must be a Boolean vector on the requested q grid")
        self.requested_q = q
        self.feasibility = np.stack([accessible(q, e) for e in energy])
        self.mask = supplied & self.feasibility.all(axis=0) & (q > 0)
        self.q = _array(q[self.mask])
        if not self.q.size:
            raise CalculationError("No common physically accessible q > 0")
        self.work = len(reference.elements)**2 * len(self.q) * len(energy)
        if not isinstance(max_work, int) or max_work < 1 or self.work > max_work:
            raise CalculationError("Joint energy workload exceeds configured atom² × energy × q budget")
        self.reference = reference
        raw = np.asarray(values)
        if raw.ndim != 2 or raw.shape[1] != len(q):
            raise CalculationError("Supply energy-major observations on the full requested q grid")
        if covariance is not None and np.ndim(covariance) == 3:
            covariance = _array(covariance, (len(q), len(energy), len(energy)))[self.mask]
        self.transform = EnergyTransform(len(energy), len(self.q), contrasts=contrasts, covariance=covariance,
                                         budget=budget)
        if values_are_contrasts and contrasts is None:
            raise CalculationError("Contrast observations require their energy contrast matrix")
        observed = _array(raw[:, self.mask])
        y = observed if values_are_contrasts else self.transform.transform(observed)
        self.transform.check_consistency(y)
        self.obs = SimpleNamespace(q=self.q, y=_array(y.ravel()))
        self.input_estimand = "energy_contrasts" if values_are_contrasts else "raw_delta_I"
        self.contexts = tuple(
            InverseForward(Observation(self.q, np.zeros(len(self.q)), "delta_I", (e,), source, mode, units,
                                       origin="joint", precision=precision), reference,
                           factor_provider=factor_provider, max_work=max_work) for e in energy
        )

    @classmethod
    def from_observations(cls, observations, reference, **options):
        channels = tuple(observations)
        if not channels:
            raise CalculationError("Supply at least one single-energy observation")
        first = channels[0]
        for c in channels:
            if (c.kind != "delta_I" or not np.array_equal(c.q, first.q)
                    or (c.source, c.mode, c.units, c.reference_fingerprint, c.precision) !=
                    (first.source, first.mode, first.units, first.reference_fingerprint, first.precision)):
                raise CalculationError("Single-energy observations must share q, source, units, mode and reference")
        return cls(reference, first.q, np.stack([c.y for c in channels]), [c.energy_keV[0] for c in channels],
                   source=first.source, mode=first.mode, units=first.units, precision=first.precision,
                   reference_fingerprint=first.reference_fingerprint, **options)

    def _check_model(self, model):
        self.contexts[0]._check_model(model)

    def raw_response(self, frame):
        frame = align_frames(self.reference, frame)
        return np.stack([context._aligned_response(frame) for context in self.contexts])

    def predict(self, frame, population=1., mapping=None):
        aligned = align_frames(self.reference, frame, mapping)
        return _population(population) * self._aligned_response(aligned)

    def _aligned_response(self, frame):
        return self.transform.transform(self.raw_response(frame)).ravel()

    def raw_jacobian(self, model, theta, population=1., *, free_population=False):
        self._check_model(model)
        return self._raw_jacobian(model.free_modes, model.geometry(theta), _population(population), free_population)

    def _raw_jacobian(self, modes, frame, p, free_population):
        return np.stack([c._differentiate(modes, frame, p, c._aligned_response(frame) if free_population else None)
                         for c in self.contexts])

    def _differentiate(self, modes, frame, p, unit):
        raw = self._raw_jacobian(modes, frame, p, False)
        report = self.transform.transform(raw).reshape(len(self.obs.y), raw.shape[-1])
        return report if unit is None else np.column_stack((report, unit))

    def jacobian(self, model, theta, population=1., *, free_population=False):
        raw = self.raw_jacobian(model, theta, population, free_population=free_population)
        return self.transform.transform(raw).reshape(len(self.obs.y), raw.shape[-1])

    def _fit_transform(self, values):
        leading = (len(self.transform.matrix), len(self.q))
        whitened = self.transform.whiten(np.asarray(values).reshape(*leading, *values.shape[1:]))
        return whitened.reshape(self.transform.rank * len(self.q), *values.shape[1:])

    def _fit_diagnostics(self, jacobian, scales, rtol):
        report = jacobian.reshape(len(self.transform.matrix), len(self.q), len(scales))
        return self.transform.diagnostics(report, scales, rtol)

    def provenance(self):
        channels = tuple(c.provenance() for c in self.contexts)
        warnings = tuple(dict.fromkeys((*self.transform.warnings,
                                       *(w for c in channels for w in c["numerical_warnings"]))))
        first = self.contexts[0].obs
        return {**self.transform.provenance(), "q_Ainv": self.q, "requested_q_Ainv": self.requested_q,
                "common_q_mask": self.mask, "per_energy_feasibility": self.feasibility,
                "energy_contexts": channels, "input_estimand": self.input_estimand,
                "energy_keV": tuple(c.obs.energy_keV[0] for c in self.contexts),
                "observable": self.transform.estimand, "units": first.units,
                "source": first.source, "domain_mode": first.mode, "numerical_warnings": warnings,
                "reference_fingerprint": self.reference.fingerprint}

    def select_q(self, mask):
        mask = np.asarray(mask)
        if mask.dtype.kind != "b" or mask.shape != self.q.shape or not mask.any():
            raise CalculationError("Select a nonempty Boolean subset of the fitted q grid")
        covariance = self.transform.raw_covariance
        if covariance.ndim == 3:
            covariance = covariance[mask]
        selected = object.__new__(JointForward)
        selected.reference = self.reference
        selected.input_estimand = self.input_estimand
        selected.requested_q = self.q
        selected.feasibility = np.ones((len(self.contexts), len(self.q)), dtype=bool)
        selected.mask = mask.copy()
        selected.q = _array(self.q[mask])
        selected.work = len(selected.q) * self.work // len(self.q)
        selected.contexts = tuple(context.select_q(mask) for context in self.contexts)
        selected.transform = EnergyTransform(len(self.contexts), len(selected.q),
                                             contrasts=self.transform.provenance()["contrast_matrix"],
                                             covariance=covariance)
        selected.transform.budget = self.transform.budget
        y = self.obs.y.reshape(-1, len(self.q))[:, mask]
        selected.obs = SimpleNamespace(q=selected.q, y=_array(y.ravel()))
        return selected

    def fit(self, model, **options):
        result = refine(self, model, **options)
        free = len(result["parameters"]) > len(model.free_modes)
        theta = result["parameters"][:len(model.free_modes)]
        raw = self.raw_jacobian(model, theta, result["population"], free_population=free)
        result["energy_information"] = self.transform.information(
            raw, result["diagnostics"]["parameter_scales"], rtol=result["diagnostics"]["rank_rtol"])
        return result
