"""Controlled synthetic truth and independent geometry-only inverse fitting."""

from dataclasses import asdict, dataclass
from typing import Callable

import numpy as np

from .competing_models import compare_geometry
from .debye import debye_intensity, factor_table
from .factors import atomic_factor
from .feasibility import accessible
from .geometry import GeometryFrame, align_frames, pair_distances
from .inverse import InverseForward, Observation, StructuralModel, _array, _population, refine
from .sources import source_metadata
from .validation import CalculationError, WORKSPACE_DOMAIN


@dataclass(frozen=True)
class ElectronicCorrection:
    """Illustrative on-state Br correction in electrons, with keV profile coordinates."""

    real_e: float
    imaginary_e: float
    profile: str = "gaussian"
    center_keV: float = 13.450
    width_keV: float = 0.025

    def __post_init__(self):
        _array((self.real_e, self.imaginary_e, self.center_keV, self.width_keV), (4,))
        if self.profile not in ("gaussian", "flat") or self.center_keV <= 0 or self.width_keV <= 0:
            raise CalculationError("Choose a flat or Gaussian Br profile with positive center and width")

    def at(self, energy):
        profile = 1. if self.profile == "flat" else np.exp(-0.5*((energy-self.center_keV)/self.width_keV)**2)
        return complex(self.real_e, self.imaginary_e) * profile


@dataclass(frozen=True)
class GaussianBaseline:
    amplitude_e2: float
    center_Ainv: float = 2.5
    width_Ainv: float = 0.75

    def __call__(self, q):
        _array((self.amplitude_e2, self.center_Ainv, self.width_Ainv), (3,))
        if self.width_Ainv <= 0:
            raise CalculationError("Gaussian baseline width must be positive")
        return self.amplitude_e2 * np.exp(-0.5*((q-self.center_Ainv)/self.width_Ainv)**2)


@dataclass(frozen=True)
class TruthConfiguration:
    population: float = 1.
    electronic: ElectronicCorrection | None = None
    additive: np.ndarray | Callable | None = None


@dataclass(frozen=True)
class InverseConfiguration:
    source: str = "XrayDB"
    population: float = 1.
    fit_population: bool = False
    mode: str = WORKSPACE_DOMAIN


@dataclass(frozen=True)
class TruthObservation:
    q: np.ndarray
    signal: np.ndarray
    energies_keV: tuple
    model: StructuralModel
    theta: np.ndarray
    geometry: GeometryFrame
    population: float
    source: str
    details: dict


class TruthForward:
    """Cache off-state factors and intensities for synthetic two-energy truth."""

    def __init__(self, reference, q, energies_keV, *, source="XrayDB", mode=WORKSPACE_DOMAIN,
                 factor_provider=None, max_work=2_000_000):
        q = _array(q)
        energies = _array(energies_keV, (2,))
        if (q.ndim != 1 or not len(q) or np.any(q < 0) or np.any(np.diff(q) <= 0)
                or energies[0] == energies[1] or not accessible(q, *energies).all()):
            raise CalculationError("Require ordered physical q, a distinct near/far pair and feasible q/E")
        if np.any(energies <= 0):
            raise CalculationError("Photon energies must be positive")
        if not isinstance(max_work, int) or max_work < 1 or len(q)*len(reference.elements)**2 > max_work:
            raise CalculationError("Truth evaluation exceeds the configured atom² × q budget")
        self.reference, self.q, self.energies = reference, q, tuple(float(e) for e in energies)
        self.source, self.mode = source, mode
        self.factor_provenance = (source_metadata(source, reference.elements) if factor_provider is None else
                                  getattr(factor_provider, "metadata", {"custom_provider": True}))
        provider = factor_provider or atomic_factor
        self._unshifted = {
            e: {key: np.array(val, copy=True) for key, val in factor_table(reference, q, e, source, mode, provider).items()}
            for e in self.energies
        }
        self._off = {e: self._intensity(reference, e, self._unshifted[e]) for e in self.energies}

    def _intensity(self, geometry, energy, table):
        def factors(element, q, e, source, *, mode):
            if e != energy or source != self.source or mode != self.mode or not np.array_equal(q, self.q):
                raise CalculationError("Truth factors require their exact q/energy/source context")
            return table[element]
        factors.metadata = self.factor_provenance
        return debye_intensity(geometry, self.q, energy, self.source, mode=self.mode, factor_provider=factors)

    def generate(self, model, theta, configuration=TruthConfiguration(), *, omitted_modes=()):
        """Generate truth with optional (CartesianMode, amplitude_A) terms excluded from inversion."""
        if model.reference.fingerprint != self.reference.fingerprint:
            raise CalculationError("Truth model requires the declared reference")
        theta = _array(theta, (len(model.free_modes),))
        p = _population(configuration.population)
        omitted_modes = tuple(omitted_modes)
        extra = tuple(mode for mode, _ in omitted_modes)
        if any(mode.fixed for mode in extra):
            raise CalculationError("Explicit omitted amplitudes require free Cartesian modes")
        if extra:
            combined = StructuralModel(model.reference, (*model.modes, *extra), model.minimum_distance_A)
            geometry = combined.geometry(np.r_[theta, [amp for _, amp in omitted_modes]])
        else:
            geometry = model.geometry(theta)
        geometry = align_frames(self.reference, geometry)
        if np.any(pair_distances(geometry)[2] <= model.minimum_distance_A):
            raise CalculationError("Truth geometry violates the configured collision guard")
        if configuration.electronic is not None and "Br" not in geometry.elements:
            raise CalculationError("Br corrections require Br in the truth geometry")
        intensities = []
        p_ld = np.longdouble(p)
        for e in self.energies:
            table = self._unshifted[e].copy()
            if configuration.electronic is not None:
                table["Br"] = table["Br"] + configuration.electronic.at(e)
            excited = self._intensity(geometry, e, table)
            off = self._off[e]
            if configuration.electronic is not None:
                excited.metadata["factor_model"] = "Synthetic on-state Br anomalous correction"
            on_total = (1-p_ld)*off.total + p_ld*excited.total
            intensities.append({"energy_keV": e, "off": off, "excited": excited, "on_total": on_total,
                                "on_self_terms": (1-p_ld)*off.self_terms + p_ld*excited.self_terms,
                                "on_pair_terms": (1-p_ld)*off.pair_terms + p_ld*excited.pair_terms})
        near, far = intensities
        delta = (near["on_total"] - near["off"].total) - (far["on_total"] - far["off"].total)
        additive = configuration.additive
        if additive is None:
            contamination = np.zeros_like(self.q)
        else:
            contamination = _array(additive(self.q) if callable(additive) else additive, self.q.shape)
        details = {
            "truth_source_provenance": self.factor_provenance, "truth_domain_mode": self.mode,
            "electronic_correction": asdict(configuration.electronic) if configuration.electronic else None,
            "omitted_modes": [{"registry": mode.record(), "amplitude_A": float(amp)} for mode, amp in omitted_modes],
            "additive_d_e2": contamination, "intensities": intensities,
            "interpretation": "Synthetic mismatch sensitivity; illustrative corrections and additive signals.",
        }
        return TruthObservation(self.q, _array(np.asarray(delta, dtype=float) + contamination),
                                self.energies, model, theta, geometry, p, self.source, details)


def inverse_context(simulation, inverse_model, configuration, *, factor_provider=None, max_work=2_000_000):
    """Fit inputs contain the signal and declared inverse assumptions only."""
    reference = inverse_model.reference
    if reference.fingerprint != simulation.model.reference.fingerprint:
        raise CalculationError("Truth and inverse must use the same reference geometry")
    observation = Observation(simulation.q, simulation.signal, "D", simulation.energies_keV,
                              configuration.source, configuration.mode, origin="synthetic",
                              reference_fingerprint=reference.fingerprint, precision="standard")
    return InverseForward(observation, reference, factor_provider=factor_provider, max_work=max_work)


def _common_parameters(truth_model, recovered_model, truth_theta, fit_theta):
    source_amplitudes = {mode.parameter_id: value for mode, value in zip(truth_model.free_modes, truth_theta)}
    fitted_amplitudes = {mode.parameter_id: value for mode, value in zip(recovered_model.free_modes, fit_theta)}
    truth_index = {mode.parameter_id: mode for mode in truth_model.modes}
    biases = {}
    for mode in recovered_model.modes:
        other = truth_index.get(mode.parameter_id)
        if other is None or mode.unit != other.unit or not np.array_equal(mode.vectors, other.vectors):
            continue
        true = float(source_amplitudes.get(mode.parameter_id, other.initial))
        fitted = float(fitted_amplitudes.get(mode.parameter_id, mode.initial))
        biases[mode.parameter_id] = {"truth_A": true, "fitted_A": fitted, "signed_bias_A": fitted-true,
                                     "absolute_bias_A": abs(fitted-true),
                                     "relative_bias": (fitted-true)/abs(true) if true else None}
    return biases


def analyze_mismatch(simulation, inverse_model, configuration=InverseConfiguration(), *, factor_provider=None,
                     residual_cut=0.01, bias_cut_A=0.001, max_work=2_000_000, fit_options=None):
    """Perform the blind fit before inspecting truth parameters for bias scoring."""
    cuts = _array((residual_cut, bias_cut_A), (2,))
    if np.any(cuts <= 0):
        raise CalculationError("Descriptive mismatch thresholds must be positive")
    forward = inverse_context(simulation, inverse_model, configuration,
                              factor_provider=factor_provider, max_work=max_work)
    fit = refine(forward, inverse_model, population=configuration.population, fit_population=configuration.fit_population,
                 **({} if fit_options is None else fit_options))
    shared = _common_parameters(simulation.model, inverse_model, simulation.theta, fit["parameters"])
    max_bias = max((x["absolute_bias_A"] for x in shared.values()), default=None)
    relative = fit["relative_l2"]
    return {"truth": {"geometry": simulation.geometry, "theta_A": simulation.theta,
                      "parameter_names": simulation.model.names, "source": simulation.source,
                      "population": simulation.population, "q_Ainv": simulation.q,
                      "observation": simulation.signal, **simulation.details},
            "inverse_configuration": asdict(configuration), "fit": fit, "fitted_observation": forward.obs.y,
            "population_bias": fit["population"] - simulation.population,
            "source_changed": simulation.source != configuration.source,
            "shared_parameter_bias": shared, "maximum_absolute_parameter_bias_A": max_bias,
            "geometry_comparison": compare_geometry(simulation.geometry, fit["geometry"]),
            "zero_signal": fit["zero_signal"],
            "small_residual_high_bias": bool(relative is not None and relative < residual_cut
                                             and max_bias is not None and max_bias > bias_cut_A),
            "residual_cut": residual_cut, "bias_cut_A": bias_cut_A,
            "threshold_interpretation": "Descriptive sensitivity cuts; no experimental significance."}
