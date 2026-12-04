import numpy as np
from .factors import atomic_factor
from .sources import guard_source_interval
from .validation import parse_pair, validate, CalculationError, MAX_POINTS


def _weight_at_energies(atoms, q, energy, source, mode):
    a, b = atoms
    return np.real(atomic_factor(a, q, energy, source, mode=mode) *
                   np.conj(atomic_factor(b, q, energy, source, mode=mode)))


def pair_weight(pair, q, energy, source="XrayDB", *, mode="Default"):
    """Re[f_a f_b*], electrons² per unordered pair; q Å⁻¹, energy keV."""
    atoms = parse_pair(pair)
    guard_source_interval(atoms, energy, source)
    return _weight_at_energies(atoms, q, energy, source, mode)


def _contrast_weights(pair, q, e_near, e_far, source, mode):
    validate(q, e_near, mode)
    validate(q, e_far, mode)
    try:
        shape = np.broadcast_shapes(np.shape(q), np.shape(e_near), np.shape(e_far))
    except ValueError as exc:
        raise CalculationError("q, near and far shapes cannot broadcast") from exc
    if np.prod(shape) > MAX_POINTS:
        raise CalculationError("contrast allocation exceeds 10000 points")
    atoms = parse_pair(pair)
    # Atomic factor evaluation validates each requested energy directly.
    near = _weight_at_energies(atoms, q, e_near, source, mode)
    far = _weight_at_energies(atoms, q, e_far, source, mode)
    return near, far


def delta_pair_weight(pair, q, e_near, e_far, source="XrayDB", *, mode="Default"):
    near, far = _contrast_weights(pair, q, e_near, e_far, source, mode)
    return near - far


pair_weight_curve = pair_weight
delta_weight_curve = delta_pair_weight
