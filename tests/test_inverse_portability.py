"""Dtype and energy-series checks that run on Linux and Windows x64."""
import numpy as np
import pytest

from atrxl import inverse
from atrxl.difference import double_difference
from atrxl.inverse_session import molecular_transfer, runtime_info
from atrxl.molecular_energies import evaluate_energies
from atrxl.molecular_results import evaluate
from atrxl.validation import WORKSPACE_DOMAIN
from scripts.validate_cbr4 import geometries

ENERGIES = (12., 13., 13.4, 13.45)


def test_inverse_svd_uses_native_float64(monkeypatch):
    print(runtime_info())
    original = np.linalg.svd
    value = np.array([[1, 0], [0, 2], [0, 0]], dtype=np.longdouble)
    if value.dtype.type is not np.float64 and value.dtype.itemsize == 8:
        with pytest.raises(TypeError, match="unsupported in linalg"):
            original(value)

    def checked(operand, *args, **kwargs):
        assert type(operand) is np.ndarray
        assert operand.dtype.type is np.float64 and operand.dtype.num == np.dtype(np.float64).num
        return original(operand, *args, **kwargs)

    monkeypatch.setattr(np.linalg, "svd", checked)
    result = inverse.diagnostics(value, [1., 1.])
    assert result["rank"] == 2
    np.testing.assert_allclose(result["singular_values"], [2 / np.sqrt(3), 1 / np.sqrt(3)])


@pytest.mark.parametrize("precision", ["standard", "high"])
def test_series_sign_and_masks_match_four_intensity_pair(precision):
    ref, target = geometries()
    q = np.array([.1, 4., 12.16, 12.5, 13.5, 14.])
    matrix = [[-1, 0, 0, 1], [0, -1, 0, 1]]
    result = evaluate_energies(ref, target, q, ENERGIES, "XrayDB", WORKSPACE_DOMAIN, precision, True, matrix)
    mask = result.physical[[0, 3]].all(axis=0)
    pair = double_difference(ref, target, q[mask], 13.45, 12., mode=WORKSPACE_DOMAIN, precision=precision)
    for actual, expected in (("I_off_1_e2", "I_off_far"), ("I_on_4_e2", "I_on_near"), ("contrast_1_e2", "D_e2")):
        np.testing.assert_allclose(result.table[actual][mask].to_numpy(dtype=float),
                                   pair.table[expected].to_numpy(dtype=float), rtol=0, atol=1e-12)
    assert result.table["contrast_1_e2"][~mask].isna().all()
    assert result.table["contrast_2_e2"].notna().sum() > mask.sum()
    assert result.table["delta_I_4_e2"].notna().sum() > mask.sum()
    paired = evaluate(ref, target, q, 13.45, 12., "XrayDB", WORKSPACE_DOMAIN, precision, True, "Br", ())
    transferred, observations, provenance, dataset = molecular_transfer({**paired, "energy_series": result})
    assert transferred.fingerprint == ref.fingerprint
    assert "target" not in provenance and "high_precision_intensities" not in provenance
    assert len(dataset.energies) == 4 and set(observations) >= {"D", "energy_0", "energy_3"}
    np.testing.assert_array_equal(dataset.q, q[mask])
    np.testing.assert_array_equal(dataset.values, result.signals[:, mask])
