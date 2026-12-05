"""External byte-pinned decimal totals; the original archive tests remain separate."""

import csv
from hashlib import file_digest
import json
import os
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from atrxl.debye import debye_intensity
from atrxl.difference import double_difference
from atrxl.gaussian_parser import parse_geometry
from atrxl.pair_analysis import CLASSES, pair_analysis
from test_phase2_golden_v2 import FrozenFactors

STATES = (
    "A_VAR_CC_STRETCH_v1", "A_VAR_RIGID_v1",
    "B_VAR_BrBr_STRETCH_v1", "B_VAR_RIGID_v1",
    "C_VAR_BrBr_SEPARATION_v1", "C_VAR_BrC_LOCAL_v1", "C_VAR_CC_STRETCH_v1", "C_VAR_RIGID_v1",
)
SOURCES = ("XrayDB_primary", "Henke_Br_swap", "NIST_Br_swap")
SCENARIOS = ("realistic_native", "ideal_fixed_nonBr")
CONTRASTS = ("13450-12000", "13240-12000", "13450-13240")
FACTOR_SHA = "c31596a60aaa9a985fa6895708a062eb65ea6c21a77374bd136323afd5577235"
XYZ_SHA = "b4feec503f9fd63fa954b9ad62a5b759d96be46f3c44e76f6d28bb42a4b42cfc"
CSV_SHA = "82e2064f0b8f2823c63ee399485a5bbe5eb9b064faee15c683e3ece95bf1f4e8"
CANONICAL_SHA = "ee6e4aa9853d2b745a1bd7e630cc19d48f85b1ccb02d212f022978af3cf1442b"


def checked(path, sha):
    with path.open("rb") as stream:
        assert file_digest(stream, "sha256").hexdigest() == sha, f"Unexpected bytes for {path.name}"
    return path


@pytest.fixture(scope="module")
def frozen():
    step34 = os.environ.get("ATRXL_PHASE3_STEP34_DIR")
    if not step34:
        pytest.skip("Set ATRXL_PHASE3_STEP34_DIR for the byte-preserved Phase 2 inputs")
    root = Path(step34) / "data/frozen"
    factors = xr.load_dataset(checked(root / "step12_native_xraydb_4_5_8.nc", FACTOR_SHA), engine="scipy")
    frames = parse_geometry(checked(root / "synthetic_structures_with_variants.xyz", XYZ_SHA))
    frames = {dict(token.split("=", 1) for token in f.metadata["title"].split())["state_id"]: f for f in frames}
    return root, factors, frames


@pytest.fixture(scope="module")
def decimals(frozen):
    csv_path = os.environ.get("ATRXL_PHASE2_MP65_CSV")
    if not csv_path:
        pytest.skip("Set ATRXL_PHASE2_MP65_CSV for original decimal D and summed pair totals")
    _, factors, _ = frozen
    groups = {}
    columns = ("physical_q_Ainv", "D_four_mp65_decimal", "D_pair_mp65_decimal",
               "abs_four_minus_pair_mp65_decimal")
    with checked(Path(csv_path), CSV_SHA).open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            key = tuple(row[field] for field in ("scenario", "source", "state_id", "contrast"))
            values = groups.setdefault(key, {})
            index = int(row["q_index"])
            assert index not in values
            values[index] = [float(row[field]) for field in columns]
    expected = {(a, b, c, d) for a in SCENARIOS for b in SOURCES for c in STATES for d in CONTRASTS}
    assert groups.keys() == expected
    q = factors.q_Ainv.values
    for key, values in groups.items():
        assert sorted(values) == list(range(292))
        series = np.asarray([values[i] for i in range(292)])
        assert np.isfinite(series).all() and np.all(series[:, 3] >= 0)
        np.testing.assert_allclose(series[:, 0], q, atol=1e-12, rtol=0)
        groups[key] = series[:, 1:3]
    return groups


@pytest.fixture(scope="module")
def metrics():
    recorded = {"decimal_totals": [], "canonical_reference_intensities": [],
                "step32_overlapping_pair_classes": []}
    yield recorded
    output = os.environ.get("ATRXL_PHASE2_CSV_METRICS")
    if output:
        Path(output).write_text(json.dumps(recorded, indent=2, allow_nan=False) + "\n", encoding="utf-8")


@pytest.mark.parametrize("scenario", SCENARIOS)
@pytest.mark.parametrize("source", SOURCES)
@pytest.mark.parametrize("state", STATES)
@pytest.mark.parametrize("contrast", CONTRASTS)
def test_phase2_mp65_decimal_totals(frozen, decimals, metrics, scenario, source, state, contrast):
    _, factors, frames = frozen
    key = (scenario, source, state, contrast)
    d = decimals[key]
    near, far = (int(e) / 1000 for e in contrast.split("-"))
    original, excited = frames[state.split("_VAR_")[0] + "_REF_v1"], frames[state]
    provider = FrozenFactors(factors, source, scenario)
    backend = "XrayDB" if source == "XrayDB_primary" else source
    q = factors.q_Ainv.values
    actual = double_difference(original, excited, q, near, far, backend, precision="high",
                               factor_provider=provider).table.D_e2.to_numpy(dtype=float)
    assert actual[0] == d[0, 0] == d[0, 1] == 0
    error = actual - d[:, 0]
    expected_norm = np.linalg.norm(d[1:, 0])
    absolute = float(np.max(np.abs(error)))
    relative = float(np.linalg.norm(error[1:]) / expected_norm) if expected_norm >= 1e-8 else None
    # Same near-zero gate and non-null relative gate as the original archive test.
    if relative is None:
        assert absolute <= 1e-9
    else:
        assert relative <= 1e-10
    p = pair_analysis(original, excited, q, near, far, backend, factor_provider=provider)["D_pair_e2"]
    np.testing.assert_allclose(p, actual, atol=1e-9, rtol=1e-10)
    np.testing.assert_allclose(p, d[:, 1], atol=1e-9, rtol=1e-10)
    metrics["decimal_totals"].append({"case": key, "q_points": len(q), "max_D_abs_e2": absolute,
                                      "relative_D_l2": relative, "max_pair_abs_e2": float(np.max(abs(p - d[:, 1])))})


@pytest.fixture(scope="module")
def canonical(frozen):
    root, _, _ = frozen
    return xr.load_dataset(checked(root / "synthetic_observations_step32.nc", CANONICAL_SHA), engine="scipy")


@pytest.mark.parametrize("source", SOURCES)
@pytest.mark.parametrize("model", ("A", "B", "C"))
def test_reference_total_against_separate_step32_canonical(frozen, canonical, metrics, source, model):
    _, factors, frames = frozen
    q = factors.q_Ainv.values
    np.testing.assert_array_equal(canonical.q_Ainv.values, q)
    reference = frames[model + "_REF_v1"]
    expected = canonical.I_off.sel(case=model + "_NULL", source=source, scenario="realistic_native")
    provider = FrozenFactors(factors, source, "realistic_native")
    backend = "XrayDB" if source == "XrayDB_primary" else source
    max_error = 0.
    for energy in (12000., 13240., 13450.):
        actual = debye_intensity(reference, q, energy / 1000, backend, factor_provider=provider).total
        legacy = expected.sel(energy_eV=energy).values
        np.testing.assert_allclose(actual, legacy, atol=1e-9, rtol=1e-12)
        max_error = max(max_error, float(np.max(abs(actual - legacy))))
    metrics["canonical_reference_intensities"].append({"source": source, "model": model,
                                                        "max_total_abs_e2": max_error})


OVERLAP = {
    "A_VAR_CC_STRETCH_v1": "A_CC_PLUS_010",
    "B_VAR_BrBr_STRETCH_v1": "B_BRBR_PLUS_010",
    "C_VAR_BrBr_SEPARATION_v1": "C_BRBR_PLUS_010",
    "C_VAR_BrC_LOCAL_v1": "C_BRC_PLUS_010",
    "C_VAR_CC_STRETCH_v1": "C_CC_PLUS_010",
}


@pytest.fixture(scope="module")
def step32_mp65(frozen):
    root, _, _ = frozen
    ds = xr.load_dataset(checked(root / "synthetic_observations_step32_mp65_float64_view.nc",
                                 "29d998fdf5172e23e850b3004960c14d2dac9c632d8ad1b73a02768b577d7148"),
                         engine="scipy")
    assert ds.attrs["input_factor_sha256"] == FACTOR_SHA
    return ds


@pytest.mark.parametrize("state,case", list(OVERLAP.items()))
def test_pair_classes_against_overlapping_step32_cases(frozen, decimals, step32_mp65, metrics, state, case):
    _, factors, frames = frozen
    q = factors.q_Ainv.values
    np.testing.assert_array_equal(q, step32_mp65.q_Ainv.values)
    ref, target = frames[state.split("_VAR_")[0] + "_REF_v1"], frames[state]
    for scenario in SCENARIOS:
        for source in SOURCES:
            backend = "XrayDB" if source == "XrayDB_primary" else source
            provider = FrozenFactors(factors, source, scenario)
            for contrast in CONTRASTS:
                near, far = (int(e) / 1000 for e in contrast.split("-"))
                overlap = step32_mp65.sel(case=case, source=source, scenario=scenario, contrast=contrast)
                expect_total = decimals[scenario, source, state, contrast][:, 0]
                np.testing.assert_allclose(expect_total, overlap.D_four.values, rtol=1e-10, atol=1e-9)
                pairs = pair_analysis(ref, target, q, near, far, backend, factor_provider=provider)
                max_error = 0.
                for ours, archive in zip(CLASSES, ("Br-Br", "Br-nonBr", "nonBr-nonBr")):
                    expected = overlap.D_pair_truth.sel(pair_class=archive).values
                    actual = pairs["classes"][ours]
                    np.testing.assert_allclose(actual, expected, atol=1e-9, rtol=1e-10)
                    max_error = max(max_error, float(np.max(abs(actual - expected))))
                metrics["step32_overlapping_pair_classes"].append({
                    "case": (scenario, source, state, contrast), "max_pair_class_abs_e2": max_error,
                    "max_overlap_D_abs_e2": float(np.max(abs(expect_total - overlap.D_four.values))),
                })
