import json
from io import BytesIO

import numpy as np
import pandas as pd
import pytest

from atrxl.calculator import run_calculation
from atrxl.debye import debye_intensity
from atrxl.difference import double_difference, path_evolution
from atrxl.element_selector import canonical_element
from atrxl.export import calculate, csv_bytes, energy_scan, results_json
from atrxl.geometry import make_frame
from atrxl.pair_analysis import pair_analysis
from atrxl.plotting import interactive, png, segmented_line
from atrxl.sources import ensure_energy, full_table, guard_source_interval
from atrxl.validation import CalculationError
from atrxl.weights import delta_pair_weight, pair_weight

PAIR = ("Eu", "C")


def test_eu_example_uses_two_independent_energies():
    args = dict(source="XrayDB", mode="Extended")
    near = pair_weight(PAIR, 5., 48.5, **args)
    far = pair_weight(PAIR, 5., .5, **args)
    assert delta_pair_weight(PAIR, 5., 48.5, .5, **args) == near - far
    assert delta_pair_weight(PAIR, 5., .5, 48.5, **args) == far - near
    frame, meta = calculate(PAIR, 5., 48.5, .5, **args)
    assert frame.delta_W_e2.iloc[0] == near - far
    assert meta["energy_notice"] and any(b["element"] == "Eu" for b in meta["intervening_energy_boundaries"])
    with pytest.raises(CalculationError, match="Default domain"):
        delta_pair_weight(PAIR, 5., 48.5, .5)


@pytest.mark.parametrize(("source", "message"), [
    ("Henke", "0.0293–30 keV; no extrapolation"),
    ("NIST", "forbidden interpolation gap 48.4705–48.7616 keV"),
])
def test_eu_example_respects_archived_source_limits(source, message):
    for near, far in ((48.5, .5), (.5, 48.5)):
        with pytest.raises(CalculationError, match=message):
            delta_pair_weight(PAIR, 5., near, far, source, mode="Extended")


def test_array_contrasts_evaluate_each_pair_of_energies():
    near = np.array([13.45, 13.5])
    far = np.array([13.5, 13.45])
    expected = np.array([pair_weight("Br-C", 4., a, mode="Extended") -
                         pair_weight("Br-C", 4., b, mode="Extended") for a, b in zip(near, far)])
    np.testing.assert_allclose(delta_pair_weight("Br-C", 4., near, far, mode="Extended"), expected, atol=1e-12)
    with pytest.raises(CalculationError, match="K-edge"):
        guard_source_interval("Br-C", near, "XrayDB")


def test_q_scan_keeps_independently_valid_energies():
    point = {"q_Ainv": 5., "energy_far_keV": .5, "energy_near_keV": 48.5}
    frame, meta = run_calculation(PAIR, "Extended", "ΔW", point, "XrayDB", ("Henke", "NIST"),
                                  variable="q", bounds=(.2, 5., .2), compare=True)
    q = frame.q_Ainv.to_numpy()
    expected = pair_weight(PAIR, q, 48.5, mode="Extended") - pair_weight(PAIR, q, .5, mode="Extended")
    np.testing.assert_array_equal(frame.delta_W_e2, expected)
    assert meta["energy_notice"]
    assert set(meta["source_failures"]) == {"Henke", "NIST"}
    assert meta["fixed_variables"] == {"energy_far_keV": .5, "energy_near_keV": 48.5}


def test_native_grid_spanning_many_edges_keeps_point_values():
    energies = [.02, .04, .28, .3, .5, 6.9, 7., 8.1, 9., 48.4, 48.6]
    frame, meta = energy_scan(PAIR, 5., energies, mode="Extended")
    np.testing.assert_array_equal(frame.energy_keV, energies)
    expected = [pair_weight(PAIR, 5., e, mode="Extended") for e in energies]
    np.testing.assert_allclose(frame.W_e2, expected, atol=1e-12, rtol=1e-13)
    assert len(meta["scan_segments"]) >= 5
    for segment in meta["scan_segments"]:
        grid = frame.iloc[segment["first_index"]:segment["last_index"] + 1].energy_keV
        guard_source_interval(PAIR, grid.to_numpy(), "XrayDB")


@pytest.mark.parametrize(("source", "feature"), [("Henke", "Br"), ("NIST", "Eu")])
def test_exact_gap_boundaries_are_retained_and_interior_is_missing(source, feature):
    raw, metadata = full_table(source, feature)
    lo, hi, _ = next(entry for entry in metadata["forbidden_intervals_eV"] if entry[0] > 13000)
    assert lo in raw[:, 0] and hi in raw[:, 0]
    interior = (lo + hi) / 2
    assert interior not in raw[:, 0]
    energies = np.array([lo, interior, hi]) / 1000
    frame, meta = energy_scan((feature, feature), 4., energies, source, "Extended")
    assert frame.scan_status.tolist() == ["valid", "missing", "valid"]
    assert frame.scan_segment.iloc[[0, 2]].tolist() == [1, 2]
    with pytest.raises(CalculationError, match="forbidden interpolation gap"):
        ensure_energy(feature, energies[1], source)
    for i in (0, 2):
        expected = pair_weight((feature, feature), 4., energies[i], source, mode="Extended")
        assert frame.W_e2.iloc[i] == pytest.approx(expected, rel=1e-13)
    assert meta["invalid_scan_points"][0]["index"] == 1


def test_original_raw_knot_inside_a_conservative_gap_is_still_valid(monkeypatch):
    raw, metadata = full_table("NIST", "Eu")
    knots = raw[:, 0]
    i = len(knots) // 2
    original = knots[i]
    # Exercise the general exact-knot exception with a wider gap over real raw knots.
    wider_gap = {"forbidden_intervals_eV": [(knots[i-1], knots[i+1], "test interval")]}
    monkeypatch.setattr("atrxl.sources.full_table", lambda *args: (raw, {**metadata, **wider_gap}))
    frame, _ = energy_scan(("Eu", "Eu"), 4., [original / 1000], "NIST", "Extended")
    assert frame.scan_status.iloc[0] == "valid"
    assert frame.Eu_fprime_e.iloc[0] == raw[i, 1] - metadata["Z"]
    assert frame.Eu_fdoubleprime_e.iloc[0] == raw[i, 2]


@pytest.mark.parametrize("scan", ["Efar", "Enear"])
def test_fixed_contrast_energy_is_validated_separately(scan):
    fixed_name = "e_far" if scan == "Enear" else "e_near"
    table, metadata = energy_scan(PAIR, 5., [3., 5., 48.9], "NIST", "Extended",
                                  calculation_mode="ΔW", **{fixed_name: .5})
    assert metadata["energy_notice"] and table.delta_W_e2.notna().all()
    with pytest.raises(CalculationError, match="forbidden interpolation gap"):
        energy_scan(PAIR, 5., [3., 5., 48.9], "NIST", "Extended",
                    calculation_mode="ΔW", **{fixed_name: 48.5})


def test_comparison_exports_shared_grid_and_source_specific_gaps():
    frame, metadata = run_calculation(
        ("Br", "C"), "Extended", "W", {"q_Ainv": 4., "energy_keV": 13.45},
        "XrayDB", ("Henke", "NIST"), compare=True, variable="E", bounds=(13.465, 13.486),
    )
    for _, rows in frame.groupby("source"):
        np.testing.assert_array_equal(rows.energy_keV, metadata["scan_grid"])
    missing = {item["source"]["source"]: len(item["invalid_scan_points"]) for item in metadata["calculations"]}
    assert 0 == missing["XrayDB"] < missing["Henke"] < missing["NIST"]
    parsed = json.loads(results_json(frame, metadata))
    csv = pd.read_csv(BytesIO(csv_bytes(frame)))
    for row, exported in zip(parsed["results"], csv.to_dict("records")):
        if row["scan_status"] == "missing":
            assert row["W_e2"] is None and row["scan_segment"] is None and row["scan_issue"]
            assert np.isnan(exported["W_e2"]) and np.isnan(exported["scan_segment"])
            assert exported["scan_issue"] == row["scan_issue"]
        else:
            assert row["scan_segment"] in (1, 2) and row["W_e2"] is not None


def test_all_source_scan_points_outside_domain_export_as_missing():
    frame, meta = run_calculation(PAIR, "Extended", "W", {"q_Ainv": 5., "energy_keV": 20.},
                                  "Henke", variable="E", bounds=(31., 40.))
    assert len(frame) == len(meta["scan_grid"]) == 160
    assert set(frame.scan_status) == {"missing"}
    assert frame.W_e2.isna().all() and len(meta["invalid_scan_points"]) == 160
    assert "Henke" in meta["source_failures"]
    assert meta["scan_segments"] == []
    with pytest.raises(CalculationError, match="no extrapolation"):
        pair_weight(PAIR, 5., 31., "Henke", mode="Extended")


def test_plot_data_breaks_between_bands_and_keeps_singletons():
    x = np.arange(6, dtype=float)
    y = np.array([1., 2., 3., 4., np.nan, 6.])
    segments = {"native": np.array([1., 1., 2., 2., np.nan, 3.])}
    xx, yy, isolated = segmented_line(x, y, segments["native"])
    assert isolated == [6]
    np.testing.assert_array_equal(yy, [1., 2., np.nan, 3., 4., np.nan, 6.])
    options = dict(segments=segments, x_limits=(0., 7.))
    figure = interactive(x, {"native": y}, "E", "Bands", **options)
    assert figure.layout.xaxis.range == options["x_limits"]
    trace = figure.data[0]
    assert trace.connectgaps is False
    np.testing.assert_array_equal(trace.x, xx)
    np.testing.assert_array_equal(trace.y, yy)
    assert trace.marker.size[isolated[0]] == 5
    assert png(x, {"native": y}, "E", "Bands", **options).startswith(b"\x89PNG")


@pytest.mark.parametrize("precision", ["standard", "high"])
def test_molecular_four_intensities_pair_path_across_bands(precision):
    ref = make_frame(["Eu", "C"], [[0., 0., 0.], [1.8, 0., 0.]], name="off.xyz")
    tgt = make_frame(["Eu", "C"], [[0., 0., 0.], [2., 0., 0.]], name="on.xyz")
    q = np.array([0., .2, 5.])
    result = double_difference(ref, tgt, q, 48.5, .5, mode="Extended", precision=precision)
    assert result.metadata["primary_method"] == "four-intensity subtraction"
    assert result.metadata["energy_notice"]
    explicit = {}
    for label, geometry in (("off", ref), ("on", tgt)):
        for side, energy in (("near", 48.5), ("far", .5)):
            key = f"I_{label}_{side}"
            explicit[key] = debye_intensity(geometry, q, energy, mode="Extended").total
            np.testing.assert_allclose(result.table[key], explicit[key], rtol=1e-13)
    d = (explicit["I_on_near"] - explicit["I_off_near"]) - (explicit["I_on_far"] - explicit["I_off_far"])
    np.testing.assert_allclose(result.table.D_e2, d, atol=1e-10)
    pairs = pair_analysis(ref, tgt, q, 48.5, .5, mode="Extended")
    np.testing.assert_allclose(result.table.D_e2, pairs["D_pair_e2"], atol=1e-10)
    curves, mapping = path_evolution(ref, [ref, tgt], q, 48.5, .5, mode="Extended", precision=precision)
    np.testing.assert_array_equal(curves[0], np.zeros_like(q))
    np.testing.assert_array_equal(curves[1], result.table.D_e2.to_numpy(dtype=float))
    assert mapping[1]["energy_notice"] == result.metadata["energy_notice"]
    with pytest.raises(CalculationError, match="NIST/Eu: forbidden interpolation gap"):
        double_difference(ref, tgt, q, 48.5, .5, "NIST", mode="Extended", precision=precision)


@pytest.mark.parametrize(("typed", "expected"), [("he", "He"), ("HE", "He"), (" He ", "He"),
                                               ("H", "H"), ("Xyz", None), ("Cf", None), ("", None)])
def test_server_checks_exact_supported_symbols(typed, expected):
    assert canonical_element(typed, ("H", "He", "Sr")) == expected
