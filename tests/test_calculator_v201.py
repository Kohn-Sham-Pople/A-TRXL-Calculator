import json
from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xraydb
from streamlit.testing.v1 import AppTest

from atrxl.calculator import ENERGY_SAMPLES, SCAN_COLUMNS, SOURCE_LABELS, edge_offset, run_calculation
from atrxl.export import calculate, calculate_w, csv_bytes, energy_scan, results_json
from atrxl.sources import pair_domain, pair_edges
from atrxl.validation import q_grid

APP = Path(__file__).resolve().parents[1] / "app.py"
PAIR = ("Br", "C")
POINT = {"q_Ainv": 4., "energy_far_keV": 12., "energy_near_keV": 13.45}
BOUNDS = {"Efar": (11.85, 12.3), "Enear": (12.9, 13.45), "E": (12.9, 13.45), "q": (.2, .8, .2)}


@pytest.mark.parametrize("source", ["XrayDB", "Henke", "NIST"])
@pytest.mark.parametrize("variable", ["Efar", "Enear"])
def test_energy_curves_match_repeated_single_points(source, variable):
    frame, meta = run_calculation(PAIR, "Default", "ΔW", POINT, source, variable=variable, bounds=BOUNDS[variable])
    grid = np.linspace(*BOUNDS[variable], ENERGY_SAMPLES)
    np.testing.assert_array_equal(frame[SCAN_COLUMNS[variable]], grid)
    np.testing.assert_array_equal(frame.q_Ainv, POINT["q_Ainv"])
    reference = []
    for value in grid:
        inputs = {**POINT, SCAN_COLUMNS[variable]: value}
        point, _ = calculate(
            PAIR, inputs["q_Ainv"], inputs["energy_near_keV"], inputs["energy_far_keV"], source
        )
        reference.append(point.iloc[0])
    for column in ("W_far_e2", "W_near_e2", "delta_W_e2", "relative_change_percent"):
        np.testing.assert_allclose(frame[column], [p[column] for p in reference], atol=1e-12, rtol=1e-13)
    np.testing.assert_array_equal(frame.delta_W_e2, frame.W_near_e2 - frame.W_far_e2)
    np.testing.assert_allclose(frame.relative_change_percent, 100 * frame.delta_W_e2 / frame.W_far_e2)
    assert meta["fixed_variables"] == {key: val for key, val in POINT.items() if key != SCAN_COLUMNS[variable]}


@pytest.mark.parametrize("source", ["XrayDB", "Henke", "NIST"])
@pytest.mark.parametrize("variable", ["Efar", "Enear", "E"])
def test_each_energy_curve_splits_at_br_edge(source, variable):
    fixed = {"Efar": {"e_near": 13.45}, "Enear": {"e_far": 12.}, "E": {}}[variable]
    frame, metadata = energy_scan(PAIR, 4., [13.45, 13.50], source, "Extended",
                                  calculation_mode="W" if variable == "E" else "ΔW", **fixed)
    assert frame.scan_segment.tolist() == [1, 2]
    assert frame.scan_status.tolist() == ["valid", "valid"]
    assert metadata["scan_boundaries"] and len(metadata["scan_segments"]) == 2


@pytest.mark.parametrize(("output", "variable"), [
    ("ΔW", None), ("ΔW", "Efar"), ("ΔW", "Enear"), ("ΔW", "q"),
    ("W", None), ("W", "E"), ("W", "q"),
])
def test_comparison_overlays_use_same_grids_and_link_exports(output, variable):
    point = POINT if output == "ΔW" else {"q_Ainv": 4., "energy_keV": 13.45}
    frame, meta = run_calculation(
        PAIR, "Default", output, point, "NIST", ("Henke", "NIST", "XrayDB", "Henke"),
        variable=variable, bounds=BOUNDS.get(variable, ()), compare=True,
    )
    assert meta["primary_source"] == "NIST"
    assert meta["comparison_sources"] == ["Henke", "XrayDB"]
    assert meta["scan_variable"] == variable and meta["calculator_version"] == "2.0.3"
    assert meta["source_failures"] == {}
    assert frame.source.unique().tolist() == ["NIST", "Henke", "XrayDB"]
    if variable == "q":
        independent = q_grid(*BOUNDS[variable])
    elif variable is not None:
        independent = np.linspace(*BOUNDS[variable], ENERGY_SAMPLES)
    for source in frame.source.unique():
        rows = frame[frame.source == source]
        if variable is not None:
            np.testing.assert_array_equal(meta["scan_grid"], independent)
            np.testing.assert_array_equal(rows[SCAN_COLUMNS[variable]], independent)
        if output == "W":
            q = rows.q_Ainv.to_numpy()
            direct, _ = calculate_w(PAIR, q, rows.energy_keV.to_numpy(), source)
            np.testing.assert_array_equal(rows.W_e2, direct.W_e2)
        elif variable in ("q", None):
            q = POINT["q_Ainv"] if variable is None else rows.q_Ainv.to_numpy()
            direct, _ = calculate(PAIR, q, 13.45, 12., source)
            np.testing.assert_array_equal(rows.delta_W_e2, direct.delta_W_e2)

    payload = json.loads(results_json(frame, meta))
    assert {row["calculation_id"] for row in payload["results"]} == {
        m["calculation_id"] for m in payload["metadata"]["calculations"]
    }
    assert [m["source"]["source"] for m in payload["metadata"]["calculations"]] == ["NIST", "Henke", "XrayDB"]
    for column in ("W_e2", "delta_W_e2", "relative_change_percent"):
        if column in frame:
            assert [row[column] for row in payload["results"]] == frame[column].tolist()
    csv = pd.read_csv(BytesIO(csv_bytes(frame)))
    assert set(csv.source) == {"NIST", "Henke", "XrayDB"}
    assert len(csv) == len(frame)


def test_native_nominal_edges_and_source_boundaries_are_distinct():
    edges = pair_edges(("Br", "H"), "XrayDB")
    for atom in ("Br", "H"):
        actual = {e["shell"]: e["energy_keV"] for e in edges if e["element"] == atom}
        assert actual == {shell: edge.energy / 1000 for shell, edge in xraydb.xray_edges(atom).items()}
    assert all(e["provenance"] == "installed XrayDB xray_edges" for e in edges)
    assert pair_edges(("Br", "Br"), "XrayDB") == [e for e in edges if e["element"] == "Br"]
    assert not any(e["shell"].startswith("L") for e in edges if e["element"] == "H")
    nist = next(e for e in pair_domain(PAIR, "NIST")["edges"] if e["element"] == "Br" and e["shell"] == "K")
    assert nist["provenance"] == "NIST archived shelldata.csv"
    henke = pair_domain(PAIR, "Henke")["edges"]
    assert henke and all("bracket_keV" in e and "energy_keV" not in e for e in henke)
    k_edge = next(e for e in edges if e["element"] == "Br" and e["shell"] == "K")
    k = k_edge["energy_keV"]
    assert edge_offset(k - .024, edges) == "24 eV below nominal Br K-edge"
    assert edge_offset(k + .024, edges) == "24 eV above nominal Br K-edge"
    assert edge_offset(k, edges) == "At nominal Br K-edge"
    assert edge_offset(13.45, [next(e for e in edges if e["element"] == "H")]).endswith("H K-edge")


def test_comparison_failure_keeps_grid_and_available_sources():
    bounds = (13.45, 13.47)
    frame, metadata = run_calculation(
        PAIR, "Extended", "ΔW", POINT, "NIST_Br_swap", ("XrayDB", "Henke"),
        variable="Enear", bounds=bounds, compare=True,
    )
    assert metadata["source_failures"] == {}
    assert metadata["primary_source"] == "NIST_Br_swap"
    assert frame.source.unique().tolist() == ["NIST_Br_swap", "XrayDB", "Henke"]
    missing = frame[frame.scan_status == "missing"]
    assert missing.source.unique().tolist() == ["NIST_Br_swap"]
    assert missing.scan_issue.str.contains("no extrapolation").all()
    assert missing.delta_W_e2.isna().all()
    for _, rows in frame.groupby("source"):
        np.testing.assert_array_equal(rows.energy_near_keV, np.linspace(*bounds, ENERGY_SAMPLES))


def app():
    return AppTest.from_file(str(APP), default_timeout=90).run()


def calculate_ui(at):
    at.button(key="calculate").click().run()
    assert not at.exception
    return at.session_state["result"]["calculations"]


def test_both_and_q_overlay_match_separate_energy_curves():
    at = app()
    at.checkbox(key="enable_comparison").set_value(True)
    at.checkbox(key="enable_energy").set_value(True)
    at.checkbox(key="enable_q").set_value(True).run()
    assert at.selectbox(key="scan_variable").value == "Enear"
    at.selectbox(key="scan_variable").set_value("Both").run()
    for key, value in {"efar_min": 11.85, "efar_max": 12.3, "emin": 12.9, "emax": 13.45, "qhi": .8}.items():
        at.number_input(key=key).set_value(value)
    results = calculate_ui(at)
    assert not at.error
    assert list(results) == [None, "Efar", "Enear", "q"]
    for frame, metadata in results.values():
        assert list(frame.source.unique()) == ["XrayDB", "Henke", "NIST"]
        assert metadata["comparison_enabled"]
    for variable in ("Efar", "Enear"):
        expected, _ = run_calculation(
            ("Br", "Br"), "Default", "ΔW", POINT, "XrayDB", ("Henke", "NIST"),
            variable=variable, bounds=BOUNDS[variable], compare=True, restrict_physical=True,
        )
        pd.testing.assert_frame_equal(results[variable][0].drop(columns="calculation_id"),
                                      expected.drop(columns="calculation_id"))
    _, q_meta = results["q"]
    assert q_meta["fixed_variables"] == {"energy_far_keV": 12., "energy_near_keV": 13.45}
    specs = [json.loads(chart.proto.spec) for chart in at.get("plotly_chart")]
    assert [spec["layout"]["xaxis"]["title"]["text"] for spec in specs] == [
        "Efar (keV)", "Enear (keV)", "Physical q (Å⁻¹)",
    ]
    for spec in specs:
        assert [trace["name"] for trace in spec["data"]] == [
            SOURCE_LABELS["XrayDB"] + " (primary)", SOURCE_LABELS["Henke"], SOURCE_LABELS["NIST"],
        ]
        assert [t["line"] for t in spec["data"]] == [t["line"] for t in specs[0]["data"]]

    at.checkbox(key="enable_q").set_value(False)
    at.selectbox(key="scan_variable").set_value("Efar").run()
    assert not at.get("plotly_chart")
    assert list(calculate_ui(at)) == [None, "Efar"]
    at.selectbox(key="scan_variable").set_value("Enear").run()
    assert at.number_input(key="emin").value == BOUNDS["Enear"][0]
    assert list(calculate_ui(at)) == [None, "Enear"]
    at.checkbox(key="enable_energy").set_value(False)
    at.checkbox(key="enable_q").set_value(True).run()
    assert list(calculate_ui(at)) == [None, "q"]


def test_partial_source_failure_does_not_hide_point_or_q_scan():
    at = app()
    at.selectbox(key="domain_mode").set_value("Extended")
    at.checkbox(key="enable_comparison").set_value(True)
    at.checkbox(key="enable_energy").set_value(True)
    at.checkbox(key="enable_q").set_value(True).run()
    at.multiselect(key="comparison_sources").set_value(["NIST_Br_swap"])
    at.number_input(key="emax").set_value(13.47)
    at.number_input(key="qhi").set_value(.8)
    results = calculate_ui(at)
    assert not at.error
    scan, metadata = results["Enear"]
    assert list(scan.source.unique()) == ["XrayDB", "NIST_Br_swap"]
    assert metadata["calculations"][1]["invalid_scan_points"]
    assert any("NIST Br-only swap" in c.value and "unsupported grid point" in c.value for c in at.caption)
    for key in (None, "q"):
        assert list(results[key][0].source.unique()) == ["XrayDB", "NIST_Br_swap"]
        assert results[key][1]["source_failures"] == {}


def test_absorption_display_and_segmented_scan_marker_before_and_after_calculate():
    at = app()
    assert not at.warning and sum("Br nominal edges" in c.value for c in at.caption) == 1
    assert any("24 eV below nominal Br K-edge" in c.value for c in at.caption)
    assert not at.expander[0].proto.expanded
    at.session_state["element_b"] = "H"
    at.run()
    assert any(c.value == "H nominal edges · K 0.0136 keV" for c in at.caption)
    at.selectbox(key="domain_mode").set_value("Extended")
    at.checkbox(key="enable_energy").set_value(True).run()
    at.number_input(key="emax").set_value(13.50)
    results = calculate_ui(at)
    assert not at.warning and not at.error
    assert not results[None][0].empty
    assert len(results["Enear"][1]["scan_segments"]) == 2
    spec = json.loads(at.get("plotly_chart")[0].proto.spec)
    assert spec["data"][0]["connectgaps"] is False
    k_keV = xraydb.xray_edge("Br", "K").energy / 1000
    assert spec["layout"]["shapes"][0]["x0"] == spec["layout"]["shapes"][0]["x1"] == k_keV
    assert "Br K-edge" in spec["layout"]["annotations"][0]["text"]
    assert any(e.label == "Domain details" and not e.proto.expanded for e in at.expander)


def test_clean_warnings_and_input_signature_for_comparison():
    at = app()
    at.selectbox(key="domain_mode").set_value("Extended").run()
    assert not at.warning
    initial = calculate_ui(at)[None][1]
    assert not any("Outside Phase 1" in c.value for c in at.caption)
    assert any("Neutral-atom near-edge predictions" in w for w in initial["warnings"])
    at.checkbox(key="enable_comparison").set_value(True).run()
    assert not at.metric and not at.get("download_button")
    calculated = calculate_ui(at)[None][1]
    assert initial["calculation_id"] != calculated["calculation_id"]
    at.multiselect(key="comparison_sources").set_value(["NIST"]).run()
    assert not at.get("download_button") and any("Inputs changed" in info.value for info in at.info)
    at.checkbox(key="enable_comparison").set_value(False)
    at.radio(key="calculation_mode").set_value("W").run()
    assert not at.get("download_button") and not any(w.key == "scan_variable" for w in at.selectbox)
    assert any("24 eV below nominal Br K-edge" in c.value for c in at.caption)
    at.selectbox(key="domain_mode").set_value("Default")
    at.number_input(key="q").set_value(7.)
    calculate_ui(at)
    assert any("Default domain" in e.value for e in at.error)
