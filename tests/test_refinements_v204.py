from dataclasses import replace
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
from streamlit.testing.v1 import AppTest

from atrxl.export import calculate
from atrxl.geometry import make_frame
from atrxl.molecular_path import annotate_frames, heatmap_hover_rows

APP = Path(__file__).resolve().parents[1] / "app.py"
PAGES = ["Home", "Atomic Scattering & Contrast", "Molecular Scattering & Contrast", "Structural Recovery & Inverse Analysis", "About / Scientific Notes"]


def test_workspace_navigation_and_unified_atomic_policy():
    at = AppTest.from_file(str(APP), default_timeout=90).run()
    assert at.sidebar.radio(key="page").options == PAGES
    assert at.header[0].value == PAGES[1]
    assert all("domain mode" not in control.label.lower() for control in at.selectbox)
    at.checkbox(key="enable_q").set_value(True).run()
    at.button(key="qhi_max").click().run()
    assert 12 < at.number_input(key="qhi").value < 13
    at.checkbox(key="enable_q").set_value(False).run()
    at.session_state["element_a"], at.session_state["element_b"] = "Eu", "C"
    at.number_input(key="q").set_value(5.)
    at.number_input(key="far").set_value(.5)
    at.number_input(key="near").set_value(48.5)
    at.button(key="calculate").click().run()
    assert at.error and not at.exception
    at.checkbox(key="atomic_restrict_physical").set_value(False).run()
    at.button(key="calculate").click().run()
    frame, metadata = at.session_state["result"]["calculations"][None]
    expected, _ = calculate(("Eu", "C"), 5., 48.5, .5, mode="Extended")
    assert frame.delta_W_e2.iloc[0] == expected.delta_W_e2.iloc[0]
    assert metadata["mode"] == "Extended"
    assert any("Outside Phase 1" in w for w in metadata["warnings"])
    assert all("Outside Phase 1" not in caption.value for caption in at.caption)
    at.sidebar.radio(key="page").set_value(PAGES[0]).run()
    assert all(any(page in text.value for text in at.markdown) for page in PAGES[1:3])


def scan_frames():
    coords = [(1., 3.), (2., 4.), (1.5, 5.)]
    frames = []
    for k, (i, j) in enumerate(coords):
        frame = make_frame(["N", "O", "O"], [[0, 0, 0], [i, 0, 0], [0, j, 0]],
                           name="scan.xyz", frame_index=k)
        frames.append(replace(frame, source_sha256="same-job", calculation_type="Relaxed Scan",
                              scan_coordinate=[2.5], metadata={"role": "scan_endpoint",
                              "scan_point_index": (0, 4, 9)[k], "scannames": ["R(2,3)"]}))
    return frames


def test_hover_mapping_uses_ids_duplicate_coordinates_and_original_numbers():
    reference, first, second = scan_frames()
    mixed = replace(second, atomic_numbers=(8, 7, 8), elements=("O", "N", "O"))
    records = [{"frame_id": second.frame_id, "status": "Evaluated"},
               {"frame_id": first.frame_id, "status": "Evaluated"}]
    curves = np.array([[1., np.nan], [-1., 2.]])
    rows, pair = annotate_frames(records, [first, second], reference, (0, 1), 0, [2.5, 2.5], "Distance R(2,3) (Å)")
    assert [row["original_point_identifier"] for row in rows] == ["Scan point 10", "Scan point 5"]
    assert pair["reference_pair_distance_A"] == 1.
    assert [row["path_pair_distance_A"] for row in rows] == [1.5, 2.]
    assert [row["pair_distance_change_A"] for row in rows] == [.5, 1.]
    hover = heatmap_hover_rows(rows, curves)
    assert "Scan coordinate: 2.5 Å" in hover[0][0] and hover[0][1] is None
    assert "Selected pair: N(0)–O(1)" in hover[1][1]
    rows2, pair2 = annotate_frames(records, [first, second], reference, (0, 2), 0, [2.5, 2.5], "Distance R(2,3) (Å)")
    assert pair2["reference_pair_distance_A"] == 3.
    assert heatmap_hover_rows(rows2, curves)[0][0] != hover[0][0]
    records[1]["status"] = "Excluded"
    invalid, _ = annotate_frames(records, [first, mixed], reference, (0, 1), 0, [2.5, 2.5], "Distance R(2,3) (Å)")
    assert all(row["path_pair_distance_A"] is None for row in invalid)
    np.testing.assert_array_equal(curves, [[1., np.nan], [-1., 2.]])


def test_hover_irc_branch_and_missing_point_id():
    ref, frame, _ = scan_frames()
    irc = replace(frame, calculation_type="IRC", irc_direction="reverse", scan_coordinate=-.25,
                  metadata={"irc_point_number": 32, "role": "irc_endpoint"})
    records = [{"frame_id": irc.frame_id, "status": "Evaluated"}]
    rows, _ = annotate_frames(records, [irc], ref, (1, 2), 0, [-.25], "Reaction coordinate (sqrt(amu)·bohr)")
    assert rows[0]["original_point_identifier"] == "IRC point 32 · reverse"
    assert rows[0]["original_coordinate_unit"] == "sqrt(amu)·bohr"
    numbered = replace(irc, irc_direction=None, metadata={**irc.metadata, "irc_path_number": 2})
    branch, _ = annotate_frames(records, [numbered], ref, (), 0, [-.25], "Reaction coordinate (sqrt(amu)·bohr)")
    assert branch[0]["original_point_identifier"] == "IRC point 32 · Path 2"
    fallback, _ = annotate_frames(records, [replace(irc, metadata={})], ref, (), 0, [1], "File frame index")
    assert fallback[0]["original_point_identifier"] == "Frame index 1 · reverse"
    assert fallback[0]["original_coordinate"] == -.25 and fallback[0]["original_coordinate_unit"] is None


def test_molecular_extended_paths_and_pair_change_reuses_cached_scattering():
    at = AppTest.from_file(str(APP), default_timeout=90)
    at.session_state["molecular_test_frames"] = scan_frames()
    at.run().sidebar.radio(key="page").set_value(PAGES[2]).run()
    assert at.header[0].value == PAGES[2]
    assert all("domain mode" not in control.label.lower() for control in at.selectbox)
    at.number_input(key="molecular_near").set_value(.54)
    at.number_input(key="molecular_far").set_value(.35)
    at.number_input(key="molecular_qhi").set_value(.3)
    at.multiselect(key="molecular_comparisons").set_value(["Henke"])
    at.checkbox(key="molecular_enable_path").set_value(True)
    at.button(key="molecular_calculate").click().run()
    assert not at.error and not at.exception
    assert at.session_state["molecular_result"]["metadata"]["domain_mode"] == "Extended"
    assert "Henke" in at.session_state["molecular_result"]["comparisons"]
    at.button(key="molecular_batch").click().run()
    signature, grid, (curves, *_unused) = at.session_state["molecular_path"]
    first = curves.copy()

    def heatmap():
        return next(trace for chart in at.get("plotly_chart")
                    for trace in json.loads(chart.proto.spec)["data"] if trace["type"] == "heatmap")
    old = heatmap()
    at.session_state["molecular_atom_j"] = 2
    with patch("atrxl.molecular_path.double_difference", side_effect=AssertionError("Path scattering reran")):
        at.run()
    saved_signature, saved_grid, (changed, *_unused) = at.session_state["molecular_path"]
    assert not at.exception and signature == saved_signature
    np.testing.assert_array_equal(grid, saved_grid)
    np.testing.assert_array_equal(first, changed)
    assert "N(0)–O(1)" in old["customdata"][1][0]
    assert "N(0)–O(2)" in heatmap()["customdata"][1][0]
    at.button(key="molecular_qhi_max").click().run()
    assert .35 < at.number_input(key="molecular_qhi").value < .36
