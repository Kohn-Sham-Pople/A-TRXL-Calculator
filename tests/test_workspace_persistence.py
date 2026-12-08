"""Navigation must restore displayed results without calling scientific engines."""
from pathlib import Path

from streamlit.testing.v1 import AppTest

from atrxl import calculator_app, inverse_app, inverse_session, inverse_ui_advanced, molecular_app, molecular_path, molecular_results
from atrxl.gaussian_parser import parse_geometry
from atrxl.workspace_state import ATOMIC, INVERSE, MOLECULAR

ROOT = Path(__file__).resolve().parents[1]


def navigate(at, page):
    at.sidebar.radio(key="page").set_value(page).run()
    assert not at.exception


def downloads(at):
    return {element.label for element in at.get("download_button")}


def test_three_round_trips_preserve_calculations_and_sections(monkeypatch):
    at = AppTest.from_file(str(ROOT / "app.py"), default_timeout=120).run()
    at.selectbox(key="data_source").set_value("Henke")
    at.number_input(key="q").set_value(3.)
    at.number_input(key="near").set_value(13.4)
    at.checkbox(key="enable_energy").check()
    at.checkbox(key="enable_q").check().run()
    at.number_input(key="qhi").set_value(2.)
    at.button(key="calculate").click().run()
    atomic = at.session_state["result"]
    assert set(atomic["calculations"]) == {None, "Enear", "q"}
    atomic_exports = downloads(at)
    assert {"single_point JSON", "Enear Scan PNG", "q_scan CSV"} <= atomic_exports

    path = ROOT / "examples"
    frames = parse_geometry((path / "br2_reference.xyz").read_bytes() + (path / "br2_target.xyz").read_bytes(),
                            "test_public_path.xyz")
    sha = frames[0].source_sha256
    at.session_state["molecular_uploads"] = {sha: molecular_app.ParsedUpload("test_public_path.xyz", tuple(frames))}
    navigate(at, MOLECULAR)
    at.selectbox(key="molecular_precision").set_value("high")
    at.number_input(key="molecular_qhi").set_value(2.)
    at.number_input(key="molecular_qstep").set_value(.2)
    at.checkbox(key="molecular_enable_path").check()
    at.button(key="molecular_calculate").click().run()
    at.button(key="molecular_batch").click().run()
    molecular = at.session_state["molecular_result"]
    batch = at.session_state["molecular_path"]
    molecular_exports = downloads(at)
    assert {"Molecular result JSON + metadata", "Path results + frame mapping JSON"} <= molecular_exports
    at.button(key="molecular_send_inverse").click().run()
    assert at.session_state["page"] == INVERSE
    at.session_state["inv_upload_candidates"] = (("candidate.xyz", (path / "br2_target.xyz").read_bytes()),)
    at.run()
    next(b for b in at.button if b.label == "Save parameter").click().run()
    at.number_input(key="inv_pref_starts").set_value(2)
    at.button(key="inv_run_candidates").click().run()
    at.button(key="inv_run_refine").click().run()
    at.button(key="inv_run_energy").click().run()
    at.radio(key="inv_pref_advanced").set_value("Competing models").run()
    at.button(key="inv_run_competing").click().run()
    at.radio(key="inv_pref_advanced").set_value("Model mismatch").run()
    at.checkbox(key="inv_pref_truth_electronic").check()
    at.button(key="inv_run_mismatch").click().run()
    assert not at.exception and not at.error, [e.value for e in (*at.exception, *at.error)]
    slots = {key: at.session_state[f"inv_result_{key}"] for key in
             ("candidates", "refinement", "energy", "competing", "mismatch")}
    assert slots["refinement"][1]["fit"]["diagnostics"]["rank"] == 1

    def redundant(*args, **kwargs):
        raise AssertionError("Scientific operation repeated during navigation")

    for module, name in ((calculator_app, "run_calculation"), (molecular_app, "parse_geometry"),
                         (molecular_app, "evaluate"), (molecular_path, "evaluate_path"),
                         (molecular_results, "pair_distances_table"),
                         (inverse_session, "parse_geometry"), (inverse_app, "candidate_search"),
                         (inverse_app, "refine"), (inverse_app, "fit_options"),
                         (inverse_ui_advanced, "analyze_mismatch"), (inverse_ui_advanced, "compare_models")):
        monkeypatch.setattr(module, name, redundant)
    for _ in range(3):
        for page in (ATOMIC, MOLECULAR, INVERSE, "Home", "About / Scientific Notes", ATOMIC, MOLECULAR, INVERSE):
            navigate(at, page)
            if page == ATOMIC:
                assert at.session_state["result"] is atomic and downloads(at) == atomic_exports
            elif page == MOLECULAR:
                assert at.session_state["molecular_result"] is molecular and at.session_state["molecular_path"] is batch
                assert downloads(at) == molecular_exports
            elif page == INVERSE:
                assert at.session_state["inv_result_refinement"] is slots["refinement"]
                assert at.radio(key="inv_pref_advanced").value == "Model mismatch"
                assert "Download model-mismatch results" in downloads(at)
    for choice, key, export in (("Competing models", "competing", "Download competing-model results"),
                                ("Multi-energy", "energy", "Download multi-energy results"),
                                ("Model mismatch", "mismatch", "Download model-mismatch results")):
        at.radio(key="inv_pref_advanced").set_value(choice).run()
        assert at.session_state[f"inv_result_{key}"] is slots[key] and export in downloads(at)
    assert at.checkbox(key="inv_pref_truth_electronic").value
    assert at.session_state["inv_result_candidates"] is slots["candidates"]

    navigate(at, MOLECULAR)
    at.selectbox(key="molecular_profile_unit").set_value("eV").run()
    at.checkbox(key="molecular_enable_path").uncheck().run()
    at.checkbox(key="molecular_enable_path").check().run()
    assert downloads(at) == molecular_exports
    at.number_input(key="molecular_near").set_value(13.4).run()
    assert "Molecular result JSON + metadata" not in downloads(at)
    assert "Path results + frame mapping JSON" not in downloads(at)
    navigate(at, ATOMIC)
    next(b for b in at.sidebar.button if b.label == "Reset Atomic Workspace").click().run()
    assert "result" not in at.session_state and at.number_input(key="q").value == 4.
    navigate(at, MOLECULAR)
    at.number_input(key="molecular_near").set_value(13.45).run()
    assert at.session_state["molecular_result"] is molecular
    at.button(key=f"molecular_remove_{sha}").click().run()
    assert not at.session_state["molecular_uploads"]
    assert "molecular_result" not in at.session_state and "molecular_path" not in at.session_state
    navigate(at, INVERSE)
    assert at.session_state["inv_result_refinement"] is slots["refinement"]
    next(b for b in at.sidebar.button if b.label == "Reset Inverse Workspace").click().run()
    assert "inv_transfer" not in at.session_state and "inv_result_refinement" not in at.session_state
    navigate(at, MOLECULAR)
    assert not at.session_state["molecular_uploads"]
