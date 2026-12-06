"""Integration checks for the Phase 3 Streamlit entry points and data handoff."""

import numpy as np
from pathlib import Path
import pytest

from streamlit.testing.v1 import AppTest

from atrxl import __version__
from atrxl.gaussian_parser import parse_geometry
from atrxl.geometry import make_frame
from atrxl.inverse_session import INVERSE_PAGE, TRANSFER
from atrxl.inverse_ui_inputs import input_csv
from atrxl.inverse_ui_results import curve_table, xyz_text
from atrxl.validation import CalculationError

APP = Path(__file__).resolve().parents[1] / "app.py"


def ready():
    at = AppTest.from_file(str(APP), default_timeout=120).run()
    at.sidebar.radio(key="page").set_value(INVERSE_PAGE).run()
    assert not at.exception and any(h.value == INVERSE_PAGE for h in at.header)
    return at


def mode(at):
    next(b for b in at.button if b.label == "Save parameter").click().run()
    assert not at.exception and not at.error


def result(at, key):
    assert not at.exception and not at.error, [e.value for e in (*at.exception, *at.error)]
    return at.session_state[f"inv_result_{key}"][1]


def test_molecular_transfer_and_known_free_fit():
    ref = make_frame(("Br", "Br"), [[-1.14, 0, 0], [1.14, 0, 0]], name="Pump-off")
    target = make_frame(ref.elements, [[-1.19, 0, 0], [1.19, 0, 0]], name="Pump-on")
    at = AppTest.from_file(str(APP), default_timeout=120)
    at.session_state["molecular_test_frames"] = [ref, target]
    at.run().sidebar.radio(key="page").set_value("Molecular Scattering & Contrast").run()
    at.number_input(key="molecular_qlo").set_value(0.)
    at.number_input(key="molecular_qstep").set_value(.1)
    at.selectbox(key="molecular_target").set_value(target.frame_id)
    at.button(key="molecular_calculate").click().run()
    at.button(key="molecular_send_inverse").click().run()
    transferred = at.session_state[TRANSFER]
    assert at.session_state["page"] == INVERSE_PAGE
    assert transferred[0].fingerprint == ref.fingerprint
    assert {"D", "near", "far"} == set(transferred[1])
    assert all(o.q[0] > 0 and o.q0_signal is not None for o in transferred[1].values())
    assert "target" not in transferred[2]
    assert at.session_state["molecular_result"]["target"].fingerprint == target.fingerprint
    mode(at)
    at.button(key="inv_run_refine").click().run()
    known = result(at, "refinement")["fit"]
    assert known["parameters"][0] == pytest.approx(.1, abs=1e-6)
    at.checkbox(key="inv_pref_free_fit").check().run()
    assert any("Inputs changed" in i.value for i in at.info)
    at.button(key="inv_run_refine").click().run()
    free = result(at, "refinement")["fit"]
    assert free["diagnostics"]["rank"] == 2 and free["population"] > .995
    assert any(x.label == "Download recovered XYZ" for x in at.get("download_button"))


def test_synthetic_candidates_stale_results_and_exports():
    at = ready().button(key="inv_load_demo").click().run()
    at.button(key="inv_run_candidates").click().run()
    data = result(at, "candidates")
    assert len(data["rows"][0]["tied_best_ids"]) == 2
    assert {r["rank"] for r in data["rows"][:2]} == {1}
    frame = data["rows"][0]["geometry"]
    recovered = parse_geometry(xyz_text(frame), "roundtrip.xyz")[0]
    np.testing.assert_array_equal(frame.coordinates_angstrom, recovered.coordinates_angstrom)
    predicted = data["rows"][0]["prediction"]
    table = curve_table(data["q"], data["observed"], predicted)
    np.testing.assert_array_equal(table.residual_e2, predicted-data["observed"])
    at.checkbox(key="inv_pref_free_candidates").check().run()
    assert any("Inputs changed" in i.value for i in at.info)
    assert not any(x.label == "Download candidate ranking CSV" for x in at.get("download_button"))


def test_external_validation_uses_metadata_and_hides_changed_input():
    at = ready()
    at.session_state["inv_upload_observation"] = ("outside.csv", b"q_Ainv,D_e2\n1,0\n2,0\n")
    at.session_state["inv_upload_reference"] = ("ref.xyz", b"2\nexample\nBr 0 0 0\nBr 2.28 0 0\n")
    at.radio(key="inv_pref_input").set_value("External CSV").run()
    at.button(key="inv_validate_csv").click().run()
    assert result(at, "csv_input").active.reference_fingerprint
    at.button(key="inv_run_refine").click().run()
    assert result(at, "refinement")["fit"]["zero_signal"]
    at.text_input(key="inv_pref_csv_units").set_value("arb").run()
    assert not any(x.label == "Download complete analysis JSON" for x in at.get("download_button"))
    at.button(key="inv_validate_csv").click().run()
    assert any("relative electrons" in x.value for x in at.error)


def test_advanced_fits_and_assumptions():
    at = ready().button(key="inv_load_demo").click().run()
    mode(at)
    at.number_input(key="inv_pref_starts").set_value(2).run()
    at.selectbox(key="inv_pref_energy_estimand").set_value("Shared-reference contrasts").run()
    at.selectbox(key="inv_pref_energy_budget").set_value("Fixed total budget").run()
    at.button(key="inv_run_energy").click().run()
    joint = result(at, "energy")
    assert joint["provenance"]["independent_contrasts"] == 5
    assert joint["provenance"]["transformed_covariance"][0, 1] == pytest.approx(6.)
    assert joint["comparison"][0]["sigma_min"] > joint["comparison"][1]["sigma_min"]
    at.radio(key="inv_pref_advanced").set_value("Competing models").run()
    at.button(key="inv_run_competing").click().run()
    compared = result(at, "competing")
    assert len(compared["models"]) == 2 and len(compared["holdout"]) == 2
    at.radio(key="inv_pref_advanced").set_value("Model mismatch").run()
    at.checkbox(key="inv_pref_truth_electronic").check().run()
    at.button(key="inv_run_mismatch").click().run()
    mismatch = result(at, "mismatch")
    assert mismatch["truth"]["electronic_correction"]["profile"] == "gaussian"
    assert not mismatch["zero_signal"]
    at.number_input(key="inv_pref_truth_p").set_value(0.).run()
    at.button(key="inv_run_mismatch").click().run()
    assert result(at, "mismatch")["zero_signal"]


def test_editor_validation_work_limit_and_source_domain():
    at = ready().button(key="inv_load_demo").click().run()
    next(x for x in at.number_input if x.label == "Lower bound (Å)").set_value(.2)
    next(b for b in at.button if b.label == "Save parameter").click().run()
    assert at.error
    next(x for x in at.number_input if x.label == "Lower bound (Å)").set_value(-.2)
    mode(at)
    at.number_input(key="inv_pref_work").set_value(1).run()
    at.button(key="inv_run_refine").click().run()
    assert any("workload" in x.value.lower() for x in at.error)
    ref = at.session_state["inv_demo"].reference
    with pytest.raises(CalculationError, match="backscattering"):
        input_csv(("bad.csv", b"q_Ainv,delta_I_e2\n14,0\n"), ref, "Single energy",
                  (12.,), "keV", "XrayDB", "relative electrons²", "test", None)
    with pytest.raises(CalculationError, match="CSV"):
        input_csv(("bad.csv", b"q_Ainv,JUNK\n2,0\n"), ref, "Single energy",
                  (12.,), "keV", "XrayDB", "relative electrons²", "test", None)


def test_version_consistency():
    assert __version__ == "3.0.0"
    import tomllib
    assert tomllib.loads((APP.parent / "pyproject.toml").read_text())["project"]["version"] == __version__
