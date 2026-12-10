"""Integration checks for the Phase 3 Streamlit entry points and data handoff."""

import numpy as np
from pathlib import Path
import pytest

from streamlit.testing.v1 import AppTest

from atrxl import __version__
from atrxl.gaussian_parser import parse_geometry
from atrxl.geometry import make_frame
from atrxl.inverse_app import demo_candidates
from atrxl.inverse_session import INVERSE_PAGE, TRANSFER
from atrxl.inverse_ui_inputs import PAIR, build_mode, input_csv, synthetic_run
from atrxl.inverse_ui_results import curve_table, xyz_text
from atrxl.validation import CalculationError

APP = Path(__file__).resolve().parents[1] / "app.py"


def ready():
    at = AppTest.from_file(str(APP), default_timeout=120).run()
    at.sidebar.radio(key="page").set_value(INVERSE_PAGE).run()
    assert not at.exception and any(h.value == INVERSE_PAGE for h in at.header)
    return at


def mode(at):
    at.button(key="inv_add_motion").click().run()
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


def uploaded_benchmark(dataset):
    at = ready()
    at.session_state["inv_upload_reference"] = ("reference.xyz", xyz_text(dataset.reference).encode())
    lines = ["q_Ainv,D_e2", *(f"{q:.17g},{y:.17g}" for q, y in zip(dataset.active.q, dataset.active.y))]
    at.session_state["inv_upload_observation"] = ("observed.csv", "\n".join(lines).encode())
    at.radio(key="inv_pref_input").set_value("External CSV").run()
    at.button(key="inv_validate_csv").click().run()
    return at


def test_synthetic_candidates_stale_results_and_exports():
    dataset = synthetic_run()
    at = uploaded_benchmark(dataset)
    at.session_state["inv_upload_candidates"] = tuple((f"{f.source_file}.xyz", xyz_text(f).encode())
                                                       for f in demo_candidates(dataset.reference))
    at.run()
    at.number_input(key="inv_pref_p_candidates").set_value(.65).run()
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
    mode(at)
    at.button(key="inv_run_refine").click().run()
    assert result(at, "refinement")["fit"]["zero_signal"]
    at.text_input(key="inv_pref_csv_units").set_value("arb").run()
    assert not any(x.label == "Download complete analysis JSON" for x in at.get("download_button"))
    at.button(key="inv_validate_csv").click().run()
    assert any("relative electrons" in x.value for x in at.error)


def test_six_energy_handoff_and_comparison():
    ref = make_frame(("Br", "Br"), [[-1.14, 0, 0], [1.14, 0, 0]], name="Pump-off")
    target = make_frame(ref.elements, [[-1.19, 0, 0], [1.19, 0, 0]], name="Pump-on")
    at = AppTest.from_file(str(APP), default_timeout=120)
    at.session_state["molecular_test_frames"] = [ref, target]
    at.run().sidebar.radio(key="page").set_value("Molecular Scattering & Contrast").run()
    at.text_input(key="molecular_extra_energies").set_value("12.4, 12.8, 13.0, 13.4")
    at.number_input(key="molecular_qstep").set_value(.2)
    at.button(key="molecular_calculate").click().run()
    assert not at.exception and not at.error
    assert any(x.label == "Download energy-resolved JSON" for x in at.get("download_button"))
    saved = at.session_state["molecular_result"]["energy_series"]
    at.button(key="molecular_send_inverse").click().run()
    transfer = at.session_state[TRANSFER]
    assert len(transfer[3].energies) == 6 and "target" not in transfer[2]
    assert transfer[2]["source_provenance"]["source"] == "XrayDB"
    np.testing.assert_array_equal(saved.signals, transfer[3].values)
    assert at.radio(key="inv_pref_input").options == ["Molecular Workspace", "External CSV"]
    assert [tab.label for tab in at.tabs] == ["Observation & Reference", "Candidate Search", "Structure Fitting"]
    mode(at)
    at.number_input(key="inv_pref_starts").set_value(2)
    assert at.multiselect(key="inv_pref_compare_sizes").value == list(range(1, 7))
    assert [widget.label for widget in at.multiselect if str(widget.key).startswith("inv_pref_compare_")] == [
        "Photon energies to compare", "Number of energies to compare",
    ]
    at.button(key="inv_run_energy").click().run()
    value = result(at, "energy")
    fits = value["runs"]
    assert value["combination_counts"] == {1: 6, 2: 15, 3: 20, 4: 15, 5: 6, 6: 1}
    assert len({run["energies_keV"] for run in fits}) == len(fits) == 63
    assert all(run["provenance"]["independent_contrasts"] == len(run["energies_keV"]) - 1 for run in fits)
    np.testing.assert_allclose([run["fit"]["parameters"][0] for run in fits], .1, rtol=0, atol=1e-6)
    for run in fits:
        n = len(run["energies_keV"])
        np.testing.assert_array_equal(run["provenance"]["raw_covariance"], np.eye(n))
        assert run["reference_energy_keV"] == (min(run["energies_keV"]) if n > 1 else None)
        assert np.array_equal(run["q"], fits[0]["q"])
    assert fits[-1]["provenance"]["transformed_covariance"][0, 1] == pytest.approx(1.)
    assert {x.label for x in at.get("download_button")} >= {
        "Download multi-energy summary CSV", "Download multi-energy results",
    }

    at.multiselect(key="inv_pref_compare_photons").set_value([13.45, 12., 13.4]).run()
    assert len(at.multiselect(key="inv_pref_compare_sizes").options) == 3
    at.multiselect(key="inv_pref_compare_sizes").set_value([3, 1]).run()
    assert not any(x.label == "Download multi-energy results" for x in at.get("download_button"))
    at.button(key="inv_run_energy").click().run()
    assert [run["energies_keV"] for run in result(at, "energy")["runs"]] == [
        (12.,), (13.4,), (13.45,), (12., 13.4, 13.45),
    ]

    prefix = f"inv_edit_{ref.fingerprint[:12]}_motion_1"
    at.selectbox(key=f"{prefix}_move").set_value("j")
    at.number_input(key=f"{prefix}_initial").set_value(.03)
    at.number_input(key=f"{prefix}_lower").set_value(-.17)
    at.number_input(key=f"{prefix}_upper").set_value(.23)
    at.checkbox(key="inv_pref_free_fit").check().run()
    at.number_input(key="inv_pref_p_fit").set_value(.65)
    at.number_input(key="inv_pref_starts").set_value(3).run()
    assert not any(x.label == "Download multi-energy results" for x in at.get("download_button"))
    summary = next(t.value for t in at.dataframe if "Displacement definition" in t.value)
    assert "endpoint: j" in summary.iloc[0]["Displacement definition"]
    assert summary.iloc[0]["Initial or fixed (Å)"] == .03
    assert tuple(summary.iloc[0][["Minimum (Å)", "Maximum (Å)"]]) == (-.17, .23)
    at.radio(key=f"{prefix}_behavior").set_value("Fix displacement").run()
    at.number_input(key=f"{prefix}_fixed_value").set_value(.1)
    at.multiselect(key="inv_pref_compare_sizes").set_value([3]).run()
    at.button(key="inv_run_energy").click().run()
    fixed = result(at, "energy")
    registry = fixed["structure_model"]["parameter_registry"]
    assert registry[0]["fixed"] and registry[0]["initial"] == .1
    assert fixed["structure_model"]["excitation_fraction"]["optimized"]
    assert fixed["structure_model"]["excitation_fraction"]["initial_or_fixed"] == .65
    assert len(fixed["multistart_initial_guesses"]) == 3
    assert fixed["runs"][0]["fit"]["parameter_registry"][:-1] == registry

    at.selectbox(key=f"{prefix}_kind").set_value("Atomic displacement").run()
    assert not any(x.label == "Download multi-energy results" for x in at.get("download_button"))
    summary = next(t.value for t in at.dataframe if "Displacement definition" in t.value)
    assert summary.iloc[0]["Affected atoms"] == "0 · Br"


def test_editor_validation_work_limit_and_source_domain():
    at = uploaded_benchmark(synthetic_run())
    assert at.button(key="inv_run_refine").disabled
    mode(at)
    next(x for x in at.number_input if x.label == "Minimum displacement (Å)").set_value(.2).run()
    assert at.button(key="inv_run_refine").disabled and at.warning
    next(x for x in at.number_input if x.label == "Minimum displacement (Å)").set_value(-.2).run()
    at.radio(key="inv_edit_" + at.session_state["inv_result_csv_input"][1].reference.fingerprint[:12] + "_motion_1_behavior").set_value("Fix displacement").run()
    assert any(x.label == "Fixed displacement value (Å)" for x in at.number_input)
    assert not any(x.label.startswith(("Minimum displacement", "Parameter scale")) for x in at.number_input)
    at.number_input(key="inv_pref_work").set_value(1).run()
    at.button(key="inv_run_refine").click().run()
    assert any("workload" in x.value.lower() for x in at.error)
    ref = at.session_state["inv_result_csv_input"][1].reference
    with pytest.raises(CalculationError, match="backscattering"):
        input_csv(("bad.csv", b"q_Ainv,delta_I_e2\n14,0\n"), ref, "Single energy",
                  (12.,), "keV", "XrayDB", "relative electrons²", "test", None)
    with pytest.raises(CalculationError, match="CSV"):
        input_csv(("bad.csv", b"q_Ainv,JUNK\n2,0\n"), ref, "Single energy",
                  (12.,), "keV", "XrayDB", "relative electrons²", "test", None)


def test_energy_resolved_csv_remains_available_for_comparison():
    at = ready()
    data = synthetic_run()
    at.session_state["inv_upload_reference"] = ("reference.xyz", xyz_text(data.reference).encode())
    rows = ["q_Ainv,delta_I_1_e2,delta_I_2_e2"]
    rows.extend(f"{q:.17g},{a:.17g},{b:.17g}" for q, a, b in zip(data.q, data.values[0], data.values[-1]))
    at.session_state["inv_upload_observation"] = ("raw.csv", "\n".join(rows).encode())
    at.radio(key="inv_pref_input").set_value("External CSV").run()
    at.selectbox(key="inv_pref_csv_kind").set_value("Raw multi-energy ΔI").run()
    at.text_input(key="inv_pref_csv_energies").set_value("12, 13.45")
    at.button(key="inv_validate_csv").click().run()
    assert at.selectbox(key="inv_pref_csv_curve").options == ["Single-energy ΔI · 12 keV", "Single-energy ΔI · 13.45 keV"]
    assert at.multiselect(key="inv_pref_compare_photons").value == [12., 13.45]


def test_version_consistency():
    assert __version__ == "3.0.3"
    import tomllib
    assert tomllib.loads((APP.parent / "pyproject.toml").read_text())["project"]["version"] == __version__


@pytest.mark.parametrize("move", ["i", "j", "both"])
def test_pair_displacement_preserves_legacy_geometry_signal_and_jacobian(move):
    from atrxl.inverse import InverseForward, StructuralModel

    data = synthetic_run()
    forward = InverseForward(data.active, data.reference)
    models = [StructuralModel(data.reference, [build_mode(data.reference, {
        "name": "distance", "id": "test", "type": kind, "atoms": [0, 1], "move": move,
        "initial": 0., "lower": -.2, "upper": .2, "scale": .1, "fixed": False,
    })]) for kind in (PAIR, "bond_stretch", "nonbonded_distance")]
    for model in models[1:]:
        np.testing.assert_array_equal(model.geometry([.1]).coordinates_angstrom,
                                      models[0].geometry([.1]).coordinates_angstrom)
        np.testing.assert_array_equal(forward.predict(model.geometry([.1])), forward.predict(models[0].geometry([.1])))
        np.testing.assert_array_equal(forward.jacobian(model, [.1]), forward.jacobian(models[0], [.1]))
