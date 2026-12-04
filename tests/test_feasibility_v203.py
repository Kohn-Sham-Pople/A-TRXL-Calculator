from dataclasses import replace
from pathlib import Path

import json
import numpy as np
import pytest
from streamlit.testing.v1 import AppTest

from atrxl.calculator import run_calculation
from atrxl.difference import double_difference
from atrxl.energy_profile import energy_profile, groups_by_job, is_endpoint, profile_axis
from atrxl.export import calculate, results_json
from atrxl.feasibility import HC_KEV_ANGSTROM, accessible, minimum_energy, q_max
from atrxl.geometry import make_frame
from atrxl.geometry_visualization import molecule_figure
from atrxl.molecular_results import evaluate
from atrxl.molecular_export import json_export
from atrxl.molecular_path import evaluate_path

ROOT = Path(__file__).resolve().parents[1]
PAIR = ("N", "O")
POINT = {"q_Ainv": 6.231, "energy_far_keV": .35, "energy_near_keV": .54}


def run(variable=None, bounds=(), restrict=True, point=POINT, output="ΔW", mode="Extended",
        comparisons=()):
    return run_calculation(PAIR, mode, output, point, "XrayDB", comparisons, variable=variable,
                           bounds=bounds, restrict_physical=restrict, compare=bool(comparisons))


def test_kinematics_analytical_and_boundary():
    q = 4 * np.pi * .35 / HC_KEV_ANGSTROM
    assert q_max(.35) == pytest.approx(.35474115022594)
    assert minimum_energy(q) == pytest.approx(.35)
    assert accessible(q, .35, .54)
    assert accessible(np.nextafter(q, np.inf), .35, .54)
    assert not accessible(q+1e-8, .35, .54)
    assert accessible(0, .35, .54)


def test_user_regression_on_off_and_accessible_point():
    frame, meta = run()
    assert frame.empty and "theoretical" in meta["request_error"]
    frame, meta = run(restrict=False)
    previous, _ = calculate(PAIR, 6.231, .54, .35, mode="Extended")
    assert frame.delta_W_e2.iloc[0] == previous.delta_W_e2.iloc[0]
    assert not frame.physically_accessible.iloc[0]
    assert meta["physical_feasibility"]["inaccessible_indices"] == [0]
    frame, _ = run(point={**POINT, "q_Ainv": .3})
    assert frame.physically_accessible.iloc[0]


@pytest.mark.parametrize("variable", ["Efar", "Enear", "E"])
def test_energy_scans_keep_requested_grid_and_limit(variable):
    if variable == "E":
        point = {"q_Ainv": .3, "energy_keV": .54}
    else:
        point = {**POINT, "q_Ainv": .3}
    frame, meta = run(variable, (.2, .55), point=point, output="W" if variable == "E" else "ΔW",
                      comparisons=("Henke", "NIST"))
    assert len(frame) == 480
    assert len(meta["scan_grid"]) == 160
    for _, group in frame.groupby("source"):
        physical = group.physically_accessible.to_numpy()
        np.testing.assert_array_equal(physical, np.array(meta["scan_grid"]) >= minimum_energy(.3))
        assert (group.loc[~physical, "scan_status"] == "missing").all()
    assert meta["physical_shading"][0] == .2
    row = json.loads(results_json(frame, meta))["results"][0]
    assert row["scan_issue"] and row["physically_accessible"] is False


def test_inaccessible_fixed_energy_excludes_whole_grid_and_preserves_source_checks():
    frame, meta = run("Enear", (.7, 1.5), point={**POINT, "q_Ainv": .5})
    assert frame.delta_W_e2.isna().all()
    assert meta["physical_shading"] == (.7, 1.5)
    assert meta["source_failures"]
    frame, meta = run("q", (.2, .5, .1))
    assert frame.delta_W_e2.notna().tolist() == [True, True, False, False]
    assert frame.q_Ainv.size == 4 and meta["evaluated_indices"] == [0, 1]
    frame, meta = run("q", (.5, .7, .1))
    assert frame.delta_W_e2.isna().all() and len(frame) == len(meta["scan_grid"])


def test_default_policy_and_restriction_are_independent():
    frame, meta = run(restrict=False, mode="Default")
    assert frame.empty and "Default domain" in meta["request_error"]
    frame, meta = run(restrict=False, point={"q_Ainv": .3, "energy_keV": .001}, output="W")
    assert frame.empty and "no extrapolation" in meta["source_failures"]["XrayDB"]


def geometry_examples():
    a = make_frame(["N", "O"], [[0,0,0],[1.2,0,0]], frame_index=0)
    b = make_frame(["N", "O"], [[0,0,0],[1.4,0,0]], frame_index=1)
    return a, b


def test_planar_viewer_uses_equal_finite_cartesian_axis_spans():
    frame, _ = geometry_examples()
    figure = molecule_figure(frame, (0, 1), view_radius=1.5)
    scene = figure.layout.scene
    assert scene.aspectmode == "cube"
    assert [axis.range[1]-axis.range[0] for axis in (scene.xaxis, scene.yaxis, scene.zaxis)] == [3., 3., 3.]
    assert figure.data[0].customdata == (0, 1)


@pytest.mark.parametrize("precision", ["standard", "high"])
def test_molecular_classes_and_path_use_same_physical_q(precision):
    a, b = geometry_examples()
    q = np.array([0., .3, .4, .5])
    result = evaluate(a, b, q, .54, .35, "XrayDB", "Extended", precision, True, "N", ["Henke"])
    data = result["table"]
    reference = double_difference(a, b, q[:2], .54, .35, mode="Extended", precision=precision)
    np.testing.assert_array_equal(data.D_e2.to_numpy()[:2], reference.table.D_e2)
    assert data.D_e2.isna().tolist() == [False, False, True, True]
    assert result["classes"]["Target–nonTarget"][:2] == pytest.approx(reference.table.D_e2)
    assert all(np.isnan(x) for x in result["comparisons"]["Henke"][2:])
    assert result["metadata"]["numerical_validation"]["status"] == "PASS"
    assert json.loads(json_export(data, result["metadata"]))["results"][2]["D_e2"] is None
    curves, frames, physical, _, _ = evaluate_path(a, [a, b], q, .54, .35, "XrayDB", "Extended", precision, True)
    assert physical["evaluated_indices"] == [0, 1] and frames[1]["frame_id"] == b.frame_id
    np.testing.assert_array_equal(curves[1], data.D_e2.to_numpy(dtype=float))
    whole = evaluate(a, b, q[2:], .54, .35, "XrayDB", "Extended", precision, True, "N", [])
    assert whole["metadata"]["numerical_validation"]["status"] == "Not evaluated"
    unrestricted = evaluate(a, b, q, .54, .35, "XrayDB", "Extended", precision, False, "O", [])
    assert unrestricted["table"].D_e2.notna().all()


def test_path_preserves_failed_frames():
    a, b = geometry_examples()
    bad = make_frame(["O", "N"], [[0,0,0],[1.4,0,0]], frame_index=2)
    curves, frames, *_ = evaluate_path(a, [a, bad, b], np.array([.2,.3]), .54,.35,
                                      "XrayDB","Extended","standard",True)
    assert [record["status"] for record in frames] == ["Evaluated", "Failed", "Evaluated"]
    assert np.isnan(curves[1]).all()


def profile_frames():
    a, b = geometry_examples()
    attrs = dict(source_sha256="single-job", calculation_type="Relaxed Scan", energy_unit="eV",
                 convergence_status="converged")
    return [replace(f, **attrs, energy_value=e, scan_coordinate=[c],
                    metadata={"role":"scan_endpoint", "scan_point_index":i, "scannames":["R(1,2)"]})
            for i, (f,e,c) in enumerate(zip((a,b), (3.,1.), (1.2,1.2)))]


@pytest.mark.parametrize(("unit", "per_ev"), [("Hartree", .03674932379085202), ("eV", 1.),
                                             ("kcal/mol", 23.060548867), ("kJ/mol", 96.4853364596)])
def test_profile_reference_units_and_duplicate_coordinates(unit, per_ev):
    frames = profile_frames()
    assert profile_axis(frames) == ([1.2,1.2], "Distance R(1,2) (Å)")
    relative, meta = energy_profile(frames, unit)
    assert relative == pytest.approx([2*per_ev, 0.])
    assert meta["reference_frame_id"] == frames[1].frame_id
    first, _ = energy_profile(frames, unit, "First geometry")
    assert first == pytest.approx([0.,-2*per_ev])
    selected, _ = energy_profile(frames, unit, "User-selected geometry", frames[0].frame_id)
    assert selected == pytest.approx(first)
    absolute, _ = energy_profile(frames, unit, None)
    assert absolute == pytest.approx([3*per_ev, per_ev])
    assert [f.energy_value for f in frames] == [3.,1.]


def test_profile_excludes_raw_or_incompatible_energy_and_keeps_branch_identity():
    a,b = profile_frames()
    raw = replace(b, energy_value=None, energy_unit=None, metadata={**b.metadata, "corrected_endpoint_energy_raw": -5.})
    assert energy_profile([a,raw], "eV")[0] == [0.,None]
    assert energy_profile([raw,a], "eV", "First geometry")[0] == [None,None]
    assert not is_endpoint(replace(b, convergence_status="unconverged"))
    assert energy_profile([a, replace(b,job_index=1)], "eV")[0] == [0.,None]
    assert len(groups_by_job([a,replace(b,job_index=1)])) == 2
    irc = replace(b, calculation_type="IRC", irc_direction="reverse", scan_coordinate=-.2,
                  metadata={"reaction_coordinate_unit":"sqrt(amu)·bohr", "role":"irc_endpoint"})
    assert profile_axis([irc])[0] == [-.2]
    assert len(groups_by_job([irc,replace(irc,irc_direction="forward")])) == 2


def test_gui_default_physical_limit_and_maximum_button():
    at = AppTest.from_file(str(ROOT/"app.py"),default_timeout=90).run()
    assert at.checkbox(key="atomic_restrict_physical").value
    at.selectbox(key="domain_mode").set_value("Extended").run()
    at.session_state["element_a"], at.session_state["element_b"] = PAIR
    at.number_input(key="far").set_value(.35)
    at.number_input(key="near").set_value(.54)
    at.number_input(key="q").set_value(6.231)
    at.checkbox(key="enable_q").set_value(True).run()
    assert any("0.354" in caption.value for caption in at.caption)
    at.button(key="qhi_max").click().run()
    assert at.number_input(key="qhi").value == pytest.approx(q_max(.35))
    at.button(key="calculate").click().run()
    assert any("theoretical elastic" in e.value for e in at.error)
    at.checkbox(key="atomic_restrict_physical").set_value(False).run()
    at.button(key="calculate").click().run()
    assert not at.exception and not at.error
