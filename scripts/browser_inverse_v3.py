"""Exercise the released Streamlit workflow in Chromium with public Br₂ examples."""

from csv import DictReader
from io import StringIO
import json
import os
from time import monotonic
from pathlib import Path

from playwright.sync_api import expect, sync_playwright

from browser_molecular_v203 import choose as choose_widget, download, scope, watch_reruns

ROOT = Path(__file__).resolve().parents[1]
URL = os.environ.get("ATRXL_APP_URL", "http://127.0.0.1:8512")
OUT = Path(os.environ.get("ATRXL_SCREENSHOTS", "/tmp/atrxl-v3-screenshots"))
APP_VERSION = os.environ.get("ATRXL_APP_VERSION", "3.0.0")
WORKSPACE = "Structural Recovery & Inverse Analysis"


def rerun(page, operation):
    before = len(page.atrxl_reruns)
    operation()
    deadline = monotonic() + 60
    while len(page.atrxl_reruns) == before and monotonic() < deadline:
        page.wait_for_timeout(60)
    assert len(page.atrxl_reruns) > before, "Expected a Streamlit rerun"
    page.wait_for_timeout(180)


def click_label(page, name):
    rerun(page, lambda: page.get_by_text(name, exact=True).filter(visible=True).last.click())


def click_run(page, name):
    rerun(page, lambda: page.get_by_role("button", name=name, exact=True).click())


def choose(page, key, option):
    rerun(page, lambda: choose_widget(page, key, option))


def number(page, label, value):
    field = page.get_by_label(label, exact=True).filter(visible=True).last
    field.fill(str(value))
    rerun(page, lambda: field.press("Enter"))
    assert float(field.input_value()) == float(value)


def activate(page, name):
    page.get_by_role("tab", name=name, exact=True).click()


def workspace(page, name):
    rerun(page, lambda: page.get_by_role("radiogroup", name="Workspace").get_by_text(name, exact=True).click())
    expect(page.get_by_role("heading", name=name, exact=True)).to_be_visible(timeout=30_000)


def set_text(page, label, value):
    field = page.get_by_label(label, exact=True).last
    field.fill(value)
    rerun(page, lambda: field.press("Tab"))


def upload(page, key, paths):
    rerun(page, lambda: scope(page, key).locator("input[type=file]").set_input_files(paths))


def make_mode(page):
    activate(page, "Structural model")
    page.get_by_text("Add or edit Cartesian parameter", exact=True).filter(visible=True).click()
    click_run(page, "Save parameter")
    panel = page.get_by_role("tabpanel", name="Structural model")
    expect(panel.get_by_test_id("stPlotlyChart")).to_be_visible(timeout=20_000)


def fit(page, free=False):
    activate(page, "Refinement & identifiability")
    if free:
        click_label(page, "Fit excitation fraction")
    click_run(page, "Run Refinement")
    expect(page.get_by_text("Scientific classification", exact=False).first).to_be_visible(timeout=45_000)
    expander = page.get_by_text("Export selected solution", exact=True)
    if expander.locator("xpath=ancestor::details[1]").get_attribute("open") is None:
        expander.click()
    result = json.loads(download(page, "Download complete analysis JSON"))
    assert result["fit"]["success"] is not False
    return result


def capture(page, locator, filename):
    locator.scroll_into_view_if_needed()
    page.wait_for_timeout(400)
    locator.screenshot(path=OUT / filename)


def molecular_transfer(page):
    workspace(page, "Molecular Scattering & Contrast")
    upload(page, "molecular_files", [str(ROOT / "examples/br2_reference.xyz"), str(ROOT / "examples/br2_target.xyz")])
    expect(page.get_by_role("heading", name="Scattering Conditions")).to_be_visible(timeout=35_000)
    number(page, "q step (Å⁻¹)", .16)
    page.get_by_text("Advanced settings", exact=True).click()
    choose(page, "molecular_precision", "High precision")
    click_run(page, "Calculate molecular scattering")
    expect(page.get_by_role("heading", name="Numerical Validation — PASS")).to_be_visible(timeout=60_000)
    meta = json.loads(download(page, "Molecular result JSON + metadata"))["metadata"]
    assert meta["precision"] == "high" and meta["precision_dps"] == 65
    click_run(page, "Send to Inverse Analysis")
    expect(page.get_by_role("heading", name=WORKSPACE)).to_be_visible(timeout=30_000)
    expect(page.get_by_text("Molecular handoff · high", exact=False)).to_be_visible()
    page.screenshot(path=OUT / "molecular-handoff.png")
    make_mode(page)
    known = fit(page)
    assert abs(known["fit"]["parameters"][0]-.1) < 1e-6
    fit_result = fit(page, free=True)
    assert fit_result["fit"]["diagnostics"]["rank"] == 2 and fit_result["fit"]["population"] > .995
    frame = fit_result["fit"]["all_starts"][fit_result["selected_start"]]["geometry"]
    xyz = download(page, "Download recovered XYZ").decode().splitlines()
    assert int(xyz[0]) == len(frame["elements"])
    assert [[float(v) for v in line.split()[1:]] for line in xyz[2:]] == frame["coordinates_angstrom"]
    csv = list(DictReader(StringIO(download(page, "Download observation, prediction and residual CSV").decode("utf-8-sig"))))
    original = fit_result["fit"]["all_starts"][fit_result["selected_start"]]
    assert [float(row["predicted_e2"]) for row in csv] == original["prediction"]
    assert [float(row["residual_e2"]) for row in csv] == original["residual"]
    click_label(page, "Reference and selected geometry · 3D")
    expect(page.get_by_role("tabpanel", name="Refinement & identifiability")
           .get_by_test_id("stPlotlyChart").nth(2)).to_be_visible(timeout=45_000)
    click_label(page, "Identifiability · best fit")
    diagnostics = json.loads(download(page, "Download Jacobian and SVD"))
    assert diagnostics["rank"] == 2 and len(diagnostics["singular_values"]) == 2
    panel = page.get_by_role("tabpanel", name="Refinement & identifiability")
    capture(page, panel.get_by_test_id("stPlotlyChart").first, "refinement-curves.png")
    capture(page, panel.get_by_test_id("stPlotlyChart").filter(has_text="Singular index"), "identifiability.png")


def synthetic_and_candidates(page):
    workspace(page, WORKSPACE)
    click_run(page, "Load synthetic benchmark")
    expect(page.get_by_role("heading", name="Validated observation")).to_be_visible(timeout=30_000)
    make_mode(page)
    activate(page, "Candidate search")
    click_label(page, "Fit excitation fraction")
    click_run(page, "Run candidate search")
    expect(page.get_by_text("Best-fit group", exact=False)).to_contain_text("Stretch A")
    candidate = json.loads(download(page, "Download candidate analysis JSON"))
    assert len(candidate["rows"][0]["tied_best_ids"]) == 2
    assert abs(candidate["rows"][0]["population"]-.65) < 1e-9
    upload(page, "inv_file_candidates", [str(ROOT/"examples/br2_reference.xyz"), str(ROOT/"examples/br2_target.xyz")])
    expect(page.get_by_role("combobox", name="Candidate frames")).to_be_visible()
    page.get_by_text("Explicit atom mapping and limits", exact=True).click()
    choose(page, "inv_pref_edit_mapping", "Stretch A · job 1 · frame 1 · Cartesian")
    set_text(page, "Candidate mapping · JSON index list", "[1,1]")
    click_run(page, "Run candidate search")
    expect(page.get_by_text("zero-based bijection", exact=False)).to_be_visible(timeout=15_000)


def advanced(page):
    activate(page, "Advanced analysis")
    choose(page, "inv_pref_energy_estimand", "Shared-reference contrasts")
    choose(page, "inv_pref_energy_budget", "Fixed total budget")
    click_run(page, "Run multi-energy analysis")
    expect(page.get_by_text("Minimum singular value", exact=True)).to_be_visible(timeout=45_000)
    energy = json.loads(download(page, "Download multi-energy results"))
    assert energy["provenance"]["independent_contrasts"] == 5
    assert energy["provenance"]["transformed_covariance"][0][1] == 6
    assert energy["comparison"][0]["sigma_min"] > energy["comparison"][1]["sigma_min"]
    panel = page.get_by_role("tabpanel", name="Advanced analysis")
    capture(page, panel.get_by_test_id("stPlotlyChart").first, "multi-energy-fit.png")
    choose(page, "inv_pref_energy_budget", "Declared covariance")
    set_text(page, "Raw covariance (JSON)", json.dumps([[1 for _ in range(6)] for _ in range(6)]))
    click_run(page, "Run multi-energy analysis")
    expect(page.get_by_text("require hard constraints", exact=False)).to_be_visible(timeout=15_000)

    click_label(page, "Competing models")
    click_run(page, "Compare structural models")
    expect(page.get_by_text("Alternating-q holdout", exact=True).last).to_be_visible(timeout=45_000)
    result = json.loads(download(page, "Download competing-model results"))
    assert len(result["holdout"]) == len(result["models"]) == 2
    assert result["models"][0]["model_id"] == "Full model"

    click_label(page, "Model mismatch")
    click_label(page, "Apply synthetic electronic-state correction")
    click_label(page, "Add truth-only Cartesian displacement")
    panel = page.get_by_role("tabpanel", name="Synthetic truth")
    panel.get_by_text("Add or edit Cartesian parameter", exact=True).click()
    panel.get_by_label("Parameter ID", exact=True).fill("omitted_motion")
    panel.get_by_label("Parameter name", exact=True).fill("Omitted motion")
    panel.get_by_label("Initial (Å)", exact=True).fill("0.02")
    click_run(page, "Save parameter")
    click_run(page, "Run mismatch analysis")
    expect(page.get_by_text("Maximum parameter bias (Å)", exact=True)).to_be_visible(timeout=45_000)
    mismatch = json.loads(download(page, "Download model-mismatch results"))
    assert mismatch["truth"]["electronic_correction"]["profile"] == "gaussian"
    assert mismatch["truth"]["omitted_modes"][0]["amplitude_A"] == .02
    assert mismatch["population_bias"] == .35
    number(page, "True population", 0)
    click_run(page, "Run mismatch analysis")
    expect(page.get_by_text("uninformative zero signal", exact=False)).to_be_visible(timeout=20_000)


def external(page):
    workspace(page, WORKSPACE)
    click_label(page, "External CSV")
    upload(page, "inv_file_observation", str(ROOT / "examples/inverse_br2_double_difference.csv"))
    upload(page, "inv_file_reference", str(ROOT / "examples/br2_reference.xyz"))
    click_run(page, "Validate observation")
    expect(page.get_by_role("heading", name="Validated observation")).to_be_visible(timeout=30_000)
    make_mode(page)
    checked = fit(page, free=True)
    assert abs(checked["fit"]["parameters"][0]-.1) < 1e-5
    assert abs(checked["fit"]["population"]-.65) < 1e-5
    activate(page, "Observation & reference")
    set_text(page, "Signal units", "unsupported")
    click_run(page, "Validate observation")
    expect(page.get_by_text("no normalization conversion", exact=False)).to_be_visible()
    activate(page, "Refinement & identifiability")
    expect(page.get_by_role("button", name="Run Refinement", exact=True)).to_have_count(0)


def legacy_scattering(page):
    click_run(page, "Calculate")
    atomic = json.loads(download(page, "single_point JSON"))
    assert atomic["metadata"]["calculator_version"] == APP_VERSION
    assert "delta_W_e2" in atomic["results"][0]
    assert b"delta_W_e2" in download(page, "single_point CSV")
    print("PASS atomic calculation and downloads", flush=True)

    workspace(page, "Molecular Scattering & Contrast")
    base = Path(os.environ.get("ATRXL_TEST_DATA", "/workspace/atrxl-v2-testdata"))
    upload(page, "molecular_files", str(base/"public"/"dvb_scan_revA.02.log"))
    choose(page, "molecular_target", "Scan point 5")
    number(page, "qmax (Å⁻¹)", 1.)
    number(page, "q step (Å⁻¹)", .2)
    click_run(page, "Calculate molecular scattering")
    expect(page.get_by_role("heading", name="Numerical Validation — PASS")).to_be_visible()
    molecular = json.loads(download(page, "Molecular result JSON + metadata"))
    assert any(abs(row["D_e2"]) > 0 for row in molecular["results"])
    page.get_by_text("Atomic Pair Analysis", exact=True).click()
    expect(page.get_by_text("190 of 190 pairs", exact=False)).to_be_visible()
    assert b"delta_r_A" in download(page, "Pair distance / class CSV")
    click_label(page, "Enable Path Evolution")
    click_run(page, "Calculate Path Evolution")
    expect(scope(page, "molecular_heatmap")).to_be_visible()
    path = json.loads(download(page, "Path results + frame mapping JSON"))
    assert [f["original_point_identifier"] for f in path["metadata"]["frames"]] == [
        f"Scan point {i}" for i in range(1, 14)
    ]
    assert b"missing_point_reason" in download(page, "Path results CSV")
    print("PASS Gaussian scan, pair analysis, Path Evolution and downloads", flush=True)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=os.environ.get("ATRXL_CHROMIUM", "/usr/bin/chromium"),
                                     args=["--no-sandbox", "--use-gl=angle", "--use-angle=swiftshader",
                                           "--enable-unsafe-swiftshader"])
        flows = {"legacy": (legacy_scattering,), "transfer": (molecular_transfer,), "advanced": (synthetic_and_candidates, advanced),
                 "external": (external,)}
        only = os.environ.get("ATRXL_BROWSER_FLOW")
        for steps in ([flows[only]] if only else flows.values()):
            page = browser.new_page(viewport={"width": 1440, "height": 1050}, accept_downloads=True)
            page.set_default_timeout(45_000)
            watch_reruns(page)
            errors = []
            page.on("pageerror", lambda err: errors.append(str(err)))
            page.goto(URL)
            expect(page.get_by_role("heading", name=f"A-TRXL Calculator v{APP_VERSION}")).to_be_visible()
            for workflow in steps:
                workflow(page)
                print(f"PASS {workflow.__name__}", flush=True)
            assert not errors, errors
            page.close()
        print(f"Chromium {browser.version} · inverse workflow checks passed", flush=True)


if __name__ == "__main__":
    main()
