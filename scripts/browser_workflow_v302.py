"""Chromium validation of the v3.0.2 workflow with public or supplied files."""
import argparse
import json
import os
from pathlib import Path

from playwright.sync_api import expect, sync_playwright

from atrxl.geometry_explorer import concise_label
from atrxl.inverse_ui_results import xyz_text
from browser_inverse_v3 import WORKSPACE, activate, choose, click_label, click_run, number, rerun, upload, workspace
from browser_molecular_v203 import combo, download, scope, watch_reruns
from validate_cbr4 import geometries

MOLECULAR = "Molecular Scattering & Contrast"
ATOMIC = "Atomic Scattering & Contrast"
COMPARE = "Download multi-energy results"
ANALYSIS = "Download complete analysis JSON"


def contents(name, frame):
    return {"name": name, "mimeType": "chemical/x-xyz", "buffer": xyz_text(frame).encode()}


def capture(page, locator, path):
    locator.evaluate("el => el.scrollIntoView({block:'center'})")
    page.screenshot(path=path)


def check_clean_navigation(page):
    observations = page.get_by_role("radiogroup", name="Observation source")
    assert observations.locator("input").count() == 2
    for name in ("Synthetic Benchmark", "Model Mismatch", "Competing Models", "Br-source sensitivity"):
        expect(page.get_by_text(name, exact=True)).to_have_count(0)
    assert page.get_by_role("tab").all_text_contents() == [
        "Observation & Reference", "Candidate Search", "Structure Fitting",
    ]


def workflow(page, files, out):
    ref, target = geometries(files)
    uploads = [str(p) for p in files] if files else [
        contents("public-cbr4-reference.xyz", ref), contents("public-cbr4-displacement.xyz", target),
    ]
    workspace(page, MOLECULAR)
    upload(page, "molecular_files", uploads)
    expect(page.get_by_role("heading", name="Scattering Conditions")).to_be_visible()
    labels = ([concise_label(frame, file=True) for frame in (ref, target)] if files else
              [f"Structure 1 · public-cbr4-{name}.xyz / Job 1" for name in ("reference", "displacement")])
    for key, label in zip(("molecular_ref", "molecular_target"), labels):
        if combo(page, key).input_value() != label:
            choose(page, key, label)
    number(page, "qmin (Å⁻¹)", .1)
    number(page, "qmax (Å⁻¹)", 12.16)
    extra = page.get_by_label("Additional photon energies (keV)", exact=True)
    extra.fill("13.00, 13.40")
    rerun(page, lambda: extra.press("Enter"))
    click_run(page, "Calculate molecular scattering")
    spectrum = download(page, "Download energy-resolved JSON")
    assert set(json.loads(spectrum)["metadata"]["energies_keV"]) == {12., 13., 13.4, 13.45}
    click_run(page, "Send to Inverse Analysis")
    expect(page.get_by_role("heading", name=WORKSPACE, exact=True)).to_be_visible()
    check_clean_navigation(page)
    print("PASS four evaluated energies, Molecular-to-Inverse handoff and streamlined navigation", flush=True)

    activate(page, "Candidate Search")
    upload(page, "inv_file_candidates", uploads)
    click_label(page, "Fit excitation fraction")
    click_run(page, "Run Candidate Search")
    candidates = json.loads(download(page, "Download candidate analysis JSON"))
    assert candidates["rows"][0]["rank"] == 1
    assert candidates["rows"][0]["population"] > .99
    assert download(page, "Download candidate XYZ").splitlines()[0] == b"5"
    capture(page, page.get_by_role("button", name="Download candidate XYZ"), out / "candidate-search.png")
    print("PASS free-p candidate search and XYZ export before defining a structural model", flush=True)

    activate(page, "Structure Fitting")
    expect(page.get_by_role("button", name="Run Structure Fitting", exact=True)).to_be_disabled()
    click_run(page, "Add displacement")
    expect(page.get_by_role("combobox", name="Displacement type", exact=True)).to_have_value("Pair Distance Displacement")
    click_label(page, "Fix displacement")
    expect(page.get_by_label("Fixed displacement value (Å)", exact=True)).to_be_visible()
    expect(page.get_by_label("Minimum displacement (Å)", exact=True)).to_have_count(0)
    click_label(page, "Optimize displacement")
    for label, option in (("Reference atom i", "1 · Br"), ("Reference atom j", "2 · Br"), ("Moving endpoint", "j")):
        widget = page.get_by_role("combobox", name=label, exact=True)
        if widget.input_value() != option:
            widget.click()
            rerun(page, lambda: page.get_by_role("option", name=option, exact=True).last.click())
    number(page, "Minimum displacement (Å)", -1)
    number(page, "Maximum displacement (Å)", 2)
    click_run(page, "Run Structure Fitting")
    fixed = json.loads(download(page, ANALYSIS))["fit"]
    assert fixed["success"] and fixed["diagnostics"]["rank"] == 1
    click_label(page, "Fit excitation fraction")
    page.get_by_text("Advanced optimizer settings", exact=True).click()
    number(page, "Population scale", .2)
    starts = 9 if files else 2
    if not files:
        number(page, "Multistarts", starts)
    diagnostics = json.loads(download(page, "Download runtime diagnostics"))
    assert diagnostics["float64"]["type"] == "float64" and diagnostics["float64"]["itemsize"] == 8
    print("Streamlit numerical runtime", json.dumps(diagnostics), flush=True)
    click_run(page, "Run Structure Fitting")
    fitting = download(page, ANALYSIS)
    free = json.loads(fitting)["fit"]
    assert free["success"] and free["diagnostics"]["rank"] == 2 and len(free["all_starts"]) == starts
    assert download(page, "Download recovered XYZ").splitlines()[0] == b"5"
    capture(page, page.get_by_role("button", name="Run Structure Fitting", exact=True), out / "structure-fitting.png")
    print("PASS live pair definition, fixed-displacement controls, fixed/free-p fitting and diagnostic export", flush=True)

    page.get_by_role("button", name="Run Multi-energy Comparison", exact=True).click()
    expect(page.get_by_role("button", name=COMPARE, exact=True)).to_be_visible(timeout=180_000)
    comparison = download(page, COMPARE)
    fits = json.loads(comparison)["runs"]
    assert [len(run["energies_keV"]) for run in fits] == [1, 2, 3, 4]
    assert [run["provenance"]["independent_contrasts"] for run in fits] == [0, 1, 2, 3]
    assert all(run["fit"]["success"] and run["q"] == fits[0]["q"] for run in fits)
    capture(page, page.get_by_role("button", name="Run Multi-energy Comparison"), out / "multi-energy-comparison.png")
    workspace(page, MOLECULAR)
    assert download(page, "Download energy-resolved JSON") == spectrum
    workspace(page, ATOMIC)
    workspace(page, WORKSPACE)
    expect(page.get_by_role("tab", name="Structure Fitting")).to_have_attribute("aria-selected", "true")
    assert download(page, ANALYSIS) == fitting and download(page, COMPARE) == comparison
    number(page, "Maximum displacement (Å)", 1.9)
    expect(page.get_by_role("button", name=ANALYSIS, exact=True)).to_have_count(0)
    expect(page.get_by_role("button", name=COMPARE, exact=True)).to_have_count(0)
    print("PASS 1E/2E/3E/4E fits on a common grid, persisted results and input-change invalidation", flush=True)


def irc_profile(page, file):
    workspace(page, MOLECULAR)
    upload(page, "molecular_files", str(file))
    choose(page, "molecular_profile_reference", "Transition state (TS)")
    graph = scope(page, "molecular_energy_panel").locator(".js-plotly-plot")
    expect(graph).to_be_visible()
    choose(page, "molecular_target", "IRC point 5 · forward")
    target = combo(page, "molecular_target").input_value()
    workspace(page, WORKSPACE)
    workspace(page, MOLECULAR)
    expect(graph).to_be_visible()
    assert combo(page, "molecular_target").input_value() == target
    assert combo(page, "molecular_profile_reference").input_value() == "Transition state (TS)"
    print("PASS existing IRC profile and selected Cartesian frame survive workspace navigation", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--gaussian", nargs=2, type=Path)
    parser.add_argument("--irc", type=Path)
    args = parser.parse_args()
    out = Path(os.environ["ATRXL_SCREENSHOTS"])
    out.mkdir(parents=True, exist_ok=True)
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=os.environ.get("ATRXL_CHROMIUM", "/usr/bin/chromium"),
                                     args=["--no-sandbox", "--use-gl=angle", "--use-angle=swiftshader",
                                           "--enable-unsafe-swiftshader"])
        page = browser.new_page(viewport={"width": 1440, "height": 1050}, accept_downloads=True)
        page.set_default_timeout(45_000)
        errors = []
        page.on("pageerror", lambda err: errors.append(str(err)))
        watch_reruns(page)
        page.goto(os.environ.get("ATRXL_APP_URL", "http://127.0.0.1:8524"))
        expect(page.get_by_role("heading", name="A-TRXL Calculator v3.0.2")).to_be_visible(timeout=60_000)
        if args.irc:
            irc_profile(page, args.irc)
        else:
            workflow(page, args.gaussian, out)
        assert not errors, errors
        print(f"Chromium {browser.version} · validation complete", flush=True)
