"""Verify automatic comparison in Chromium with public or supplied CBr₄ inputs."""
import argparse
import csv
from collections import Counter
from io import StringIO
from itertools import combinations
import json
import os
from pathlib import Path

from playwright.sync_api import expect, sync_playwright

from atrxl.geometry_explorer import concise_label
from browser_inverse_v3 import WORKSPACE, activate, choose, click_label, click_run, number, rerun, upload, workspace
from browser_molecular_v203 import combo, download, scope, watch_reruns
from browser_workflow_v302 import MOLECULAR, capture, contents, irc_profile
from validate_cbr4 import geometries

ENERGIES = (12., 13., 13.4, 13.45)
EXPORT = "Download multi-energy results"


def wait_comparison(page):
    page.get_by_role("button", name="Run Multi-energy Comparison").click()
    expect(page.get_by_role("button", name=EXPORT, exact=True)).to_be_visible(timeout=300_000)
    return download(page, EXPORT)


def assert_runs(data, free):
    assert data["combination_counts"] == {"1": 4, "2": 6, "3": 4, "4": 1}
    result = data["runs"]
    expected = [list(combo) for size in range(1, 5) for combo in combinations(ENERGIES, size)]
    assert [r["energies_keV"] for r in result] == expected
    assert all(r["status"] != "failed" and r["q"] == result[0]["q"] for r in result)
    assert all(r["provenance"]["independent_contrasts"] == len(r["energies_keV"]) - 1 for r in result)
    assert all(r["reference_energy_keV"] == (min(r["energies_keV"]) if len(r["energies_keV"]) > 1 else None) for r in result)
    model = data["structure_model"]
    assert model["excitation_fraction"]["optimized"] is free
    assert "endpoint: j" in model["parameter_registry"][0]["definition"]
    assert all(run["fit"]["parameter_registry"][:-1] == model["parameter_registry"] for run in result)
    assert len(result[0]["q"]) == 604
    return Counter(run["status"] for run in result)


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
    assert set(json.loads(spectrum)["metadata"]["energies_keV"]) == set(ENERGIES)
    click_run(page, "Send to Inverse Analysis")
    expect(page.get_by_role("heading", name=WORKSPACE, exact=True)).to_be_visible()
    activate(page, "Structure Fitting")
    click_run(page, "Add displacement")
    for field, option in (("Reference atom i", "1 · Br"), ("Reference atom j", "2 · Br"), ("Moving endpoint", "j")):
        widget = page.get_by_role("combobox", name=field, exact=True)
        if widget.input_value() != option:
            widget.click()
            rerun(page, lambda: page.get_by_role("option", name=option, exact=True).last.click())
    number(page, "Minimum displacement (Å)", -1)
    number(page, "Maximum displacement (Å)", 2)
    page.get_by_text("Advanced optimizer settings", exact=True).click()
    number(page, "Multistarts", 2)

    panel = scope(page, "inv_energy_controls")
    assert panel.get_by_role("combobox").count() == 2
    for label in ("Photon energies to compare", "Number of energies to compare"):
        expect(panel.get_by_role("combobox", name=label, exact=True)).to_be_visible()
    for label in ("Measurement budget", "Shared reference energy", "Total measurement proxy",
                  "Advanced measurement settings", "Observable for two or more energies",
                  "Equal precision per energy", "Fixed total budget"):
        expect(page.get_by_text(label, exact=True)).to_have_count(0)
    expect(scope(page, "inv_energy_model").get_by_text("Current structural fitting model")).to_be_visible()
    expect(panel.get_by_text("Total configurations · 15")).to_be_visible()
    capture(page, panel, out / "comparison-inputs.png")
    print("PASS actual Molecular transfer, live model summary, two inputs and automatic 4/6/4/1 counts", flush=True)

    fixed = json.loads(wait_comparison(page))
    print("PASS fixed p ·", dict(assert_runs(fixed, False)), flush=True)
    click_label(page, "Fit excitation fraction")
    expect(page.get_by_role("button", name=EXPORT, exact=True)).to_have_count(0)
    free_bytes = wait_comparison(page)
    free = json.loads(free_bytes)
    print("PASS free p ·", dict(assert_runs(free, True)), flush=True)
    rows = list(csv.DictReader(StringIO(download(page, "Download multi-energy summary CSV").decode("utf-8-sig"))))
    assert len(rows) == 15 and Counter(row["Energy count"] for row in rows) == {"1": 4, "2": 6, "3": 4, "4": 1}
    capture(page, page.get_by_text("2E · 6 combinations", exact=True), out / "comparison-results.png")
    choose(page, "inv_pref_energy_inspect", "4E · 12, 13, 13.4, 13.45 keV")
    details = page.get_by_text("Comparison covariance and identifiability", exact=True)
    rerun(page, details.click)
    expect(page.get_by_text("Internal reference · 12 keV", exact=True)).to_be_visible()
    expect(page.get_by_role("button", name="Download Jacobian and SVD", exact=True)).to_be_visible()
    assert download(page, "Download Jacobian and SVD")
    capture(page, details, out / "comparison-diagnostics.png")
    workspace(page, MOLECULAR)
    assert download(page, "Download energy-resolved JSON") == spectrum
    workspace(page, WORKSPACE)
    expect(page.get_by_role("tab", name="Structure Fitting")).to_have_attribute("aria-selected", "true")
    assert download(page, EXPORT) == free_bytes
    number(page, "Maximum displacement (Å)", 1.9)
    expect(page.get_by_role("button", name=EXPORT, exact=True)).to_have_count(0)
    print("PASS all combinations exported, per-fit SVD available, state preserved and edited model invalidates results", flush=True)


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
        page.goto(os.environ.get("ATRXL_APP_URL", "http://127.0.0.1:8527"))
        expect(page.get_by_role("heading", name="A-TRXL Calculator v3.0.3")).to_be_visible(timeout=60_000)
        if args.irc:
            irc_profile(page, args.irc)
        else:
            workflow(page, args.gaussian, out)
        assert not errors, errors
        print(f"Chromium {browser.version} · validation complete", flush=True)
