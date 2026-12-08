"""Run the hotfix workflows in Chromium against baseline and v3.0.1 servers."""
import json
import os
from pathlib import Path

from playwright.sync_api import expect, sync_playwright

from browser_inverse_v3 import (
    ROOT, WORKSPACE, activate, choose, click_label, click_run, fit, make_mode, number, rerun, upload, workspace,
)
from browser_molecular_v203 import click_geometry, combo, download, scope, watch_reruns

ATOMIC = "Atomic Scattering & Contrast"
MOLECULAR = "Molecular Scattering & Contrast"
ATOMIC_EXPORTS = ("single_point JSON", "enear_scan CSV", "q_scan JSON", "q Scan PNG")
MOLECULAR_EXPORTS = ("Molecular result JSON + metadata", "Path results + frame mapping JSON")
RESULT_EXPORT = "Download complete analysis JSON"


def click_workspace(page, label):
    rerun(page, lambda: page.get_by_role("radiogroup", name="Workspace").get_by_text(label, exact=True).click())


def exports(page, names):
    return [download(page, name) for name in names]


def atomic_inputs(page, scans=False):
    element = page.get_by_role("combobox", name="Element A", exact=True)
    element.fill("O")
    rerun(page, lambda: element.press("Enter"))
    choose(page, "data_source", "CXRO/Henke — both elements")
    number(page, "Physical q (Å⁻¹)", 3)
    number(page, "Enear (keV)", 13.4)
    number(page, "Efar (keV)", 12.1)
    if scans:
        click_label(page, "Enable Energy Scan")
        click_label(page, "Enable q Scan")
        number(page, "qmax (Å⁻¹)", 2)
        number(page, "q step (Å⁻¹)", .2)
    click_run(page, "Calculate")


def atomic_baseline(page, out):
    atomic_inputs(page)
    workspace(page, MOLECULAR)
    workspace(page, ATOMIC)
    assert float(page.get_by_label("Physical q (Å⁻¹)", exact=True).input_value()) == 4
    expect(page.get_by_role("button", name="single_point JSON", exact=True)).to_have_count(0)
    page.screenshot(path=out / "before-atomic-return.png")
    print("PASS baseline reproduces Atomic input and result loss on navigation", flush=True)


def repeated_navigation(page, browser, out):
    atomic_inputs(page, scans=True)
    atomic = exports(page, ATOMIC_EXPORTS)
    files = ROOT / "examples"
    trajectory = (files / "br2_reference.xyz").read_bytes() + (files / "br2_target.xyz").read_bytes()
    workspace(page, MOLECULAR)
    upload(page, "molecular_files", {"name": "public-br2-path.xyz", "mimeType": "chemical/x-xyz", "buffer": trajectory})
    expect(page.get_by_text("public-br2-path.xyz · 2 structures", exact=False)).to_be_visible()
    page.get_by_text("Advanced settings", exact=True).click()
    choose(page, "molecular_precision", "High precision")
    number(page, "qmax (Å⁻¹)", 2)
    number(page, "q step (Å⁻¹)", .2)
    click_label(page, "Enable Path Evolution")
    click_run(page, "Calculate molecular scattering")
    click_run(page, "Calculate Path Evolution")
    molecular = exports(page, MOLECULAR_EXPORTS)
    click_run(page, "Send to Inverse Analysis")
    expect(page.get_by_role("heading", name=WORKSPACE, exact=True)).to_be_visible()
    make_mode(page)
    fit(page)
    recovered = download(page, "Download recovered XYZ")
    refit = download(page, RESULT_EXPORT)
    click_label(page, "Identifiability · best fit")
    svd = download(page, "Download Jacobian and SVD")

    for iteration in range(1, 4):
        for label in (ATOMIC, MOLECULAR, WORKSPACE, "Home", "About / Scientific Notes", ATOMIC, MOLECULAR, WORKSPACE):
            click_workspace(page, label)
            if label == ATOMIC:
                expect(page.get_by_role("combobox", name="Element A", exact=True)).to_have_value("O")
                assert float(page.get_by_label("Physical q (Å⁻¹)", exact=True).input_value()) == 3
                assert exports(page, ATOMIC_EXPORTS)[:3] == atomic[:3]
                assert download(page, ATOMIC_EXPORTS[3]).startswith(b"\x89PNG")
            elif label == MOLECULAR:
                expect(page.get_by_text("public-br2-path.xyz · 2 structures", exact=False)).to_be_visible()
                assert exports(page, MOLECULAR_EXPORTS) == molecular
            elif label == WORKSPACE:
                expect(page.get_by_role("tab", name="Refinement & identifiability")).to_have_attribute("aria-selected", "true")
                expect(page.get_by_role("button", name="Download Jacobian and SVD")).to_be_visible()
                assert download(page, RESULT_EXPORT) == refit
                assert download(page, "Download recovered XYZ") == recovered
                assert download(page, "Download Jacobian and SVD") == svd
        print(f"PASS navigation cycle {iteration}: configuration and scientific exports restored", flush=True)

    isolated = browser.new_page(viewport={"width": 1440, "height": 1050})
    watch_reruns(isolated)
    isolated.goto(page.url)
    workspace(isolated, MOLECULAR)
    expect(isolated.get_by_text("public-br2-path.xyz", exact=False)).to_have_count(0)
    expect(isolated.get_by_role("button", name="Calculate molecular scattering", exact=True)).to_have_count(0)
    isolated.close()
    print("PASS separate browser context has no retained molecular uploads or results", flush=True)

    workspace(page, ATOMIC)
    page.screenshot(path=out / "after-atomic-return.png")
    click_run(page, "Reset Atomic Workspace")
    expect(page.get_by_role("button", name="single_point JSON", exact=True)).to_have_count(0)
    expect(page.get_by_role("combobox", name="Element A", exact=True)).to_have_value("Br")
    workspace(page, MOLECULAR)
    expect(scope(page, "molecular_heatmap")).to_be_visible()
    scope(page, "molecular_heatmap").screenshot(path=out / "after-molecular-path-return.png")
    number(page, "Molecular Enear (keV)", 13.4)
    expect(page.get_by_role("button", name=MOLECULAR_EXPORTS[0], exact=True)).to_have_count(0)
    expect(page.get_by_role("button", name=MOLECULAR_EXPORTS[1], exact=True)).to_have_count(0)
    number(page, "Molecular Enear (keV)", 13.45)
    assert exports(page, MOLECULAR_EXPORTS) == molecular
    click_run(page, "Remove public-br2-path.xyz")
    expect(page.get_by_role("button", name="Calculate molecular scattering", exact=True)).to_have_count(0)
    workspace(page, WORKSPACE)
    assert download(page, RESULT_EXPORT) == refit
    workspace(page, MOLECULAR)
    expect(page.get_by_text("public-br2-path.xyz", exact=False)).to_have_count(0)
    print("PASS scoped reset, file removal, scientific invalidation and shared transfer isolation", flush=True)


def attached_irc(page, out, fixture, baseline):
    workspace(page, MOLECULAR)
    upload(page, "molecular_files", str(fixture))
    expect(page.get_by_role("heading", name="Potential Energy Profile")).to_be_visible(timeout=60_000)
    if baseline:
        expect(page.get_by_text("No verified energy profile", exact=False)).to_be_visible()
        page.screenshot(path=out / "private-before-irc.png")
        print("PASS baseline reproduces missing IRC potential energy profile", flush=True)
        return
    choose(page, "molecular_profile_unit", "Hartree")
    choose(page, "molecular_profile_reference", "Transition state (TS)")
    graph = scope(page, "molecular_energy_panel").locator(".js-plotly-plot").last
    expect(graph).to_be_visible()
    rerun(page, lambda: page.get_by_role("radiogroup", name="Select structure").get_by_text("Pump-on (Target)", exact=True).click())
    target = click_geometry(page, 4, "ON")
    expect(combo(page, "molecular_target")).to_have_value("IRC point 5 · forward")
    expect(scope(page, "molecular_on_3d").locator(".js-plotly-plot")).to_be_visible()
    page.get_by_text("Energy profile exports", exact=True).click()
    profile = json.loads(download(page, "Energy profile JSON"))
    rows = profile["results"]
    assert len(rows) == 68 and all(row["energy"] == row["ts_relative_hartree"] for row in rows)
    assert rows[4]["frame_id"] == target
    graph.screenshot(path=out / "private-after-irc.png")
    click_label(page, "Absolute")
    absolute = json.loads(download(page, "Energy profile JSON"))["results"]
    assert all(row["energy"] == row["absolute_hartree"] for row in absolute)
    print("PASS actual IRC upload: 68 TS-relative and absolute points and clickable Cartesian geometry", flush=True)


def main():
    out = Path(os.environ["ATRXL_SCREENSHOTS"])
    out.mkdir(parents=True, exist_ok=True)
    baseline = os.environ.get("ATRXL_BROWSER_BASELINE") == "1"
    fixture = os.environ.get("ATRXL_V301_IRC")
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=os.environ.get("ATRXL_CHROMIUM", "/usr/bin/chromium"),
                                     args=["--no-sandbox", "--use-gl=angle", "--use-angle=swiftshader",
                                           "--enable-unsafe-swiftshader"])
        page = browser.new_page(viewport={"width": 1440, "height": 1050}, accept_downloads=True)
        watch_reruns(page)
        page.set_default_timeout(45_000)
        errors = []
        page.on("pageerror", lambda err: errors.append(str(err)))
        page.goto(os.environ["ATRXL_APP_URL"])
        expect(page.get_by_role("heading", name=f"A-TRXL Calculator v3.0.{0 if baseline else 1}")).to_be_visible(timeout=45_000)
        if fixture:
            attached_irc(page, out, Path(fixture), baseline)
        elif baseline:
            atomic_baseline(page, out)
        else:
            repeated_navigation(page, browser, out)
        assert not errors, errors
        print(f"Chromium {browser.version} · workflow completed", flush=True)


if __name__ == "__main__":
    main()
