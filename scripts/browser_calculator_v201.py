"""Real Chromium smoke test. Start Streamlit on port 8503 before running."""
import csv
import json
import os
import re
from io import StringIO

from playwright.sync_api import expect, sync_playwright

URL = os.environ.get("ATRXL_APP_URL", "http://127.0.0.1:8503")
X_LABELS = ["Efar (keV)", "Enear (keV)", "Physical q (Å⁻¹)"]


def download(page, label):
    with page.expect_download() as pending:
        page.get_by_role("button", name=label, exact=True).click()
    return pending.value.path().read_bytes()


def set_number(page, label, value):
    field = page.get_by_label(label, exact=True)
    field.fill(str(value))
    field.press("Enter")
    expect(field).to_have_value(re.compile(rf"^{re.escape(str(value))}0*$"))


def main():
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(
            executable_path=os.environ.get("ATRXL_CHROMIUM", "/usr/bin/chromium"), headless=True
        )
        page = browser.new_page(viewport={"width": 1440, "height": 1100}, accept_downloads=True)
        errors = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(URL, wait_until="networkidle")
        expect(page.get_by_role("heading", name="A-TRXL Calculator v2.0.1")).to_be_visible()
        expect(page.get_by_text("24 eV below nominal Br K-edge", exact=True)).to_be_visible()
        expect(page.get_by_test_id("stAlert")).to_have_count(0)
        workspace = page.get_by_role("radiogroup", name="Workspace", exact=True)
        expect(workspace.get_by_text("Source Comparison", exact=True)).to_have_count(0)
        expect(page.get_by_role("checkbox", name="Enable Source Comparison")).not_to_be_checked()
        calculate = page.get_by_role("button", name="Calculate", exact=True)
        calculate.click()
        expect(page.get_by_test_id("stMetricValue").last).to_contain_text("-155.2758466592", timeout=30_000)

        page.get_by_text("Enable Source Comparison", exact=True).click()
        expect(page.get_by_role("button", name="single_point CSV")).to_have_count(0)
        page.get_by_text("Enable Energy Scan", exact=True).click()
        selector = page.get_by_test_id("stSelectbox").filter(has_text="Scan variable")
        selector.get_by_role("combobox").click()
        page.get_by_role("option", name="Both", exact=True).click()
        expect(page.get_by_label("Efar min (keV)", exact=True)).to_be_visible()
        expect(page.get_by_label("Enear max (keV)", exact=True)).to_be_visible()
        page.get_by_text("Enable q Scan", exact=True).click()
        calculate.click()
        expect(page.locator(".js-plotly-plot")).to_have_count(3, timeout=30_000)
        plots = page.locator(".js-plotly-plot").evaluate_all(
            "els => els.map(el => [el.layout.xaxis.title.text, el.data.map(trace => trace.name)])"
        )
        assert [plot[0] for plot in plots] == X_LABELS, plots
        for _, labels in plots:
            assert labels == [
                "XrayDB/Chantler 4.5.8 (primary)", "CXRO/Henke — both elements", "NIST/Chantler archived — both elements",
            ]
        for variable, prefix in [(None, "single_point"), ("Efar", "efar_scan"), ("Enear", "enear_scan"), ("q", "q_scan")]:
            payload = json.loads(download(page, f"{prefix} JSON"))
            assert payload["metadata"]["scan_variable"] == variable
            assert len({row["source"] for row in payload["results"]}) == 3
        rows = list(csv.DictReader(StringIO(download(page, "efar_scan CSV").decode("utf-8-sig"))))
        assert len(rows) == 3 * 160
        assert download(page, "Efar Scan PNG").startswith(b"\x89PNG\r\n\x1a\n")
        metadata = json.loads(download(page, "q_scan metadata"))
        assert metadata["fixed_variables"] == {"energy_far_keV": 12., "energy_near_keV": 13.45}

        page.close()
        page = browser.new_page(viewport={"width": 1440, "height": 1100}, accept_downloads=True)
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(URL, wait_until="networkidle")
        domain = page.get_by_test_id("stSelectbox").filter(has_text="Domain mode")
        domain.get_by_role("combobox").click()
        page.get_by_role("option", name="Extended", exact=True).click()
        page.get_by_text("Enable Source Comparison", exact=True).click()
        page.get_by_text("Enable Energy Scan", exact=True).click()
        set_number(page, "Enear max (keV)", "13.5")
        calculate = page.get_by_role("button", name="Calculate", exact=True)
        calculate.click()
        expect(page.get_by_text("Single-point result · ΔW", exact=True)).to_be_visible(timeout=30_000)
        expect(page.get_by_text("Br K-edge · 13.474 keV", exact=True)).to_be_visible(timeout=30_000)
        failed = json.loads(download(page, "enear_scan metadata"))
        assert set(failed["source_failures"]) == {"XrayDB", "Henke", "NIST"}

        page.get_by_role("radiogroup", name="Calculation mode").get_by_text("W", exact=True).click()
        expect(page.get_by_test_id("stSelectbox").filter(has_text="Scan variable")).to_have_count(0)
        expect(page.get_by_label("E (keV)", exact=True)).to_be_visible()
        set_number(page, "Energy max (keV)", "13.46")
        calculate.click()
        w = json.loads(download(page, "energy_scan JSON"))
        assert w["metadata"]["calculation_mode"] == "W" and w["metadata"]["scan_variable"] == "E"
        assert all("W_e2" in row and "delta_W_e2" not in row for row in w["results"])

        assert not errors, errors
        print(json.dumps({"browser": browser.version, "plots": plots, "exports": ["CSV", "JSON", "metadata", "PNG"],
                          "blocked_scan_marker_keV": 13.474, "W_energy_scan": True, "page_errors": errors},
                         ensure_ascii=False))
        browser.close()


if __name__ == "__main__":
    main()
