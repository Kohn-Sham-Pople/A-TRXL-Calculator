"""Run real Chromium keyboard and scan checks against an already-running app."""
import csv
from io import StringIO
import json
import os
import re

from playwright.sync_api import expect, sync_playwright

URL = os.environ.get("ATRXL_APP_URL", "http://127.0.0.1:8504")
APP_VERSION = os.environ.get("ATRXL_APP_VERSION", "2.0.2")


def new_page(browser, errors):
    page = browser.new_page(viewport={"width": 1440, "height": 1050}, accept_downloads=True)
    page.on("pageerror", lambda error: errors.append(str(error)))
    page.goto(URL, wait_until="networkidle")
    expect(page.get_by_role("heading", name=f"A-TRXL Calculator v{APP_VERSION}")).to_be_visible()
    return page


def type_symbol(field, symbol, key):
    field.focus()
    field.press("Control+a")
    if symbol:
        field.press_sequentially(symbol)
    else:
        field.press("Backspace")
    field.press(key)


def element(page, name):
    return page.get_by_role("combobox", name=f"Element {name}", exact=True)


def expect_edge(page, symbol):
    expect(page.get_by_text(f"{symbol} nominal edges", exact=False)).to_be_visible()


def download(page, label):
    with page.expect_download() as pending:
        page.get_by_role("button", name=label, exact=True).click()
    return pending.value.path().read_bytes()


def set_number(page, name, value):
    number = page.get_by_label(name, exact=True).last
    expected = re.compile(rf"^{re.escape(value)}0*$")
    # Enabling a scan can replace its controls while a rerun finishes.
    for attempt in range(3):
        number.fill(value)
        number.press("Enter")
        try:
            expect(number).to_have_value(expected, timeout=2500)
            return
        except AssertionError:
            if attempt == 2:
                raise


def select(page, name, option):
    field = page.get_by_test_id("stSelectbox").filter(has_text=name).get_by_role("combobox")
    field.evaluate("el => el.scrollIntoView({block: 'center'})")
    field.press("ArrowDown")
    expect(field).to_have_attribute("aria-expanded", "true")
    page.get_by_role("option", name=option, exact=True).click()


def check_keyboard(page):
    a, b = element(page, "A"), element(page, "B")
    calculate = page.get_by_role("button", name="Calculate", exact=True)
    type_symbol(b, "Sr", "Enter")
    expect(b).to_have_value("Sr")
    expect_edge(page, "Sr")
    calculate.click()
    expect(page.get_by_role("button", name="single_point JSON", exact=True)).to_be_visible(timeout=30_000)

    for typed in ("He", "he", "HE", " He "):
        type_symbol(b, "Sr", "Enter")
        expect_edge(page, "Sr")
        type_symbol(b, typed, "Tab")
        expect(b).to_have_value("He")
        expect_edge(page, "He")
        expect(page.get_by_role("combobox", name="Data source", exact=True)).to_be_focused()

    expect(page.get_by_role("button", name="single_point JSON", exact=True)).to_have_count(0)
    expect(page.get_by_text("Inputs changed.", exact=False)).to_be_visible()
    expect(a).to_have_value("Br")

    type_symbol(b, "cL", "Tab")
    expect_edge(page, "Cl")
    type_symbol(b, "Sr", "Enter")
    expect_edge(page, "Sr")
    for typed, key in (("Xyz", "Tab"), ("Cf", "Tab"), ("X", "Tab"), ("", "Tab"), ("He", "Escape")):
        type_symbol(b, typed, key)
        expect(b).to_have_value("Sr")
        expect_edge(page, "Sr")

    type_symbol(a, "HE", "Tab")
    expect(b).to_be_focused()
    expect(a).to_have_value("He")
    expect_edge(page, "He")
    expect(b).to_have_value("Sr")
    type_symbol(a, "C", "Tab")
    expect_edge(page, "C")
    expect(a).to_have_value("C")

    a.click()
    a.press("Control+a")
    a.press_sequentially("Cl")
    page.get_by_role("option", name="Cl", exact=True).click()
    expect_edge(page, "Cl")
    expect(a).to_have_value("Cl")
    type_symbol(b, "HE", "Enter")
    expect_edge(page, "He")
    set_number(page, "Enear (keV)", "2.8")
    expect(page.get_by_text(re.compile(r"eV below nominal Cl K-edge"))).to_be_visible()
    type_symbol(a, "C", "Tab")
    expect_edge(page, "C")
    expect(page.get_by_text(re.compile(r"eV above nominal C K-edge"))).to_be_visible()
    set_number(page, "Enear (keV)", "13.45")
    calculate.click()
    point = json.loads(download(page, "single_point JSON"))
    assert point["metadata"]["pair"] == ["C", "He"]
    return {"tab_focus": ["Element B", "Data source"], "pair_in_export": point["metadata"]["pair"]}


def check_scans(page):
    if APP_VERSION == "2.0.4" or APP_VERSION.startswith("3."):
        expect(page.get_by_role("combobox", name="Domain mode", exact=True)).to_have_count(0)
        expect(page.get_by_role("heading", name="Atomic Scattering & Contrast")).to_be_visible()
    else:
        select(page, "Domain mode", "Extended")
    page.get_by_text("Enable Source Comparison", exact=True).click()
    page.get_by_text("Enable Energy Scan", exact=True).click()
    select(page, "Scan variable", "Both")
    page.get_by_text("Enable q Scan", exact=True).click()
    set_number(page, "Enear min (keV)", "13.465")
    set_number(page, "Enear max (keV)", "13.486")
    calculate = page.get_by_role("button", name="Calculate", exact=True)
    calculate.click()
    charts = page.locator(".js-plotly-plot")
    expect(charts).to_have_count(3, timeout=30_000)
    expect(page.get_by_text("Br K-edge · 13.474 keV", exact=True)).to_be_visible()
    axes = charts.evaluate_all("els => els.map(el => el.layout.xaxis.title.text)")
    assert axes == ["Efar (keV)", "Enear (keV)", "Physical q (Å⁻¹)"]
    traces = charts.nth(1).evaluate(
        "el => el._fullData.map(t => ({name: t.name, connects: t.connectgaps, "
        "breaks: Array.from(t.y).filter(v => v === null || Number.isNaN(v)).length}))"
    )
    assert len(traces) == 3 and all(t["connects"] is False and t["breaks"] > 0 for t in traces), traces
    result = json.loads(download(page, "enear_scan JSON"))
    assert {r["source"] for r in result["results"]} == {"XrayDB", "Henke", "NIST"}
    assert len(result["results"]) == 480
    invalid = {item["source"]["source"]: len(item["invalid_scan_points"]) for item in result["metadata"]["calculations"]}
    assert 0 == invalid["XrayDB"] < invalid["Henke"] < invalid["NIST"]
    csv_rows = list(csv.DictReader(StringIO(download(page, "enear_scan CSV").decode("utf-8-sig"))))
    assert sum(row["scan_status"] == "missing" and row["delta_W_e2"] == "" for row in csv_rows) == sum(invalid.values())
    assert download(page, "Enear Scan PNG").startswith(b"\x89PNG")
    assert json.loads(download(page, "q_scan metadata"))["fixed_variables"] == {"energy_far_keV": 12., "energy_near_keV": 13.45}

    page.get_by_role("radiogroup", name="Calculation mode").get_by_text("W", exact=True).click()
    calculate.click()
    w = json.loads(download(page, "energy_scan JSON"))
    assert w["metadata"]["calculation_mode"] == "W"
    assert all("W_e2" in row and "delta_W_e2" not in row for row in w["results"])
    return {"axes": axes, "invalid_points": invalid}


def check_full_domain(page):
    for name, symbol in (("A", "N"), ("B", "O")):
        type_symbol(element(page, name), symbol, "Tab")
        expect_edge(page, symbol)
    set_number(page, "Efar (keV)", "0.35")
    set_number(page, "Enear (keV)", "0.54")
    set_number(page, "Physical q (Å⁻¹)", "6.231")
    calculate = page.get_by_role("button", name="Calculate", exact=True)
    calculate.click()
    expect(page.get_by_text("Outside the theoretical elastic q–E limit", exact=True)).to_be_visible()
    page.get_by_text("Restrict to physically accessible q–E combinations", exact=True).click()
    calculate.click()
    output = json.loads(download(page, "single_point JSON"))
    assert output["metadata"]["mode"] == "Extended"
    assert output["results"][0]["physically_accessible"] is False
    page.get_by_text("Restrict to physically accessible q–E combinations", exact=True).click()
    set_number(page, "Physical q (Å⁻¹)", "0.3")
    calculate.click()
    output = json.loads(download(page, "single_point JSON"))
    assert output["results"][0]["physically_accessible"] is True


def main():
    errors = []
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(
            executable_path=os.environ.get("ATRXL_CHROMIUM", "/usr/bin/chromium"), headless=True
        )
        page = new_page(browser, errors)
        keyboard = check_keyboard(page)
        page.close()
        page = new_page(browser, errors)
        scans = check_scans(page)
        if APP_VERSION == "2.0.4" or APP_VERSION.startswith("3."):
            page.close()
            page = new_page(browser, errors)
            check_full_domain(page)
            scans["physical_on_off"] = True
        assert not errors, errors
        print(json.dumps({"chromium": browser.version, "keyboard": keyboard, "scans": scans, "page_errors": errors},
                         ensure_ascii=False))
        browser.close()


if __name__ == "__main__":
    main()
