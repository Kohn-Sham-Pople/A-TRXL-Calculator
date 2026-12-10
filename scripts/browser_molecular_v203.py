"""Exercise genuine Plotly mouse events and molecular downloads in Chromium."""
import json
import os
from pathlib import Path
import re
from time import monotonic

from playwright.sync_api import Error as BrowserError, TimeoutError as BrowserTimeout, expect, sync_playwright
from streamlit.proto.ForwardMsg_pb2 import ForwardMsg

URL = os.environ.get("ATRXL_APP_URL", "http://127.0.0.1:8505")
DATA = Path(os.environ.get("ATRXL_TEST_DATA", "/workspace/atrxl-v2-testdata")) / "public"
SCREENSHOTS = os.environ.get("ATRXL_SCREENSHOTS")
APP_VERSION = os.environ.get("ATRXL_APP_VERSION", "2.0.3")
FULL_DOMAIN = APP_VERSION == "2.0.4" or APP_VERSION.startswith("3.")
ATOMIC = "Atomic Scattering & Contrast" if FULL_DOMAIN else "Calculator"
MOLECULAR = "Molecular Scattering & Contrast" if FULL_DOMAIN else "Debye Scattering & Double Difference"
WORKSPACES = ["Home", ATOMIC, MOLECULAR, "About / Scientific Notes"]
if APP_VERSION.startswith("3."):
    WORKSPACES.insert(3, "Structural Recovery & Inverse Analysis")


def combo(page, key):
    return page.locator(f".st-key-{key}").get_by_role("combobox").last


def choose(page, key, option):
    control = combo(page, key)
    control.evaluate("el => el.scrollIntoView({block:'center'})")
    menu = page.get_by_role("option", name=option, exact=True).last
    for attempt in range(3):
        if control.get_attribute("aria-expanded") != "true":
            button = scope(page, key).get_by_role("button", name="Open", exact=True).last
            if button.is_visible():
                button.click()
            else:
                control.press("ArrowDown")
        try:
            menu.click(timeout=2000)
            return
        except BrowserTimeout:
            if attempt == 2:
                raise


def number(page, label, value):
    field = page.get_by_label(label, exact=True).last
    field.fill(str(value))
    field.press("Enter")
    expect(field).to_have_value(re.compile(rf"^{re.escape(str(value))}0*$"))


def click_label(page, label):
    page.get_by_text(label, exact=True).click()


def watch_reruns(page):
    finished = []

    def receive(payload):
        if isinstance(payload, bytes):
            msg = ForwardMsg.FromString(payload)
            if msg.WhichOneof("type") == "script_finished":
                finished.append(msg.script_finished)

    page.on("websocket", lambda socket: socket.on("framereceived", receive))
    page.atrxl_reruns = finished


def change_role(page, group, label):
    before = len(page.atrxl_reruns) if hasattr(page, "atrxl_reruns") else None
    page.get_by_role("radiogroup", name=group).get_by_text(label, exact=True).click()
    if before is not None:
        deadline = monotonic() + 30
        while len(page.atrxl_reruns) == before and monotonic() < deadline:
            page.wait_for_timeout(50)
        assert len(page.atrxl_reruns) > before, f"{label} rerun did not finish"


def download(page, label):
    with page.expect_download() as pending:
        page.get_by_role("button", name=label, exact=True).click()
    return pending.value.path().read_bytes()


def capture(locator, name):
    if SCREENSHOTS:
        output = Path(SCREENSHOTS)
        output.mkdir(parents=True, exist_ok=True)
        locator.evaluate("el => el.scrollIntoView({block:'center'})")
        locator.screenshot(path=output / name)


def scope(page, key):
    return page.locator(f".st-key-{key}").last


def wait_marker(page, label, frame, timeout=30_000):
    page.wait_for_function(
        """([label,id]) => Array.from(document.querySelectorAll('.st-key-molecular_energy_panel .js-plotly-plot'))
            .at(-1)?.data?.some(t => t.name === label && t.customdata[0] === id)""",
        arg=[label, frame], timeout=timeout,
    )


def click_geometry(page, index, label):
    section = scope(page, "molecular_energy_panel")
    plot = section.locator(".js-plotly-plot:has(.scatterlayer .points .point)").last
    point = plot.locator(".scatterlayer .trace").first.locator(".points .point").nth(index)
    for attempt in range(3):
        try:
            frame, x, y = point.evaluate("""el => {
                const graph = el.closest('.js-plotly-plot');
                graph.scrollIntoView({block:'center'});
                const b = el.getBoundingClientRect();
                return [graph.data[0].customdata[el.__data__.i], b.x+b.width/2, b.y+b.height/2];
            }""")
            page.mouse.move(x - 8, y - 8)
            page.mouse.move(x, y)
            expect(plot.locator(".hoverlayer .hovertext").first).to_be_visible(timeout=2500)
            page.mouse.click(x, y)
            wait_marker(page, label, frame, timeout=3500)
            return frame
        except (BrowserError, AssertionError):
            if attempt == 2:
                raise


def atom_point(plot, index):
    # Project the actual GL marker through Plotly's model, view and projection.
    # Only the position is read. Playwright dispatches native mouse input below.
    plot.evaluate("el => el.scrollIntoView({block:'center'})")
    return plot.evaluate("""(el, index) => {
        const gl = el._fullLayout.scene._scene.glplot;
        const {model,view,projection} = gl.cameraParams;
        const mul = (m,v) => v.map((_,i) => v.reduce((s,a,j) => s+m[i+4*j]*a,0));
        const r = gl.canvas.getBoundingClientRect();
        const projected = gl.objects[0].points.map(point => {
            const [x,y,z,w] = mul(projection,mul(view,mul(model,[...point,1])));
            return [r.x+r.width*(1+x/w)/2,r.y+r.height*(1-y/w)/2];
        });
        return index === null ? projected : projected[index];
    }""", index)


def viewer(page, role):
    return scope(page, f"molecular_{role}_panel").locator(".js-plotly-plot:has(canvas)").last


def click_atom(page, role, index, designation):
    plot = viewer(page, role)
    caption = page.get_by_text(re.compile(rf"Atom {designation} · [A-Z][a-z]? {index}\b"))
    for attempt in range(2):
        x, y = atom_point(plot, index)
        plot.evaluate("""el => {
            window.lastNativeAtomClick = null;
            el.once('plotly_click', e => window.lastNativeAtomClick =
                e.points.map(p => [p.pointNumber, p.customdata, p.data?.meta]));
        }""")
        page.mouse.move(x, y)
        # The GL draw loop picks the marker after pointer motion.
        plot.evaluate("() => new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve)))")
        page.mouse.click(x, y, delay=150)
        try:
            expect(caption).to_be_visible(timeout=3000)
            break
        except AssertionError:
            if attempt:
                raise AssertionError(f"Native {role} click for {index}: {page.evaluate('window.lastNativeAtomClick')}")
    color = "#2563eb" if designation == "i" else "#f97316"
    for side in ("off", "on"):
        page.wait_for_function(
            """([side,i,color]) => Array.from(document.querySelectorAll(
                `.st-key-molecular_${side}_panel .js-plotly-plot`
            )).at(-1)?.data?.[0]?.marker?.color?.[i] === color""",
            arg=[side, index, color],
        )


def valid_downloads(page):
    payload = json.loads(download(page, "Molecular result JSON + metadata"))
    meta = payload["metadata"]
    assert meta["numerical_validation"]["status"] == "PASS"
    assert meta["primary_method"] == "four-intensity subtraction"
    assert any(row["physically_accessible"] for row in payload["results"])
    assert any(row["D_e2"] is None and not row["physically_accessible"] for row in payload["results"])
    assert download(page, "Double Difference PNG").startswith(b"\x89PNG")
    assert b"physically_accessible" in download(page, "Molecular result CSV")
    return meta


def wait_path_curves(page, count):
    page.wait_for_function(
        """n => Array.from(document.querySelectorAll('.st-key-molecular_path_curves .js-plotly-plot'))
            .at(-1)?.data?.length === n""",
        arg=count,
    )


def hover_path(page, frame_row, pair_label, filename):
    chart = scope(page, "molecular_heatmap").locator(".js-plotly-plot").last
    chart.evaluate("el => el.scrollIntoView({block:'center'})")
    x, y = chart.evaluate("""(el, row) => {
        const rect = el.getBoundingClientRect();
        const trace = el._fullData[0], {xaxis,yaxis} = el._fullLayout;
        return [rect.x + xaxis._offset + xaxis.d2p(trace.x[2]),
                rect.y + yaxis._offset + yaxis.d2p(trace.y[row])];
    }""", frame_row)
    page.mouse.move(x, y)
    tooltip = chart.locator(".hoverlayer .hovertext").last
    for label in ("Scan point 5", re.compile(r"q: 0\.240* Å⁻¹"), "Scan coordinate:", "°", "Selected pair: " + pair_label,
                  "Pair distance:", "Δr:", "D:"):
        expect(tooltip).to_contain_text(label)
    body = tooltip.text_content()
    if SCREENSHOTS:
        folder = Path(SCREENSHOTS)
        folder.mkdir(parents=True, exist_ok=True)
        chart.screenshot(path=folder / filename)
    return body


def check_path_hover(page, before, j):
    from csv import DictReader
    from io import StringIO
    from math import isclose

    chart = scope(page, "molecular_heatmap").locator(".js-plotly-plot").last
    before_matrix = chart.evaluate("el => el.data[0].z")
    pair = before["metadata"]["selected_pair"]
    assert pair["selected_pair_indices"] == [12, j]
    first = hover_path(page, 1, f"H(12)–{pair['selected_pair_elements'][1]}({j})", "heatmap-pair-before.png")
    change_role(page, "Select atom", "Select atom i")
    projected = atom_point(viewer(page, "off"), None)
    new_i = max((k for k in range(len(projected)) if k not in (12, j)),
                key=lambda k: min((projected[k][0]-x)**2+(projected[k][1]-y)**2
                                  for i, (x, y) in enumerate(projected) if i != k))
    click_atom(page, "off", new_i, "i")
    wait_path_curves(page, 3)
    after = json.loads(download(page, "Path results + frame mapping JSON"))
    new_pair = after["metadata"]["selected_pair"]
    assert new_pair["selected_pair_indices"] == [new_i, j]
    second = hover_path(page, 1, f"{new_pair['selected_pair_elements'][0]}({new_i})–"
                        f"{new_pair['selected_pair_elements'][1]}({j})", "heatmap-pair-after.png")
    assert first != second
    assert chart.evaluate("el => el.data[0].z") == before_matrix
    keys = ("frame_id", "q_Ainv", "D_e2")
    assert [[r[k] for k in keys] for r in before["results"]] == [[r[k] for k in keys] for r in after["results"]]
    csv = list(DictReader(StringIO(download(page, "Path results CSV").decode("utf-8-sig"))))
    assert {int(row["selected_atom_i"]) for row in csv} == {new_i}
    row = next(r for r in csv if r["original_point_identifier"] == "Scan point 5")
    assert isclose(float(row["pair_distance_change_A"]), after["metadata"]["frames"][1]["pair_distance_change_A"])
    print("Native heatmap hover, changed pair exports and identical D matrix verified", flush=True)


def test_molecular(page):
    expect(page.get_by_role("heading", name=f"A-TRXL Calculator v{APP_VERSION}")).to_be_visible()
    workspace = page.get_by_role("radiogroup", name="Workspace")
    expect(workspace.get_by_role("radio")).to_have_count(len(WORKSPACES))
    assert [label.strip() for label in workspace.locator("label").all_text_contents()] == WORKSPACES
    workspace.get_by_text(WORKSPACES[2], exact=True).click()
    page.locator("input[type=file]").set_input_files(str(DATA / "dvb_scan_revA.02.log"))
    section = scope(page, "molecular_energy_panel")
    chart = section.locator(".js-plotly-plot").last
    expect(chart).to_be_visible(timeout=90_000)
    expect(page.get_by_text("Advanced metadata & parsing warnings", exact=True)).to_be_visible()
    assert chart.evaluate("el => el.layout.xaxis.title.text") == "Dihedral angle D(3,4,9,10) (°)"
    choose(page, "molecular_profile_unit", "Hartree")
    expect(page.get_by_text("Relative energy (Hartree)", exact=True).last).to_be_visible()
    choose(page, "molecular_profile_reference", "First geometry")
    expect(page.get_by_text(re.compile("Energy reference · Scan point 1"))).to_be_visible()
    page.wait_for_function("""() => Array.from(document.querySelectorAll('.st-key-molecular_energy_panel .js-plotly-plot'))
        .at(-1)?.data?.[0]?.y?.[0] === 0""")
    off = click_geometry(page, 3, "OFF")
    expect(combo(page, "molecular_ref")).to_have_value("Scan point 4")
    change_role(page, "Select structure", "Pump-on (Target)")
    on = click_geometry(page, 6, "ON")
    expect(combo(page, "molecular_target")).to_have_value("Scan point 7")
    choose(page, "molecular_profile_unit", "kJ/mol")
    wait_marker(page, "OFF", off)
    wait_marker(page, "ON", on)
    click_label(page, "Absolute")
    wait_marker(page, "ON", on)
    click_label(page, "Relative")
    page.get_by_role("button", name="Swap Pump-off / Pump-on").click()
    wait_marker(page, "OFF", on)
    wait_marker(page, "ON", off)
    page.get_by_role("button", name="Swap Pump-off / Pump-on").click()
    wait_marker(page, "OFF", off)
    capture(section, "energy-profile.png")
    print("Profile, units, real clicks and swap verified", flush=True)

    click_atom(page, "off", 12, "i")
    initial_distances = page.get_by_test_id("stMetricValue").all_text_contents()
    change_role(page, "Select atom", "Select atom j")
    expect(page.get_by_role("radio", name="Select atom j")).to_be_checked()
    projected = atom_point(viewer(page, "on"), None)
    # Choose a visually separated marker so the test does not click an occluded atom.
    j = max((k for k in range(len(projected)) if k not in (1, 12)),
            key=lambda k: min((projected[k][0]-x)**2+(projected[k][1]-y)**2
                              for i, (x, y) in enumerate(projected) if i != k))
    click_atom(page, "on", j, "j")
    distances = page.get_by_test_id("stMetricValue").all_text_contents()
    assert len(distances) == 3 and distances != initial_distances
    scene = viewer(page, "on")
    canvas = scene.locator("canvas").first
    canvas.scroll_into_view_if_needed()
    box = canvas.bounding_box()
    x, y = box["x"] + box["width"] / 2, box["y"] + box["height"] / 2
    camera = scene.evaluate("el => el._fullLayout.scene._scene.glplot.cameraParams.view.slice()")
    page.mouse.move(x + 75, y - 50)
    page.mouse.down()
    page.mouse.move(x + 110, y - 23, steps=10)
    page.mouse.up()
    page.mouse.wheel(0, -120)
    page.wait_for_function(
        """initial => Array.from(document.querySelectorAll('.st-key-molecular_on_panel .js-plotly-plot'))
        .at(-1)?._fullLayout?.scene?._scene?.glplot?.cameraParams?.view?.some((v,i) => v !== initial[i])""",
        arg=camera,
    )
    expect(page.get_by_text(re.compile(rf"Atom i · H 12.*Atom j · [A-Z][a-z]? {j}\b"))).to_be_visible()
    assert page.get_by_test_id("stMetricValue").all_text_contents() == distances
    viewers = scope(page, "molecular_on_panel").locator("xpath=ancestor::*[@data-testid='stHorizontalBlock'][1]")
    capture(viewers, "linked-atom-selection.png")
    print("Both 3D viewers and camera verified", flush=True)

    choose(page, "molecular_target_element", "C")
    expect(page.get_by_text(re.compile("C nominal edges"))).to_be_visible()
    if FULL_DOMAIN:
        expect(page.get_by_role("combobox", name="Molecular domain mode")).to_have_count(0)
        expect(page.get_by_role("heading", name=MOLECULAR, exact=True)).to_be_visible()
    else:
        choose(page, "molecular_mode", "Extended")
    number(page, "Molecular Enear (keV)", .54)
    number(page, "Molecular Efar (keV)", .35)
    number(page, "qmax (Å⁻¹)", .6)
    expect(page.get_by_text(re.compile("Maximum common q: 0.3547"))).to_be_visible()
    calculate = page.get_by_role("button", name="Calculate molecular scattering")
    calculate.click()
    expect(page.get_by_role("heading", name="Numerical Validation — PASS")).to_be_visible(timeout=90_000)
    expect(page.get_by_role("heading", name="Double Difference Results")).to_be_visible()
    expect(scope(page, "molecular_classes")).to_be_visible()
    assert page.get_by_text("Selected Pair Contributions", exact=True).count() == 0
    click_label(page, "Validation details")
    expect(page.get_by_text("Validation details", exact=True)).to_be_visible()
    click_label(page, "Atomic Pair Analysis")
    choose(page, "molecular_pair_class", "Target-related pairs")
    expect(page.get_by_text(re.compile(r"\d+ of 190 pairs"))).to_be_visible()
    meta = valid_downloads(page)
    assert (meta["reference"]["frame_id"], meta["target"]["frame_id"]) == (off, on)
    capture(scope(page, "molecular_D"), "double-difference.png")
    choose(page, "molecular_target_element", "H")
    expect(page.get_by_text(re.compile("eV above nominal H K-edge"))).to_be_visible()
    expect(page.get_by_role("button", name="Molecular result CSV", exact=True)).to_have_count(0)
    print("Physical q, pair filtering and downloads verified", flush=True)

    click_label(page, "Enable Path Evolution")
    expect(page.get_by_role("radio", name="All points")).to_be_checked()
    path = page.get_by_role("button", name="Calculate Path Evolution")
    path.click()
    expect(scope(page, "molecular_heatmap")).to_be_visible(timeout=90_000)
    wait_path_curves(page, 13)
    if FULL_DOMAIN:
        all_points = json.loads(download(page, "Path results + frame mapping JSON"))
        assert [f["original_point_identifier"] for f in all_points["metadata"]["frames"]] == [
            f"Scan point {n}" for n in range(1, 14)
        ]
    capture(scope(page, "molecular_heatmap"), "path-heatmap.png")
    click_label(page, "Selected range")
    path_download = page.get_by_role("button", name="Path results + frame mapping JSON", exact=True)
    choose(page, "molecular_path_end", "Scan point 3")
    expect(combo(page, "molecular_path_end")).to_have_value("Scan point 3")
    expect(path_download).to_have_count(0)
    path.click()
    wait_path_curves(page, 3)
    range_result = json.loads(download(page, "Path results + frame mapping JSON"))
    assert len(range_result["metadata"]["frames"]) == 3
    if FULL_DOMAIN:
        assert [f["original_point_identifier"] for f in range_result["metadata"]["frames"]] == [
            f"Scan point {n}" for n in (1, 2, 3)
        ]
    click_label(page, "Custom points")
    expect(path_download).to_have_count(0)
    custom_points = (1, 5, 10) if FULL_DOMAIN else (5,)
    for n in custom_points:
        choose(page, "molecular_path_custom", f"Scan point {n}")
        page.keyboard.press("Escape")
    expect(path).to_be_enabled()
    path.click()
    wait_path_curves(page, len(custom_points))
    custom = json.loads(download(page, "Path results + frame mapping JSON"))
    assert [f["point"] for f in custom["metadata"]["frames"]] == [f"Scan point {n}" for n in custom_points]
    if FULL_DOMAIN:
        check_path_hover(page, custom, j)
    assert custom["metadata"]["reference_frame_id"] == off
    assert b"missing_point_reason" in download(page, "Path results CSV")

    # The dropdown and plotted state stay synchronized for an identical-state control.
    choose(page, "molecular_target", "Scan point 4")
    wait_marker(page, "ON", off)
    calculate.click()
    null = json.loads(download(page, "Molecular result JSON + metadata"))
    assert all(row["D_e2"] == 0. for row in null["results"] if row["physically_accessible"])
    return {"real_profile_clicks": [off, on], "real_3D_atom_clicks": [12, j],
            "distance_metrics": distances, "physical_q_rows": len(meta["physical_feasibility"]["evaluated_indices"]),
            "path_modes": ["All points", "Selected range", "Custom points"], "identical_state_zero": True}


def main():
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(
            executable_path=os.environ.get("ATRXL_CHROMIUM", "/usr/bin/chromium"), headless=True,
            args=["--use-gl=angle", "--use-angle=swiftshader", "--enable-unsafe-swiftshader"],
        )
        page = browser.new_page(viewport={"width": 1450, "height": 1100}, accept_downloads=True)
        watch_reruns(page)
        errors = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(URL, wait_until="networkidle")
        summary = test_molecular(page)
        assert not errors, errors
        print(json.dumps({"chromium": browser.version, **summary, "page_errors": errors}, ensure_ascii=False))
        browser.close()


if __name__ == "__main__":
    main()
