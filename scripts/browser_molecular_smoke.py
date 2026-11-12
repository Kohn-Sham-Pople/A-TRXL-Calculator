"""Real upload/engine/download integration, no mock results. Optional playwright."""
from pathlib import Path
import json,os
from playwright.sync_api import sync_playwright,expect
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/v2.0';(OUT/'figures').mkdir(exist_ok=True)
with sync_playwright() as p:
 browser=p.chromium.launch(executable_path=os.environ.get('ATRXL_CHROMIUM','/usr/bin/chromium'),headless=True,args=['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader'])
 page=browser.new_page(viewport={'width':1600,'height':1100},accept_downloads=True);errors=[]
 page.on('pageerror',lambda e:errors.append(str(e)))
 page.goto('http://127.0.0.1:8503',wait_until='networkidle')
 page.get_by_role('radiogroup',name='Workspace',exact=True).get_by_text('Debye Scattering & Double Difference',exact=True).click()
 page.locator('input[type=file]').set_input_files([str(ROOT/'examples/br2_reference.xyz'),str(ROOT/'examples/br2_target.xyz')])
 expect(page.get_by_role('button',name='Calculate molecular scattering',exact=True)).to_be_visible(timeout=120000)
 page.get_by_role('button',name='Calculate molecular scattering',exact=True).click()
 expect(page.get_by_text('Scattering results · primary four-intensity subtraction',exact=True)).to_be_visible(timeout=120000)
 with page.expect_download() as download:
  page.get_by_text('Molecular result JSON + metadata',exact=True).click()
 target=OUT/'example_br2_result.json';download.value.save_as(target);payload=json.loads(target.read_text())
 nearest=min(payload['results'],key=lambda r:abs(r['q_Ainv']-4))
 assert abs(nearest['D_e2']-13.313907793843962)<1e-9
 assert payload['metadata']['primary_method']=='four-intensity subtraction'
 page.screenshot(path=str(OUT/'figures/molecular_workspace.png'),full_page=True)
 page.get_by_role('button',name='Calculate path evolution',exact=True).click()
 expect(page.get_by_text('Path results + frame mapping JSON',exact=True)).to_be_visible(timeout=120000)
 # Real user IRC upload: preserve .out and confirm explorer semantics in browser.
 user=Path(os.environ.get('ATRXL_TEST_DATA','/workspace/atrxl-v2-testdata'))/'user'
 def fresh_page():
  page=browser.new_page(viewport={'width':1600,'height':1100},accept_downloads=True)
  page.on('pageerror',lambda e:errors.append(str(e)))
  page.goto('http://127.0.0.1:8503',wait_until='networkidle')
  page.get_by_role('radiogroup',name='Workspace',exact=True).get_by_text('Debye Scattering & Double Difference',exact=True).click()
  return page
 if (user/'irc.out').exists():
  page.close();page=fresh_page()
  page.locator('input[type=file]').set_input_files(str(user/'irc.out'))
  expect(page.get_by_text('Some accepted IRC geometries have no provable evaluated SCF energy.',exact=False)).to_be_visible(timeout=120000)
  expect(page.get_by_role('button',name='Calculate molecular scattering',exact=True)).to_be_visible()
  selected_id=page.locator('.js-plotly-plot').first.evaluate("""el => { const d=el.data[0]; const point={curveNumber:0,pointNumber:2,pointIndex:2,x:d.x[2],y:d.y[2],customdata:d.customdata[2]}; el.emit('plotly_selected',{points:[point]}); return d.customdata[2][0]; }""")
  page.get_by_role('button',name='Calculate molecular scattering',exact=True).click()
  expect(page.get_by_text('Scattering results · primary four-intensity subtraction',exact=True)).to_be_visible(timeout=120000)
  with page.expect_download() as download:
   page.get_by_text('Molecular result JSON + metadata',exact=True).click()
  path=Path('/tmp/atrxl_actual_irc_browser.json');download.value.save_as(path);irc=json.loads(path.read_text())
  assert irc['metadata']['reference']['source_file']=='irc.out'
  assert irc['metadata']['reference']['metadata']['role']=='irc_endpoint'
  assert irc['metadata']['target']['metadata']['role']=='irc_endpoint'
  assert irc['metadata']['target']['frame_id']==selected_id
 if (user/'scan.out').exists():
  page.close();page=fresh_page()
  page.locator('input[type=file]').set_input_files(str(user/'scan.out'))
  expect(page.get_by_role('button',name='Calculate molecular scattering',exact=True)).to_be_visible(timeout=180000)
  expect(page.get_by_text('Coordinate profile parameter',exact=True)).to_be_visible(timeout=180000)
  page.get_by_role('button',name='Calculate molecular scattering',exact=True).click()
  expect(page.get_by_text('Scattering results · primary four-intensity subtraction',exact=True)).to_be_visible(timeout=120000)
  with page.expect_download() as download:
   page.get_by_text('Molecular result JSON + metadata',exact=True).click()
  path=Path('/tmp/atrxl_actual_scan_browser.json');download.value.save_as(path);scan=json.loads(path.read_text())
  assert scan['metadata']['reference']['source_file']=='scan.out'
  assert scan['metadata']['target']['metadata']['role']=='scan_endpoint'
  assert scan['metadata']['target']['convergence_status']=='converged'
 assert not errors,errors
 print(json.dumps({'browser':browser.version,'XYZ_upload_primary_D_q4_e2':nearest['D_e2'],'four_intensity_JSON_download':True,'path_evolution':True,'interactive_energy_profile_selection':True,'actual_irc_out_upload':(user/'irc.out').exists(),'actual_scan_out_upload':(user/'scan.out').exists(),'page_errors':errors},indent=2))
 browser.close()
