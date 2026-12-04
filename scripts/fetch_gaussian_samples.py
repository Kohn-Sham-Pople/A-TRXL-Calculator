"""Fetch pinned real cclib-data outputs to external test data, never app runtime."""
from pathlib import Path
import urllib.request,json,hashlib,sys
ROOT=Path(sys.argv[1] if len(sys.argv)>1 else '/workspace/atrxl-v2-testdata/public')
ROOT.mkdir(parents=True,exist_ok=True)
COMMIT='127b2229d584d54fb84a74e383edb18a271fc283'
FILES=['Gaussian/Gaussian03/dvb_sp.out','Gaussian/Gaussian09/dvb_gopt_unconverged.log','Gaussian/Gaussian09/dvb_scan_revA.02.log','Gaussian/Gaussian09/ansaBPFP2_acetylene_ircf_LQA.out','Gaussian/Gaussian16/water_neutral_nbo_opt.out','Gaussian/Gaussian16/1615.gjf','Gaussian/Gaussian09/stopiter_gaussian.out']
manifest=[]
for path in FILES:
 url=f'https://raw.githubusercontent.com/cclib/cclib-data/{COMMIT}/{path}'
 data=urllib.request.urlopen(url,timeout=60).read();p=ROOT/Path(path).name;p.write_bytes(data)
 manifest.append({'file':p.name,'url':url,'sha256':hashlib.sha256(data).hexdigest(),'bytes':len(data)})
for filename in ['dvb_scan_unrelaxed.log','dvb_scan_relaxed.gjf','water_mp2.com']:
 url=f'https://raw.githubusercontent.com/cclib/cclib/a13e17c1721f2613bb773db08ef91e7b2878fd10/data/Gaussian/basicGaussian16/{filename}'
 data=urllib.request.urlopen(url,timeout=60).read();(ROOT/filename).write_bytes(data)
 manifest.append({'file':filename,'url':url,'sha256':hashlib.sha256(data).hexdigest(),'bytes':len(data)})
(ROOT/'manifest.json').write_text(json.dumps(manifest,indent=2))
print(json.dumps(manifest,indent=2))
