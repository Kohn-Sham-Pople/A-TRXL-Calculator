"""Read-only audit of external real Gaussian samples; no Cartesian data released."""
from pathlib import Path
import sys,os,json,hashlib
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from atrxl.gaussian_parser import parse_geometry
root=Path(os.environ.get('ATRXL_TEST_DATA','/workspace/atrxl-v2-testdata'));out=[]
for folder in ['user','public']:
 for path in sorted((root/folder).iterdir()):
  if path.suffix.lower() not in ('.out','.log','.gjf','.com'): continue
  try:
   frames=parse_geometry(path)
   out.append({'sample':folder+'/'+path.name,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'bytes':path.stat().st_size,
               'frames':len(frames),'jobs':sorted({f.job_index for f in frames}),'atom_counts':sorted({len(f.elements) for f in frames}),
               'roles':dict(Counter(f.metadata.get('role','Cartesian input') for f in frames)),
               'convergence_status':dict(Counter(f.convergence_status for f in frames)),
               'verified_energy_frames':sum(f.energy_value is not None for f in frames),
               'missing_energy_frames':sum(f.energy_value is None for f in frames),
               'scan_failed_points_zero_based':[f.metadata['scan_point_index'] for f in frames if f.metadata.get('role')=='scan_failed_endpoint'],
               'irc_directions':sorted({f.irc_direction for f in frames if f.irc_direction}),
               'coordinate_units':'Å','energy_units':sorted({f.energy_unit for f in frames if f.energy_unit})})
  except Exception as exc: out.append({'sample':folder+'/'+path.name,'explicit_rejection':str(exc)})
print(json.dumps(out,indent=2))
