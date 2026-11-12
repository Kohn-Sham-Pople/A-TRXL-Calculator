"""Exercise >200 actual converged Scan endpoints through the shared path engine."""
from pathlib import Path
import sys,os,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from atrxl.gaussian_parser import parse_geometry
from atrxl.difference import path_evolution
root=Path(os.environ.get('ATRXL_TEST_DATA','/workspace/atrxl-v2-testdata'))
frames=parse_geometry(root/'user/scan.out');ends=[f for f in frames if f.metadata.get('role')=='scan_endpoint']
q=np.array([0.,.2,4.,6.]);values,metadata=path_evolution(ends[0],ends,q)
assert values.shape==(225,4) and len(metadata)==225
assert np.isfinite(values).all() and np.max(abs(values[:,0]))==0
np.testing.assert_array_equal(values[0],np.zeros(4))
print(json.dumps({'actual_converged_scan_endpoints':len(ends),'q_Ainv':q.tolist(),'array_shape':list(values.shape),'frame_mapping_count':len(metadata),'q0_max_abs_D':float(np.max(abs(values[:,0]))),'reference_self_difference_max':float(np.max(abs(values[0]))),'finite':bool(np.isfinite(values).all())},indent=2))
