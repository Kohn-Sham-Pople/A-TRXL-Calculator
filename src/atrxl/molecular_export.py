"""Keep native accumulator digits in CSV and mp65 intensity decimals in JSON metadata."""
import json
from uuid import uuid4
from datetime import datetime,timezone
import numpy as np
from . import __version__

def normal(value):
    if isinstance(value,np.ndarray): return [normal(v) for v in value.tolist()]
    if isinstance(value,(float,np.floating)): return float(value) if np.isfinite(value) else None
    if isinstance(value,np.integer): return int(value)
    if isinstance(value,dict): return {str(k):normal(v) for k,v in value.items()}
    if isinstance(value,(tuple,list)): return [normal(v) for v in value]
    return value

def package_result(result):
    uid=str(uuid4());frame=result.table.copy();frame.insert(0,'calculation_id',uid)
    meta={'calculation_id':uid,'calculator_version':__version__,'timestamp_utc':datetime.now(timezone.utc).isoformat(),**result.metadata}
    return frame,meta

def json_export(frame,meta):
    return json.dumps(normal({'metadata':meta,'results':frame.to_dict(orient='records')}),ensure_ascii=False,allow_nan=False,indent=2).encode('utf-8')

def csv_export(frame):
    copy=frame.copy()
    for col in copy:
        if copy[col].dtype==np.dtype(np.longdouble) and np.dtype(np.longdouble)!=np.dtype(float):
            copy[col]=[np.format_float_scientific(v,unique=True,trim='k') if np.isfinite(v) else None
                       for v in copy[col].to_numpy()]
    return copy.to_csv(index=False,float_format='%.17g').encode('utf-8-sig')
