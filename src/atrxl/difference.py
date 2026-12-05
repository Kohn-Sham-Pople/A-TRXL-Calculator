"""Primary observable ALWAYS four independently evaluated Debye intensities."""
from dataclasses import dataclass
from threading import RLock
_MP_LOCK=RLock()
import numpy as np
import pandas as pd
from .debye import debye_intensity,factor_table
from .geometry import align_frames,GeometryError
from .sources import contrast_energy_metadata
from .validation import numeric,CalculationError

@dataclass
class DifferenceResult:
    table: pd.DataFrame
    metadata: dict

def high_precision_intensities(frame,q,energy,source,mode,dps=65,factor_provider=None):
    import mpmath as mp
    from .debye import factor_table
    f=factor_table(frame,q,energy,source,mode,factor_provider)
    with _MP_LOCK,mp.workdps(dps):
        xyz=[[mp.mpf(float(v)) for v in row] for row in frame.coordinates_angstrom]
        distances=[(i,j,mp.sqrt(sum((xyz[i][k]-xyz[j][k])**2 for k in range(3)))) for i in range(len(xyz)) for j in range(i+1,len(xyz))]
        components=None
        if factor_provider is None or hasattr(factor_provider,'components'):
            from .factors import factor_components
            component_fn=factor_components if factor_provider is None else factor_provider.components
            components={el:component_fn(el,q,energy,source,mode=mode) for el in dict.fromkeys(frame.elements)}
        out=[]
        for k,value in enumerate(q):
            qq=mp.mpf(float(value))
            if components is not None:
                factors=[mp.mpc(mp.mpf(float(components[el][0][k]))+mp.mpf(float(components[el][1][k])),mp.mpf(float(components[el][2][k]))) for el in frame.elements]
            else:
                factors=[mp.mpc(mp.mpf(float(f[el][k].real)),mp.mpf(float(f[el][k].imag))) for el in frame.elements]
            terms=[abs(v)**2 for v in factors]
            for i,j,r in distances:
                x=qq*r;kernel=mp.sin(x)/x if x else mp.mpf(1)
                terms.append(2*mp.re(factors[i]*mp.conj(factors[j]))*kernel)
            out.append(mp.fsum(terms))
        return out

def double_difference(reference,target,q,e_near=13.45,e_far=12.,source='XrayDB',*,mode='Default',mapping=None,precision='standard',factor_provider=None):
    target=align_frames(reference,target,mapping)
    q=np.atleast_1d(numeric(q,'q'))
    if q.ndim!=1: raise CalculationError('q must be one-dimensional')
    if precision not in ('standard','high'): raise CalculationError('precision must be standard or high')
    if precision=='high' and len(q)*len(reference.elements)**2>2_000_000: raise CalculationError('High-precision workload exceeds 2 million atom²×q budget')
    inputs={'I_off_near':(reference,e_near),'I_on_near':(target,e_near),'I_off_far':(reference,e_far),'I_on_far':(target,e_far)}
    results={key:debye_intensity(frame,q,e,source,mode=mode,factor_provider=factor_provider) for key,(frame,e) in inputs.items()}
    meta={'observable':'(I_on_near-I_off_near)-(I_on_far-I_off_far)','primary_method':'four-intensity subtraction',
          'reference':reference.record(),'target':target.record(),'energy_near_keV':float(e_near),'energy_far_keV':float(e_far),'source':source,
          'domain_mode':mode,'precision':precision,'units':'relative electrons²','factor_model':'identical on/off neutral atoms, geometry-only',
          'atom_mapping_assumption':'declared ordering; no automatic same-element permutation inference',
          'self_cancellation_assumption':'valid only for identical on/off composition and shared factors; no electronic-state factors supported',
          'calculation_details':{key:r.metadata for key,r in results.items()},
          **contrast_energy_metadata(reference.elements,e_near,e_far,source)}
    table={'q_Ainv':q,**{key:r.total for key,r in results.items()}}
    if precision=='high':
        if len(q)*len(reference.elements)**2>2_000_000: raise CalculationError('High-precision workload exceeds 2 million atom²×q budget')
        import mpmath as mp
        with _MP_LOCK,mp.workdps(65):
            hp={key:high_precision_intensities(f,q,e,source,mode,factor_provider=factor_provider) for key,(f,e) in inputs.items()}
            dn=[a-b for a,b in zip(hp['I_on_near'],hp['I_off_near'])]
            df=[a-b for a,b in zip(hp['I_on_far'],hp['I_off_far'])]
            dd=[a-b for a,b in zip(dn,df)]
            meta['high_precision_intensities']={key:[mp.nstr(v,67) for v in values] for key,values in hp.items()}
            meta['precision_dps']=65
            table.update({key:np.array([np.longdouble(mp.nstr(v,40)) for v in values]) for key,values in hp.items()})
            table.update({'delta_I_near':np.array([float(v) for v in dn]),'delta_I_far':np.array([float(v) for v in df]),'D_e2':np.array([float(v) for v in dd])})
    else:
        table['delta_I_near']=table['I_on_near']-table['I_off_near']
        table['delta_I_far']=table['I_on_far']-table['I_off_far']
        table['D_e2']=table['delta_I_near']-table['delta_I_far']
    table['self_delta_near']=results['I_on_near'].self_terms-results['I_off_near'].self_terms
    table['self_delta_far']=results['I_on_far'].self_terms-results['I_off_far'].self_terms
    return DifferenceResult(pd.DataFrame(table),meta)

def path_evolution(reference,frames,q,e_near=13.45,e_far=12.,source='XrayDB',*,mode='Default',precision='standard'):
    if not frames or len(frames)>1000 or len({f.frame_id for f in frames})!=len(frames): raise GeometryError('Path needs 1–1000 unique frames')
    for frame in frames: align_frames(reference,frame)
    if len(frames)*len(q)*len(reference.elements)**2>100_000_000: raise CalculationError('Path workload exceeds bounded atom²×q×frame budget')
    results=[double_difference(reference,f,q,e_near,e_far,source,mode=mode,precision=precision) for f in frames]
    return np.stack([r.table.D_e2.to_numpy(dtype=float) for r in results]),[
        {'frame_id':f.frame_id,'scan_coordinate':f.scan_coordinate,'irc_direction':f.irc_direction,
         'metadata':f.metadata,
         **{key:r.metadata[key] for key in ('energy_notice','intervening_energy_boundaries') if key in r.metadata}}
        for f,r in zip(frames,results)
    ]
