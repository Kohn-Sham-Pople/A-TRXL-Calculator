"""Geometry-only independent pair identity and bounded per-pair decomposition."""
import numpy as np
import pandas as pd
from .geometry import align_frames,pair_distances
from .debye import factor_table
from .validation import numeric,validate,CalculationError
CLASSES=('Target–Target','Target–nonTarget','nonTarget–nonTarget')

def pair_class(a,b,target):
    count=int(a==target)+int(b==target)
    return CLASSES[2-count]

def pair_analysis(reference,target,q,e_near=13.45,e_far=12.,source='XrayDB',*,target_element='Br',mode='Default',mapping=None,factor_provider=None,include_pairs=True):
    target=align_frames(reference,target,mapping);q=np.atleast_1d(numeric(q,'q'))
    i,j,r0=pair_distances(reference);_,_,r1=pair_distances(target)
    if include_pairs and len(i)*len(q)>2_000_000: raise CalculationError('Per-pair curves exceed 2 million values; select a smaller q grid or aggregate classes only')
    for energy in (e_near,e_far):
        validate(q,energy,mode)
        if np.ndim(energy): raise CalculationError('Debye energy must be scalar')
    fn=factor_table(reference,q,e_near,source,mode,factor_provider);ff=factor_table(reference,q,e_far,source,mode,factor_provider)
    sums={c:np.zeros(len(q),dtype=np.longdouble) for c in CLASSES};records=[];curves=[]
    for k,(a,b) in enumerate(zip(i,j)):
        ea,eb=reference.elements[a],reference.elements[b]
        wn=np.real(fn[ea]*np.conj(fn[eb]));wf=np.real(ff[ea]*np.conj(ff[eb]))
        ds=np.sinc(q*r1[k]/np.pi)-np.sinc(q*r0[k]/np.pi)
        if not np.isfinite(ds).all(): raise CalculationError('Nonfinite pair sinc evaluation')
        pn=2*wn*ds;pf=2*wf*ds;d=2*(wn-wf)*ds
        label=pair_class(ea,eb,target_element);sums[label]+=d
        if include_pairs:
            records.append({'atom_i':int(a),'atom_j':int(b),'element_pair':ea+'-'+eb,'reference_distance_A':float(r0[k]),'target_distance_A':float(r1[k]),'delta_r_A':float(r1[k]-r0[k]),'pair_class':label})
            curves.append({'off_near':2*wn*np.sinc(q*r0[k]/np.pi),'on_near':2*wn*np.sinc(q*r1[k]/np.pi),'off_far':2*wf*np.sinc(q*r0[k]/np.pi),'on_far':2*wf*np.sinc(q*r1[k]/np.pi),'delta_near':pn,'delta_far':pf,'D':d})
    return {'q_Ainv':q,'classes':sums,'D_pair_e2':sum(sums.values()),'pairs':pd.DataFrame(records),'curves':curves,
            'convention':'2 ΔW Δsinc, independent geometry-only validation; primary remains four-intensity subtraction'}
