"""Chunked coherent isotropic Debye intensity; q Å⁻¹, r Å, E keV."""
from dataclasses import dataclass
import numpy as np
from .factors import atomic_factor
from .sources import guard_source_interval,source_metadata,pair_domain
from .validation import numeric,validate,CalculationError
from .geometry import pair_distances

@dataclass
class DebyeResult:
    q: np.ndarray
    total: np.ndarray
    self_terms: np.ndarray
    pair_terms: np.ndarray
    metadata: dict

def factor_table(frame,q,energy,source,mode,provider=None):
    provider=provider or atomic_factor
    factors={}
    for element in dict.fromkeys(frame.elements):
        guard_source_interval((element,element),[energy],source)
        value=np.broadcast_to(np.asarray(provider(element,q,energy,source,mode=mode),dtype=np.complex128),q.shape)
        if not np.isfinite(value).all(): raise CalculationError(f'{element}: nonfinite atomic factors')
        factors[element]=value
    return factors

def molecular_domain(frame,source):
    domains=[pair_domain((el,el),source) for el in dict.fromkeys(frame.elements)]
    return {'min_keV':max(d['min_keV'] for d in domains),'max_keV':min(d['max_keV'] for d in domains),'element_domains':domains}

def debye_intensity(frame,q,energy,source='XrayDB',*,mode='Default',q_chunk=128,pair_chunk=2048,factor_provider=None):
    q=numeric(q,'q')
    if q.ndim>1: raise CalculationError('Debye q must be scalar or one-dimensional')
    q=np.atleast_1d(q);_,_,scientific_warnings=validate(q,energy,mode)
    if np.ndim(energy)!=0: raise CalculationError('Debye energy must be scalar')
    if not isinstance(q_chunk,int) or not isinstance(pair_chunk,int) or not 1<=q_chunk<=512 or not 1<=pair_chunk<=8192:
        raise CalculationError('Invalid bounded Debye chunk dimensions')
    factors=factor_table(frame,q,energy,source,mode,factor_provider)
    dtype=np.longdouble
    self_terms=np.zeros(len(q),dtype=dtype);pair_terms=np.zeros(len(q),dtype=dtype)
    for el,f in factors.items(): self_terms+=frame.elements.count(el)*(f.real.astype(dtype)**2+f.imag.astype(dtype)**2)
    i,j,r=pair_distances(frame)
    labels=np.array(frame.elements)
    for qs in range(0,len(q),q_chunk):
        end=min(qs+q_chunk,len(q));sl=slice(qs,end)
        for ps in range(0,len(r),pair_chunk):
            pe=min(ps+pair_chunk,len(r))
            fa=np.array([factors[el][sl] for el in labels[i[ps:pe]]],dtype=np.complex128)
            fb=np.array([factors[el][sl] for el in labels[j[ps:pe]]],dtype=np.complex128)
            weight=fa.real.astype(dtype)*fb.real.astype(dtype)+fa.imag.astype(dtype)*fb.imag.astype(dtype)
            # np.sinc(x/pi)=sin(x)/x, including exact x=0 limit.
            kernel=np.sinc(r[ps:pe,None]*q[None,sl]/np.pi).astype(dtype)
            pair_terms[sl]+=np.sum(2*weight*kernel,axis=0,dtype=dtype)
    scientific_warnings.append('Neutral independent-atom geometry model; no electronic-state or experimental-intensity calibration.')
    if any(el not in ('Br','C','O','H') for el in frame.elements): scientific_warnings.append('Expanded species have source-level tests, not Phase 1 research validation.')
    meta={'warnings':scientific_warnings,'frame_id':frame.frame_id,'source_sha256':frame.source_sha256,'energy_keV':float(energy),'source':source,
          'factor_model':'shared neutral-atom factors; geometry-only','units':'relative electrons²','q_units':'Å⁻¹','coordinate_units':'Å',
          'counting':'self + 2 sum(i<j), bonded and nonbonded pairs','q_chunk':q_chunk,'pair_chunk':pair_chunk,
          'accumulator':str(np.dtype(dtype)),'accumulator_mantissa_bits':int(np.finfo(dtype).nmant+1),'source_provenance':source_metadata(source,frame.elements) if factor_provider is None else getattr(factor_provider,'metadata',{'custom_provider':'caller-supplied; not claimed native source evaluation'})}
    if not np.isfinite(self_terms+pair_terms).all(): raise CalculationError('Nonfinite Debye intensity/kernel evaluation; reduce the numerical q/distance range')
    return DebyeResult(q,self_terms+pair_terms,self_terms,pair_terms,meta)
