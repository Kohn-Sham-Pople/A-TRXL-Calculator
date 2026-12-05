"""Phase 3 Stage 1: geometry-only inverse engine (no GUI or uncertainty model).

Uses the v2.0.4 Debye and four-intensity implementations without changing them.
All energies are keV, q is physical inverse Angstrom, coordinates are Angstrom.
"""
from dataclasses import dataclass, replace
from io import StringIO
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from .geometry import GeometryFrame, align_frames, pair_distances
from .debye import debye_intensity, factor_table
from .difference import double_difference, DifferenceResult
from .validation import CalculationError, validate

UNITS = 'relative electrons²'
WARNING = ('Local, model-conditional diagnostics only; no experimental noise '
           'covariance, confidence intervals, or global uniqueness claim.')

def _array(value, shape=None):
    a = np.array(value, dtype=float, copy=True)
    if (shape is not None and a.shape != shape) or not np.isfinite(a).all():
        raise CalculationError('Invalid array shape or nonfinite value')
    a.setflags(write=False)
    return a

def _population(p):
    p = float(p)
    if not np.isfinite(p) or not 0 <= p <= 1:
        raise CalculationError('Excitation fraction must be in [0,1]')
    return p

@dataclass(frozen=True, eq=False)
class Observation:
    q: np.ndarray
    y: np.ndarray
    kind: str
    energy_keV: tuple
    source: str = 'XrayDB'
    mode: str = 'Default'
    units: str = UNITS
    origin: str = 'external'
    reference_fingerprint: str | None = None
    precision: str = 'unspecified'

    def __post_init__(self):
        q, y = _array(self.q), _array(self.y)
        e = tuple(float(v) for v in self.energy_keV)
        if (q.ndim != 1 or y.shape != q.shape or len(q) < 1
                or len(q) > 20000 or np.any(q < 0) or np.any(np.diff(q) <= 0)):
            raise CalculationError('Require strictly increasing nonnegative q and matched finite signal')
        if self.kind not in ('D', 'delta_I') or len(e) != (2 if self.kind == 'D' else 1):
            raise CalculationError('D requires (near,far); delta_I requires one energy')
        if not np.isfinite(e).all() or min(e) <= 0 or (len(e) == 2 and e[0] == e[1]):
            raise CalculationError('Invalid energy coordinates')
        if self.units != UNITS:
            raise CalculationError('Only explicit relative electrons² supported; no normalization conversion')
        for en in e:
            validate(q, en, self.mode)
        # q=0 is a forward-limit diagnostic, not a fit point.
        mask = q > 0
        if not mask.any():
            raise CalculationError('At least one physical q>0 is required')
        object.__setattr__(self, 'q', _array(q[mask]))
        object.__setattr__(self, 'y', _array(y[mask]))
        object.__setattr__(self, 'energy_keV', e)

    @classmethod
    def from_difference(cls, result, reference, *, kind='D', population=1.0):
        """Consume a v2.0.4 result; intentionally do not retain target geometry."""
        if not isinstance(result, DifferenceResult):
            raise CalculationError('Expected v2.0.4 DifferenceResult')
        m = result.metadata
        if (m['reference']['elements'] != list(reference.elements)
                and tuple(m['reference']['elements']) != reference.elements):
            raise CalculationError('Reference element order differs')
        if not np.array_equal(m['reference']['coordinates_angstrom'], reference.coordinates_angstrom):
            raise CalculationError('Reference geometry differs from observation')
        p = _population(population)
        choices = {'D': ('D_e2', 'D', (m['energy_near_keV'], m['energy_far_keV'])),
                   'near': ('delta_I_near', 'delta_I', (m['energy_near_keV'],)),
                   'far': ('delta_I_far', 'delta_I', (m['energy_far_keV'],))}
        if kind not in choices:
            raise CalculationError('kind must be D, near, or far')
        col, observable, energies = choices[kind]
        return cls(result.table['q_Ainv'], p * result.table[col], observable,
                   energies, m['source'], m['domain_mode'], m['units'],
                   'molecular_workspace', reference.fingerprint, m['precision'])

    @classmethod
    def from_csv(cls, csv_text, *, kind, energy_keV, source, mode='Default',
                 units=UNITS, reference_fingerprint=None):
        """CSV columns q_Ainv and D_e2 or delta_I_e2; metadata supplied explicitly."""
        t = pd.read_csv(StringIO(csv_text))
        col = 'D_e2' if kind == 'D' else 'delta_I_e2'
        if 'q_Ainv' not in t or col not in t:
            raise CalculationError('CSV requires q_Ainv and ' + col)
        return cls(t['q_Ainv'], t[col], kind, energy_keV, source, mode, units,
                   'external_csv', reference_fingerprint)

@dataclass(frozen=True, eq=False)
class CartesianMode:
    name: str
    vectors: np.ndarray
    lower: float
    upper: float
    scale: float = 0.1

    def __post_init__(self):
        a = _array(self.vectors)
        if (not self.name or self.name == 'p' or a.ndim != 2 or a.shape[1] != 3
                or not np.any(a) or not np.isfinite([self.lower,self.upper,self.scale]).all()
                or not self.lower < self.upper or self.scale <= 0):
            raise CalculationError('Invalid Cartesian mode, bounds, or scale')
        object.__setattr__(self, 'vectors', a)

def pair_stretch(reference, i, j, *, name, lower, upper, move='both', scale=0.1):
    """Fixed reference-direction amplitude; not an independently fixed distance."""
    n = len(reference.elements)
    if not (0 <= i < n and 0 <= j < n and i != j) or move not in ('both','i','j'):
        raise CalculationError('Invalid pair or moving endpoint')
    x = reference.coordinates_angstrom
    u = x[j] - x[i]
    u = u / np.linalg.norm(u)
    v = np.zeros_like(x)
    if move == 'both':
        v[i], v[j] = -u/2, u/2
    elif move == 'i':
        v[i] = -u
    else:
        v[j] = u
    return CartesianMode(name,v,lower,upper,scale)

@dataclass(frozen=True, eq=False)
class StructuralModel:
    reference: GeometryFrame
    modes: tuple
    minimum_distance_A: float = 0.75

    def __post_init__(self):
        modes = tuple(self.modes)
        n = len(self.reference.elements)
        if (not modes or len(modes) > 30 or len({m.name for m in modes}) != len(modes)
                or not np.isfinite(self.minimum_distance_A) or self.minimum_distance_A <= 0
                or any(m.vectors.shape != (n,3) for m in modes)):
            raise CalculationError('Invalid structural mode registry')
        # Conservative whole-box collision guard. Reject unsafe/uncertified
        # boxes instead of silently clipping or changing the fit objective.
        i,j,r = pair_distances(self.reference)
        reduction = np.zeros_like(r)
        for m in modes:
            reduction += max(abs(m.lower),abs(m.upper))*np.linalg.norm(
                m.vectors[j]-m.vectors[i],axis=1)
        if np.any(r-reduction <= self.minimum_distance_A):
            raise CalculationError('Cannot certify pair separation over mode bounds; narrow bounds or explicitly revise guard')
        object.__setattr__(self,'modes',modes)

    @property
    def names(self):
        return tuple(m.name for m in self.modes)

    @property
    def bounds(self):
        return np.array([m.lower for m in self.modes]), np.array([m.upper for m in self.modes])

    @property
    def scales(self):
        return np.array([m.scale for m in self.modes])

    def geometry(self, theta):
        theta = _array(theta,(len(self.modes),))
        lo,hi = self.bounds
        if np.any(theta<lo) or np.any(theta>hi):
            raise CalculationError('Mode amplitude outside bounds')
        xyz = self.reference.coordinates_angstrom.copy()
        for a,m in zip(theta,self.modes):
            xyz += a*m.vectors
        return replace(self.reference, frame_id=self.reference.frame_id+':inverse',
                       coordinates_angstrom=xyz, energy_value=None,energy_unit=None,
                       convergence_status='unknown', metadata={'inverse_mode_amplitudes_A':
                           dict(zip(self.names,theta.tolist())),
                           'reference_fingerprint':self.reference.fingerprint,
                           'synthetic_refinement':True})

class InverseForward:
    """Shared forward and analytic geometry-only Jacobian. Cache factors per q/E."""
    def __init__(self, observation, reference, *, factor_provider=None):
        self.obs, self.reference = observation, reference
        if (observation.reference_fingerprint is not None
                and observation.reference_fingerprint != reference.fingerprint):
            raise CalculationError('Observation/reference fingerprint mismatch')
        if len(reference.elements)**2*len(observation.q)>2_000_000:
            raise CalculationError('Stage 1 inverse workload exceeds 2 million atom²×q per evaluation')
        self.tables = {e:factor_table(reference,observation.q,e,observation.source,
                           observation.mode,factor_provider) for e in observation.energy_keV}
        self.i,self.j,_ = pair_distances(reference)
        self.off = {}
        for e in observation.energy_keV:
            self.off[e] = debye_intensity(reference,observation.q,e,observation.source,
                    mode=observation.mode,factor_provider=self._provider).total
        self.provider_metadata = getattr(factor_provider,'metadata',None)
        self.custom_provider = factor_provider is not None

    def _provider(self, el, q, energy, source, *, mode):
        if (source!=self.obs.source or mode!=self.obs.mode or not np.array_equal(q,self.obs.q)):
            raise CalculationError('Cached factor grid mismatch')
        return self.tables[energy][el]

    def unit_response(self, frame, mapping=None):
        frame = align_frames(self.reference,frame,mapping)
        o = self.obs
        if o.kind == 'D':
            d = double_difference(self.reference,frame,o.q,*o.energy_keV,o.source,
                      mode=o.mode,factor_provider=self._provider)
            return d.table['D_e2'].to_numpy(dtype=float)
        e = o.energy_keV[0]
        return np.asarray(debye_intensity(frame,o.q,e,o.source,mode=o.mode,
                       factor_provider=self._provider).total-self.off[e],dtype=float)

    def predict(self, frame, population=1.0, mapping=None):
        # Exact binary intensity mixture: p multiplies the full excited-minus-reference signal.
        return _population(population)*self.unit_response(frame,mapping)

    def jacobian(self, model, theta, population=1.0, *, free_population=False):
        if model.reference.fingerprint!=self.reference.fingerprint:
            raise CalculationError('Structural model/reference mismatch')
        p = _population(population)
        frame = model.geometry(theta)
        q = self.obs.q
        i,j = self.i,self.j
        v = frame.coordinates_angstrom[j]-frame.coordinates_angstrom[i]
        r = np.linalg.norm(v,axis=1)
        g = np.column_stack([np.sum(v*(m.vectors[j]-m.vectors[i]),axis=1)/r
                             for m in model.modes])
        out = np.zeros((len(q),len(model.modes)),dtype=float)
        elements = np.asarray(frame.elements)
        for a in range(0,len(r),512):
            s = slice(a,a+512)
            z = r[s,None]*q[None,:]
            small = abs(z)<1e-3
            dk = np.empty_like(z)
            dk[small] = (-z[small]/3+z[small]**3/30-z[small]**5/840)
            t = z[~small]
            dk[~small] = (t*np.cos(t)-np.sin(t))/(t*t)
            dk *= q[None,:]
            def weight(e):
                f = self.tables[e]
                x = np.array([f[k] for k in elements[i[s]]])
                y = np.array([f[k] for k in elements[j[s]]])
                return np.real(x*np.conj(y))
            w = weight(self.obs.energy_keV[0])
            if self.obs.kind == 'D':
                w -= weight(self.obs.energy_keV[1])
            out += (2*p*w*dk).T @ g[s]
        if free_population:
            out = np.column_stack([out,self.unit_response(frame)])
        return out

def diagnostics(jacobian, scales, *, rtol=1e-10):
    """RMS-normalized, scaled SVD; not noise whitening."""
    j = _array(jacobian)
    if j.ndim!=2 or min(j.shape)==0:
        raise CalculationError('Nonempty 2D Jacobian required')
    s = _array(scales,(j.shape[1],))
    if np.any(s<=0) or not 0<rtol<1:
        raise CalculationError('Invalid positive parameter scales or rank tolerance')
    a = j*s[None,:]/np.sqrt(len(j))
    # Complete V basis when underdetermined, without allocating full U for tall matrices.
    _,sv,vt = np.linalg.svd(a,full_matrices=a.shape[0]<a.shape[1])
    sv = np.pad(sv,(0,a.shape[1]-len(sv)))
    rank = int(np.count_nonzero(sv>rtol*sv[0])) if sv[0]>0 else 0
    norms = np.linalg.norm(a,axis=0)
    normalized = np.divide(a,norms,out=np.zeros_like(a),where=norms>0)
    return {'raw_jacobian':j,'scaled_jacobian':a,'singular_values':sv,
            'right_singular_vectors':vt,'rank':rank,'n_parameters':a.shape[1],
            'condition_number':float(sv[0]/sv[-1]) if rank==a.shape[1] else float('inf'),
            'column_cosine':normalized.T@normalized,'column_norms':norms,
            'rank_rtol':rtol,'parameter_scales':s,'warning':WARNING}

def _metrics(y, prediction):
    r = np.asarray(prediction)-y
    norm = float(np.linalg.norm(y))
    return {'residual':r,'rms':float(np.sqrt(np.mean(r*r))),
            'relative_l2':float(np.linalg.norm(r)/norm) if norm>0 else None}

def candidate_search(forward, candidates, *, population=1.0, fit_population=False,
                     mappings=None):
    """Rank declared candidate frames by RMS. Exact ties remain visible."""
    p = _population(population)
    candidates = tuple(candidates)
    if not 1<=len(candidates)<=1000 or len({c.frame_id for c in candidates})!=len(candidates):
        raise CalculationError('Need 1–1000 unique candidate frame IDs')
    if len(candidates)*len(forward.obs.q)*len(forward.reference.elements)**2>100_000_000:
        raise CalculationError('Candidate workload exceeds 100 million atom²×q×frame budget')
    mappings = {} if mappings is None else mappings
    if set(mappings)-{c.frame_id for c in candidates}:
        raise CalculationError('Mapping supplied for unknown candidate')
    y = forward.obs.y
    rows = []
    for c in candidates:
        unit = forward.unit_response(c,mappings.get(c.frame_id))
        denom = float(unit@unit)
        # Zero template has no population information; return None rather than a fake estimate.
        pop = float(np.clip((unit@y)/denom,0,1)) if fit_population and denom>0 else p
        prediction = pop*unit
        rows.append({'frame_id':c.frame_id,'geometry':align_frames(forward.reference,c,mappings.get(c.frame_id)),
                     'population':None if fit_population and denom==0 else pop,
                     'prediction':prediction,**_metrics(y,prediction),'warning':WARNING})
    return sorted(rows,key=lambda r:r['rms'])

def refine(forward, model, *, population=1.0, fit_population=False,
           starts=None, max_nfev=700, rank_rtol=1e-10):
    """Bounded multistart least squares; never receives the hidden truth."""
    p = _population(population)
    if model.reference.fingerprint!=forward.reference.fingerprint:
        raise CalculationError('Structural model/reference mismatch')
    lo,hi = model.bounds
    scales = model.scales
    if fit_population:
        lo,hi,scales = np.r_[lo,0.],np.r_[hi,1.],np.r_[scales,1.]
    if not isinstance(max_nfev,int) or not 1<=max_nfev<=2000:
        raise CalculationError('max_nfev must be between 1 and 2000')
    n = len(lo)
    if starts is None:
        # Fixed starts independent of y and truth; nonzero mixed starts for free p.
        rng = np.random.default_rng(314159)
        center = np.clip(np.r_[np.zeros(len(model.modes)),p] if fit_population
                         else np.zeros(n),lo,hi)
        starts = [center]+[lo+(hi-lo)*rng.uniform(.15,.85,n) for _ in range(8)]
    starts = tuple(starts)
    if not 1<=len(starts)<=32:
        raise CalculationError('Need 1–32 starts')
    y = forward.obs.y
    normalizer = max(float(np.sqrt(np.mean(y*y))),1e-8)
    def split(x):
        return (x[:-1],float(x[-1])) if fit_population else (x,p)
    def predict(x):
        theta, pop = split(x)
        return forward.predict(model.geometry(theta),pop)
    def fun(x):
        return (predict(x)-y)/normalizer
    def jac(x):
        theta,pop = split(x)
        return forward.jacobian(model,theta,pop,free_population=fit_population)/normalizer
    runs = []
    for st in starts:
        st = _array(st,(n,))
        if np.any(st<lo) or np.any(st>hi):
            raise CalculationError('Initial guess outside bounds')
        opt = least_squares(fun,st,jac=jac,bounds=(lo,hi),method='trf',
                            x_scale=scales,ftol=1e-12,xtol=1e-12,gtol=1e-12,
                            max_nfev=max_nfev)
        prediction = predict(opt.x)
        runs.append({'parameters':opt.x.copy(),'start':st.copy(),'success':bool(opt.success),
                     'status':int(opt.status),'message':str(opt.message),'nfev':int(opt.nfev),
                     'active_mask':opt.active_mask.copy(),'prediction':prediction,
                     **_metrics(y,prediction)})
    converged = [r for r in runs if r['success']]
    best = min(converged or runs,key=lambda r:r['rms'])
    theta,pop = split(best['parameters'])
    j = forward.jacobian(model,theta,pop,free_population=fit_population)
    info = diagnostics(j,scales,rtol=rank_rtol)
    return {**best,'parameter_names':model.names+(('p',) if fit_population else ()),
            'population':pop,'geometry':model.geometry(theta),'diagnostics':info,
            'all_starts':runs,'local_full_rank':info['rank']==len(scales),
            'zero_signal':bool(np.all(y==0)), 'observation_origin':forward.obs.origin,
            'source':forward.obs.source,'custom_factor_provider':forward.custom_provider,
            'forward_precision':'standard v2.0.4','warning':WARNING}
