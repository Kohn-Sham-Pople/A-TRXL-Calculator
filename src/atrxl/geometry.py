"""Immutable, provenance-linked Cartesian geometries (Angstrom)."""
from dataclasses import dataclass,field,replace
import hashlib,json
import numpy as np
import xraydb
from .validation import CalculationError
MAX_ATOMS=2000
class GeometryError(CalculationError): pass

@dataclass(frozen=True,eq=False)
class GeometryFrame:
    frame_id: str
    source_file: str
    job_index: int
    frame_index: int
    calculation_type: str
    elements: tuple[str,...]
    atomic_numbers: tuple[int,...]
    coordinates_angstrom: np.ndarray
    source_sha256: str=''
    energy_value: float|None=None
    energy_unit: str|None=None
    convergence_status: str='unknown'
    scan_coordinate: object=None
    irc_direction: str|None=None
    metadata: dict=field(default_factory=dict)

    def __post_init__(self):
        xyz=np.array(self.coordinates_angstrom,dtype=np.float64,copy=True)
        n=len(self.elements)
        if not self.frame_id or n<1 or n>MAX_ATOMS or len(self.atomic_numbers)!=n or xyz.shape!=(n,3):
            raise GeometryError(f'Geometry needs 1–{MAX_ATOMS} atoms, matching identities and N×3 coordinates')
        if not np.isfinite(xyz).all(): raise GeometryError('Nonfinite Cartesian coordinates')
        for el,z in zip(self.elements,self.atomic_numbers):
            if not isinstance(z,(int,np.integer)) or z<1 or z>118 or xraydb.atomic_symbol(int(z))!=el:
                raise GeometryError('Atomic symbol/number mismatch or unsupported dummy atom')
        if self.energy_value is not None and (not np.isfinite(self.energy_value) or not self.energy_unit):
            raise GeometryError('Energy must be finite with an explicit unit')
        # Duplicate atoms are invalid molecular structures, rather than an implicit
        # self-term/pair merger. q=0 is handled in the scattering sinc limit.
        if n>1:
            for start in range(0,n,128):
                dist=np.linalg.norm(xyz[start:start+128,None,:]-xyz[None,:,:],axis=2)
                if not np.isfinite(dist).all(): raise GeometryError('Pair distance overflow from extreme coordinates')
                rows=np.arange(start,min(start+128,n));dist[np.arange(len(rows)),rows]=np.inf
                if np.any(dist<1e-8): raise GeometryError('Coincident/duplicate atomic centers')
        xyz.setflags(write=False)
        object.__setattr__(self,'coordinates_angstrom',xyz)
        object.__setattr__(self,'elements',tuple(self.elements))
        object.__setattr__(self,'atomic_numbers',tuple(int(z) for z in self.atomic_numbers))

    def record(self):
        import copy
        return {name:(getattr(self,name).tolist() if name=='coordinates_angstrom' else copy.deepcopy(getattr(self,name))) for name in self.__dataclass_fields__}

    @property
    def fingerprint(self):
        return hashlib.sha256(self.coordinates_angstrom.tobytes()+repr(self.atomic_numbers).encode()).hexdigest()

def make_frame(elements,coordinates,*,name='constructed geometry',frame_index=0,metadata=None):
    """Explicit mathematical/example geometry, not a Gaussian parser validation sample."""
    elements=tuple(elements);sha=hashlib.sha256(json.dumps([elements,np.asarray(coordinates).tolist()]).encode()).hexdigest()
    return GeometryFrame(sha[:16]+f':0:{frame_index}',name,0,frame_index,'Cartesian',elements,
                         tuple(xraydb.atomic_number(el) for el in elements),coordinates,sha,metadata=metadata or {})

def align_frames(reference,target,mapping=None):
    if len(reference.elements)!=len(target.elements): raise GeometryError('Reference/target atom counts differ')
    n=len(reference.elements)
    if mapping is None:
        if reference.atomic_numbers!=target.atomic_numbers:
            raise GeometryError('Element order differs: provide an explicit validated target-index mapping')
        return target
    a=np.asarray(mapping)
    if a.shape!=(n,) or a.dtype.kind not in 'iu' or sorted(a.tolist())!=list(range(n)):
        raise GeometryError('Atom mapping must be a zero-based bijection of all target atom indices')
    if tuple(target.atomic_numbers[i] for i in a)!=reference.atomic_numbers:
        raise GeometryError('Atom mapping violates element identity')
    return replace(target,elements=reference.elements,atomic_numbers=reference.atomic_numbers,
                   coordinates_angstrom=target.coordinates_angstrom[a],
                   metadata={**target.metadata,'explicit_target_index_mapping':a.tolist()})

def pair_distances(frame):
    i,j=np.triu_indices(len(frame.elements),1)
    return i,j,np.linalg.norm(frame.coordinates_angstrom[i]-frame.coordinates_angstrom[j],axis=1)

def validate_frames(frames):
    if len({f.frame_id for f in frames})!=len(frames): raise GeometryError('Duplicate frame_id')
    if not frames: raise GeometryError('No Cartesian geometries parsed')
    return frames
