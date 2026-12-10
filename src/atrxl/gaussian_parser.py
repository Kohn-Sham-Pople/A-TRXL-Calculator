"""cclib-primary Gaussian parser with position-verified evidence, never execution.
IRC accepted CURRENT STRUCTURE tables supplement cclib's corrector geometries.
Energy is left missing when coordinate/energy correspondence is not demonstrable.
"""
from dataclasses import replace
from pathlib import Path
from io import StringIO
import hashlib,re,warnings
import numpy as np
import xraydb
import cclib
from cclib.parser.data import ccData
from cclib.parser import utils
from .geometry import GeometryFrame,GeometryError,validate_frames
from .gaussian_irc import NUM, Endpoint, directions, summary_energies

def number(value): return float(value.replace('D','E').replace('d','e'))

def _frame(coords,z,sha,name,job,index,kind,**kwargs):
    return GeometryFrame(f'{sha[:20]}:j{job}:f{index}',name,job,index,kind,
                         tuple(xraydb.atomic_symbol(int(v)) for v in z),tuple(int(v) for v in z),coords,sha,**kwargs)

def parse_input(text,name,sha):
    chunks=re.split(r'^\s*--Link1--\s*$',text,flags=re.M|re.I);frames=[]
    for job,chunk in enumerate(chunks):
        lines=chunk.splitlines();route_start=next((i for i,l in enumerate(lines) if l.lstrip().startswith('#')),None)
        if route_start is None: raise GeometryError('Gaussian input lacks route section')
        i=route_start
        while i<len(lines) and lines[i].strip(): i+=1
        route=' '.join(lines[route_start:i])
        if re.search(r'geom\s*=\s*(?:\([^)]*(?:check|allcheck)|\w*check)',route,re.I):
            raise GeometryError('Checkpoint-dependent geometry is unsupported; supply explicit Cartesian coordinates')
        i+=1
        while i<len(lines) and not lines[i].strip(): i+=1
        title=[]
        while i<len(lines) and lines[i].strip(): title.append(lines[i]);i+=1
        while i<len(lines) and not lines[i].strip(): i+=1
        if i>=len(lines) or not re.fullmatch(r'\s*-?\d+\s+\d+\s*',lines[i]):
            raise GeometryError('Gaussian input charge/multiplicity section is missing or unsupported')
        charge,multiplicity=map(int,lines[i].split())
        if multiplicity<1: raise GeometryError('Multiplicity must be positive')
        i+=1;z=[];xyz=[]
        while i<len(lines) and lines[i].strip():
            fields=lines[i].replace(',',' ').split();i+=1
            if len(fields) not in (4,5): raise GeometryError('Only Cartesian molecular specifications are supported, not Z-matrix or ONIOM')
            symbol=fields[0]
            try: zz=int(symbol) if symbol.isdigit() else xraydb.atomic_number(symbol)
            except Exception as exc: raise GeometryError('Invalid atomic symbol in Gaussian input') from exc
            if not zz or xraydb.atomic_symbol(zz)!=symbol and not symbol.isdigit(): raise GeometryError('Unsupported atomic symbol/annotation')
            if len(fields)==5 and fields[1] not in ('0','-1'): raise GeometryError('Unsupported Cartesian freeze flag')
            try: xyz.append([number(v) for v in fields[-3:]])
            except ValueError as exc: raise GeometryError('Z-matrix or nonnumeric coordinates are unsupported') from exc
            z.append(zz)
        units=re.search(r'\bunits\s*=\s*(\([^)]*\)|\S+)',route,re.I)
        if units:
            if re.search(r'bohr|atomic|\bau\b',units.group(1),re.I): xyz=utils.convertor(np.asarray(xyz),'bohr','Angstrom')
            elif not re.search(r'ang',units.group(1),re.I): raise GeometryError('Unrecognized Gaussian Cartesian input length units')
        frames.append(_frame(xyz,z,sha,name,job,0,'Gaussian Cartesian input',metadata={'route':route,'title':' '.join(title),'charge':charge,'multiplicity':multiplicity,'coordinates_unit':'Å','warnings':['Input geometry only; Gaussian was not executed.']}))
    return validate_frames(frames)

def parse_xyz(text,name,sha):
    lines=text.splitlines();frames=[];i=0
    while i<len(lines):
        if not lines[i].strip(): i+=1;continue
        try: n=int(lines[i])
        except ValueError as exc: raise GeometryError('Invalid XYZ atom count') from exc
        if not 1<=n<=2000 or i+n+2>len(lines): raise GeometryError('Incomplete or oversized XYZ frame')
        title=lines[i+1];xyz=[];z=[]
        for line in lines[i+2:i+n+2]:
            fields=line.split()
            if len(fields)!=4: raise GeometryError('XYZ requires symbol and three Cartesian coordinates')
            zz=xraydb.atomic_number(fields[0])
            if not zz: raise GeometryError('Invalid XYZ element')
            try: xyz.append([number(v) for v in fields[1:]])
            except ValueError as exc: raise GeometryError('Invalid XYZ coordinate') from exc
            z.append(zz)
        frames.append(_frame(xyz,z,sha,name,0,len(frames),'XYZ',metadata={'title':title,'coordinates_unit':'Å','warnings':['XYZ specifies coordinates, not validated electronic energies.']}));i+=n+2
    return validate_frames(frames)

def _table(lines,start):
    z=[];coords=[];last=start
    for k in range(start+1,min(len(lines),start+2010)):
        fields=lines[k].split()
        isrow=len(fields) in (5,6) and fields[0].isdigit() and re.fullmatch(r'-?\d+',fields[1])
        if isrow:
            try: xyz=[number(v) for v in fields[-3:]]
            except ValueError: isrow=False
        if isrow:
            if int(fields[0])!=len(z)+1: raise GeometryError('Nonsequential Gaussian atom centers')
            z.append(int(fields[1]));coords.append(xyz);last=k
        elif z: break
        elif k-start>12: return None
    return (np.asarray(coords),tuple(z),last) if z else None

def _route(lines):
    for i,line in enumerate(lines):
        if line.lstrip().startswith('#'):
            r=[]
            for value in lines[i:]:
                if not value.strip() or re.match(r'^\s*-{5,}',value): break
                r.append(value.strip())
            return ' '.join(r)
    return ''

def _scan_coordinate_kinds(lines):
    """Read named coordinates from their positions in the echoed Gaussian Z-matrix."""
    kinds = {}
    for index, line in enumerate(lines):
        if "Symbolic Z-matrix:" not in line:
            continue
        for row in lines[index + 1:]:
            if "Variables:" in row or "Constants:" in row or not row.strip():
                break
            fields = row.split()
            if not re.fullmatch(r"[A-Za-z][A-Za-z0-9]*", fields[0]):
                continue
            for kind, place in zip(("R", "A", "D"), (2, 4, 6)):
                if len(fields) > place and fields[place-1].isdigit() and re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", fields[place]):
                    kinds.setdefault(fields[place], set()).add(kind)
    return {name: next(iter(values)) for name, values in kinds.items() if len(values) == 1}


def parse_output(text,name,sha):
    # Internal Link1 continuation boundaries are real job boundaries, not every
    # "Entering Link 1" executable invocation within a Gaussian job.
    pieces=re.split(r'^\s*(?:Link1:\s+Proceeding to internal job step number.*|--Link1--)\s*$',text,flags=re.M|re.I)
    jobs=[]
    for piece in pieces:
        jobs.extend(re.split(r'(?=^\s*Entering Gaussian System)',piece,flags=re.M))
    jobs=[job for job in jobs if job.strip() and re.search(r'Entering Gaussian System|^\s*#|orientation:|CURRENT STRUCTURE',job,re.I|re.M)]
    if not any(re.search(r'orientation:|CURRENT STRUCTURE',job,re.I) for job in jobs): raise GeometryError('No recognizable Gaussian Cartesian output blocks')
    allframes=[];skipped_jobs=[]
    for job_index,job in enumerate(jobs):
        if not re.search(r'orientation:|CURRENT STRUCTURE',job,re.I):
            skipped_jobs.append(job_index);continue
        lines=job.splitlines();route=_route(lines)
        scan_evidence=bool(re.search(r'Number of optimizations in scan|on scan point\s+\d+|potential surface scan|^\s*!.*\bScan\s*!',job,re.I|re.M)) or bool(re.search(r'\bscan\b',route,re.I))
        kind='IRC' if re.search(r'\birc\b',route,re.I) or 'reaction path following' in job.lower() else ('Relaxed Scan' if scan_evidence and re.search(r'\bopt\b',route,re.I) else ('Unrelaxed Scan' if scan_evidence else ('Optimization' if re.search(r'\bopt\b',route,re.I) else 'Single Point')))
        try:
            with warnings.catch_warnings(record=True) as caught:
                data=cclib.parser.Gaussian(StringIO(job),loglevel=50).parse()
        except Exception as exc: raise GeometryError(f'cclib could not parse job {job_index}: {type(exc).__name__}: {exc}') from exc
        if not hasattr(data,'atomcoords') or not hasattr(data,'atomnos'): raise GeometryError('cclib found no atomic Cartesian geometry')
        coordinate_kinds=_scan_coordinate_kinds(lines) if kind.endswith('Scan') else {}
        direction_by_line = list(directions(lines)) if kind == 'IRC' else ()
        raw=[];scfs=[]
        for line_index,line in enumerate(lines):
            if re.search(r'(Standard|Input|Z-Matrix) orientation:',line):
                if 'Angstrom' not in '\n'.join(lines[line_index:line_index+5]): continue
                table=_table(lines,line_index)
                if table and any(z<=0 for z in table[1]): raise GeometryError('Gaussian dummy/ghost centers are unsupported; no automatic atom removal')
                if table: raw.append({'line':line_index,'end':table[2],'xyz':table[0],'z':table[1],'standard':'Standard orientation' in line})
            m=re.search(r'SCF Done:.*?=\s*('+NUM+r')\s+A\.U\.',line)
            if m: scfs.append((line_index,number(m.group(1))))
        canonical=[r for r in raw if r['standard']] or raw
        cursor=0;frames=[]
        scancoords=getattr(data,'scancoords',None);scanenergies=getattr(data,'scanenergies',None)
        status=getattr(data,'optstatus',None);done=[i for i,s in enumerate(status) if s&ccData.OPT_DONE] if status is not None and len(status)==len(data.atomcoords) else []
        for idx,coords in enumerate(data.atomcoords):
            notes=[str(w.message) for w in caught];match=None
            for k in range(cursor,len(canonical)):
                block=canonical[k]
                if tuple(data.atomnos)==block['z'] and np.shape(coords)==block['xyz'].shape and np.allclose(coords,block['xyz'],rtol=0,atol=5.1e-7):
                    match=k;cursor=k+1;break
            ev=None;unit=None;meta={'parser':'cclib','cclib_version':cclib.__version__,'cclib_frame_index':idx,'molecular_charge':getattr(data,'charge',None),'multiplicity':getattr(data,'mult',None),'gaussian_package_version':data.metadata.get('package_version'),'route':route,'job_normal_termination':bool(data.metadata.get('success',False)),'role':'intermediate' if kind in ('Optimization','Relaxed Scan','IRC') else 'single_point','warnings':notes,'coordinates_unit':'Å'}
            pos=-1;endpos=-1
            if match is not None:
                block=canonical[match];pos=block['line'];endpos=canonical[match+1]['line'] if match+1<len(canonical) else len(lines)
                energy_records=[(k,v) for k,v in enumerate(scfs) if pos<v[0]<endpos]
                meta['orientation_line_1based']=pos+1
                if len(energy_records)==1:
                    energy_idx,(_,hartree)=energy_records[0];cce=getattr(data,'scfenergies',[])
                    converted=utils.convertor(hartree,'hartree','eV')
                    if energy_idx<len(cce) and abs(cce[energy_idx]-converted)<1e-6:
                        ev=float(cce[energy_idx]);unit='eV';meta['energy_evidence']='unique SCF Done A.U. in this coordinate block, confirmed against cclib eV';meta['energy_method']='SCF (not necessarily final correlated energy)'
            if ev is None: notes.append('No unambiguous coordinate-to-SCF-energy mapping; energy left missing.')
            flag=int(status[idx]) if status is not None and len(status)==len(data.atomcoords) else ccData.OPT_UNKNOWN
            meta['cclib_optstatus']=flag
            if status is not None and len(status)!=len(data.atomcoords): notes.append('cclib status/coordinate counts differ; convergence flags not guessed.')
            state='unknown'
            if kind in ('Optimization','Relaxed Scan'):
                evidence='\n'.join(lines[max(pos,0):endpos])
                if flag&ccData.OPT_UNCONVERGED: state='unconverged'
                elif flag&ccData.OPT_DONE and 'Optimization completed' in evidence: state='converged';meta['role']='optimized_endpoint'
                else: state='intermediate'
            elif kind=='IRC': state='corrector_iteration';meta['role']='irc_intermediate'
            coordinate=None;iteration_direction=None
            if kind=='IRC' and pos>=0:
                general, _, current = direction_by_line[pos]
                iteration_direction = current or general
                meta['ts_reference']='checkpoint/explicit output only; first cclib iteration is not assumed TS'
            if kind.endswith('Scan') and scancoords is not None and scanenergies is not None:
                candidates=done if kind=='Relaxed Scan' else list(range(len(data.atomcoords)))
                if len(candidates)==len(scancoords)==len(scanenergies) and idx in candidates:
                    scan_idx=candidates.index(idx)
                    if np.allclose(coords,scancoords[scan_idx],rtol=0,atol=5.1e-7):
                        meta['role']='scan_endpoint';meta['scan_point_index']=scan_idx;meta['scannames']=getattr(data,'scannames',[])
                        parms=getattr(data,'scanparm',None)
                        coordinate=[float(p[scan_idx]) for p in parms] if parms is not None and all(len(p)==len(scancoords) for p in parms) else None
                        meta['scan_energy_eV']=float(scanenergies[scan_idx]);meta['scan_energy_mapping']='cclib scancoords/scanenergies with exact endpoint coordinate agreement'
                        if ev is None: ev=float(scanenergies[scan_idx]);unit='eV'
                else: notes.append('Scan summary lengths do not prove endpoint alignment; scan coordinate not assigned.')
            if kind=='Relaxed Scan' and pos>=0:
                evidence='\n'.join(lines[pos:endpos])
                point=re.search(r'on scan point\s+(\d+)\s+out of\s+(\d+)',evidence,re.I)
                if point:
                    pi,total=int(point.group(1))-1,int(point.group(2))
                    meta['scan_point_index']=pi;meta['scan_point_mapping']='explicit Gaussian on-scan-point line within matched coordinate evaluation block'
                    meta['scannames']=getattr(data,'scannames',[])
                    if state in ('converged','unconverged'):
                        meta['role']='scan_endpoint' if state=='converged' else 'scan_failed_endpoint'
                    parms=getattr(data,'scanparm',None)
                    if parms is not None and all(len(p)==total for p in parms): coordinate=[float(p[pi]) for p in parms]
                    if scanenergies is not None and len(scanenergies)==total:
                        meta['scan_energy_eV']=float(scanenergies[pi])
                    if scancoords is None or len(scancoords)!=total:
                        notes.append('cclib scancoords incomplete; endpoint identified by official optstatus, printed convergence and explicit scan point, not by zipping summary arrays.')
            if coordinate_kinds:
                meta['scan_coordinate_kinds']=coordinate_kinds
            frames.append((pos if pos>=0 else len(lines)+idx,_frame(coords,data.atomnos,sha,name,job_index,idx,kind,energy_value=ev,energy_unit=unit,convergence_status=state,scan_coordinate=coordinate,irc_direction=iteration_direction,metadata=meta)))
        if kind=='IRC':
            # cclib 1.8.1 atomcoords contains predictor/corrector inputs, not all
            # accepted geometries. Parse explicitly identified CURRENT STRUCTURE
            # blocks as supplements. Never call the first cclib frame the TS.
            endpoints = []
            accepted = []
            for line_index,line in enumerate(lines):
                m=re.search(r'Point Number:\s*(\d+)\s+Path Number:\s*(\d+)',line)
                if not m or 'CURRENT STRUCTURE' not in '\n'.join(lines[line_index:line_index+5]): continue
                table=_table(lines,line_index+2)
                if table is None: continue
                coords,z,end=table
                if z!=tuple(data.atomnos): raise GeometryError('IRC accepted-point atomic order differs from cclib identity')
                context='\n'.join(lines[max(0,line_index-65):line_index])
                point, path = map(int, m.groups())
                general, announced_point, current = direction_by_line[line_index]
                direction = current if announced_point == point else general
                tail='\n'.join(lines[end+1:end+12]);rc=re.search(r'NET REACTION COORDINATE UP TO THIS POINT\s*=\s*('+NUM+r')',tail)
                endpoint = Endpoint(line_index, point, path, direction, rc[1] if rc else None)
                endpoints.append(endpoint)
                coordinate = float(endpoint.coordinate) if endpoint.coordinate is not None else None
                notes=['Accepted CURRENT STRUCTURE supplement: cclib predictor/corrector coordinates are separate frames.']
                if direction is None and point != 0:
                    notes.append('IRC direction could not be verified; native reaction coordinate retained.')
                energy=None;unit=None
                # Exact coordinate agreement with a position-verified cclib frame
                # can provide energy; nearest-neighbour matching is forbidden.
                exact=[f for _,f in frames if np.shape(f.coordinates_angstrom)==coords.shape and np.array_equal(f.coordinates_angstrom,coords) and f.energy_value is not None]
                if len(exact)==1: energy=exact[0].energy_value;unit=exact[0].energy_unit
                correction=re.findall(r'Corrected End Point Energy\s*=\s*('+NUM+r')',context)
                if energy is None: notes.append('No uniquely matching evaluated SCF geometry for this accepted endpoint.')
                metadata={'parser':'cclib + explicit Gaussian IRC endpoint evidence','cclib_version':cclib.__version__,'role':'irc_endpoint','irc_point_number':point,'irc_path_number':path,'orientation_line_1based':line_index+1,
                          'reaction_coordinate_unit':'sqrt(amu)·bohr' if 'sqrt(amu)*bohr' in job else 'unstated Gaussian reaction coordinate',
                          'irc_net_coordinate_printed':endpoint.coord_text,
                          'ts_reference':'explicit point zero' if point==0 else 'checkpoint TS; no TS geometry inferred from first iteration',
                          'corrected_endpoint_energy_raw':number(correction[-1]) if correction else None,
                          'corrected_endpoint_energy_printed':correction[-1] if correction else None,
                          'corrected_endpoint_energy_unit':'not explicitly stated in local table; no conversion applied',
                          'job_normal_termination':bool(data.metadata.get('success',False)),'warnings':notes,'coordinates_unit':'Å'}
                state='irc_corrector_converged' if re.search(r'Delta-x Convergence Met',context) else 'irc_accepted_convergence_unknown'
                accepted.append((line_index,_frame(coords,z,sha,name,job_index,0,kind,energy_value=energy,energy_unit=unit,convergence_status=state,scan_coordinate=coordinate,irc_direction=direction,metadata=metadata)))
            native = summary_energies(lines, endpoints)
            for line_index, frame in accepted:
                if line_index in native:
                    frame.metadata['irc_summary_energy'] = native[line_index]
                elif frame.energy_value is None:
                    frame.metadata['warnings'].append('No unique native IRC summary energy for this endpoint; profile energy is missing.')
            frames.extend(accepted)
        for frame_idx,(_,frame) in enumerate(sorted(frames,key=lambda item:item[0])):
            allframes.append(replace(frame,frame_id=f'{sha[:20]}:j{job_index}:f{frame_idx}',frame_index=frame_idx))
    if skipped_jobs:
        for frame in allframes: frame.metadata['jobs_without_printed_cartesian_geometry']=skipped_jobs
    return validate_frames(allframes)

def parse_geometry(data,name='geometry.out'):
    """Accept bytes/text or pathlib.Path; extension dispatch never renames .out."""
    if isinstance(data,Path): name=data.name;raw=data.read_bytes()
    elif isinstance(data,bytes): raw=data
    elif isinstance(data,str): raw=data.encode()
    else: raise GeometryError('Expected uploaded bytes/text or pathlib.Path')
    if len(raw)>64*1024*1024: raise GeometryError('Parser input exceeds 64 MiB safety limit; split jobs first')
    text=raw.decode('utf-8',errors='replace');sha=hashlib.sha256(raw).hexdigest();suffix=Path(name).suffix.lower()
    if suffix in ('.gjf','.com'): return parse_input(text,name,sha)
    if suffix=='.xyz': return parse_xyz(text,name,sha)
    if suffix in ('.out','.log'): return parse_output(text,name,sha)
    raise GeometryError('Supported formats: .gjf, .com, .out, .log, .xyz; fchk is not implemented')
