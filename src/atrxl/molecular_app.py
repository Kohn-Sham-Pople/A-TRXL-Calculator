"""Streamlit molecular workspace; scientific modules remain GUI-independent."""
from pathlib import Path
from io import BytesIO
import hashlib,json
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from .gaussian_parser import parse_geometry
from .geometry import align_frames,GeometryError
from .debye import molecular_domain
from .difference import double_difference,path_evolution
from .pair_analysis import pair_analysis,CLASSES
from .geometry_visualization import molecule_figure
from .molecular_export import package_result,json_export,csv_export,normal
from .sources import SOURCES
from .validation import q_grid,CalculationError
from .plotting import interactive as _interactive,png as _png

def interactive(x,series,xlabel,title):
    return _interactive(x,series,xlabel,title,ylabel="Relative coherent intensity / difference (electrons²)")

def png(x,series,xlabel,title):
    return _png(x,series,xlabel,title,ylabel="Relative coherent intensity / difference (electrons²)")

@st.cache_data(show_spinner='Parsing Gaussian Cartesian evidence…',max_entries=8)
def parsed(raw,name): return parse_geometry(raw,name)

def render_workspace():
    st.header('Debye Scattering & Double Difference')
    st.info('Reference = pump-off; target = pump-on. Geometry-only independent atoms; coherent relative electrons². Scan/IRC frames are not pump–probe times.')
    files=st.file_uploader('Gaussian / XYZ files (one or more)',type=['gjf','com','out','log','xyz'],accept_multiple_files=True,key='molecular_files')
    frames=[];seen=set()
    # Test/demo injection holds validated GeometryFrames, never mock numeric results.
    frames.extend(st.session_state.get('molecular_test_frames',[]))
    for upload in files or []:
        raw=upload.getvalue();sha=hashlib.sha256(raw).hexdigest()
        if sha in seen: st.warning('Duplicate input artifact ignored: '+upload.name);continue
        seen.add(sha)
        try: frames.extend(parsed(raw,upload.name))
        except (GeometryError,ValueError) as exc: st.error(upload.name+': '+str(exc))
    if not frames:
        st.write('Upload .out directly; extension changes are unnecessary. Cartesian input/XYZ examples are in examples/. Parsing never runs Gaussian.')
        return
    if len({f.frame_id for f in frames})!=len(frames): st.error('Duplicate frame IDs; remove repeated artifacts.');return
    st.subheader('Scan / IRC Explorer')
    rows=[{'frame_id':f.frame_id,'file':f.source_file,'job':f.job_index,'frame':f.frame_index,'type':f.calculation_type,'role':f.metadata.get('role','Cartesian'),'convergence':f.convergence_status,'energy':f.energy_value,'energy_unit':f.energy_unit,'raw_IRC_energy_unverified_unit':f.metadata.get('corrected_endpoint_energy_raw'),'coordinate':str(f.scan_coordinate),'direction':f.irc_direction,'warnings':'; '.join(f.metadata.get('warnings',[]))} for f in frames]
    st.dataframe(pd.DataFrame(rows),hide_index=True)
    include=st.checkbox('Include intermediate / unconverged frames in selectors',value=False,key='molecular_include_all')
    endpoints=[f for f in frames if f.metadata.get('role') in ('scan_endpoint','irc_endpoint','optimized_endpoint','single_point') or f.calculation_type in ('XYZ','Gaussian Cartesian input')]
    available=frames if include or not endpoints else endpoints
    profile=go.Figure()
    # Different files/jobs/units are separate traces; no arbitrary eV/Hartree conversion.
    groups={}
    for f in available:
        if f.energy_value is not None:
            groups.setdefault((f.source_file,f.job_index,f.energy_unit),[]).append(f)
        elif f.metadata.get('corrected_endpoint_energy_raw') is not None:
            groups.setdefault((f.source_file,f.job_index,'raw corrected endpoint energy; unit unverified'),[]).append(f)
    profile_unit=st.selectbox('Energy profile unit / evidence',sorted({key[2] for key in groups}),key='molecular_profile_unit') if groups else None
    for (name,job,unit),group in groups.items():
        if unit!=profile_unit: continue
        profile.add_trace(go.Scatter(x=[f.frame_index for f in group],y=[f.energy_value if f.energy_value is not None else f.metadata['corrected_endpoint_energy_raw'] for f in group],customdata=[[f.frame_id] for f in group],mode='markers+lines',name=f'{name} job {job} ({unit})',hovertemplate='Frame %{customdata[0]}<br>Energy %{y}'))
    selected_id=None
    if groups:
        profile.update_layout(xaxis_title='File frame order (not time)',yaxis_title='Electronic energy ('+str(profile_unit)+')')
        event=st.plotly_chart(profile,key='molecular_profile',on_select='rerun',selection_mode='points')
        points=event.selection.points if event and hasattr(event,'selection') else []
        if points: selected_id=points[-1]['customdata'][0]
    if any(f.metadata.get('role')=='irc_endpoint' and f.energy_value is None for f in available):
        st.warning('Some accepted IRC geometries have no provable evaluated SCF energy. Their energies remain missing; raw corrected endpoint values are retained without assumed units in metadata.')
    coord=[f for f in available if f.scan_coordinate is not None]
    if coord:
        choices={}
        for f in coord:
            width=len(f.scan_coordinate) if isinstance(f.scan_coordinate,list) else 1
            for k in range(width):
                names=f.metadata.get('scannames',[])
                semantic=names[k] if k<len(names) else f.metadata.get('reaction_coordinate_unit','native parameter')
                choices[(f.source_file,f.job_index,k)]=f'{f.source_file} job {f.job_index}: {semantic}'
        choice=st.selectbox('Coordinate profile parameter',list(choices),format_func=choices.get,key='molecular_coordinate_choice')
        group=[f for f in coord if (f.source_file,f.job_index)==choice[:2]];k=choice[2]
        cf=go.Figure(go.Scatter(x=[f.frame_index for f in group],y=[f.scan_coordinate[k] if isinstance(f.scan_coordinate,list) else f.scan_coordinate for f in group],mode='lines+markers',name=choices[choice]))
        cf.update_layout(xaxis_title='File frame order (not time)',yaxis_title=choices[choice]+' · native units (no conversion)')
        st.plotly_chart(cf,key='molecular_coordinate_profile')
    ids=[f.frame_id for f in available];lookup={f.frame_id:f for f in available}
    if st.session_state.get('molecular_ref') not in ids: st.session_state['molecular_ref']=ids[0]
    if selected_id!=st.session_state.get('molecular_profile_last_id'):
        if selected_id in ids: st.session_state['molecular_target']=selected_id
        st.session_state['molecular_profile_last_id']=selected_id
    if st.session_state.get('molecular_target') not in ids: st.session_state['molecular_target']=ids[-1]
    def label(fid):
        f=lookup[fid];return f'{f.source_file} · job {f.job_index} frame {f.frame_index} · {f.metadata.get("role",f.calculation_type)}'
    a,b=st.columns(2)
    rid=a.selectbox('Reference (pump-off)',ids,format_func=label,key='molecular_ref')
    tid=b.selectbox('Target (pump-on)',ids,format_func=label,key='molecular_target')
    ref,target=lookup[rid],lookup[tid]
    mapping_text=st.text_input('Explicit zero-based target atom-index mapping (JSON list; blank = declared ordering)',key='molecular_mapping')
    mapping=None
    try:
        if mapping_text.strip(): mapping=json.loads(mapping_text)
        aligned=align_frames(ref,target,mapping)
    except (GeometryError,ValueError) as exc: st.error(str(exc));return
    for key,default in [('molecular_atom_i',0),('molecular_atom_j',min(1,len(ref.elements)-1))]:
        if not 0<=st.session_state.get(key,default)<len(ref.elements): st.session_state[key]=default
    a,b=st.columns(2)
    atom_i=a.number_input('Selected atom i (zero-based)',min_value=0,max_value=len(ref.elements)-1,value=0,key='molecular_atom_i')
    atom_j=b.number_input('Selected atom j (zero-based)',min_value=0,max_value=len(ref.elements)-1,value=min(1,len(ref.elements)-1),key='molecular_atom_j')
    selection=(int(atom_i),int(atom_j))
    r0=np.linalg.norm(ref.coordinates_angstrom[atom_i]-ref.coordinates_angstrom[atom_j]);r1=np.linalg.norm(aligned.coordinates_angstrom[atom_i]-aligned.coordinates_angstrom[atom_j])
    st.write(f'Selected distance: off {r0:.8f} Å, on {r1:.8f} Å, Δr {r1-r0:+.8f} Å')
    a,b=st.columns(2)
    a.plotly_chart(molecule_figure(ref,selection),key='molecular_ref_3d')
    b.plotly_chart(molecule_figure(aligned,selection),key='molecular_target_3d')
    st.caption('Bonds use covalent-radius proximity for display only. Debye includes all i<j bonded AND nonbonded pairs.')
    with st.expander('Selected geometry provenance / parsing evidence'):
        st.json(normal({'reference':ref.record(),'target':target.record()}))
    a,b,c=st.columns(3)
    source=a.selectbox('Molecular scattering source',SOURCES,key='molecular_source')
    near=b.number_input('Molecular Enear (keV)',value=13.45,format='%.6f',key='molecular_near')
    far=c.number_input('Molecular Efar (keV)',value=12.,format='%.6f',key='molecular_far')
    a,b,c=st.columns(3)
    qlo=a.number_input('Molecular q minimum (Å⁻¹)',value=.2,key='molecular_qlo')
    qhi=b.number_input('Molecular q maximum (Å⁻¹)',value=6.,key='molecular_qhi')
    step=c.number_input('Molecular q step (Å⁻¹)',value=.02,format='%.6f',key='molecular_qstep')
    mode=st.selectbox('Molecular domain mode',['Default','Extended'],key='molecular_mode')
    precision=st.selectbox('Four-intensity precision',['standard','high'],format_func=lambda p:'65 decimal digits (slower)' if p=='high' else 'Native factors, extended accumulator',key='molecular_precision')
    target_el=st.selectbox('Target anomalous element',sorted(set(ref.elements)|{'Br'}),index=sorted(set(ref.elements)|{'Br'}).index('Br'),key='molecular_target_element')
    if target_el not in ref.elements: st.warning('Selected anomalous element is absent: all pairs are nonTarget–nonTarget.')
    try:
        domain=molecular_domain(ref,source)
        st.info(f"All-atom energy envelope: {domain['min_keV']:.10g}–{domain['max_keV']:.10g} keV; each energy is checked against the source domain.")
        with st.expander('All molecular source domains and excluded intervals'): st.json(domain)
    except CalculationError as exc: st.error(str(exc))
    comparisons=st.multiselect('Molecular source comparison',SOURCES,default=[],key='molecular_comparisons')
    signature=(rid,tid,ref.fingerprint,aligned.fingerprint,mapping_text,source,near,far,qlo,qhi,step,mode,precision,target_el,tuple(comparisons))
    if st.button('Calculate molecular scattering',type='primary',key='molecular_calculate'):
        st.session_state.pop('molecular_result',None)
        try:
            q=q_grid(qlo,qhi,step)
            result=double_difference(ref,target,q,near,far,source,mode=mode,mapping=mapping,precision=precision)
            analysis=pair_analysis(ref,target,q,near,far,source,target_element=target_el,mode=mode,mapping=mapping,include_pairs=len(q)*len(ref.elements)**2<4_000_000)
            table,meta=package_result(result)
            residue=np.max(np.abs(table.D_e2-analysis['D_pair_e2']))
            meta['pair_identity_max_residual_e2']=float(residue)
            norm=float(np.linalg.norm(table.D_e2.to_numpy(dtype=float)[q>0]))
            rel=float(np.linalg.norm((table.D_e2.to_numpy(dtype=float)-analysis['D_pair_e2'])[q>0])/norm) if norm>=1e-8 else None
            meta['pair_identity_L2_relative']=rel
            meta['pair_identity_criterion_pass']=(rel<=1e-10) if rel is not None else bool(residue<=1e-9)
            comp={};comparison_meta={}
            for other in comparisons:
                other_result=double_difference(ref,target,q,near,far,other,mode=mode,mapping=mapping,precision=precision)
                comp[other]=other_result.table.D_e2.to_numpy(dtype=float);comparison_meta[other]=other_result.metadata
            meta['source_comparison_metadata']=comparison_meta
            st.session_state['molecular_result']={'signature':signature,'table':table,'metadata':meta,'analysis':analysis,'comparisons':comp}
        except (CalculationError,ValueError) as exc: st.error(str(exc))
    result=st.session_state.get('molecular_result')
    if result and result['signature']!=signature: st.info('Geometry/parameters changed. Calculate again; old results are hidden.')
    if result and result['signature']==signature:
        table,meta,analysis=result['table'],result['metadata'],result['analysis'];q=table.q_Ainv.to_numpy()
        st.subheader('Scattering results · primary four-intensity subtraction')
        if meta.get('energy_notice'): st.caption(meta['energy_notice'])
        for warning in dict.fromkeys(w for info in meta['calculation_details'].values() for w in info.get('warnings',[])): st.warning(warning)
        if not meta['pair_identity_criterion_pass']: st.warning('Four-intensity/pair validation criterion not met in this arithmetic. Use high precision; the primary observable has not been replaced with a pair formula.')
        for title,cols in [('I(q,E)',['I_off_near','I_on_near','I_off_far','I_on_far']),('ΔI(q,E)',['delta_I_near','delta_I_far']),('D(q)',['D_e2'])]:
            series={col:table[col].to_numpy(dtype=float) for col in cols}
            st.plotly_chart(interactive(q,series,'Physical q (Å⁻¹)',title),key='molecular_'+title)
            st.download_button(title+' PNG',png(q,series,'Physical q (Å⁻¹)',title),'molecular_'+cols[0]+'.png','image/png')
        st.plotly_chart(interactive(q,{key:np.asarray(value,dtype=float) for key,value in analysis['classes'].items()},'Physical q (Å⁻¹)','Pair-class double-difference contributions'),key='molecular_classes')
        st.write(f"Independent pair identity max discrepancy: {meta['pair_identity_max_residual_e2']:.6g} e². Primary remains four-intensity subtraction.")
        st.dataframe(analysis['pairs'],hide_index=True)
        st.download_button('Molecular result CSV',csv_export(table),'molecular_results.csv','text/csv')
        st.download_button('Molecular result JSON + metadata',json_export(table,meta),'molecular_results.json','application/json')
        st.download_button('Pair distance / class CSV',csv_export(analysis['pairs']),'molecular_pairs.csv','text/csv')
        class_frame=pd.DataFrame({'q_Ainv':q,**analysis['classes']});st.download_button('Pair-class contribution CSV',csv_export(class_frame),'molecular_classes.csv','text/csv')
        if len(analysis['pairs']):
            sel=analysis['pairs'].index[(analysis['pairs'].atom_i==min(selection))&(analysis['pairs'].atom_j==max(selection))].tolist()
            if sel:
                curves=analysis['curves'][sel[0]];st.plotly_chart(interactive(q,curves,'Physical q (Å⁻¹)','Selected pair contributions'),key='molecular_selected_pair')
                st.download_button('Selected pair contribution CSV',csv_export(pd.DataFrame({'q_Ainv':q,**curves})),'selected_pair.csv','text/csv')
        if result['comparisons']:
            st.plotly_chart(interactive(q,result['comparisons'],'Physical q (Å⁻¹)','Molecular D source comparison'),key='molecular_source_plot')
            st.download_button('Molecular source comparison CSV',csv_export(pd.DataFrame({'q_Ainv':q,**result['comparisons']})),'molecular_source_comparison.csv','text/csv')
    st.subheader('Path evolution · fixed reference (not experimental time)')
    chosen=st.multiselect('Path target frames (maximum 1000)',ids,default=ids[:min(5,len(ids))],format_func=label,key='molecular_batch_frames')
    bsig=(signature,tuple(chosen))
    if st.button('Calculate path evolution',key='molecular_batch'):
        st.session_state.pop('molecular_path',None)
        try:
            if mapping is not None: raise GeometryError('Batch requires declared identical ordering; explicit mappings must be applied per frame in single-target mode')
            q=q_grid(qlo,qhi,step);values,mapping_meta=path_evolution(ref,[lookup[i] for i in chosen],q,near,far,source,mode=mode,precision=precision)
            st.session_state['molecular_path']=(bsig,q,values,mapping_meta)
        except (CalculationError,ValueError) as exc: st.error(str(exc))
    path=st.session_state.get('molecular_path')
    if path and path[0]==bsig:
        _,q,values,mapping_meta=path
        if mapping_meta[0].get('energy_notice'): st.caption(mapping_meta[0]['energy_notice'])
        st.plotly_chart(interactive(q,{fid:values[i] for i,fid in enumerate(chosen)},'Physical q (Å⁻¹)','Fixed-reference static path curves (not time)'),key='molecular_path_curves')
        st.plotly_chart(go.Figure(go.Heatmap(x=q,y=list(range(len(chosen))),z=values,colorbar={'title':'D (e²)'})).update_layout(xaxis_title='q (Å⁻¹)',yaxis_title='Selected path-frame index (not time)'),key='molecular_heatmap')
        out=pd.DataFrame([{'frame_id':fid,'q_Ainv':float(qq),'D_e2':float(value)} for fid,row in zip(chosen,values) for qq,value in zip(q,row)])
        st.download_button('Path results + frame mapping JSON',json_export(out,{'frames':mapping_meta,'reference_frame_id':rid,'energies_keV':[near,far],'source':source,'interpretation':'static path index, not pump–probe time'}),'molecular_path.json','application/json')
