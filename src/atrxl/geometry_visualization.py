"""Chemical bonds are visualization only; Debye includes every unordered pair."""
import numpy as np
import plotly.graph_objects as go
import periodictable

def molecule_figure(frame,selected_pair=None):
    xyz=frame.coordinates_angstrom;fig=go.Figure()
    fig.add_trace(go.Scatter3d(x=xyz[:,0],y=xyz[:,1],z=xyz[:,2],mode='markers+text',text=[f'{i}:{el}' for i,el in enumerate(frame.elements)],textposition='top center',marker={'size':7,'color':frame.atomic_numbers,'colorscale':'Turbo'},name='atoms (zero-based labels)'))
    bonds=[]
    for i in range(len(xyz)):
        for j in range(i+1,len(xyz)):
            ri=getattr(periodictable.elements[frame.atomic_numbers[i]],'covalent_radius',None)
            rj=getattr(periodictable.elements[frame.atomic_numbers[j]],'covalent_radius',None)
            if ri and rj and .1<np.linalg.norm(xyz[i]-xyz[j])<1.2*(ri+rj): bonds.append((i,j))
    if bonds:
        points=np.array([v for i,j in bonds for v in (xyz[i],xyz[j],[np.nan]*3)])
        fig.add_trace(go.Scatter3d(x=points[:,0],y=points[:,1],z=points[:,2],mode='lines',line={'color':'gray','width':4},name='visual bonds: 1.2 × summed covalent radii'))
    if selected_pair:
        points=xyz[list(selected_pair)]
        fig.add_trace(go.Scatter3d(x=points[:,0],y=points[:,1],z=points[:,2],mode='lines',line={'color':'magenta','width':8},name='selected distance'))
    fig.update_layout(scene={'aspectmode':'data','xaxis_title':'x (Å)','yaxis_title':'y (Å)','zaxis_title':'z (Å)'},title=frame.source_file+' · '+frame.frame_id)
    return fig
