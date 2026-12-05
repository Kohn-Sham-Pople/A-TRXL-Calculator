"""Chemical bonds are visualization only; Debye includes every unordered pair."""
import numpy as np
import plotly.graph_objects as go
import periodictable

ATOM_COLORS = {"H": "#909cac", "C": "#4b5563", "N": "#674cb2", "O": "#c94248", "Br": "#8d4636"}

def molecule_figure(frame,selected_pair=None,*,title=None,view_radius=None):
    xyz=frame.coordinates_angstrom;fig=go.Figure()
    colors = [ATOM_COLORS.get(el, "#599c8a") for el in frame.elements]
    sizes = [7] * len(xyz)
    if selected_pair:
        for index, color in zip(selected_pair, ("#2563eb", "#f97316")):
            colors[index], sizes[index] = color, 11
    fig.add_trace(go.Scatter3d(
        x=xyz[:,0], y=xyz[:,1], z=xyz[:,2], mode="markers+text",
        text=[f"{i} · {el}" for i,el in enumerate(frame.elements)], textposition="top center",
        customdata=list(range(len(xyz))), meta="atom", marker={"size": sizes, "color": colors},
        name="Atoms", hovertemplate="%{text}<extra></extra>",
    ))
    bonds=[]
    for i in range(len(xyz)):
        for j in range(i+1,len(xyz)):
            ri=getattr(periodictable.elements[frame.atomic_numbers[i]],'covalent_radius',None)
            rj=getattr(periodictable.elements[frame.atomic_numbers[j]],'covalent_radius',None)
            if ri and rj and .1<np.linalg.norm(xyz[i]-xyz[j])<1.2*(ri+rj): bonds.append((i,j))
    if bonds:
        points=np.array([v for i,j in bonds for v in (xyz[i],xyz[j],[np.nan]*3)])
        fig.add_trace(go.Scatter3d(x=points[:,0],y=points[:,1],z=points[:,2],mode='lines',line={'color':'gray','width':4},hoverinfo='skip',name='Visual bonds'))
    if selected_pair:
        points=xyz[list(selected_pair)]
        fig.add_trace(go.Scatter3d(x=points[:,0],y=points[:,1],z=points[:,2],mode='lines',line={'color':'#875db8','width':8},hoverinfo='skip',name='Selected distance'))
    # A cubic plotting box with equal Å spans avoids degenerate camera scaling
    # for planar and linear structures while preserving Cartesian proportions.
    center = (xyz.min(axis=0) + xyz.max(axis=0)) / 2
    radius = view_radius if view_radius is not None else max(.5, .6 * np.ptp(xyz, axis=0).max())
    scene = {"aspectmode": "cube", **{
        f"{axis}axis": {"title": f"{axis} (Å)", "range": [value - radius, value + radius]}
        for axis, value in zip("xyz", center)
    }}
    fig.update_layout(scene=scene,title=title or frame.source_file, showlegend=False, height=385,
                      margin={"t": 46, "l": 0, "r": 0, "b": 0}, uirevision=frame.fingerprint,
                      clickmode="event")
    return fig
