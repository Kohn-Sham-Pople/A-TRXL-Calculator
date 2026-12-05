from io import BytesIO
import numpy as np
import plotly.graph_objects as go
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DASHES = {"solid": "-", "dash": "--", "dot": ":", "dashdot": "-.", "longdash": (0, (8, 3))}
EDGE_COLOR = "#64748b"


def segmented_line(x, y, segments):
    """Insert a break between adjacent samples in different valid bands."""
    if segments is None:
        return x, y, []
    joined = np.isfinite(segments[:-1]) & (segments[:-1] == segments[1:])
    isolated = np.isfinite(segments) & ~np.r_[False, joined] & ~np.r_[joined, False]
    cuts = np.flatnonzero(np.isfinite(segments[:-1]) & np.isfinite(segments[1:]) & ~joined) + 1
    positions = np.flatnonzero(isolated)
    markers = (positions + np.searchsorted(cuts, positions, side="right")).tolist()
    return np.insert(np.asarray(x, dtype=float), cuts, np.nan), np.insert(y, cuts, np.nan), markers


def interactive(x,series,xlabel,title,*,ylabel="Pair weight / contrast (electrons²)",
                styles=None,markers=(),subtitle="",segments=None,x_limits=None,shade=None):
    fig=go.Figure()
    if shade:
        fig.add_vrect(x0=shade[0], x1=shade[1], fillcolor="#8d98aa", opacity=.20, line_width=0,
                      layer="below", annotation_text="Outside physical limit", annotation_position="top left")
    for label,y in series.items():
        xs, ys, isolated = segmented_line(x, y, (segments or {}).get(label))
        options = {}
        if isolated:
            sizes = np.zeros(len(xs))
            sizes[isolated] = 5
            options = {"marker": {"size": sizes}}
        fig.add_scatter(x=xs,y=ys,name=label,mode="lines+markers" if isolated else "lines",
                        connectgaps=False,line=(styles or {}).get(label),**options)
    for index, (energy, label) in enumerate(markers):
        fig.add_shape(type="line", x0=energy, x1=energy, y0=0, y1=1, yref="paper",
                      line={"color": EDGE_COLOR, "dash": "dash", "width": 1.2})
        fig.add_annotation(x=energy, y=1 - .18 * (index % 4), yref="paper", text=label,
                           showarrow=False, textangle=-90, yanchor="top", xshift=7,
                           font={"color": EDGE_COLOR, "size": 10})
    if x_limits is not None or markers:
        fig.update_xaxes(range=x_limits if x_limits is not None else [x[0], x[-1]])
    plot_title = {"text": title, "subtitle": {"text": subtitle}} if subtitle else title
    fig.update_layout(title=plot_title,xaxis_title=xlabel,yaxis_title=ylabel,template="plotly_white")
    return fig


def png(x,series,xlabel,title,*,ylabel="Pair weight / contrast (electrons²)",
        styles=None,markers=(),subtitle="",segments=None,x_limits=None,shade=None):
    fig,ax=plt.subplots(figsize=(8,4.5),layout="constrained")
    if shade:
        ax.axvspan(*shade, color="#8d98aa", alpha=.20, label="Outside physical limit")
    for label,y in series.items():
        style = (styles or {}).get(label, {})
        xs, ys, isolated = segmented_line(x, y, (segments or {}).get(label))
        ax.plot(xs,ys,label=label,color=style.get("color"),marker="o" if isolated else None,markevery=isolated,
                linewidth=style.get("width"),linestyle=DASHES.get(style.get("dash"), "-"))
    for index, (energy, label) in enumerate(markers):
        ax.axvline(energy, color=EDGE_COLOR, linestyle="--", linewidth=1)
        ax.annotate(label, (energy, .98 - .18 * (index % 4)), xycoords=ax.get_xaxis_transform(),
                    xytext=(3, 0), textcoords="offset points", rotation=90,
                    va="top", color=EDGE_COLOR, fontsize=7)
    if x_limits is not None or markers:
        ax.set_xlim(x_limits if x_limits is not None else [x[0], x[-1]])
    ax.set(xlabel=xlabel,ylabel=ylabel,title=f"{title}\n{subtitle}" if subtitle else title)
    if series:
        ax.legend()
    ax.grid(alpha=.2)
    out=BytesIO();fig.savefig(out,format="png",dpi=180);plt.close(fig)
    return out.getvalue()
