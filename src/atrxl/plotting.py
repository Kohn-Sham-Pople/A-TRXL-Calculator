from io import BytesIO
import plotly.graph_objects as go
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DASHES = {"solid": "-", "dash": "--", "dot": ":", "dashdot": "-.", "longdash": (0, (8, 3))}
EDGE_COLOR = "#64748b"


def interactive(x,series,xlabel,title,*,ylabel="Pair weight / contrast (electrons²)",
                styles=None,markers=(),subtitle=""):
    fig=go.Figure()
    for label,y in series.items():
        fig.add_scatter(x=x,y=y,name=label,mode="lines",line=(styles or {}).get(label))
    for index, (energy, label) in enumerate(markers):
        fig.add_shape(type="line", x0=energy, x1=energy, y0=0, y1=1, yref="paper",
                      line={"color": EDGE_COLOR, "dash": "dash", "width": 1.2})
        fig.add_annotation(x=energy, y=1 - .18 * (index % 4), yref="paper", text=label,
                           showarrow=False, textangle=-90, yanchor="top", xshift=7,
                           font={"color": EDGE_COLOR, "size": 10})
    if markers:
        fig.update_xaxes(range=[x[0], x[-1]])
    plot_title = {"text": title, "subtitle": {"text": subtitle}} if subtitle else title
    fig.update_layout(title=plot_title,xaxis_title=xlabel,yaxis_title=ylabel,template="plotly_white")
    return fig


def png(x,series,xlabel,title,*,ylabel="Pair weight / contrast (electrons²)",
        styles=None,markers=(),subtitle=""):
    fig,ax=plt.subplots(figsize=(8,4.5),layout="constrained")
    for label,y in series.items():
        style = (styles or {}).get(label, {})
        ax.plot(x,y,label=label,color=style.get("color"),
                linewidth=style.get("width"),linestyle=DASHES.get(style.get("dash"), "-"))
    for index, (energy, label) in enumerate(markers):
        ax.axvline(energy, color=EDGE_COLOR, linestyle="--", linewidth=1)
        ax.annotate(label, (energy, .98 - .18 * (index % 4)), xycoords=ax.get_xaxis_transform(),
                    xytext=(3, 0), textcoords="offset points", rotation=90,
                    va="top", color=EDGE_COLOR, fontsize=7)
    if markers:
        ax.set_xlim(x[0], x[-1])
    ax.set(xlabel=xlabel,ylabel=ylabel,title=f"{title}\n{subtitle}" if subtitle else title)
    if series:
        ax.legend()
    ax.grid(alpha=.2)
    out=BytesIO();fig.savefig(out,format="png",dpi=180);plt.close(fig)
    return out.getvalue()
