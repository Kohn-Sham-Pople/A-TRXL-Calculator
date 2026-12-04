"""Streamlit bridge for click events ignored by its native selection API."""
from pathlib import Path

import streamlit as st

_bridge = st.components.v2.component(
    "atrxl_plot_click",
    js=Path(__file__).with_name("plot_click.js").read_text(encoding="utf-8"),
    css=":host { display: none; }",
)


def clicked(containers, trace, token, *, key):
    result = _bridge(key=key, data={"containers": containers, "trace": trace, "token": token},
                     on_clicked_change=lambda: None)
    event = result.get("clicked")
    if isinstance(event, dict) and event.get("token") == token:
        return event.get("value")
    return None
