"""Searchable, source-constrained element field for Streamlit 1.67."""
from pathlib import Path

import streamlit as st

ASSETS = Path(__file__).with_name("element_selector_assets")


def canonical_element(value, supported):
    if not isinstance(value, str):
        return None
    symbol = value.strip().casefold()
    return next((element for element in supported if element.casefold() == symbol), None)


def _changed():
    # Streamlit runs the script when this component state changes.
    pass


_selector = st.components.v2.component(
    "atrxl_element_selector",
    html=(ASSETS / "control.html").read_text(encoding="utf-8"),
    css=(ASSETS / "control.css").read_text(encoding="utf-8"),
    js=(ASSETS / "control.js").read_text(encoding="utf-8"),
)


def element_selector(label, supported, *, key):
    widget_key = f"{key}_selector"
    previous = canonical_element(st.session_state.get(key), supported)
    default = "Br" if "Br" in supported else supported[0]
    widget_state = st.session_state.get(widget_key) or {}
    selection = canonical_element(widget_state.get("selected"), supported) or previous or default
    result = _selector(
        key=widget_key,
        data={"name": label, "id": key, "options": list(supported), "selected": selection},
        on_selected_change=_changed,
    )
    selection = canonical_element(result.get("selected"), supported) or selection
    st.session_state[key] = selection
    return selection
