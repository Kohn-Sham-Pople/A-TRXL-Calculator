"""Shared Streamlit controls for theoretical physical accessibility."""
import numpy as np
import streamlit as st

from .feasibility import LIMIT_NOTE, accessible, q_max


def good(*energies):
    return all(e is not None and np.isfinite(e) and e > 0 for e in energies)


def show_accessibility(q, energies):
    if not good(*energies.values()):
        return
    limits = {name: float(q_max(e)) for name, e in energies.items()}
    common = min(limits.values())
    summary = " · ".join(f"{name} q max {limit:.6g} Å⁻¹" for name, limit in limits.items())
    state = "" if q is None else (" · Accessible" if accessible(q, *energies.values()) else " · Outside physical limit")
    st.caption(f"Accessible q: 0–{common:.6g} Å⁻¹{state}" + (f" · {summary}" if len(limits) > 1 else ""))
    st.caption(LIMIT_NOTE)


def show_q_range(lo, hi, energies, mode, *, key, enabled=True):
    if not good(*energies.values()):
        return
    common = min(float(q_max(e)) for e in energies.values())
    allowed = min(common, 6.) if mode == "Default" else common
    candidate = allowed if allowed >= .2 or mode == "Extended" else 0.
    if enabled and lo is not None and hi is not None:
        status = ("Invalid q range" if lo < 0 or hi < lo else
                  "Fully accessible" if accessible(hi, *energies.values()) else
                  "Partly accessible" if accessible(lo, *energies.values()) else "Outside physical limit")
        st.caption(f"Maximum common q: {common:.6g} Å⁻¹ · {status}")
    if mode == "Default":
        st.caption(f"Default upper bound: {allowed:.6g} Å⁻¹ · q = 0 or 0.20–6.00 Å⁻¹")

    def set_maximum():
        st.session_state[key] = candidate

    below_minimum = lo is not None and lo > candidate
    if enabled and below_minimum:
        st.caption("Lower qmin to use the accessible maximum.")
    st.button("Use maximum accessible q", on_click=set_maximum, key=f"{key}_max",
              disabled=not enabled or below_minimum)
