"""Linked atom-pair controls for both molecular views."""
import numpy as np
import streamlit as st

from .geometry_visualization import molecule_figure
from .plot_click import clicked

I_KEY, J_KEY = "molecular_atom_i", "molecular_atom_j"


def valid_pair(i, j, count):
    return (type(i) is int and type(j) is int and
            0 <= i < count and 0 <= j < count and i != j)


def show_viewers(reference, target):
    st.subheader("3D Molecular Structures")
    count = len(reference.elements)
    if count > 1:
        i, j = st.session_state.get(I_KEY, 0), st.session_state.get(J_KEY, 1)
        if not valid_pair(i, j, count):
            i, j = 0, 1
            st.session_state[I_KEY], st.session_state[J_KEY] = i, j
        role = st.radio("Select atom", ["Select atom i", "Select atom j"], horizontal=True, key="molecular_atom_role")
        token = f"{reference.frame_id}:{target.frame_id}:{role}"
        event = clicked(["molecular_off_panel", "molecular_on_panel"], "atom", token, key="molecular_atom_click")
        if type(event) is int:
            candidate = (event, j) if role == "Select atom i" else (i, event)
            if valid_pair(*candidate, count):
                i, j = candidate
                st.session_state[I_KEY], st.session_state[J_KEY] = i, j
            elif 0 <= event < count:
                st.caption("Select two distinct atoms.")
        selection = i, j
    else:
        selection = None
    radius = max(.5, .6 * max(np.ptp(frame.coordinates_angstrom, axis=0).max()
                             for frame in (reference, target)))
    a, b = st.columns(2)
    for column, frame, label, key in ((a, reference, "Pump-off", "off"), (b, target, "Pump-on", "on")):
        with column, st.container(key=f"molecular_{key}_panel"):
            st.plotly_chart(molecule_figure(frame, selection, title=label, view_radius=radius),
                            key=f"molecular_{key}_3d")
    if selection is None:
        st.caption("A distance requires two atoms.")
        return ()
    i, j = selection
    r0 = np.linalg.norm(reference.coordinates_angstrom[i] - reference.coordinates_angstrom[j])
    r1 = np.linalg.norm(target.coordinates_angstrom[i] - target.coordinates_angstrom[j])
    st.caption(f"Atom i · {reference.elements[i]} {i}   |   Atom j · {reference.elements[j]} {j} (zero-based indices)")
    a, b, c = st.columns(3)
    a.metric("Pump-off distance (Å)", f"{r0:.6f}")
    b.metric("Pump-on distance (Å)", f"{r1:.6f}")
    c.metric("Δr (Å)", f"{r1-r0:+.6f}")
    with st.expander("Enter atom indices"):
        # Exclude the other index by validation, without remapping atom identities.
        ai, aj = st.columns(2)
        ni = ai.number_input("Atom i (zero-based)", 0, count - 1, i, key=f"manual_i_{count}_{i}_{j}")
        nj = aj.number_input("Atom j (zero-based)", 0, count - 1, j, key=f"manual_j_{count}_{i}_{j}")
        if st.button("Apply atom indices"):
            if valid_pair(ni, nj, count):
                st.session_state[I_KEY], st.session_state[J_KEY] = ni, nj
                st.rerun()
            else:
                st.error("Select two distinct atoms.")
    return selection
