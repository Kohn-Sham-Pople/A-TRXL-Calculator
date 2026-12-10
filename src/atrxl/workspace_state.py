"""Restore workspace controls after Streamlit removes their inactive widgets."""
from contextlib import contextmanager

import streamlit as st

ATOMIC = "Atomic Scattering & Contrast"
MOLECULAR = "Molecular Scattering & Contrast"
INVERSE = "Structural Recovery & Inverse Analysis"
MOLECULAR_UPLOAD_REVISION = "molecular_uploader_revision"

ATOMIC_CONTROLS = frozenset("""
    data_source element_a element_b calculation_mode q energy far near
    atomic_restrict_physical enable_comparison comparison_sources enable_energy
    scan_variable emin emax efar_min efar_max enable_q qlo qhi qstep
""".split())
MOLECULAR_CONTROLS = frozenset("""
    molecular_include_all molecular_explorer_group molecular_profile_coordinate
    molecular_profile_unit molecular_representation molecular_profile_reference
    molecular_profile_reference_frame molecular_profile_evidence molecular_profile_role
    molecular_ref molecular_target molecular_atom_i molecular_atom_j molecular_atom_role
    molecular_source molecular_target_element molecular_near molecular_far molecular_qlo
    molecular_qhi molecular_qstep molecular_precision molecular_comparisons
    molecular_extra_energies molecular_energy_matrix
    molecular_restrict_physical molecular_pair_class molecular_pair_element molecular_pair_sort
    molecular_enable_path molecular_path_group molecular_path_coordinate molecular_path_selection
    molecular_path_start molecular_path_end molecular_path_custom
""".split())


def is_control(page, key):
    if page == ATOMIC:
        return key in ATOMIC_CONTROLS or key.startswith("offset_edge_")
    if page == MOLECULAR:
        return key in MOLECULAR_CONTROLS or key.startswith(("molecular_offset_", "manual_i_", "manual_j_"))
    return key.startswith("inv_pref_") or (
        key.startswith("inv_edit_") and not key.endswith(("_save", "_delete"))
    )


def reset_workspace(page):
    state = st.session_state
    upload_revision = state.get(MOLECULAR_UPLOAD_REVISION, 0)
    state.pop(f"workspace_controls:{page}", None)
    for key in tuple(state):
        if page == ATOMIC:
            owned = is_control(page, key) or key in {"result", "element_a_selector", "element_b_selector"}
        elif page == MOLECULAR:
            owned = key.startswith("molecular_") or is_control(page, key) or key == "inv_transfer_error"
        else:
            owned = key.startswith("inv_") and key != "inv_transfer_error"
        if owned:
            del state[key]
    if page == MOLECULAR:
        state[MOLECULAR_UPLOAD_REVISION] = upload_revision + 1


@contextmanager
def workspace_controls(page):
    # Keep ordinary values in a separate application key. Button events,
    # component click events and UploadedFile objects never enter this store.
    state = st.session_state
    saved = state.setdefault(f"workspace_controls:{page}", {})
    for key, value in saved.items():
        if key not in state:
            state[key] = value
    label = {ATOMIC: "Atomic", MOLECULAR: "Molecular", INVERSE: "Inverse"}[page]
    st.sidebar.button(f"Reset {label} Workspace", on_click=reset_workspace, args=(page,))
    try:
        yield
    finally:
        saved.update((key, state[key]) for key in state if is_control(page, key))
