"""Local app. Controls rerun immediately; numerical work only starts on Calculate."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'src'))
import streamlit as st
from atrxl import __version__
from atrxl.calculator import SOURCE_LABELS
from atrxl.sources import SOURCES, supported_elements
from atrxl.validation import CalculationError
from atrxl.workspace_state import ATOMIC, MOLECULAR, INVERSE, workspace_controls

st.set_page_config(page_title=f'A-TRXL Calculator v{__version__}', page_icon='⚛', layout='wide')
st.title(f'A-TRXL Calculator v{__version__}')
st.caption('Neutral atoms • Physical q (Å⁻¹) • Photon energy (keV) • Pair coefficients (electrons²)')
page = st.sidebar.radio(
    'Workspace', ['Home', ATOMIC, MOLECULAR, INVERSE, 'About / Scientific Notes'],
    index=1, key='page',
)

if page == MOLECULAR:
    from atrxl.molecular_app import render_workspace
    with workspace_controls(page):
        render_workspace()
elif page == INVERSE:
    from atrxl.inverse_app import render_inverse
    with workspace_controls(page):
        render_inverse()
elif page=='Home':
    st.header('Choose a scattering workspace')
    st.write('**Atomic Scattering & Contrast** provides atomic scattering factors, pair weights and anomalous contrast.')
    st.write('**Molecular Scattering & Contrast** simulates molecular scattering and double-difference signals from atomic structures.')
    st.write('**Structural Recovery & Inverse Analysis** fits Cartesian models to observed scattering signals.')
    st.latex(r'f_a=f_{0,a}(q)+f_a^{\prime}(E)+if_a^{\prime\prime}(E),\quad W_{ab}=\mathrm{Re}(f_af_b^*),\quad \Delta W=W_{near}-W_{far}')
    st.write('Choose two independently supported neutral elements. W uses one photon energy. ΔW uses near-minus-far energies. Energy and q scans are independent and optional.')
    st.info('Primary Phase 1 benchmark: Br–Br, q=4 Å⁻¹, 13.45−12 keV, ΔW=−155.27584665917914 e².')
elif page=='About / Scientific Notes':
    st.write('Atomic Scattering & Contrast evaluates atomic pair-weight coefficients. Molecular Scattering & Contrast evaluates geometry-based coherent Debye intensity and noise-free four-intensity double differences. Experimental SNR is outside the model scope.')
    st.write('Structural Recovery & Inverse Analysis uses isotropic coherent Debye scattering with neutral atoms, a geometry-only inverse model, and restricted Cartesian modes. Identifiability is local. Structural degeneracy and model mismatch can affect recovery. Experimental covariance, confidence intervals and demonstrated A-TRXL superiority are outside the evidence available here.')
    st.write('Common f0: XrayDB/Waasmaier–Kirfel neutral-atom parameterization evaluated at physical q/(4π). Both selected atoms use the selected source anomalous factors. Henke/NIST full f1 is converted to f′ by subtracting each atomic Z. Imaginary terms and complex conjugation are retained; no Debye factor 2 or structural sinc kernel is included.')
    st.write('Historical Phase 1 benchmark range: Br/C/O/H, q=0.20–6.00 Å⁻¹ and E=11.83–13.46 keV, with q=0 as an analytical diagnostic. Both workspaces use the full numerical domain with source-specific restrictions and a separate physical q–E policy. Python APIs retain the historical Default and Extended modes. Neutral-atom near-edge predictions do not model chemical-state spectra or experimental uncertainty.')
    st.write('Full-source names Henke/NIST now mean both elements. Explicit Henke_Br_swap/NIST_Br_swap APIs preserve the historical Br-only comparisons. Enable Source Comparison in Atomic Scattering & Contrast to select these labeled legacy channels.')
    st.write('The physical limit uses 180° elastic backscattering. Actual detector coverage depends on the instrument. Mathematical exploration can include inaccessible conditions with an explicit export flag.')
    st.write('Molecular geometry uses declared atom ordering. Element labels cannot detect permutations between atoms of the same element.')
    st.write('Native XrayDB 4.5.8 f1 depends on spline extent. Historical Br/C/O/H within 11.83–13.46 keV retain Phase 1 endpoint anchors. Other energies/species use scalar native API. See validation report for numerical boundaries and provenance.')
    for source in SOURCES:
        with st.expander(SOURCE_LABELS[source]+' supported species'):
            try: st.write(', '.join(supported_elements(source)))
            except CalculationError as exc: st.error(str(exc))
    st.caption('Original Phase 1 reference files are read-only. All full source tables are stored locally with URL/version/retrieval timestamp/SHA-256. No table download occurs during a calculation.')
else:
    from atrxl.calculator_app import render_calculator
    with workspace_controls(page):
        render_calculator()
