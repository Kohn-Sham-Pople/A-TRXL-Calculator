# Structural Recovery & Inverse Analysis

From a clean Python 3.12 environment, install with
`python -m pip install -r requirements.txt` and `python -m pip install --no-deps -e .`.
Start the calculator with `python -m streamlit run app.py`. On Windows, the
same commands work from the activated Conda prompt described in the README.

## Fit a public synthetic example

1. Choose **Structural Recovery & Inverse Analysis**. In **Observation & reference**,
   choose **Synthetic Benchmark** and click **Load synthetic benchmark**. The
   demonstration uses the public Br₂-like geometry, a +0.10 Å stretch and p=0.65.
2. In **Structural model**, expand **Add or edit Cartesian parameter**. Add a
   bond stretch between atoms 0 and 1 with both ends moving along their original
   separation axis. Use initial amplitude 0 Å, bounds from −0.20 to +0.20 Å
   and scale 0.10 Å. Save the parameter. All distances are derived from the
   same Cartesian coordinates.
3. In **Refinement & identifiability**, set fixed p to 0.65 or enable **Fit
   excitation fraction**. Click **Run Refinement**. Choose a multistart
   result, inspect the curve and residual, and compare geometries using
   two atom indices. The identifiability panel is explicitly tied to the
   best fit. Expand **Export selected solution** to download the selected XYZ
   and the corresponding CSV and analysis JSON.
4. In **Candidate search**, the example library includes translated
   equivalents. Select the frames to test and run with either fixed
   or fitted p. Equal predicted signals can produce a tied group.

To transfer an existing result, run **Calculate molecular scattering** in
**Molecular Scattering & Contrast** and click **Send to Inverse Analysis**.
The inverse tab offers D, near ΔI and far ΔI. The transfer carries the
reference, physical q choices, energies and provenance. It does not carry
the pump-on target. The forward result remains in the molecular workspace.

## External observations

Upload a CSV and a reference structure using Gaussian `.out`, `.log`, `.gjf`,
`.com` or `.xyz`. When several frames are available, select the reference
by file, job and frame. Enter the energy unit, source, signal units and
precision provenance, then click **Validate observation**.

| Observable | Required CSV columns | Energy order |
| --- | --- | --- |
| Single-energy ΔI | `q_Ainv,delta_I_e2` | One measurement energy |
| Double difference D | `q_Ainv,D_e2` | Near, far |
| Raw multi-energy ΔI | `q_Ainv,delta_I_1_e2,delta_I_2_e2,…` | Same order as numbered columns |
| Contrast-only | `q_Ainv,contrast_1_e2,contrast_2_e2,…` | Same order as matrix columns |

Contrast coefficients are a JSON matrix in energy-column order. For example
`[[-1,1,0],[-1,0,1]]` gives two differences relative to energy 1. Signals
use relative electrons², and q is physical Å⁻¹ in strictly increasing
order. q=0 is diagnostic and stays out of the fit. Single and double
observations outside their elastic q/E limits are rejected. Joint analysis
displays the intersection mask rather than interpolating missing q.

For a worked upload, use [the simulated Br₂ D CSV](../examples/inverse_br2_double_difference.csv)
and [its reference XYZ](../examples/br2_reference.xyz) with 13.45, 12 keV and
XrayDB. The CSV is generated from the public example with p=0.65 and the
existing standard-precision forward model. It is independent of the historical
Gaussian fixtures and private frozen archives.

Candidates use the reference atom order unless you supply the explicit
zero-based target indices in reference order in **Explicit atom mapping and
limits**. Atom labels identify elements and indices. Repeated elements require
an explicit correspondence whenever ordering is uncertain.

## Advanced analysis

- **Multi-energy** selects measured energies, raw or contrast rows, the
  reference energy, and an equal-precision, fixed-budget or declared
  covariance model. Covariance accepts one energy matrix or a matrix
  per q in JSON. Fit and diagnostics use the same whitening. The alternative
  budget sensitivities are evaluated at the fitted geometry. A relative
  gain requires a scientifically comparable baseline singular value.
- **Competing models** fits full, restricted, no-change and named
  alternative Cartesian registries. Use alternating-q holdout to check
  each family's numerical fit, and use a nonzero finite amplitude to
  perturb the full model's weakest structural direction. Source
  sensitivity holds the chosen full-model geometry fixed.
- **Model mismatch** has separate panels for truth and inverse settings.
  The truth can use an omitted displacement, an electronic correction,
  a Br-only alternate source, a different p, or an additive baseline.
  Compare the predicted signal, fit, element-pair distances and signed
  bias of shared parameter definitions. The residual and bias cuts
  are descriptive.

## Scientific scope

The forward model uses isotropic coherent Debye scattering and neutral-atom
factors. The inverse model fits restricted geometry-only Cartesian modes.
Diagnostics address local identifiability and may reveal structural
degeneracy or sensitivity to model mismatch. The budgets, electronic
corrections and additive signals are synthetic or assumed. Calibrated
experimental covariance, experimental confidence intervals, and demonstrated
experimental A-TRXL superiority are outside this implementation.

Observation data and geometry are held in the active Streamlit session.
Widget edits invalidate displayed outputs whenever their input signatures
differ. Explicit run actions perform numerical fits and report completed
starts. The [Stage 1 API](Inverse_Stage1_API.md) and [Stage 2 API](Advanced_Stage2_API.md)
describe the same computational backend.
