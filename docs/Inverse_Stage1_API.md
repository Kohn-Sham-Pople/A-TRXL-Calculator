# Stage 1 inverse-core API

Use `atrxl.inverse` with the existing `GeometryFrame` objects. The Stage 1 core
accepts one double-difference curve or one single-energy pump-on/off difference.
The prescribed reference and candidate geometries must share atomic identities
in the same order, or the caller must supply an explicit zero-based bijection.
For repeated elements, the caller owns atom correspondence.

## Observation and fitting

```python
from pathlib import Path

from atrxl.gaussian_parser import parse_geometry
from atrxl.inverse import InverseForward, Observation, StructuralModel, pair_stretch, refine

reference, = parse_geometry(Path("examples/br2_reference.xyz"))
observation = Observation.from_csv(
    Path("measured_contrast.csv").read_text(encoding="utf-8"),
    kind="D",
    energy_eV=(13450.0, 12000.0),
    source="XrayDB",
    reference_fingerprint=reference.fingerprint,
    precision="recorded measurement precision",
)
stretch = pair_stretch(reference, 0, 1, name="Br–Br stretch", lower=-0.20, upper=0.20)
model = StructuralModel(reference, (stretch,))
forward = InverseForward(observation, reference)
fit = refine(forward, model, population=0.5, fit_population=True)
print(fit["parameters"], fit["scientific_classification"], fit["diagnostics"]["rank"])
```

Use CSV columns `q_Ainv,D_e2` for D or `q_Ainv,delta_I_e2` for a single-energy
difference. Supply either `energy_keV` or `energy_eV`. Two energies always mean
`(near, far)` in that order. They must be distinct and are never sorted. For
single-energy data supply a one-element tuple. The source must be a supported
calculator source. Signal units are relative electrons² and q is physical Å⁻¹.
Express the source and precision in the metadata before fitting. A CSV with no
fingerprint is bound to the explicit reference when constructing the predictor.
The optional q=0 datum is retained in `q0_signal` and excluded from fitting.
Physical q/E limits apply to every fitted point. Source-specific energy domains
are checked against every element when constructing the predictor.

Existing numerical results can use `Observation.from_difference(result, reference)`.
For a molecular workspace payload with a feasibility mask, use
`Observation.from_molecular_result(payload, reference)`. This imports evaluated
rows after checking their q coordinates against the workspace metadata. Both accept
`kind="near"` or `kind="far"` to use a single-energy curve. Inputs evaluated
outside physical q with the GUI restriction disabled must be reduced to physically
accessible observations before inversion.

For a synthetic control, use `synthetic_observation(reference, target, q, ...)`.
Generate the observation separately and pass only the observation, the reference,
and a declared mode registry to `refine`. Keep target coordinates and target
amplitudes with the scorer.

## Parameters and candidate libraries

- Use `cartesian_displacement(reference, [i], direction, ...)` for one atom
  and multiple zero-based indices for a group translation.
- Use `pair_stretch(..., move="both" | "i" | "j")` with bonded or
  `nonbonded=True` pairs. The reference axis is fixed. Other pair distances
  change according to the same Cartesian coordinates.
- Use `CartesianMode` for supplied N×3 vectors with bounds, scale, initial
  amplitude, identifier, and optional `fixed=True`. The registry records
  displacement amplitudes in Å and population as dimensionless.
- Set `StructuralModel.minimum_distance_A` for the system being modeled. The
  default 0.75 Å is a numerical guard. The entire free-parameter box must
  certify separation through a conservative triangle-inequality bound. Narrow
  the mode bounds if the check rejects a box appropriate for the system.
- For Gaussian Optimization, Scan, IRC, or XYZ libraries, parse with
  `parse_geometry`, choose the appropriate frames and call
  `candidate_search(forward, frames, population=0.5, fit_population=True)`.
  Use `mappings={frame_id: target_index_for_each_reference_atom}` for a changed
  ordering. Candidate ranks use RMS residual with configurable tie tolerances.
  A candidate with RMS unit-population response at or below
  `zero_response_rms_atol` (default 1e−12 e²) returns `population=None` when p is fitted.
  This configurable numerical floor covers roundoff in invariant geometries.

## Results and Stage 2 interface

Candidate and continuous results expose the prediction, residual
(`prediction − observation`), RMS, relative L2, geometry, and population.
The refinement result also exposes all start records, active bounds, fit status,
local rank, source and precision provenance, and alternative fitted parameter
sets within the same RMS tolerance. Parameters and Jacobian columns follow
`parameter_names` with p last when free. Fixed values remain in
`parameter_registry`. `scientific_classification` identifies zero-signal
controls and local rank separately from the optimizer's `success` flag.

`InverseForward.predict`, `InverseForward.jacobian`, and `diagnostics` are
the reuse points for Stage 2. Create an independent context for each observation.
Each context caches factors and reference intensities for its fixed q, energy,
source, domain policy, forward precision and reference fingerprint. The
parameterization produces a Cartesian geometry that can be reused across contexts.
A future nonlinear parameterization also needs its own Cartesian derivative
before use in continuous refinement.

The SVD uses `J diag(scales) / sqrt(Nq)`. The right singular and null-space
directions are in scaled parameter coordinates. Zero Jacobian columns have
undefined cosine similarity. Ranks include the requested tolerance and the
Step 3.4 sensitivity tolerances. A condition number describes relative numerical
sensitivity, while singular values retain absolute sensitivity on the declared
scale. Neither provides experimental covariance or global uniqueness.

Source factors use the existing standard forward precision. Full observation
provenance is kept separately, including for the mp65-derived benchmark. The
defaults of 2 million atom² × q per evaluation and 100 million atom² × q × frame
per candidate library bound work. Raise `max_work` explicitly for larger jobs.
Refinement cost also depends on starts, free parameter count and optimizer
evaluations. There is no Stage 1 GUI.

## Reproduce the frozen comparison

Run from the repository root after installing the existing dependencies and the
editable package. Extract the original Step 3.4 archive separately.

```sh
python scripts/validate_inverse_stage1.py "/path/to/Step 3.4" --output stage1-validation.json
ATRXL_PHASE3_STEP34_DIR="/path/to/Step 3.4" python -m pytest -q -ra tests/test_inverse_stage1.py
```

The runner verifies pinned input hashes, uses the original XYZ and mode registry,
and fits from the original known-p contract and mp65-derived observations.
It independently evaluates the ordered-complex Debye sum, explicit intensity
mixture and a five-point derivative. It reads the scoring ground truth after
fitting, compares the frozen numerical checkpoints, and writes JSON.
