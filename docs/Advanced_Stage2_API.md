# Stage 2 advanced inverse analysis

Stage 2 extends the existing Python inverse backend. Wavenumber is physical q in
Å⁻¹, model displacement amplitudes are in Å, and signals are relative electrons².
Every fitter shares the Stage 1 Cartesian model, geometry-only forward calculation,
analytic Jacobian and bounded multistart optimizer. The existing Stage 1 functions
remain callable with their original arguments.

## Joint energy fitting

```python
from atrxl.multi_energy import JointForward, MeasurementBudget, shared_reference

# raw_delta_I[m, q] holds pump-on minus pump-off at each measured energy.
energies_keV = [12., 12.8, 13.24, 13.45]
joint = JointForward(
    reference, q, raw_delta_I, energies_keV, source="XrayDB",
    contrasts=shared_reference(len(energies_keV)),
    budget=MeasurementBudget(total=1.0),
)
result = joint.fit(structural_model, population=0.4, fit_population=True)
info = result["energy_information"]
```

Omit `contrasts` for raw ΔI, including one energy. Two energies with one
`[-1, 1]` row give the usual double difference. Supply a contrast matrix with
`values_are_contrasts=True` for already differenced observations. Use
`energy_unit="eV"` to convert archive energies. `from_observations` accepts
Stage 1 single-energy observations whose q, source, units, precision and
reference identity agree. Signals are energy-major arrays. A contrast matrix
uses the original ordering of the energies and each row sums to zero.

The context retains the requested q grid, feasibility of each energy and common
Boolean q mask. It fits the common physical q points selected by the caller's
optional `q_mask`. q=0 is excluded. Existing source-specific energy checks
remain active. Source factors are cached on exact coordinates for each energy.

Supply `covariance` as one (M,M) energy matrix or independent (Nq,M,M) q
blocks on the requested grid. There is no dense cross-q covariance input.
The context propagates A C Aᵀ, then applies Cholesky/triangular whitening in an
independent row basis. A redundant observation must obey its exact row
identities within numerical tolerance. A singular raw covariance is accepted
when its kernel lies outside the measured contrasts. Deterministic directions
in the measured subspace raise an error because the current optimizer has
no equality-constraint interface for those observations.

`MeasurementBudget()` uses equal precision per energy. A fixed total uses
relative variance `base_variance/(total*fraction)`. With `total=1` and uniform
fractions, each energy variance is M times the one-energy variance. Fractions
may be given explicitly. These assumptions are descriptive numerical proxies.

Residuals and Jacobians share the fitted whitening transform. The unweighted
RMS is retained beside `objective_rms`. SVD scales Jacobian columns by model
parameter scales, then divides by √Nq irrespective of energy count.
`relative_information_gain` from `EnergyTransform.information(..., baseline=...)`
compares squared minimum singular values on explicitly matched scales. Raw ΔI
and energy contrasts remain separately labeled estimands.

## Competing families and numerical holdout

```python
from atrxl.competing_models import ModelCandidate, compare_models, alternating_q_holdout
from atrxl.inverse import StructuralModel

restricted = StructuralModel(reference, structural_model.modes[:1])
no_change = StructuralModel(reference, ())
candidates = [
    ModelCandidate("full", structural_model),
    ModelCandidate("restricted", restricted),
    ModelCandidate("reference", no_change),
]
comparison = compare_models(joint, candidates, population=0.4)
holdout = alternating_q_holdout(joint, restricted, population=0.4)
```

Comparison uses the same observations, q, weights and population contract for
all families. Rankings use objective RMS, with configurable near-tie
thresholds. Tests distinguish exact zero residual, within numerical tolerance
and finite differences between similar curves. A no-free-parameter model is
evaluated directly. Fits retain all initialization results and active bounds.

Geometry diagnostics give atom-indexed Cartesian and pair differences, sorted
element-pair distance multisets, proper Kabsch rotation and bounded
element-preserving permutation search. If an exhaustive permutation search
would exceed its limit, congruence can remain unresolved. An explicit
reference-to-target mapping is accepted by `compare_geometry`.

`weak_direction` evaluates finite displacements along a structural direction
supplied in amplitude coordinates. To use a right singular vector from the
scaled Jacobian, multiply its structural components by the corresponding
scales before calling. `source_sensitivity` evaluates a previously fitted
geometry on a matching observation context with a declared alternative source.
`alternating_q_holdout` uses every other physical sample for fitting and the
interleaved samples for validation of the same synthetic curve.

## Model mismatch

```python
from atrxl.model_mismatch import (
    ElectronicCorrection, InverseConfiguration, TruthConfiguration, TruthForward,
    analyze_mismatch,
)

truth_engine = TruthForward(reference, q, (13.45, 12.0), source="Henke_Br_swap")
simulation = truth_engine.generate(
    structural_model, truth_amplitudes,
    TruthConfiguration(population=0.4, electronic=ElectronicCorrection(0.025, 0.005)),
)
bias = analyze_mismatch(
    simulation, structural_model, InverseConfiguration(source="XrayDB", population=0.5),
)
```

On-state Br corrections have flat or Gaussian energy profiles. The research
Gaussian is centered at 13.450 keV with σ = 0.025 keV. Corrections are applied
only to Br, prior to calculating the full excited self and pair terms. The
engine forms the mixture intensities, evaluates the four-intensity difference,
and then adds optional user-supplied D(q). `GaussianBaseline` is the benchmark
additive signal. Use `omitted_modes=[(mode, amplitude_A), …]` for explicit
extra Cartesian motion in the truth alone. The Step 3.7 source alternatives
`Henke_Br_swap` and `NIST_Br_swap` preserve the Br-only substitution.

The optimizer receives the generated signal, shared reference, inverse model,
assumed source and population contract. Truth geometry and amplitudes are used
for post-fit scoring. Coefficient bias requires matching ID, unit and
Cartesian vectors. Different bases can still be scored against geometric
alignment and pair distances. The default 1% residual and 0.001 Å bias cuts
are descriptive. A population of zero yields exact zero four-intensity signal
even with nonzero truth displacement. An explicitly added signal is separate.

## Stage 3 integration

- Store observations, model registries and forward contexts outside the
  view layer. Use reference/source, q, energies, mask and precision to identify
  a context. Refits can reuse its immutable factor and reference caches.
- `fit(..., progress=callback)` reports completed starts as `(done, total)`.
  `compare_models(..., progress=callback)` reports `(done, total, model_id)`.
  Fit options include deterministic starts, evaluation limits and solver
  tolerance. The workflows can be called from a worker.
- Report optimizer status, local rank, null directions, residuals, assumed
  covariance and provenance as separate fields. Show the common q mask and
  distinguish raw and contrast estimands.
- `atrxl.stage2_export.analysis_json(result)` serializes NumPy arrays,
  geometry/provenance records and metrics in memory. Undefined values become
  JSON null. Full exports may contain user inputs, so export only with the
  appropriate access and visibility.

## Frozen references

From the repository root, with the pinned dependencies and external files:

```sh
PYTHONPATH=src python -m scripts.validate_advanced_stage2 "/path/to/Step 3.7" --output stage2-summary.json
ATRXL_PHASE3_STEP37_DIR="/path/to/Step 3.7" python -m pytest -q -ra tests/test_advanced_stage2.py
```

The runner reads the hash-verified archived Step 3.5–3.7 artifacts and original
Stage 1 factors/geometry. The checked-out calculator performs the fits.
The independent audit separately evaluates an ordered-complex Debye sum,
the explicit population mixture and its self/pair contributions. No archive
scripts or source files are needed to execute the runner.
