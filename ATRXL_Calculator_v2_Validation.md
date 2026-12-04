# A-TRXL Calculator v2.0.0 — implementation and execution report

Date: 2026-11-12 (Asia/Seoul). Base: `atrxl-calculator-v1.1`, commit
`0454b265c179dcc56665fec4de094a295245a8ba`. Development branch: `atrxl-calculator-v2.0`.

## Result

Implemented and executed a geometry-based molecular workspace while retaining the
four v1.1 atomic workflows and native scientific conventions. The primary observable
is always four separately evaluated Debye intensities, followed by on/off and
near-minus-far subtraction. Pair identity is an independent diagnostic, not a replacement.

- Baseline before implementation: **611 passed**, 0 failed/skipped, 31.26 s.
- Full v2 repository suite: **798 passed**, 0 failed, 0 skipped, 117.47 s.
- Final focused numerical-safety/GUI checks: **13 passed**, 0 failed, after final export/warning guards.
- Frozen reference bundle's original read-only tests, separately executed: **162 passed**, 1.79 s.
- New engine versus frozen refined mp65 artifact: **144 curves ×292 q =42,048 values**,
  all 81 non-null relative and 63 near-zero absolute cases passed.
- Maximum serialized Float64 residual against that mp65 artifact: **0 e²**;
  maximum non-null L2 relative residual: **0** after serialization.
- Real Chromium upload, calculation, download, profile-point target selection and path evolution passed.
- A separately installed wheel runs the scientific engine without importing Streamlit.

The full suite includes all original 611 cases without weakening or deleting their assertions.
Seven warnings are unchanged pandas round-trip parser deprecations, not scientific failures.
The separately executed 162 frozen tests validate its stored evidence; they are not mislabeled
as an additional new-engine calculation. New-engine comparisons are the 144 explicit curves.

## Implemented files and features

| New module | Responsibility |
|---|---|
| `geometry.py` | provenance-linked GeometryFrame, finite/order/count checks, immutable coordinate arrays, explicit bijective mapping |
| `gaussian_parser.py` | Cartesian input/XYZ parsers, cclib-primary output jobs, verified coordinate-energy mapping, Scan and IRC evidence |
| `debye.py` | self + unordered distinct pair sum, native factor reuse, bounded q/pair chunks, all-atom domain intersection |
| `difference.py` | primary four-intensity D, native extended accumulation and mp65 mode, common-engine batch path evolution |
| `pair_analysis.py` | all pairs, distances/Δr, near/far single-pair terms and differences, target classes and independent D identity |
| `geometry_visualization.py` | labeled 3D geometry, proximity/covalent-radius bonds, selected pair overlay |
| `molecular_export.py` | UUID/metadata-linked molecular CSV/JSON, accumulator digits and high-precision intensity strings |
| `molecular_app.py` | upload/explorer, independent energy unit/parameter profiles, point selection, 3D/results/batch UI |

`app.py` adds **Debye Scattering & Double Difference** and v2.0.0 title without removing
Single-point, Energy Scan, q Scan or Source Comparison. Existing atomic exports remain
available; metadata version is updated. `plotting.py` adds an optional axis-label argument
with its old default unchanged. Native `factors.py`, `weights.py`, `sources.py`, all source
raw tables/manifests and original Phase 1 references are unchanged.

Added tests: `test_debye_v2.py`, `test_gaussian_parser_v2.py`,
`test_molecular_app_v2.py`, `test_phase2_golden_v2.py`.
Added public-sample fetch, real-input audit, real 225-frame path audit and browser test scripts.
Added mathematical/demo XYZ/Cartesian input examples, methodology and this report.
Dependencies add cclib 1.8.1, mpmath 1.4.1 and periodictable 2.1.0; version is 2.0.0.

## Original input access and integrity

The first attempt failed because no execution workspace was available. After environment
recovery, original `opt.out` and `irc.out` were downloaded. The original raw Scan and
single large Phase 2 upload exceeded the transfer tool's 32 MiB limit.

`scan.zip` (13,189,346 bytes) was successfully CRC-checked and yielded the original-named
`scan.out` (59,160,697 bytes). No extension conversion was performed.
The later complete split archive (`.z01`–`.z04` + final `.zip`) was reconstructed with
`zip -s 0`, all **57 archive entries** CRC-checked, then extracted safely outside the checkout.
All **44 original SHA-256 entries** pass before and after tests. The duplicate earlier `.z03`
parts had identical hashes, rather than being two different missing volumes.

Original Phase 2 data are external under the test-reference directory, not application
assets or committed raw datasets. Original Float64 and refined mp65 artifacts remain
separate and unchanged. Original SHA-256 report is in `phase2_final_integrity.txt`.
All 8 original Phase 1 reference/report hashes also remain unchanged.

Files actually read include the bundle README, Final Gate, precision-refinement report,
original 2.5/2.6/2.7 reports, source modules/test code and frozen geometries/factors/intensities
used in comparisons. No original reference generator was run to overwrite outputs.
The bundle contains a Step 2.7 report but not its full electronic-state numerical dataset;
that dataset has not been compared. Electronic-state factors are not a v2 geometry-only feature.

## Real Gaussian parser evidence

| Real sample | Verified extraction |
|---|---|
| User `opt.out` (G16) | 31 frames /30 atoms, two jobs; 29 intermediate Optimization frames, one converged endpoint, one internal frequency/single-point frame; all 31 energies mapped |
| User `scan.out` (G16) | 2,128 frames /28 atoms; 225 converged scan endpoints +3 failed endpoints +1,900 intermediates; all 2,128 position-verified SCF energies |
| User `irc.out` (G16) | 138 predictor/corrector frames +92 accepted endpoint structures; reverse path points 1–92, signed coordinate −0.10726 to −9.87694 |
| Public `dvb_sp.out` | single-point output and energy |
| Public `water_neutral_nbo_opt.out` | four optimization frames and one verified converged endpoint |
| Public `dvb_gopt_unconverged.log` / `stopiter_gaussian.out` | explicit failed/incomplete handling, no false convergence |
| Public `dvb_scan_revA.02.log` | 63 frames, 13 relaxed scan endpoints |
| Public `dvb_scan_unrelaxed.log` (G16) | 13 unrelaxed scan endpoints |
| Public `ansaBPFP2_acetylene_ircf_LQA.out` | 103 corrector frames +102 accepted forward IRC endpoints |
| Public Cartesian `.gjf` | Cartesian input parsed without execution |
| Public Z-matrix `.gjf/.com` | explicit unsupported error, not silently misread |

Synthetic mathematical fixtures test Cartesian input grammar/units and numerical identities.
They are not used as evidence of real Gaussian output compatibility. Real sample provenance
and immutable public commit URLs/SHA-256 are recorded in `public_gaussian_provenance.json`.

### Important mapping decisions

Gaussian output type is identified from route/output evidence, not `.out` versus `.log`.
Internal Link1 job boundaries are preserved separately from executable link transitions.
Atom identity and ordering are verified for every matched Cartesian block.

Raw Angstrom coordinates are matched in source order to cclib coordinates. A unique
SCF Done A.U. record in that block is confirmed against cclib's documented eV energy.
Missing/ambiguous energy remains missing, rather than shifting or zipping arrays.
SCF energy is identified as such, not asserted to be a final correlated total energy.

Convergence uses installed `ccData.OPT_NEW=1`, `OPT_UNCONVERGED=2`, `OPT_DONE=4`
and local printed evidence. Overall normal termination is separate from geometry convergence.
The last frequency frame in `opt.out` is not labeled converged merely because it is last.

For the provided 2D Scan, cclib `scancoords` is empty and summary energies number 228,
while only 225 points converged. Explicit printed scan-point IDs and local convergence
map endpoints; failed points are zero-based **93/159/203** (Gaussian **94/160/204**).
The two scan parameters are preserved independently, not confused with intermediate steps.

For the provided IRC, cclib has 138 coordinates and 137 SCF energies, and accepted
CURRENT STRUCTURE coordinates are separate. Of all 230 frames, 137 have provable
SCF energies and 93 remain missing (92 accepted endpoints plus one intermediate).
The corrected endpoint energies have no explicit local unit, so are stored as raw,
unit-unverified metadata and shown in a separately labeled profile. No Hartree/eV
conversion is invented. Printed TS/checkpoint reference is retained; absent TS coordinates
are not reconstructed from the first non-TS iteration. Reverse coordinate sign is
confirmed against the reaction summary. Frame/coordinate is not experimental time.

## Numerical acceptance

The test-only frozen-component provider reads original binary64 f0/f′/f″ and original
XYZ coordinates; it performs no q/E interpolation or fitting. High mode promotes those
individual components exactly, then computes distances, complex factors, sinc and the
four separate static intensities at 65 digits before subtraction. This matches the
refinement's input interpretation, not just a precomputed D or pair table.

The test independently evaluates pair/class D and checks the three classes against
archived refined class outputs. Model A C-only negative control, B Br2-like positive
control, mixed C model, all five structural variants and all three rigid null controls,
realistic and ideal fixed non-Br scenarios, three source channels and all three energy
contrasts are included. Self cancellation and q=0 geometry response are checked.

Acceptance is unchanged: non-null physical-q L2 relative ≤1e−10; near-zero pointwise
absolute ≤1e−9 e². Saved high-precision output is Float64-serialized, so zero residual
means agreement at that serialization precision, not proof of 65-digit physical accuracy.
Original legacy three Float64 relative failures remain in the original artifacts.

Nine parameterized static forward cases (three models ×three sources), each at three
reference energies and all 292 q, compare I/self/pair against original Step 2.2 Float64
outputs with 1e−9 absolute /1e−12 relative bounds. Native factors and arbitrary source
pairs are additionally exercised by all existing 611 tests and the new independent
ordered-complex-sum tests. Frozen provider use is labeled in metadata; GUI production
calculations always use actual installed source APIs/tables.

Native runtime example from actual browser XYZ upload: q≈4 Å⁻¹, 13.45−12 keV,
D=13.313907793843905 e². Frozen B benchmark: 13.313907793843962 e²; the tiny difference
is consistent with input binary64 representation and standard arithmetic. The independently
executed new high-precision frozen comparisons have max serialized residual 0.

## GUI, batch and deployment evidence

Four new AppTests execute actual engine calculations, high precision/source comparison,
stale result hiding, invalid input clearing, path evolution and return to the old atomic
workspace/benchmark. All old atomic GUI tests continue to execute.

Real Chromium 156 /Playwright 1.64.1 successfully:

- uploaded mathematical XYZ files, calculated actual primary D and downloaded its JSON;
- executed fixed-reference path evolution and heatmap;
- uploaded the actual user IRC `.out`, selected a profile point via Plotly selection event,
  then verified that target frame ID in downloaded metadata;
- uploaded the actual 59 MB Scan `.out`, selected genuine endpoints, calculated and downloaded;
- produced no browser page errors.

A separate actual-Scan batch check executed **all 225 converged endpoints** at
q=[0,0.2,4,6], resulting in a finite 225×4 matrix with 225 frame-ID mappings,
exact zero reference self-difference and zero q=0 response. It does not claim an
all-225-frame browser heatmap was computed on the default 291-point grid.

The wheel installs separately, retains the unchanged local atomic tables, discovers
92 elements/source and executes high-precision molecular calculations without importing
Streamlit. Original Phase 2 reference data and private Gaussian outputs are absent from
that package. Memory is bounded by q/pair chunks and explicit workload limits.

## Reproduction and actual logs

```bash
python -m pip install -r requirements.txt
python -m pip install --no-deps -e .
python -m pytest -q -ra
PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -o cache_dir=/tmp/phase2-cache "$ATRXL_PHASE2_REFERENCE_DIR/tests"
python scripts/audit_gaussian_inputs.py
python scripts/audit_actual_scan_path.py
streamlit run app.py --server.headless true --server.port 8503
python scripts/browser_molecular_smoke.py
```

Set external reference paths as explained in README. Without those files the relevant
checks explicitly SKIP; a fresh clone without them does not reproduce this full PASS.
No external reference is regenerated by the tests. Optional browser tooling is available
through the existing browser extra; Chromium executable may be set with `ATRXL_CHROMIUM`.

Evidence is in `results/v2.0/logs/`: baseline/full pytest, original frozen tests,
`golden_metrics.json`, Gaussian input audit, public provenance, browser logs,
225-point path audit, integrity checks, dependency checks and standalone wheel smoke.

Actual versions: Python 3.12.14 /Linux; calculator 2.0.0; XrayDB 4.5.8 /DB 9.2;
NumPy 2.5.4; SciPy 1.18.1; pandas 3.1.1; Streamlit 1.67.0; Plotly 7.1.0;
Matplotlib 3.11.2; xarray 2026.9.0; cclib 1.8.1; mpmath 1.4.1;
periodictable 2.1.0; pytest 9.2.0. Full evidence: `versions.json`.

## Known limitations / excluded features

Windows execution and Python 3.14.6 execution were not performed. Installation guidance
and pathlib/in-memory exports are supplied without claiming platform validation.
Fchk is optional future work; input Z-matrix/ONIOM/checkpoint-dependent and ghost centers
are explicitly unsupported. Scan/IRC data can be incomplete or carry unverified energy;
those conditions are exposed rather than filled. Same-element permutation identity
cannot be inferred solely from element order. Visual bonds are not Debye pair selection.

No electronic-state-specific factor engine, measured chemical spectra, populations,
experimental time axis, noise, inverse fitting, SNR or experimental feasibility claim.
All correctness claims are conditional neutral-atom isotropic forward-model calculations.
