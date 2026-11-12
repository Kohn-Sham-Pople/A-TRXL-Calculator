# Molecular methodology — A-TRXL v2.0.0

Geometry is Cartesian Angstrom, physical q is Å⁻¹, external photon energy is keV,
native XrayDB input is eV and f0 input remains q/(4π). Atomic factors are neutral
independent-atom electron units, and intensity/differences are relative electrons².
All existing source-specific domains, shell edges, interpolation gaps, legacy Br-only
IDs and no-extrapolation rules are inherited rather than redefined.

## Primary observable

For every static geometry independently:

I(q,E) = Σ_i |f_i|² + 2 Σ_(i<j) Re[f_i conj(f_j)] sinc(q r_ij).

sinc(x)=sin(x)/x, with the exact x=0 limit 1. Self and distinct pair terms are
stored separately. Distances use all unordered pairs, irrespective of displayed bonds.
Isotropic translation/rotation invariance is tested against an ordered complex i,j sum.

The pump-off reference and pump-on target must share composition and declared atom
ordering. An explicit validated bijective permutation can reorder target atoms;
no silent matching or inference between identical atoms is performed.

D = (I_on_near − I_off_near) − (I_on_far − I_off_far).

Each of the four static I arrays is evaluated before subtraction. The independent
geometry-only identity 2Σ ΔW_ij Δsinc_ij is used only for class/pair analysis and validation.
There is no replacement/fallback from the primary observable to this identity.
Self cancellation is conditional on shared on/off factors and fixed composition.
Electronic-state-dependent factor sets are not implemented or assumed to cancel.

## Arithmetic and reference versions

Standard mode forms factors with the existing complex128 API and accumulates with
np.longdouble. The native mantissa bit count is recorded; platform storage names
must not be mistaken for true quadruple precision. High mode promotes exact binary64
components and coordinates/q to mpmath at 65 decimal digits before arithmetic.
Full precision four-static-intensity strings are retained in result metadata;
Float64 D views allow comparison with frozen serialized mp65 arrays.

Strict acceptance is non-null physical-q L2 relative discrepancy ≤1e−10, and
near-zero pointwise absolute discrepancy ≤1e−9 e². The near-zero classification
in the supplied reference has 63 curves (81 non-null). Old Step 2.5/2.6 Float64
artifacts, including the historical three relative failures, are not overwritten
or retroactively declared passed. The refined artifact is a separate benchmark.

The new engine is tested against frozen components through an explicitly labeled
external provider. Native factors are separately exercised by existing 611 tests,
new ordered-sum tests, examples and actual browser molecular calculations.
Full Henke/NIST mean both atoms from that source. Historical Phase 2 Br-only
channels use explicit legacy IDs, preserving that reference's source definition.

## Parser evidence

cclib 1.8.1 is the primary output parser. Internal Link1 continuation is split into
jobs; executable link transitions are not treated as independent jobs. Coordinate
blocks require printed Angstrom units and ordered atomic identities. Position-matched
Cartesian evidence plus a unique SCF Done A.U. record is confirmed against cclib's
SCF energies (documented eV). Equal array lengths alone do not establish matching.
SCF energy is not presented as a final correlated-method total energy.

Optimization convergence uses installed ccData OPT_NEW/OPT_DONE/OPT_UNCONVERGED
constants and local output evidence. Normal termination and geometry convergence
are independent recorded concepts. A final geometry is not automatically converged.

Relaxed scan endpoints are separated from intermediate optimization frames. Where
cclib scancoords/summary lengths cannot establish alignment, explicit printed scan-point
indices and convergence evidence supply the mapping; failed endpoints remain failed.
Native scan parameters retain their semantics and no arbitrary unit conversion occurs.

IRC accepted CURRENT STRUCTURE tables supplement cclib predictor/corrector frames.
The path and direction are preserved, and reverse sign is accepted only when the
reaction summary independently confirms it. Missing endpoint energies remain missing;
raw corrected energies with unstated units are separately labeled without conversion.
No checkpoint TS geometry is invented from the first iteration. Frame order and IRC
coordinate are structural path labels, not experimental pump–probe time.

Inputs and frames carry SHA-256, file name, job/frame index, unique frame ID, atomic
numbers/order, coordinates, energy/unit or missing state, convergence, path/scan data
and warnings. Original files are never executed or rewritten by the parser.

## Interpretation and limits

These are coherent isolated-geometry independent-atom coefficients/intensities.
No ensemble population, concentration, solvent response, detector/flux normalization,
chemical-state anomalous spectra, experimental noise, SNR or inverse inference is
implemented. A real Gaussian geometry does not establish experimental model validity.
Covalent-radius bonds are visualization only. Chunk and workload guards bound memory
and computation; a large scan can be processed in explicit subsets if needed.
