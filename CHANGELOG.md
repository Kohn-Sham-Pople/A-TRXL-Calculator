# Changelog

## v3.0.3 · Development branch

- Generate and fit every unordered combination for selected photon energies and energy counts.
- Use single-energy ΔI for 1E and automatically build independent covariance-aware contrasts for larger combinations.
- Display the current structural model, pre-run counts, combination progress, per-fit status, and grouped diagnostics with CSV and JSON exports.

## v3.0.2 · Development branch

- Combined live displacement editing, structure fitting and identifiability in one tab. Candidate search remains independent and exports the selected XYZ.
- Added energy-resolved molecular intensities, explicit energy contrasts and direct transfer of the full raw observation into multi-energy subset comparisons.
- Consolidated pair displacement controls and made fixed amplitudes explicit. Kept the synthetic, competing-model and mismatch scientific implementations available for research validation.
- Enforced native NumPy float64 scalar identity at the inverse numerical boundary and added Windows x64 regression coverage for NumPy 2.5.4 and 2.5.5.

## v3.0.1 · Development branch

- Matched Gaussian IRC summary energies to accepted Cartesian endpoints using
  signed reaction coordinates, printed precision and path identity. The
  profile supports TS referencing and retains the original energy provenance.
- Preserved controls, uploaded geometries, observations and computed results
  across workspace switches in the active session. Added scoped resets and
  removal of individual molecular uploads.

## v3.0.0 · Development branch

- Added Structural Recovery & Inverse Analysis, including molecular handoff,
  external and synthetic observations, Cartesian model editing, candidate
  ranking, multistart fits, identifiability, and geometry and curve exports.
- Connected multi-energy covariance and budget comparisons, competing
  structures, alternating-q holdout, source sensitivity, and controlled
  model mismatch to the shared numerical backend.
- Added an inverse GUI guide, public Br₂ CSV example, application and Chromium
  tests, and Stage 3 validation records. The Stage 1 and Stage 2 reference
  reports retain their original validation scope.

## v2.0.4

- Unified extended numerical domains in the two scattering workspaces.
- Added original path point and selected pair geometry to heatmap hover and exports.
