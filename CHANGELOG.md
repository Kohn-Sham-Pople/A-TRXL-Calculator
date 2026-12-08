# Changelog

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
