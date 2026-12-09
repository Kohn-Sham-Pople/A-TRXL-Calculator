# Structural Recovery & Inverse Analysis

## Start from an observation

1. In **Molecular Scattering & Contrast**, upload the Gaussian or XYZ structures and choose Pump-off and Pump-on.
2. Enter **Enear**, **Efar** and the physical q grid. For an energy series, enter additional energies in keV, separated by commas. The energy-resolved download includes pump-off, pump-on and ΔI at each energy. **Custom energy contrasts** takes one JSON row per contrast, with columns in far, near and additional-energy order.
3. Select **Calculate molecular scattering**, then **Send to Inverse Analysis**. **Observation & Reference** shows the reference structure, photon energies and signal. Choose the near-minus-far double difference or one single-energy ΔI. Energy-resolved observations remain available for comparison.
4. To import an observation instead, choose **External CSV**, upload its CSV and reference structure, specify its observable, photon energies and source, then select **Validate observation**.

The transfer supplies the Pump-off geometry and the calculated signals on their common physically accessible q range. The forward result stays in the active Molecular workspace.

## Compare candidate geometries

In **Candidate Search**, upload a candidate library and select the frames to compare. Gaussian outputs default to accepted endpoints. Enable intermediate geometries when you want those included. Choose a fixed excitation fraction or enable **Fit excitation fraction**, then select **Run Candidate Search**. Review the ranking, observed and fitted curves, and geometry. The selected candidate is available as XYZ.

Candidate geometry atom order must match the reference. If it differs, expand **Explicit atom mapping and limits** and supply the target index for each reference atom, in reference order. Indices start at zero. Candidate ties can occur.

## Fit structural displacements

1. Open **Structure Fitting** and select **Add displacement**. For a **Pair Distance Displacement**, choose any two reference atoms and whether i, j or both move along the reference pair axis. Atomic, group and explicit Cartesian displacements are also available.
2. For **Optimize displacement**, enter an initial value and minimum and maximum amplitudes in Å. For **Fix displacement**, enter the amplitude to hold fixed. A zero amplitude applies no motion from that term. Other modes may still change the same pair distance.
3. Set the fixed excitation fraction or enable **Fit excitation fraction**, then select **Run Structure Fitting**. Edits take effect when you run the fit. The same screen shows the fitted values, residuals, reference and recovered geometries, selected pair distances and downloads.
4. **Advanced optimizer settings** contains the maximum number of residual evaluations per start, multistarts, solver tolerances, workload limit, scales and the minimum separation guard. **Identifiability · best fit** contains the scaled Jacobian, SVD, numerical rank, condition number and active bounds. **All multistarts and near-equivalent solutions** shows solution consistency.

## Compare photon energy subsets

1. Review **Current structural fitting model** in **Multi-energy Comparison**.
2. Choose **Photon energies to compare** and **Number of energies to compare**. The app lists the combination counts before running. Selecting all sizes for four energies gives 4 single energies, 6 pairs, 4 triples and 1 four-energy combination.
3. Select **Run Multi-energy Comparison**. Each configuration fits independently from the current Structure Fitting model and optimizer starts on one common physical q grid.

One energy uses its ΔI. Larger combinations fit independent differences against their lowest energy, with the shared-reference covariance propagated through the existing GLS fit. The Phase 3 unit covariance convention supplies numerical weights when covariance is unavailable. Supplied raw covariance is retained for the selected energies. Experimental precision and measurement resources are unspecified.

View every configuration in its energy-count group. The largest minimum singular value among converged full-rank fits is identified within each group. This is a local sensitivity measure. Residuals are reported for their own observation types. Select a configuration to view its curves, recovered structure, Jacobian and SVD. CSV includes a row for every combination. JSON also records the complete fit, model, internal reference, contrast matrix, and covariance.

The existing per-fit work limit and the inverse batch ceiling apply. A per-fit failure is recorded in its row. If the full selection exceeds the batch ceiling, the app shows the required work and asks for a smaller selection.

Contrast-only CSVs retain their declared contrast matrix in **Structure Fitting**. An energy-resolved CSV can supply a single-energy signal to **Structure Fitting** and all observed signals to **Multi-energy Comparison**.

## External CSV formats

| Observable | Required columns |
| --- | --- |
| Single-energy ΔI | `q_Ainv,delta_I_e2` |
| Double difference | `q_Ainv,D_e2` |
| Raw multi-energy ΔI | `q_Ainv,delta_I_1_e2,delta_I_2_e2,…` |
| Contrast-only | `q_Ainv,contrast_1_e2,contrast_2_e2,…` |

Use physical q in Å⁻¹ and relative electrons². Enter the measurement energies in column order for raw multi-energy and contrast observations. For a double difference, enter the near energy first. Contrast-only input requires the matrix used to transform the raw energy signals. See the [inverse API](Inverse_Stage1_API.md) and [energy analysis API](Advanced_Stage2_API.md).

## Session and diagnostics

Switching workspaces preserves inputs and completed results within the active browser session. Changing scientific inputs hides results from the previous configuration. **Reset Inverse Workspace** clears the current inverse session data.

If a fitting error needs investigation, **Advanced optimizer settings → Download runtime diagnostics** records the Python executable, library versions and NumPy dtype identities. The Streamlit terminal also records numerical type or linear algebra errors with their traceback.
