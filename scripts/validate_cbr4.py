"""Run the reported CBr4 fit settings with public or optionally supplied geometries."""
import argparse
from pathlib import Path
import platform

import numpy as np

from atrxl.gaussian_parser import parse_geometry
from atrxl.geometry import make_frame
from atrxl.inverse import InverseForward, StructuralModel, candidate_search, pair_stretch, refine
from atrxl.inverse_session import molecular_transfer, runtime_info
from atrxl.energy_comparison import compare_energy_subsets, comparison_summary
from atrxl.molecular_energies import evaluate_energies
from atrxl.molecular_results import evaluate
from atrxl.stage2_export import analysis_json
from atrxl.validation import WORKSPACE_DOMAIN, q_grid


def geometries(files=None):
    if files:
        return tuple([f for f in parse_geometry(path) if f.convergence_status == "converged"][-1] for path in files)
    elements = ("C", "Br", "Br", "Br", "Br")
    xyz = np.array([[0, 0, 0], [1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) * (1.94 / np.sqrt(3))
    reference = make_frame(elements, xyz, name="Constructed tetrahedral CBr4")
    mode = pair_stretch(reference, 1, 2, name="Br1_Br2", lower=-1., upper=2., move="j")
    target = make_frame(elements, xyz + .32 * mode.vectors, name="Constructed CBr4 displacement")
    return reference, target


def model_for(reference):
    mode = pair_stretch(reference, 1, 2, name="Br1_Br2", lower=-1., upper=2., move="j", scale=.1, nonbonded=True)
    return StructuralModel(reference, [mode], minimum_distance_A=.75)


def exercise(files=None, *, precision="standard"):
    reference, target = geometries(files)
    q = q_grid(.10, 12.16, .02)
    source = "XrayDB"
    paired = evaluate(reference, target, q, 13.45, 12., source, WORKSPACE_DOMAIN, precision, True, "Br", ())
    reference, observations, *_ = molecular_transfer(paired)
    model = model_for(reference)
    for kind in ("D", "near"):
        forward = InverseForward(observations[kind], reference, max_work=2_000_000)
        for free in (False, True):
            ranked = candidate_search(forward, [target], fit_population=free)
            assert ranked[0]["geometry"].fingerprint == target.fingerprint
            fit = refine(forward, model, fit_population=free, population_scale=.2, max_nfev=700, solver_tol=1e-12,
                         rank_rtol=1e-10, progress=lambda count, total: print(f"Completed starts {count}/{total}"))
            diagnostics = fit["diagnostics"]
            a = diagnostics["scaled_jacobian"]
            print(f"{kind} free_p={free} status={fit['status']} rank={diagnostics['rank']} "
                  f"array={type(a).__name__} dtype_type={a.dtype.type.__name__} "
                  f"dtype_num={a.dtype.num} itemsize={a.dtype.itemsize}")
            assert fit["success"] and a.dtype.type is np.float64 and diagnostics["rank"] == (2 if free else 1)
            assert analysis_json(fit)
    energies = (12., 13., 13.4, 13.45)
    series = evaluate_energies(reference, target, q, energies, source, WORKSPACE_DOMAIN, precision, True)
    _, _, _, dataset = molecular_transfer({**paired, "energy_series": series})
    for free in (False, True):
        result = compare_energy_subsets(dataset, model, range(4), range(1, 5), 2_000_000, {
            "fit_population": free, "population_scale": .2, "starts": [[0., 1.]] if free else [[0.]],
        })
        assert result["combination_counts"] == {1: 4, 2: 6, 3: 4, 4: 1}
        runs = result["runs"]
        assert len(runs) == 15 and len({run["energies_keV"] for run in runs}) == 15
        assert all(np.array_equal(run["q"], runs[0]["q"]) for run in runs)
        assert all(run["fit"]["success"] for run in runs)
        assert all(run["provenance"]["independent_contrasts"] == len(run["energies_keV"]) - 1 for run in runs)
        assert all(run["fit"]["diagnostics"]["scaled_jacobian"].dtype.type is np.float64 for run in runs)
        assert analysis_json({**result, "summary": comparison_summary(runs)})
        print(f"PASS free_p={free}: 15 automated combinations on {len(runs[0]['q'])} common q points")



if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--gaussian", nargs=2, type=Path, metavar=("PUMP_OFF", "PUMP_ON"))
    parser.add_argument("--precision", choices=("standard", "high"), default="standard")
    args = parser.parse_args()
    print(platform.platform(), runtime_info(), flush=True)
    print("Supplied Gaussian geometries" if args.gaussian else "Constructed public CBr4 geometries", flush=True)
    exercise(args.gaussian, precision=args.precision)
