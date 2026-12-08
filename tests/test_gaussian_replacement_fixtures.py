"""Check replacement Gaussian files against raw records, independently of cclib."""

from collections import Counter
from decimal import Decimal
from pathlib import Path
import os
import re

import numpy as np
import pytest

from atrxl.gaussian_parser import parse_geometry
from atrxl.energy_profile import TS_REFERENCE, energy_profile

NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[DEde][+-]?\d+)?"
SCF = re.compile(r"SCF Done:[^\n]*?=\s*(" + NUMBER + r")\s+A\.U\.")
RULE = re.compile(r"^\s*-{5,}\s*$")
HARTREE_TO_EV = 27.21138505  # Gaussian parser's pinned cclib 1.8.1 convention.


def numeric(text):
    return float(text.upper().replace("D", "E"))


def fixture_file(filename):
    directory = os.environ.get("ATRXL_GAUSSIAN_REPLACEMENT_DIR")
    if not directory:
        pytest.skip("Set ATRXL_GAUSSIAN_REPLACEMENT_DIR for the replacement Gaussian outputs")
    path = Path(directory) / filename
    return path, path.read_text(encoding="utf-8", errors="replace")


def cartesian(lines, start, columns):
    """Read between the second and third rules of a Gaussian Cartesian table."""
    rules = [i for i in range(start, min(start + 12, len(lines))) if RULE.fullmatch(lines[i])]
    assert len(rules) >= 2 and "Angstroms" in "\n".join(lines[rules[0]:rules[1]])
    rows = []
    for line in lines[rules[1] + 1:]:
        if RULE.fullmatch(line):
            break
        cells = line.split()
        assert len(cells) == columns and int(cells[0]) == len(rows) + 1
        rows.append((int(cells[1]), tuple(numeric(x) for x in cells[-3:])))
    assert rows
    z, positions = zip(*rows)
    return z, positions


def evaluations(lines, heading, *, retain_unevaluated=False):
    marks = [i for i, line in enumerate(lines) if line.strip() == heading]
    records = []
    for begin, end in zip(marks, marks[1:] + [len(lines)]):
        body = "\n".join(lines[begin:end])
        scf = SCF.findall(body)
        assert len(scf) <= 1
        if scf or retain_unevaluated:
            records.append((cartesian(lines, begin, 6), numeric(scf[0]) if scf else None, body))
    return records


def assert_geometry(frame, printed):
    z, xyz = printed
    assert frame.atomic_numbers == z
    np.testing.assert_array_equal(frame.coordinates_angstrom, xyz)


def assert_scf(frame, scf):
    if scf is None:
        assert frame.energy_value is None and frame.energy_unit is None
    else:
        assert frame.energy_unit == "eV"
        assert frame.energy_value == pytest.approx(scf * HARTREE_TO_EV, abs=1e-8, rel=0)


def test_replacement_linked_optimization():
    path, raw = fixture_file("opt.out")
    first, second = re.split(r"(?m)^\s*Link1:\s+Proceeding to internal job step number\s+2\.", raw)
    frames = parse_geometry(path)
    assert len({frame.frame_id for frame in frames}) == len(frames)
    for job, text in enumerate((first, second)):
        route = next(line for line in text.splitlines() if line.lstrip().startswith("#"))
        is_opt = bool(re.search(r"\bopt\s*=", route, re.I))
        evaluated = evaluations(text.splitlines(), "Standard orientation:")
        assert len(evaluated) == len(SCF.findall(text))
        if is_opt:
            assert sum("Stationary point found" in body for _, _, body in evaluated) == 1
        subset = [frame for frame in frames if frame.job_index == job]
        assert len(subset) == len(evaluated)
        for frame, (coords, scf, body) in zip(subset, evaluated):
            assert_geometry(frame, coords)
            assert_scf(frame, scf)
            assert frame.calculation_type == ("Optimization" if is_opt else "Single Point")
            assert (frame.convergence_status == "converged") == (is_opt and "Stationary point found" in body)
            assert frame.metadata["job_normal_termination"] and "Normal termination of Gaussian" in text
    assert {frame.job_index for frame in frames} == {0, 1}


def test_replacement_relaxed_scan():
    path, raw = fixture_file("scan.out")
    scan_definition = re.search(r"!\s+(\w+)\s+(R\(\d+,\d+\))\s+" + NUMBER + r"\s+Scan\s+!", raw)
    assert scan_definition
    variable, distance = scan_definition.groups()
    summary = raw.split("Summary of Optimized Potential Surface Scan", 1)[1]
    values = [numeric(val) for row in re.findall(rf"(?m)^\s*{variable}\s+([^\n]+)", summary)
              for val in row.split()]
    evaluated = evaluations(raw.splitlines(), "Input orientation:")
    frames = parse_geometry(path)
    assert len(frames) == len(evaluated) == len(SCF.findall(raw))
    endpoint_ids = []
    for frame, (coords, scf, body) in zip(frames, evaluated):
        assert_geometry(frame, coords)
        assert_scf(frame, scf)
        point, total = (int(v) for v in re.search(r"on scan point\s+(\d+)\s+out of\s+(\d+)", body).groups())
        assert total == len(values)
        assert frame.calculation_type == "Relaxed Scan"
        assert frame.metadata["scan_point_index"] == point - 1
        assert frame.metadata["scannames"] == [distance]
        assert frame.scan_coordinate == [values[point - 1]]
        converged = "Stationary point found" in body
        assert frame.convergence_status == ("converged" if converged else "intermediate")
        assert (frame.metadata["role"] == "scan_endpoint") == converged
        if converged:
            endpoint_ids.append(point)
    assert endpoint_ids == list(range(1, len(values) + 1))


def test_replacement_forward_irc():
    path, raw = fixture_file("irc.out")
    if supplied := os.environ.get("ATRXL_V301_IRC"):
        path = Path(supplied)
        raw = path.read_text(encoding="utf-8")
    lines = raw.splitlines()
    evaluated = evaluations(lines, "Input orientation:", retain_unevaluated=True)
    summary = raw.split("Summary of reaction path following", 1)[1].split("Total number of points:", 1)[0]
    summary_rows = re.findall(r"(?m)^\s*(\d+)\s+(" + NUMBER + r")\s+(" + NUMBER + r")\s*$", summary)
    counts = Counter(numeric(coordinate) for _, _, coordinate in summary_rows)
    assert all(count == 1 for count in counts.values()) and 0.0 in counts
    by_coord = {numeric(coordinate): (int(row), Decimal(energy)) for row, energy, coordinate in summary_rows}
    ts = Decimal(re.search(r"Energies reported relative to the TS energy of\s+(" + NUMBER + ")", raw)[1])
    endpoints = {}
    marker = re.compile(r"\s*Point Number:\s*(\d+)\s+Path Number:\s*(\d+)\s*$")
    for i, line in enumerate(lines):
        match = marker.fullmatch(line)
        if match and lines[i + 1].strip() == "CURRENT STRUCTURE":
            point, path_index = map(int, match.groups())
            xyz = cartesian(lines, i + 2, 5)
            prefix = "\n".join(lines[max(0, i - 40):i])
            correction = re.findall(r"Corrected End Point Energy\s*=\s*(" + NUMBER + ")", prefix)
            assert correction and "Delta-x Convergence Met" in prefix
            tail = "\n".join(lines[i + 3:i + len(xyz[0]) + 14])
            coord = numeric(re.search(r"NET REACTION COORDINATE UP TO THIS POINT\s*=\s*(" + NUMBER + ")", tail)[1])
            endpoints[point] = (xyz, path_index, numeric(correction[-1]), coord)
    assert re.search(r"Point Number\s+1 in FORWARD path direction", raw)
    assert len(endpoints) == int(re.search(r"Total number of points:\s*(\d+)", raw)[1])
    assert {coord for _, _, _, coord in endpoints.values()} == by_coord.keys() - {0.0}
    frames = parse_geometry(path)
    assert len({frame.frame_id for frame in frames}) == len(frames)
    assert all(frame.irc_direction == "forward" and frame.calculation_type == "IRC" for frame in frames)
    correctors = [frame for frame in frames if frame.metadata["role"] == "irc_intermediate"]
    assert len(correctors) == len(evaluated) and sum(scf is not None for _, scf, _ in evaluated) == len(SCF.findall(raw))
    for frame, (xyz, scf, _) in zip(correctors, evaluated):
        assert_geometry(frame, xyz)
        assert_scf(frame, scf)
        assert frame.convergence_status == "corrector_iteration"
    accepted = [frame for frame in frames if frame.metadata["role"] == "irc_endpoint"]
    assert [frame.metadata["irc_point_number"] for frame in accepted] == sorted(endpoints)
    for frame in accepted:
        point = frame.metadata["irc_point_number"]
        xyz, path_index, correction, coord = endpoints[point]
        assert_geometry(frame, xyz)
        assert frame.metadata["irc_path_number"] == path_index
        assert frame.scan_coordinate == coord
        assert frame.metadata["corrected_endpoint_energy_raw"] == correction
        assert frame.convergence_status == "irc_corrector_converged"
        assert not any(geometry == xyz and scf is not None for geometry, scf, _ in evaluated)
        assert_scf(frame, None)
        assert frame.metadata["ts_reference"] != "explicit point zero"
        row, relative = by_coord[coord]
        native = frame.metadata["irc_summary_energy"]
        assert native["summary_row_number"] == row and row != point
        assert native["absolute_hartree"] == float(ts + relative)
        assert native["ts_relative_hartree"] == float(relative)
        assert native["unit"] == "Hartree"
    for unit, factor in (("Hartree", 1), ("eV", HARTREE_TO_EV), ("kcal/mol", 627.50947414), ("kJ/mol", 2625.4996398)):
        expected = [by_coord[coord][1] for *_, coord in endpoints.values()]
        np.testing.assert_allclose(energy_profile(accepted, unit, TS_REFERENCE)[0],
                                   np.array(expected, dtype=float) * factor, rtol=1e-12)
