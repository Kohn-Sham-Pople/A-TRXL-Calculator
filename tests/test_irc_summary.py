"""Exercise summary ambiguity and path layouts independently of private fixtures."""
from dataclasses import replace

import pytest

from atrxl.energy_profile import TS_REFERENCE, energy_profile
from atrxl.gaussian_irc import Endpoint, summary_energies
from atrxl.gaussian_parser import parse_geometry
from atrxl.geometry import make_frame


def parse(endpoints, rows, anchor="Energies reported relative to the TS energy of -100.000000"):
    return summary_energies([""] * 12 + [anchor, "---", "Summary of reaction path following",
                                        "---", "Energy RxCoord", *rows, "---"], endpoints)


def test_both_directions_join_signed_coordinates_instead_of_summary_row_number():
    endpoints = [Endpoint(1, 1, 1, "forward", ".100004"), Endpoint(2, 2, 1, "forward", ".20000"),
                 Endpoint(3, 1, 2, "reverse", ".10000"), Endpoint(4, 2, 2, "reverse", ".20000")]
    result = parse(endpoints, ["15 -0.00400 -.20000", "16 -0.00300 -.10000", "17 0.00000 .00000",
                               "18 -0.00100 .10000", "19 -0.00200 .20000"])
    assert [result[p.line]["summary_row_number"] for p in endpoints] == [18, 19, 16, 15]
    assert result[1]["absolute_hartree"] == -100.001
    assert result[1]["absolute_rounding_bound_hartree"] == 0.0000055
    assert float(endpoints[2].coordinate) == -.1
    assert len(result) == len(endpoints)  # zero in the summary has no Cartesian endpoint


def test_reverse_unsigned_summary_and_partial_profile():
    endpoints = [Endpoint(1, 1, 1, "reverse", ".10000"), Endpoint(2, 2, 1, "reverse", ".20000"),
                 Endpoint(3, 3, 1, "reverse", ".30000")]
    result = parse(endpoints, ["1 0.00000 .00000", "2 -0.00200 .10000", "4 -0.00500 .30000"])
    assert set(result) == {1, 3}
    frames = []
    for p in endpoints:
        metadata = {"role": "irc_endpoint", "irc_path_number": p.path}
        if p.line in result:
            metadata["irc_summary_energy"] = result[p.line]
        frame = make_frame(("Br",), [[p.point, 0, 0]], frame_index=p.line)
        frames.append(replace(frame, source_sha256="same-job", calculation_type="IRC", irc_direction="reverse",
                              metadata=metadata, energy_value=-350 if p.point == 2 else None,
                              energy_unit="eV" if p.point == 2 else None))
    assert energy_profile(frames, "Hartree", TS_REFERENCE)[0] == [-.002, None, -.005]
    assert energy_profile(frames, "Hartree", None)[0] == [-100.002, None, -100.005]
    for reference, selected in [("First geometry", None), ("User-selected geometry", frames[0].frame_id)]:
        assert energy_profile(frames, "Hartree", reference, selected)[0] == [0., None, -.003]
    assert energy_profile(frames, "Hartree")[0] == [.003, None, 0.]


@pytest.mark.parametrize("endpoints,rows", [
    ([Endpoint(1, 1, 1, "forward", ".10000")], ["1 -0.003 .10000", "2 -0.002 .10000"]),
    ([Endpoint(1, 1, 1, "forward", ".10000"), Endpoint(2, 2, 2, "forward", ".10000")], ["1 -0.003 .10000"]),
    ([Endpoint(1, 1, 1, "forward", ".10001")], ["1 -0.003 .100004"]),
    ([Endpoint(1, 1, 1, None, ".10000")], ["1 -0.003 .10000"]),
    ([Endpoint(1, 1, 1, "forward", ".30000"), Endpoint(2, 2, 1, "forward", ".10000"),
      Endpoint(3, 3, 1, "forward", ".20000")], ["1 -.003 .10000", "2 -.005 .20000", "3 -.007 .30000"]),
])
def test_ambiguous_or_inconsistent_mapping_is_missing(endpoints, rows):
    assert not parse(endpoints, rows)


def test_requires_anchor_and_current_summary_window():
    endpoints = [Endpoint(1, 1, 1, "forward", ".10000"), Endpoint(10, 1, 1, "forward", ".10000")]
    assert not parse(endpoints, ["1 -0.003 .10000"], anchor="")
    lines = ["", "", "Summary of reaction path following"] + [""] * 9 + [
        "Energies reported relative to the TS energy of -100.0",
        "Summary of reaction path following", "Energy RxCoord", "1 -0.003 .10000"]
    assert set(summary_energies(lines, endpoints)) == {10}


def test_bidirectional_cartesian_output_keeps_jobs_and_paths_distinct():
    # A small constructed output layout. Actual Gaussian evidence is checked
    # independently with the external forward IRC in the replacement suite.
    header = """
 #p IRC B3LYP/6-31G
 --------------------------
 Input orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
      1          6           0       0.000000    0.000000    0.000000
      2          8           0       1.160000    0.000000    0.000000
 ---------------------------------------------------------------------
 Rxn path following direction = Both
"""
    def endpoint(direction, path, bond):
        return f"""
 Point Number 1 in {direction} path direction.
 Delta-x Convergence Met
 Point Number:   1          Path Number:   {path}
                     CURRENT STRUCTURE
                 Cartesian Coordinates (Ang):
 ---------------------------------------------------------------------
 Center     Atomic                     Coordinates (Angstroms)
 Number     Number                        X           Y           Z
 ---------------------------------------------------------------------
      1          6                    0.000000    0.000000    0.000000
      2          8                    {bond:.6f}    0.000000    0.000000
 ---------------------------------------------------------------------
   NET REACTION COORDINATE UP TO THIS POINT =    0.10000
"""
    summary = """
 Energies reported relative to the TS energy of -100.000000
 ---------------------------------------
    Summary of reaction path following
 ---------------------------------------
                        Energy    RxCoord
   1                   -0.00400  -0.10000
   2                    0.00000   0.00000
   3                   -0.00200   0.10000
 ---------------------------------------
"""
    job = header + endpoint("FORWARD", 1, 1.2) + endpoint("REVERSE", 2, 1.3) + summary
    frames = [f for f in parse_geometry(job + "\n--Link1--\n" + job.replace("-100.000000", "-110.000000"))
              if f.metadata["role"] == "irc_endpoint"]
    assert [(f.job_index, f.irc_direction, f.scan_coordinate, f.coordinates_angstrom[1, 0]) for f in frames] == [
        (0, "forward", .1, 1.2), (0, "reverse", -.1, 1.3), (1, "forward", .1, 1.2), (1, "reverse", -.1, 1.3)
    ]
    assert [f.metadata["irc_summary_energy"]["absolute_hartree"] for f in frames] == [
        -100.002, -100.004, -110.002, -110.004
    ]
