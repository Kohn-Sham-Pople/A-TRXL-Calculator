"""Match Gaussian Link 123 summary energies to printed IRC endpoints."""
from collections import Counter, defaultdict
from dataclasses import dataclass
from decimal import Decimal
import re

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[DdEe][-+]?\d+)?"
SUMMARY = "Summary of reaction path following"
TS_ENERGY = re.compile(rf"\s*Energies reported relative to the TS energy of\s+({NUM})(?:\s+(?:Hartree|A\.U\.))?\s*", re.I)
TABLE_HEADER = re.compile(r"\s*Energy(?:\s*\((?:Hartree|A\.U\.)\))?\s+RxCoord\s*", re.I)
ROW = re.compile(rf"\s*(\d+)\s+({NUM})\s+({NUM})\s*")
GENERAL_DIRECTION = re.compile(r"\s*Rxn path following direction\s*=\s*(Forward|Reverse|Both)\s*", re.I)
POINT_DIRECTION = re.compile(r"\s*Point Number\s+(\d+)\s+in\s+(Forward|Reverse)\s+path direction\.?\s*", re.I)


def decimal(token):
    return Decimal(token.upper().replace("D", "E"))


def resolution(value):
    return Decimal(1).scaleb(value.as_tuple().exponent)


@dataclass(frozen=True)
class Endpoint:
    line: int
    point: int
    path: int
    direction: str | None
    coord_text: str | None

    @property
    def coordinate(self):
        if self.coord_text is None:
            return None
        value = decimal(self.coord_text)
        return -abs(value) if self.direction == "reverse" else value


def directions(lines):
    """Track the single-path declaration and explicit point notices in order."""
    general, current, point = None, None, None
    for line in lines:
        if match := GENERAL_DIRECTION.fullmatch(line):
            general = match[1].lower() if match[1].lower() != "both" else None
            current, point = None, None
        if match := POINT_DIRECTION.fullmatch(line):
            point, current = int(match[1]), match[2].lower()
        yield (general, point, current)


def summary_rows(lines, index):
    # The Link 123 Energy/RxCoord summary prints relative electronic energy
    # in atomic units. Require its TS header and exact table layout.
    anchor = next(((i, match[1]) for i in range(index - 1, max(-1, index - 7), -1)
                   if (match := TS_ENERGY.fullmatch(lines[i]))), None)
    header = next((i for i in range(index + 1, min(len(lines), index + 6))
                   if TABLE_HEADER.fullmatch(lines[i])), None)
    if not anchor or header is None:
        return None
    rows = []
    for i in range(header + 1, len(lines)):
        match = ROW.fullmatch(lines[i])
        if not match:
            if not rows and (not lines[i].strip() or re.fullmatch(r"\s*-+\s*", lines[i])):
                continue
            break
        rows.append((i, int(match[1]), match[2], match[3]))
    if not rows or any(left[1] >= right[1] for left, right in zip(rows, rows[1:])):
        return None
    return anchor, rows


def match_summary(endpoints, rows):
    parsed = [(line, row, rel, coord, decimal(coord)) for line, row, rel, coord in rows]
    undirected = (
        {p.direction for p in endpoints if p.point} == {"reverse"}
        and all(value >= 0 for *_, value in parsed)
    )
    identities = Counter((p.path, p.direction, p.point) for p in endpoints)
    possible = {}
    for p in endpoints:
        coord = p.coordinate
        if coord is None or (p.direction == "forward" and coord < 0):
            continue
        wanted = abs(coord) if undirected else coord
        # Two rounded representations may differ by at most their combined
        # half-last-place widths. A nonzero endpoint cannot use the TS row.
        possible[p] = matches = []
        for row in parsed:
            value = row[4]
            if (coord == 0) != (p.point == 0) or (value == 0) != (p.point == 0):
                continue
            delta = abs(abs(value) - abs(wanted)) if p.direction is None else abs(value - wanted)
            if delta <= (resolution(value) + resolution(wanted)) / 2:
                # The half-place test alone could cross zero at coarse precision.
                if p.point == 0 or p.direction is None or (value > 0) == (wanted > 0):
                    matches.append(row)
    claims = Counter(row[0] for values in possible.values() for row in values)
    paths = defaultdict(list)
    for p, values in possible.items():
        if (len(values) == 1 and claims[values[0][0]] == 1 and identities[p.path, p.direction, p.point] == 1
                and (p.direction is not None or p.point == 0)):
            paths[p.path, p.direction].append((p, values[0]))
    for matches in paths.values():
        # Gaussian can print the reverse branch in either traversal order.
        points = [p.point for p, _ in matches]
        ordinal = [row[0] for _, row in matches]
        if (points == sorted(points) and
                (ordinal == sorted(ordinal) or ordinal == sorted(ordinal, reverse=True))):
            yield from matches


def summary_energies(lines, endpoints):
    """Map within one Gaussian job and within each printed summary's output window."""
    prior_summary = -1
    verified = {}
    for index, line in enumerate(lines):
        if line.strip().casefold() != SUMMARY.casefold():
            continue
        candidates = [p for p in endpoints if prior_summary < p.line < index]
        prior_summary = index
        result = summary_rows(lines, index)
        if not result:
            continue
        (ts_line, ts_text), rows = result
        ts = decimal(ts_text)
        for p, (row_line, row, relative_text, coordinate_text, _) in match_summary(candidates, rows):
            relative = decimal(relative_text)
            if p.point == 0 and relative != 0:
                continue
            verified[p.line] = {
                "kind": "Gaussian IRC reaction-path summary",
                "unit": "Hartree",
                "ts_relative_hartree": float(relative),
                "ts_absolute_hartree": float(ts),
                "absolute_hartree": float(ts + relative),
                "absolute_rounding_bound_hartree": float((resolution(relative) + resolution(ts)) / 2),
                "printed_ts_energy": ts_text,
                "printed_ts_relative_energy": relative_text,
                "printed_endpoint_coordinate": p.coord_text,
                "printed_summary_coordinate": coordinate_text,
                "summary_line_1based": index + 1,
                "summary_row_number": row,
                "summary_row_line_1based": row_line + 1,
                "ts_energy_line_1based": ts_line + 1,
                "mapping": "Unique signed reaction coordinate within printed precision, checked against path and output order",
            }
    return verified
