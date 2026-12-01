"""Capture complete, independently authored PSpice witness measurements.

PSpice paginates wide .PRINT requests into several tables with identical
sample coordinates. Assemble those tables without rounding, interpolation,
or inference. Preserve the numeric strings and hashes of the executed
deck, output and runner log. No native ngspice output is vendor evidence.
"""

import argparse
import hashlib
import json
import math
import re
import struct
from decimal import Decimal
from pathlib import Path
from typing import NotRequired, TypedDict, TypeGuard, cast

NUMBER = re.compile(r"[+-]?\d+\.\d+E[+-]\d+")
ANALYSIS = re.compile(
    r"^\s*\*{4}\s+(DC TRANSFER CURVES|AC ANALYSIS|TRANSIENT ANALYSIS)"
    r"\s+TEMPERATURE\s*=\s*([+-]?\d+(?:\.\d+)?)\s+DEG C\s*$"
)
COLUMN = re.compile(r"^\s*(VG|FREQ|TIME)\s+I(?:R|I)?\(")
SECTION = re.compile(r"^\s*\*{4}\s")
TEMPERATURES = ("27.000", "77.000")
ANALYSES = {
    "admission": ("DC TRANSFER CURVES", "VG", ("I(VD)", "I(VS)", "I(VB)")),
    "ac": (
        "AC ANALYSIS",
        "FREQ",
        tuple(f"I{part}(V{terminal})" for terminal in "DGSB" for part in "RI"),
    ),
    "transient": ("TRANSIENT ANALYSIS", "TIME", tuple(f"I(V{t})" for t in "DGSB")),
}


class CaseShape(TypedDict):
    analysis: str
    polarity: str


class DeckCase(CaseShape):
    file: str
    level: int
    selector: str | None
    geometry: NotRequired[int]
    excited: NotRequired[str]


class Table(TypedDict):
    analysis: str
    temperature_c: str
    columns: list[str]
    rows: list[list[str]]


class MeasuredCase(DeckCase):
    errors: list[str]
    warnings: list[str]
    printed_version: list[str]
    information: list[str]
    row_count: int
    table_sha256: str | None
    deck_sha256: str
    output_sha256: str
    runner_sha256: str


class Fixture(TypedDict):
    provenance: str
    capture: str
    cases: list[MeasuredCase]
    tables_by_sha256: dict[str, list[Table]]


def strings(value: object) -> TypeGuard[list[str]]:
    return isinstance(value, list) and all(isinstance(item, str) for item in value)


def is_deck_case(value: object) -> TypeGuard[DeckCase]:
    return (
        isinstance(value, dict)
        and isinstance(value.get("file"), str)
        and type(value.get("level")) is int
        and (value.get("selector") is None or isinstance(value.get("selector"), str))
        and "selector" in value
        and isinstance(value.get("polarity"), str)
        and isinstance(value.get("analysis"), str)
        and ("geometry" not in value or type(value.get("geometry")) is int)
        and ("excited" not in value or isinstance(value.get("excited"), str))
    )


def is_measured_case(value: object) -> TypeGuard[MeasuredCase]:
    return (
        isinstance(value, dict)
        and is_deck_case(value)
        and all(
            strings(value.get(key))
            for key in ("errors", "warnings", "printed_version", "information")
        )
        and type(value.get("row_count")) is int
        and "table_sha256" in value
        and (value["table_sha256"] is None or isinstance(value["table_sha256"], str))
        and all(
            isinstance(value.get(key), str)
            for key in ("deck_sha256", "output_sha256", "runner_sha256")
        )
    )


def is_table(value: object) -> TypeGuard[Table]:
    if not isinstance(value, dict):
        return False
    rows = value.get("rows")
    return (
        isinstance(value.get("analysis"), str)
        and isinstance(value.get("temperature_c"), str)
        and strings(value.get("columns"))
        and isinstance(rows, list)
        and all(strings(row) for row in rows)
    )


def is_manifest(value: object) -> TypeGuard[list[DeckCase]]:
    return isinstance(value, list) and all(is_deck_case(item) for item in value)


def is_fixture(value: object) -> TypeGuard[Fixture]:
    if not isinstance(value, dict):
        return False
    cases = value.get("cases")
    tables = value.get("tables_by_sha256")
    return (
        isinstance(value.get("provenance"), str)
        and isinstance(value.get("capture"), str)
        and isinstance(cases, list)
        and all(is_measured_case(item) for item in cases)
        and isinstance(tables, dict)
        and all(
            isinstance(key, str)
            and isinstance(group, list)
            and all(is_table(table) for table in group)
            for key, group in tables.items()
        )
    )


def read_manifest(path: Path) -> list[DeckCase]:
    value = cast(object, json.loads(path.read_text(encoding="utf-8")))
    if not is_manifest(value):
        raise ValueError(f"invalid manifest: {path}")
    return value


def read_fixture(path: Path) -> Fixture:
    value = cast(object, json.loads(path.read_text(encoding="utf-8")))
    if not is_fixture(value):
        raise ValueError(f"invalid reference fixture: {path}")
    return value


def required_group(match: re.Match[str], index: int) -> str:
    value = match[index]
    if not isinstance(value, str):
        raise ValueError(f"missing regular-expression group {index}")
    return value


def selected(case: DeckCase, mode: str) -> bool:
    return (
        mode == "complete"
        or case["analysis"] == "admission"
        or (case["level"] == 7 and case["selector"] in (None, "3.1"))
    )


def digest(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def table_digest(tables: list[Table]) -> str:
    return digest(json.dumps(tables, separators=(",", ":"), sort_keys=True).encode())


def finite_measurement(value: str) -> bool:
    return NUMBER.fullmatch(value) is not None and math.isfinite(float(value))


def parse_output(
    source: str,
) -> tuple[list[str], list[str], list[str], list[str], list[Table]]:
    lines = source.splitlines()
    errors = [line for line in lines if re.fullmatch(r"ERROR\([^)]+\):.*", line)]
    warnings = [line for line in lines if re.fullmatch(r"WARNING\([^)]+\):.*", line)]
    versions = [
        required_group(match, 1)
        for line in lines
        if (match := re.match(r"^\s*VERSION\s+(\S+)", line))
    ]
    information = [line for line in lines if re.fullmatch(r"INFO\([^)]+\):.*", line)]
    pages: list[Table] = []
    temp: str | None = None
    analysis: str | None = None
    page: Table | None = None
    for line in lines:
        match = ANALYSIS.fullmatch(line)
        if match:
            analysis, temp = required_group(match, 1), required_group(match, 2)
            page = None
            continue
        if SECTION.match(line) or line.strip() == "JOB CONCLUDED":
            analysis = None
            temp = None
            page = None
            continue
        if COLUMN.match(line):
            if temp is None or analysis is None:
                raise ValueError(f"table without analysis temperature: {line}")
            page = {
                "analysis": analysis,
                "temperature_c": temp,
                "columns": line.split(),
                "rows": [],
            }
            pages.append(page)
            continue
        tokens = line.split()
        if page is not None and tokens and NUMBER.fullmatch(tokens[0]):
            if len(tokens) != len(page["columns"]) or not all(
                finite_measurement(token) for token in tokens
            ):
                raise ValueError(f"malformed numeric row: {line}")
            page["rows"].append(tokens)
        elif page is not None and tokens:
            raise ValueError(f"unexpected text in numeric page: {line}")
    if errors and pages:
        raise ValueError("partial result with simulation error")
    if not errors and "JOB CONCLUDED" not in source:
        raise ValueError("simulation did not conclude")
    return errors, warnings, versions, information, pages


def expected_grid(case: CaseShape) -> list[Decimal]:
    if case["analysis"] == "admission":
        sign = 1 if case["polarity"] == "NMOS" else -1
        return [Decimal(sign * i) / 10 for i in range(1, 20)]
    if case["analysis"] == "ac":
        return list(map(Decimal, ("1e6", "5.005e8", "1e9")))
    if case["analysis"] == "transient":
        return [Decimal(i).scaleb(-10) for i in range(51)]
    raise ValueError(f"unknown analysis {case['analysis']}")


def matches_printed_grid(axis: list[str], grid: list[Decimal]) -> bool:
    if len(axis) != len(grid):
        return False
    # NUMDGT=8 prints some coordinates after a binary32 conversion.
    # Accept only the exact decimal target or its actual eight-digit
    # binary32 representation, not an arbitrary matching tolerance.
    for printed, target in zip(axis, grid, strict=True):
        binary32 = struct.unpack("f", struct.pack("f", float(target)))[0]
        if Decimal(printed) not in (target, Decimal(f"{binary32:.7E}")):
            return False
    return True


def assemble(case: CaseShape, pages: list[Table]) -> list[Table]:
    analysis, scale, columns = ANALYSES[case["analysis"]]
    grid = expected_grid(case)
    # A print group can occupy several consecutive pages. Accumulate by
    # temperature and exact header first; grid validation rejects duplicate,
    # missing or reordered rows, even if the total row count looks correct.
    groups: dict[tuple[str, tuple[str, ...]], list[list[str]]] = {}
    for page in pages:
        header = tuple(page["columns"])
        if (
            page["analysis"] != analysis
            or page["temperature_c"] not in TEMPERATURES
            or len(header) < 2
            or header[0] != scale
            or len(set(header)) != len(header)
            or not set(header[1:]) <= set(columns)
            or not page["rows"]
        ):
            raise ValueError(f"unexpected print page: {header}")
        if not all(
            len(row) == len(header) and all(finite_measurement(value) for value in row)
            for row in page["rows"]
        ):
            raise ValueError(f"invalid numeric data: {header}")
        groups.setdefault((page["temperature_c"], header), []).extend(page["rows"])
    tables: list[Table] = []
    for temp in TEMPERATURES:
        values: dict[str, tuple[str, ...]] = {}
        coordinates: list[str] | None = None
        for (page_temp, header), rows in groups.items():
            if page_temp != temp:
                continue
            axis = [row[0] for row in rows]
            if not matches_printed_grid(axis, grid):
                raise ValueError(f"incomplete or reordered grid: {temp} {header}")
            if coordinates is None:
                coordinates = axis
            elif coordinates != axis:
                raise ValueError(f"print pages disagree on printed grid: {temp}")
            for name, vector in zip(
                header[1:], zip(*(row[1:] for row in rows), strict=True), strict=True
            ):
                if name in values:
                    raise ValueError(f"duplicate vector {name} at {temp}")
                values[name] = vector
        if coordinates is None or set(values) != set(columns):
            raise ValueError(f"missing vectors at {temp}: {set(columns) - set(values)}")
        rows = [
            list(row)
            for row in zip(
                coordinates, *(values[name] for name in columns), strict=True
            )
        ]
        tables.append(
            {
                "analysis": analysis,
                "temperature_c": temp,
                "columns": [scale, *columns],
                "rows": rows,
            }
        )
    return tables


def require_deck_echo(source: str, deck: str) -> None:
    # The circuit description in the report is the submitted source
    # excluding its title. Validate it independently of the filename.
    lines = source.splitlines()
    start = next(
        i
        for i, line in enumerate(lines)
        if line.strip() == "****     CIRCUIT DESCRIPTION"
    )
    titles = [
        line.strip()
        for line in lines[:start]
        if line.strip() and not SECTION.match(line)
    ]
    if titles != [deck.splitlines()[0]]:
        raise ValueError("vendor report title differs from executed deck")
    first = next(
        i for i in range(start + 1, len(lines)) if lines[i].strip().startswith("VD ")
    )
    end = next(i for i in range(first, len(lines)) if lines[i].strip() == ".END")
    if lines[first : end + 1] != deck.splitlines()[1:]:
        raise ValueError("vendor report circuit echo differs from executed deck")


def capture(manifest: Path, runs: Path, mode: str) -> Fixture:
    cases: list[MeasuredCase] = []
    tables_by_hash: dict[str, list[Table]] = {}
    authored = read_manifest(manifest)
    for case in authored:
        stem = Path(case["file"]).stem
        expected = selected(case, mode)
        directory = runs / stem
        if not expected:
            if directory.exists():
                raise ValueError(f"unexpected run in Lite capture: {stem}")
            continue
        deck = (directory / "probe.cir").read_bytes()
        original = (manifest.parent / "decks" / case["file"]).read_bytes()
        if deck != original:
            raise ValueError(f"{stem}: executed deck differs from authored deck")
        raw = (directory / "probe.out").read_bytes()
        log = (directory / "run.log").read_bytes()
        source = raw.decode("ascii")
        require_deck_echo(source, deck.decode("ascii"))
        runner = log.decode("ascii")
        if "PSpice 17.2.0 (March 2016)" not in runner:
            raise ValueError(f"{stem}: unexpected reference executable version")
        errors, warnings, versions, information, pages = parse_output(source)
        if errors:
            tables: list[Table] = []
            if (
                "ABORTING SIMULATION" not in source
                or "Run aborted" not in runner
                or "Simulation complete." in runner
            ):
                raise ValueError(f"{stem}: inconsistent failure diagnostics")
            if mode == "lite-17.2" and (
                case["level"] != 7
                or case["analysis"] != "admission"
                or case["selector"] in (None, "3.1")
                or not all("ORPSIM-15669" in error for error in errors)
            ):
                raise ValueError(f"{stem}: unexpected Lite simulator error: {errors}")
        else:
            try:
                tables = assemble(case, pages)
            except ValueError as error:
                raise ValueError(f"{stem}: {error}") from error
            if "Simulation complete." not in runner:
                raise ValueError(f"{stem}: runner did not report completion")
        count = sum(len(table["rows"]) for table in tables)
        key = table_digest(tables) if tables else None
        if key is not None:
            tables_by_hash[key] = tables
        cases.append(
            {
                **case,
                "errors": errors,
                "warnings": warnings,
                "printed_version": versions,
                "information": information,
                "row_count": count,
                "table_sha256": key,
                "deck_sha256": digest(deck),
                "output_sha256": digest(raw),
                "runner_sha256": digest(log),
            }
        )
    return {
        "provenance": "Cadence PSpice 17.2.0 (March 2016), NUMDGT=8; voltage-source current sign",
        "capture": mode,
        "cases": cases,
        "tables_by_sha256": tables_by_hash,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("runs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--capture", choices=("lite-17.2", "complete"), required=True)
    args = parser.parse_args()
    result = capture(args.manifest, args.runs, args.capture)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    cases = result["cases"]
    print(
        f"{len(cases)} cases, {sum(c['row_count'] for c in cases)} complete sample rows, "
        f"{len(result['tables_by_sha256'])} unique table sets"
    )


if __name__ == "__main__":
    main()
