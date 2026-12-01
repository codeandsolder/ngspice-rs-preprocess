"""Capture numeric tables from the independently authored PSpice witness decks.

Run the decks using the licensed PSpice command-line runner or the Lite edition
where permitted. Each run directory is named after the deck stem and contains
probe.out. Preserve the textual numeric precision and deduplicate only exact
tables, not model revisions. No ngspice output is used as vendor evidence.
"""
import argparse
import hashlib
import json
import re
from pathlib import Path

NUMBER = r"[+-]?\d+\.\d+E[+-]\d+"
ROW = re.compile(rf"^\s*{NUMBER}(?:\s+{NUMBER}){{3,4}}\s*$")
ANALYSIS = re.compile(
    r"^\s*\*{4}\s+(DC TRANSFER CURVES|AC ANALYSIS|TRANSIENT ANALYSIS)"
    r"\s+TEMPERATURE\s*=\s*([+-]?\d+(?:\.\d+)?)\s+DEG C"
)
COLUMN = re.compile(r"^\s*(VG|FREQ|TIME)\s+(?:I\(|IR\()")


def parse_output(source):
    errors = re.findall(r"^ERROR\([^)]+\):.*$", source, re.M)
    warnings = re.findall(r"^WARNING\([^)]+\):.*$", source, re.M)
    versions = re.findall(r"^\s*VERSION\s+(\S+)", source, re.M)
    tables = []
    temp = analysis = table = None
    for line in source.splitlines():
        match = ANALYSIS.match(line)
        if match:
            analysis, temp = match.groups()
            table = None
            continue
        if COLUMN.match(line):
            if temp is None:
                raise ValueError(f"table without temperature: {line}")
            table = dict(analysis=analysis, temperature_c=temp,
                         columns=line.split(), rows=[])
            tables.append(table)
            continue
        if ROW.fullmatch(line):
            if table is None:
                raise ValueError(f"numeric row outside a table: {line}")
            row = line.split()
            if len(row) != len(table["columns"]):
                raise ValueError(f"wrong column count: {line}")
            table["rows"].append(row)
    if errors and tables:
        raise ValueError("partial result with simulation error")
    if not errors and "JOB CONCLUDED" not in source:
        raise ValueError("simulation did not conclude")
    return errors, warnings, versions, tables


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("runs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    cases, tables_by_hash = [], {}
    for case in json.loads(args.manifest.read_text()):
        stem = Path(case["file"]).stem
        path = args.runs / stem / "probe.out"
        # Lite supports the older physical models; the newer model cases
        # are retained as admission diagnostics, never simulated around a gate.
        expected = case["analysis"] == "admission" or (
            case["level"] == 7 and case["selector"] in (None, "3.1")
        )
        if not expected and not path.exists():
            continue
        source = path.read_text(errors="strict")
        errors, warnings, versions, tables = parse_output(source)
        count = sum(len(table["rows"]) for table in tables)
        expected_count = {"admission": 38, "ac": 12, "transient": 102}[case["analysis"]]
        if not errors and count != expected_count:
            raise ValueError(f"{stem}: expected {expected_count} rows, got {count}")
        digest = hashlib.sha256(
            json.dumps(tables, separators=(",", ":"), sort_keys=True).encode()
        ).hexdigest()
        if tables:
            tables_by_hash[digest] = tables
        cases.append(dict(case, errors=errors, warnings=warnings,
                          printed_version=versions, row_count=count,
                          table_sha256=digest if tables else None))
    result = dict(
        provenance="Cadence PSpice Lite 17.2.0 (March 2016), NUMDGT=8; voltage-source current sign",
        cases=cases, tables_by_sha256=tables_by_hash,
    )
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(f"{len(cases)} cases, {sum(c['row_count'] for c in cases)} rows, "
          f"{len(tables_by_hash)} unique table sets")


if __name__ == "__main__":
    main()
