"""Shared command-line and output handling for direct BSIM3 v3.0 witnesses."""

import argparse
from pathlib import Path

FIXTURES = (
    Path(__file__).resolve().parents[2]
    / "crates/model-compact-intrinsic/tests/fixtures/bsim3v0"
)


def oracle_arguments(description: str | None) -> tuple[Path, Path]:
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--oracle", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=FIXTURES)
    args = parser.parse_args()
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    return Path(args.oracle).resolve(), output
