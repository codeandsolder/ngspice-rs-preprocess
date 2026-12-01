"""Generate independent v3.0 noise source densities from the pinned C routine."""

import argparse
import itertools
import math
import subprocess
from pathlib import Path

FIXTURES = (
    Path(__file__).resolve().parents[2]
    / "crates/model-compact-intrinsic/tests/fixtures/bsim3v0"
)
CASES = [
    ("basic-nmos", 1, "nmos", 300.15, 1),
    ("basic-pmos", 3, "pmos", 340.15, 4),
    ("basic-zero", 0, "nmos", 270.15, 2),
    ("physical-nmos", 2, "nmos", 300.15, 3),
    ("physical-pmos", 2, "pmos", 365.15, 5),
    ("physical-cold", 2, "nmos", 260.15, 1),
]


def witness(oracle: Path, case: tuple[str, int, str, float, int]) -> str:
    name, selector, polarity, temperature, multiplier = case
    text = (
        "\n".join(
            [
                f"t 300.15 {temperature}",
                f"m {polarity} 1",
                f"m noimod {selector}",
                f"m vth0 {-0.65 if polarity == 'pmos' else 0.65}",
                "m k1 .53",
                "m k2 -.02",
                "m mobmod 2",
                "m rsh 30",
                "m kf 1e-25",
                "m af 1.3",
                "m ef .8",
                "i l 8e-7",
                "i w 2.7e-6",
                f"i m {multiplier}",
                "i nrd 2",
                f"i nrs {0 if name == 'basic-zero' else 3}",
                "i ad 2e-12",
                "i as 1e-12",
            ]
        )
        + "\n"
    )
    biases = list(itertools.product([0.03, 0.9, -0.6], [0.2, 1.2, 2.5], [-0.65]))
    biases += [(1.2, 1.7, 0.1)]
    rows = [text.rstrip(), "--", "# VDS VGS VBS frequency Srd Srs Sid Sflicker Stotal"]
    for bias, frequency in itertools.product(biases, [1.0, 1e3, 1e6]):
        p = subprocess.run(
            [str(oracle), *(f"{value:.17g}" for value in (*bias, frequency))],
            input=text,
            capture_output=True,
            text=True,
            check=True,
        )
        values = dict(
            line.split() for line in p.stdout.splitlines() if line.startswith("noise_")
        )
        result = [
            float(values[field])
            for field in [
                "noise_rd",
                "noise_rs",
                "noise_id",
                "noise_flicker",
                "noise_total",
            ]
        ]
        if not all(math.isfinite(x) and x >= 0.0 for x in result):
            raise ValueError(f"{name} {bias} {frequency}: {result}")
        rows.append(" ".join(f"{value:.17g}" for value in (*bias, frequency, *result)))
    return "\n".join(rows) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--oracle", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=FIXTURES)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for case in CASES:
        (args.output / f"{case[0]}-noise.txt").write_text(
            witness(args.oracle.resolve(), case)
        )
        print(case[0], "generated")


if __name__ == "__main__":
    main()
