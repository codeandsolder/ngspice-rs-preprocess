"""Generate v3.0 storage and junction witnesses with the direct pinned C load."""

import argparse
import itertools
import math
import subprocess
from collections.abc import Sequence
from pathlib import Path

FIXTURES = (
    Path(__file__).resolve().parents[2]
    / "crates/model-compact-intrinsic/tests/fixtures/bsim3v0"
)
STEP = 1e-5
# Native selector 1 is abrupt; 0, 2 and 3 select the same smooth law.
CASES = [
    ("abrupt-40", 1, 0.0, "nmos", 300.15),
    ("abrupt-50", 1, 0.5, "pmos", 340.15),
    ("abrupt-100", 1, 1.0, "nmos", 265.15),
    ("smooth-0", 0, 0.0, "pmos", 320.15),
    ("smooth-2", 2, 0.5, "nmos", 300.15),
    ("smooth-3", 3, 1.0, "pmos", 280.15),
    ("disabled", 1, -1.0, "nmos", 360.15),
    ("zero-area", 2, 0.0, "nmos", 300.15),
    ("zero-js", 1, 0.0, "pmos", 330.15),
]


def witness(oracle: Path, case: tuple[str, int, float, str, float]) -> str:
    name, capmod, xpart, polarity, temperature = case
    inputs = [
        f"t 300.15 {temperature}",
        f"m {polarity} 1",
        f"m capmod {capmod}",
        f"m xpart {xpart}",
        f"m vth0 {-0.65 if polarity == 'pmos' else 0.65}",
        "m k1 0.53",
        "m k2 -0.02",
        "m cgdo 2e-10",
        "m cgso 3e-10",
        "m cgbo 1e-10",
        "m cgdl 5e-10",
        "m cgsl 7e-10",
        "m ckappa .6",
        "m dlc 2e-8",
        "m dwc 3e-8",
        "m cj 7e-4",
        "m cjsw 4e-10",
        "m pb .85",
        "m pbsw .7",
        "m mj .5",
        "m mjsw .33",
        f"m js {0 if name == 'zero-js' else 2e-4}",
        "i l 9e-7",
        "i w 3.5e-6",
        f"i ad {0 if name == 'zero-area' else 2.3e-12}",
        "i as 1.4e-12",
        "i pd 3.2e-6",
        "i ps 6.1e-6",
    ]
    text = "\n".join(inputs) + "\n"

    def evaluate(bias: Sequence[float]) -> list[float]:
        p = subprocess.run(
            [str(oracle), *(f"{value:.17g}" for value in bias)],
            input=text,
            capture_output=True,
            text=True,
            check=True,
        )
        values = {}
        for line in p.stdout.splitlines():
            parts = line.split()
            if len(parts) == 2:
                values[parts[0]] = float(parts[1])
        fields = ["qg", "qd", "qb", "qbd", "qbs", "ibd", "ibs", "capbd", "capbs"]
        result = [values[field] for field in fields]
        if not all(map(math.isfinite, result)):
            raise ValueError(f"{name} {bias}: {p.stdout}")
        return result

    # Original normalized coordinates, both channel orientations and
    # accumulation, depletion, weak inversion, and strong inversion.
    biases = list(
        itertools.product([0.03, 0.9, -0.4], [-1.0, 0.2, 0.9, 2.5], [-0.65, 0.15])
    )
    # Explicit body diode regions, exact zero and both knees. At exact knees
    # a central current difference is not a derivative and is not recorded.
    biases += [
        (0.0, 1.2, v)
        for v in [-0.8, -0.5001, -0.5, -0.4999, 0.0, 0.4999, 0.5, 0.5001, 0.8]
    ]
    rows = [
        text.rstrip(),
        "--",
        "# VDS VGS VBS Qg Qd Qb Qbd Qbs Ibd Ibs Cbd Cbs dQg/dV* dQd/dV* dQb/dV* dIbd/dV* dIbs/dV*",
    ]
    for bias in biases:
        base = evaluate(bias)
        partials = []
        for coordinate in range(3):
            lower, upper = list(bias), list(bias)
            lower[coordinate] -= STEP
            upper[coordinate] += STEP
            lo, hi = evaluate(lower), evaluate(upper)
            if coordinate == 0 and not bias[0]:
                # The exact scalar VDS=0 selects forward orientation. The
                # native gate and body charges can have distinct sided slopes.
                upper[coordinate] += STEP
                hi2 = evaluate(upper)
                partials.append(
                    [
                        (-3 * base[k] + 4 * hi[k] - hi2[k]) / (2 * STEP)
                        for k in [0, 1, 2, 5, 6]
                    ]
                )
            else:
                partials.append([(hi[k] - lo[k]) / (2 * STEP) for k in [0, 1, 2, 5, 6]])
        row = [*bias, *base, *(partials[k][j] for j in range(5) for k in range(3))]
        rows.append(" ".join(f"{value:.17g}" for value in row))
    return "\n".join(rows) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--oracle", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=FIXTURES)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for case in CASES:
        (args.output / f"{case[0]}-cv.txt").write_text(
            witness(args.oracle.resolve(), case)
        )
        print(case[0], "generated")


if __name__ == "__main__":
    main()
