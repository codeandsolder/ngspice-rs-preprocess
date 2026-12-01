"""Generate native v3.0 charge-deficit witnesses from the pinned C load."""

import argparse
import itertools
import subprocess
from collections.abc import Sequence
from pathlib import Path

FIXTURES = (
    Path(__file__).resolve().parents[2]
    / "crates/model-compact-intrinsic/tests/fixtures/bsim3v0"
)
STEP = 1e-5


def witness(
    oracle: Path,
    polarity: str,
    capmod: int,
    xpart: float,
    temp: float,
    elm: int,
    mult: int,
) -> str:
    sign = -1 if polarity == "pmos" else 1
    inputs = f"""t 300.15 {temp}
m {polarity} 1
m vth0 {sign * 0.65}
m k1 .55
m k2 -.03
m mobmod 2
m capmod {capmod}
m xpart {xpart}
m elm {elm}
m cgdo 3e-10
m cgso 4e-10
m cgbo 2e-10
i nqsmod 1
i l 8e-7
i w 2e-6
i m {mult}
i ad 2e-12
i as 1e-12
i pd 3e-6
i ps 2e-6
"""

    def point(bias: Sequence[float]) -> dict[str, float]:
        p = subprocess.run(
            [str(oracle), *(f"{v:.17g}" for v in bias)],
            input=inputs,
            text=True,
            capture_output=True,
            check=True,
        )
        return {
            key: float(value)
            for key, value in (line.split() for line in p.stdout.splitlines())
        }

    rows = [
        inputs.rstrip(),
        "--",
        "# VDS VGS VBS Qcheq Gtau Qd Qg Qs Qb dQcheq_dVD dQcheq_dVG dQcheq_dVB dGtau_dVD dGtau_dVG dGtau_dVB",
    ]
    for bias in itertools.product([0.03, 0.9, -0.8], [0.8, 1.7, 2.7], [-0.3, 0.1]):
        p = point(bias)
        qd, qg, qb = (p[key] for key in ("qd", "qg", "qb"))
        # Native load stores already oriented terminal charge including
        # overlap and junction charge; source is the complementary terminal.
        row = [*bias, p["qcheq"], p["gtau"], qd, qg, -(qd + qg + qb), qb]
        derivatives = []
        for axis in range(3):
            lower, upper = list(bias), list(bias)
            lower[axis] -= STEP
            upper[axis] += STEP
            lo, hi = point(lower), point(upper)
            derivatives.append(
                [(hi[k] - lo[k]) / (2 * STEP) for k in ("qcheq", "gtau")]
            )
        row.extend(d[0] for d in derivatives)
        row.extend(d[1] for d in derivatives)
        rows.append(" ".join(f"{v:.17g}" for v in row))
    return "\n".join(rows) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--oracle", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=FIXTURES)
    args = parser.parse_args()
    for polarity in ("nmos", "pmos"):
        for capmod, xpart, temp, elm, mult in [
            (1, 0, 300.15, 5, 1),
            (0, 0.5, 338.15, 0, 3),
            (2, 1, 270.15, 8, 2),
        ]:
            name = f"{polarity}-cap{capmod}-nqs.txt"
            (args.output / name).write_text(
                witness(args.oracle.resolve(), polarity, capmod, xpart, temp, elm, mult)
            )
            print(name, "generated")


if __name__ == "__main__":
    main()
