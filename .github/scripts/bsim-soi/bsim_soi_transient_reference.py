"""Independent BSIMSOI clamped multiport backward-Euler timestep witnesses."""

import argparse
import math
import subprocess
import tempfile
from collections.abc import Iterator
from itertools import pairwise, product
from pathlib import Path

from bsim_soi_reference import CARD, NODES


def trajectory(
    case: tuple[int, int, int, int, int], executable: str, tmp: str
) -> Iterator[tuple[float, ...]]:
    pmos, soi, cap, heat, reverse = case
    sign = -1 if pmos else 1
    duration = 3e-9
    # Change every relevant physical bias, retaining source/drain orientation.
    centers = [
        sign * v for v in (-0.55 if reverse else 0.65, 1.15, 0.0, 0.12, -0.65, -0.67)
    ] + [25.0 if heat else 0.0]
    swings = [
        sign * v for v in (-0.15 if reverse else 0.15, 0.12, 0.02, 0.08, 0.05, 0.06)
    ] + [3.0 if heat else 0.0]
    vsrc = "\n".join(
        f"V{node} {node} 0 SIN({center} {swing} {1 / duration} 0 0 90)"
        for node, center, swing in zip(NODES, centers, swings, strict=True)
    )
    currents = " ".join(f"i(v{node})" for node in NODES)
    voltages = " ".join(f"v({node})" for node in NODES)
    polarity = "pmos" if pmos else "nmos"
    deck = f"""BSIMSOI complete clamped transient reference
{vsrc}
M1 d g s e p b t soi tnodeout l=.5u w=4u nf=2 nseg=2 m=2.3 pd=4u ps=4u nrb=1.2 nrd=0 nrs=0
.model soi {polarity} level=10 soimod={soi} fdmod=1 shmod={heat} capmod={cap} vth0={sign * 0.55}
+ {CARD}
.temp 27
.options method=gear maxord=1 bypass=0 reltol=1e-7 abstol=1e-16 vntol=1e-12 chgtol=1e-16 gmin=1e-18 trtol=100
.control
set num_threads=1
set numdgt=17
set wr_singlescale
save {voltages} {currents}
tran 5e-11 {duration} 0 5e-11
wrdata tran.dat {voltages} {currents}
quit
.endc
.end
"""
    data = Path(tmp) / "tran.dat"
    data.unlink(missing_ok=True)
    proc = subprocess.run(
        [executable, "-b", "-n", "/dev/stdin"],
        check=False,
        input="wrapper title\n" + deck,
        text=True,
        capture_output=True,
        cwd=tmp,
        timeout=60,
    )
    if proc.returncode or not data.exists():
        raise RuntimeError(f"{case}\n{proc.stdout}\n{proc.stderr}")
    rows = [list(map(float, line.split())) for line in data.read_text().splitlines()]
    assert (
        len(rows) > 20
        and not rows[0][0]
        and math.isclose(rows[-1][0], duration, rel_tol=1e-10)
    ), (case, len(rows), rows[-1], proc.stdout, proc.stderr)
    assert all(len(row) == 15 and all(map(math.isfinite, row)) for row in rows)
    assert all(b[0] > a[0] for a, b in pairwise(rows))
    count = len(rows) - 1
    for index in sorted({1 + i * (count - 1) // 127 for i in range(128)}):
        previous, row = rows[index - 1], rows[index]
        yield (
            *case,
            previous[0],
            row[0],
            *previous[1:8],
            *row[1:8],
            *(-v for v in row[8:]),
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--ngspice", default="ngspice")
    args = parser.parse_args()
    with (
        tempfile.TemporaryDirectory(prefix="bsimsoi-tran-") as tmp,
        args.output.open("w") as f,
    ):
        f.write(
            "# pmos soi cap heat reverse previous_time time; previous and current native coordinates (thermal rise), external residuals\n"
        )
        f.write("# model-card " + CARD + "\n")
        for case in product(range(2), range(3), (2, 3), range(2), range(2)):
            for row in trajectory(case, args.ngspice, tmp):
                f.write(" ".join(map(str, row)) + "\n")


if __name__ == "__main__":
    main()
