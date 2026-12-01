"""Native accepted backward-Euler trajectories, with independent hidden states.

No linearize/resampling: every row is an accepted native timestep, and
the first row is the DC initial state. Clamped electrical and thermal
ports vary simultaneously, including a reverse-conduction trajectory.
"""

import argparse
import math
import subprocess
import tempfile
from collections.abc import Iterator
from itertools import pairwise, product
from pathlib import Path

from hisim_hv_device_reference import BASE, CARDS, HIDDEN


def trajectory(
    family: int,
    pol: int,
    temp: float,
    card: int,
    reverse: bool,
    executable: str,
    tmp: str,
) -> Iterator[tuple[float, ...]]:
    base = BASE + (" cordrift=0" if family == 2 else "")
    model = f".model active {'nmos' if pol == 1 else 'pmos'} level=73 version={'1.24' if family == 1 else '2.20'} {base} {CARDS[card]}"
    names = (
        ("d", "g", "s", "b")
        + (("x",) if card == 3 else ())
        + (("t",) if card in (2, 3) else ())
    )

    def values(vg: float, vd: float, vb: float, rise: float) -> list[float]:
        dv, gv, bv = (-vd, vg - vd, vb - vd) if reverse else (vd, vg, vb)
        common = 0.2 * pol
        result = [common + pol * dv, common + pol * gv, common, common + pol * bv]
        if card == 3:
            result.append(common + pol * (-0.3 - vd if reverse else -0.3))
        if card in (2, 3):
            result.append(rise)
        return result

    duration = 3e-9
    center = values(5.5, 1.25, -0.4, 5.0)
    crest = values(7.0, 2.0, -0.2, 8.0)
    deck = [
        "* wrapper title",
        "* native transient",
        model,
        f".temp {temp}",
        ".options method=gear maxord=1 bypass=0 reltol=1e-7 abstol=1e-16 vntol=1e-12 chgtol=1e-16 gmin=1e-16 trtol=100 itl4=100",
    ]
    for i, name in enumerate(names):
        amplitude = crest[i] - center[i]
        deck.append(
            f"V{name} {name} 0 SIN({center[i]} {amplitude} {1 / duration} 0 0 90)"
        )
    deck.append(
        f"M1 {' '.join(names)} active l=3u w=30u m=2 nf=2 nrd=2 nrs=1 ad=30p as=20p pd=20u ps=15u ldrift1=1.2u ldrift2=1.5u ldrift1s=.8u ldrift2s=1.1u"
    )
    voltages = [f"v({name})" for name in names] + [
        f"v(m1#{name})" for name in HIDDEN[card]
    ]
    currents = [f"i(v{name})" for name in names]
    data = Path(tmp) / "trajectory.dat"
    data.unlink(missing_ok=True)
    deck.extend(
        (
            ".control",
            "set numdgt=17",
            "set wr_singlescale",
            "save " + " ".join(voltages + currents),
            "tran 5e-11 3e-9 0 5e-11",
            "wrdata trajectory.dat " + " ".join(voltages + currents),
            "quit",
            ".endc",
            ".end",
        )
    )
    proc = subprocess.run(
        [executable, "-b", "-n", "/dev/stdin"],
        check=False,
        input="\n".join(deck) + "\n",
        text=True,
        capture_output=True,
        cwd=tmp,
        timeout=60,
    )
    if proc.returncode or not data.exists():
        raise RuntimeError(
            f"{family, pol, temp, card, reverse}\n{proc.stdout}\n{proc.stderr}"
        )
    rows = [list(map(float, line.split())) for line in data.read_text().splitlines()]
    assert (
        len(rows) > 20
        and not rows[0][0]
        and math.isclose(rows[-1][0], duration, rel_tol=1e-10)
    ), (
        family,
        pol,
        temp,
        card,
        reverse,
        len(rows),
        rows[:2],
        rows[-2:],
        proc.stdout,
        proc.stderr,
    )
    assert all(
        len(row) == 1 + len(voltages) + len(currents) and all(map(math.isfinite, row))
        for row in rows
    )
    assert all(b[0] > a[0] for a, b in pairwise(rows))
    # Sample actual adjacent accepted steps across the whole trajectory,
    # including the first and final steps. Never differentiate across a gap.
    count = len(rows) - 1
    selected = sorted({1 + i * (count - 1) // 127 for i in range(128)})
    for index in selected:
        previous, row = rows[index - 1], rows[index]
        yield (
            family,
            pol,
            temp,
            card,
            int(reverse),
            len(voltages),
            len(currents),
            previous[0],
            row[0],
            *previous[1 : 1 + len(voltages)],
            *row[1 : 1 + len(voltages)],
            *(-v for v in row[1 + len(voltages) :]),
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--ngspice", default="ngspice")
    parser.add_argument("--card", type=int)
    args = parser.parse_args()
    with (
        tempfile.TemporaryDirectory(prefix="hisim-device-tran-") as tmp,
        args.output.open("w") as f,
    ):
        f.write(
            "# family polarity temp card reverse coordinate_count port_count previous_time time; previous and current physical node values, external residuals\n"
        )
        for family, pol, temp, card, reverse in product(
            (1, 2), (1, -1), (27.0, 100.0), range(len(CARDS)), (False, True)
        ):
            if (family == 1 and card >= 3) or (
                args.card is not None and card != args.card
            ):
                continue
            for row in trajectory(family, pol, temp, card, reverse, args.ngspice, tmp):
                f.write(" ".join(map(str, row)) + "\n")


if __name__ == "__main__":
    main()
