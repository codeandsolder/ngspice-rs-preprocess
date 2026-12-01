"""Native output-referred independent noise contributions of complete devices."""

import argparse
import math
import subprocess
import tempfile
from itertools import product
from pathlib import Path

from hisim_hv_device_reference import BASE, CARDS


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--ngspice", default="ngspice")
    parser.add_argument("--card", type=int)
    args = parser.parse_args()
    with (
        tempfile.TemporaryDirectory(prefix="hisim-device-noise-") as tmp,
        args.output.open("w") as f,
    ):
        f.write(
            "# family polarity temp card reverse normalized_Vgs Vds Vbs output_port frequency; output-referred rd rs id flicker ign PSD A^2/Hz\n"
        )
        for family, pol, temp, card, reverse, gate, output in product(
            (1, 2),
            (1, -1),
            (27.0, 100.0),
            range(len(CARDS)),
            (False, True),
            (5.0, 8.0),
            (0, 2),
        ):
            if (family == 1 and card >= 3) or (
                args.card is not None and card != args.card
            ):
                continue
            drain, body = 2.0, -0.5
            dv, gv, bv = (
                (-drain, gate - drain, body - drain) if reverse else (drain, gate, body)
            )
            common = 0.2 * pol
            names = (
                ("d", "g", "s", "b")
                + (("x",) if card == 3 else ())
                + (("t",) if card in (2, 3) else ())
            )
            values = [common + pol * dv, common + pol * gv, common, common + pol * bv]
            if card == 3:
                values.append(common + pol * (-0.3 - drain if reverse else -0.3))
            if card in (2, 3):
                values.append(5.0)
            base = BASE + (" cordrift=0" if family == 2 else "")
            model = f".model active {'nmos' if pol == 1 else 'pmos'} level=73 version={'1.24' if family == 1 else '2.20'} {base} {CARDS[card]}"
            deck = [
                "* wrapper title",
                "* physical device noise",
                model,
                f".temp {temp}",
                ".options reltol=1e-10 abstol=1e-17 vntol=1e-12 gmin=1e-16 itl1=500",
            ]
            for name, value in zip(names, values, strict=True):
                deck.append(f"V{name} {name} 0 {value} ac {int(name == 'g')}")
            deck.extend(
                (
                    f"Hout out 0 V{names[output]} 1",
                    f"M1 {' '.join(names)} active l=3u w=30u m=2 nf=2 nrd=2 nrs=1 ad=30p as=20p pd=20u ps=15u ldrift1=1.2u ldrift2=1.5u ldrift1s=.8u ldrift2s=1.1u",
                )
            )
            deck.extend(
                (
                    ".control",
                    "set num_threads=1",
                    "set numdgt=17",
                    "set sqrnoise",
                    "set wr_singlescale",
                    "noise v(out) Vg dec 1 1k 1g 1",
                    "setplot noise1",
                    "wrdata noise.dat onoise.m1.rd onoise.m1.rs onoise.m1.id onoise.m1.1ovf onoise.m1.ign",
                    "quit",
                    ".endc",
                    ".end",
                )
            )
            data = Path(tmp) / "noise.dat"
            data.unlink(missing_ok=True)
            proc = subprocess.run(
                [args.ngspice, "-b", "-n", "/dev/stdin"],
                check=False,
                input="\n".join(deck) + "\n",
                text=True,
                capture_output=True,
                cwd=tmp,
                timeout=60,
            )
            if proc.returncode or not data.exists():
                raise RuntimeError(
                    f"{family, pol, temp, card, reverse, gate, output}\n{proc.stdout}\n{proc.stderr}"
                )
            for row in (
                list(map(float, line.split())) for line in data.read_text().splitlines()
            ):
                assert len(row) == 6 and all(map(math.isfinite, row))
                if any(
                    math.isclose(row[0], target, rel_tol=1e-12)
                    for target in (1e3, 1e6, 1e9)
                ):
                    f.write(
                        " ".join(
                            map(
                                str,
                                (
                                    family,
                                    pol,
                                    temp,
                                    card,
                                    int(reverse),
                                    gate,
                                    drain,
                                    body,
                                    output,
                                    *row,
                                ),
                            )
                        )
                        + "\n"
                    )


if __name__ == "__main__":
    main()
