"""Full native complex multiport response using the DC device fixture's exact cards."""

import argparse
import math
import re
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path

from hisim_hv_device_reference import BASE, CARDS

FREQS = (1e6, 1e9, 1e10)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("--ngspice", default="ngspice")
    parser.add_argument("--card", type=int)
    args = parser.parse_args()
    with (
        tempfile.TemporaryDirectory(prefix="hisim-device-ac-") as tmp,
        Path(args.output).open("w", encoding="utf-8") as f,
    ):
        f.write(
            "# family polarity temp card reverse normalized_Vgs Vds Vbs; frequency excitation port_count; real/imag physical external residual derivatives\n"
        )
        for family, pol, temp, card in product(
            (1, 2), (1, -1), (27.0, 100.0), range(len(CARDS))
        ):
            if (family == 1 and card >= 3) or (
                args.card is not None and card != args.card
            ):
                continue
            base = BASE + (" cordrift=0" if family == 2 else "")
            model = f".model active {'nmos' if pol == 1 else 'pmos'} level=73 version={'1.24' if family == 1 else '2.20'} {base} {CARDS[card]}"
            names = (
                ("d", "g", "s", "b")
                + (("x",) if card == 3 else ())
                + (("t",) if card in (2, 3) else ())
            )
            rows = list(
                product(
                    (False, True),
                    (2.0, 5.0, 8.0),
                    (0.1, 2.0),
                    (-0.5,),
                    range(len(names)),
                )
            )
            deck = [
                "* wrapper title",
                "* full native multiport response",
                model,
                f".temp {temp}",
                ".options reltol=1e-10 abstol=1e-17 vntol=1e-12 gmin=1e-16 itl1=500",
            ]
            for i, (reverse, vg, vd, vb, excite) in enumerate(rows):
                dv, gv, bv = (-vd, vg - vd, vb - vd) if reverse else (vd, vg, vb)
                common = 0.2 * pol
                values = [
                    common + pol * dv,
                    common + pol * gv,
                    common,
                    common + pol * bv,
                ]
                if card == 3:
                    values.append(common + pol * (-0.3 - vd if reverse else -0.3))
                if card in (2, 3):
                    values.append(5.0)
                for j, (node, v) in enumerate(zip(names, values, strict=True)):
                    deck.append(f"V{node}{i} {node}{i} 0 {v} ac {int(j == excite)}")
                terminal = " ".join(f"{node}{i}" for node in names)
                deck.append(
                    f"M{i} {terminal} active l=3u w=30u m=2 nf=2 nrd=2 nrs=1 ad=30p as=20p pd=20u ps=15u ldrift1=1.2u ldrift2=1.5u ldrift1s=.8u ldrift2s=1.1u"
                )
            deck.extend(
                (
                    ".control",
                    "set numdgt=16",
                    "save "
                    + " ".join(
                        f"i(v{node}{i})" for i in range(len(rows)) for node in names
                    ),
                )
            )
            for z, freq in enumerate(FREQS):
                deck.append(f"ac lin 1 {freq} {freq}")
                for i in range(len(rows)):
                    for node in names:
                        deck.extend(
                            (
                                f"let y{z}{node}{i}=-i(v{node}{i})",
                                f"print y{z}{node}{i}",
                            )
                        )
            deck.extend(("quit", ".endc", ".end"))
            proc = subprocess.run(
                [args.ngspice, "-b", "-n", "/dev/stdin"],
                check=False,
                input="\n".join(deck) + "\n",
                text=True,
                capture_output=True,
                cwd=tmp,
                timeout=120,
            )
            if proc.returncode or proc.stdout.count("No. of Data Rows : 1") != len(
                FREQS
            ):
                raise RuntimeError(
                    f"{family, pol, temp, card}\n{proc.stdout[-4000:]}\n{proc.stderr}"
                )
            if proc.stderr.strip():
                print(proc.stderr, file=sys.stderr)
            data = {
                (int(z), node, int(i)): complex(*map(float, value.split(",")))
                for z, node, i, value in re.findall(
                    r"(?m)^y(\d)([dgsbxt])(\d+)\s*=\s*([^\s]+)", proc.stdout
                )
            }
            if len(data) != len(FREQS) * len(rows) * len(names):
                raise RuntimeError(
                    (family, pol, temp, card, len(data), proc.stdout[-2000:])
                )
            for i, (reverse, vg, vd, vb, excite) in enumerate(rows):
                for z, freq in enumerate(FREQS):
                    vals = [
                        part
                        for node in names
                        for part in (data[z, node, i].real, data[z, node, i].imag)
                    ]
                    if not all(map(math.isfinite, vals)):
                        raise RuntimeError((family, pol, temp, card, i, z, vals))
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
                                    vg,
                                    vd,
                                    vb,
                                    freq,
                                    excite,
                                    len(names),
                                    *vals,
                                ),
                            )
                        )
                        + "\n"
                    )


if __name__ == "__main__":
    main()
