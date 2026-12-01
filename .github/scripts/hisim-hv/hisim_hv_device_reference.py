"""Converged native circuit equation residuals for both HiSIM-HV families."""

import math
import re
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path

BASE = "cosym=0 coisti=0 coisub=0 coiigs=0 cogidl=0 coovlp=0 coadov=0 conqs=0 corsrd=0"
GATE = "gleak1=50 gleak2=1e7 gleak3=0.06 gleak4=4 gleak5=7500 gleak6=0.25 gleak7=1e-6 glkb1=5e-16 glkb2=1 glkb3=0.1 fn1=50 fn2=170e-6 fn3=0 fvbs=0.012 glksd1=2.5e-15 glksd2=1e3 glksd3=-1e3 glpart1=0.35"
CARDS = (
    "",
    "corsrd=1 rd=0.005 rs=0.003 rdvd=0.015 rdvg11=0.4 rdvg12=5 rdvb=0.2 rsh=10 corg=1 corbnet=1 rshg=100 rbpb=50 rbpd=100 rbps=200 coiigs=1 tox=8e-9 vfbc=-0.8 eg0=1.2 egig=0.06 igtemp2=110 igtemp3=1300 "
    + GATE,
    "corsrd=3 rd=0.005 rs=0.003 rdvd=0.015 rdvg11=0.4 rdvg12=5 rdvb=0.2 rsh=10 corg=1 corbnet=1 rshg=10 rbpb=50 rbpd=100 rbps=200 conqs=1 coselfheat=1 cosubnode=0 rth0=0.1 powrat=0.6",
    "cordrift=1 nover=1e17 loverld=5e-7 lovers=3e-7 rsh=10 conqs=1 coselfheat=1 cosubnode=1 coovlp=1 coadov=1 rth0=0.1 powrat=0.6",
    "codep=1 conqs=1 coovlp=1 coadov=1 nover=1e17 loverld=5e-7 lovers=3e-7",
    "cordrift=1 nover=0 rsh=10",
)
# The output order is external D/G/S/B, optional substrate/heat, then native
# drain/source/gate/body primes, drain/source body, internal heat, Qi/Qb.
HIDDEN = (
    (),
    ("drain", "source", "gate", "body", "dbody", "sbody"),
    ("drain", "source", "gate", "body", "dbody", "sbody", "qi_nqs", "qb_nqs"),
    ("drain", "source", "qi_nqs", "qb_nqs"),
    ("qi_nqs", "qb_nqs"),
    ("drain", "source"),
)


def main() -> None:
    with (
        tempfile.TemporaryDirectory(prefix="hisim-device-") as tmp,
        Path(sys.argv[1]).open("w", encoding="utf-8") as f,
    ):
        f.write(
            "# family polarity temp card reverse normalized_Vgs Vds Vbs; coordinate_count current_count; physical node values, external residuals\n"
        )
        f.writelines(
            f"# card {i} {BASE} {card}".rstrip() + "\n" for i, card in enumerate(CARDS)
        )
        for family, pol, temp, card in product(
            (1, 2), (1, -1), (27.0, 100.0), range(len(CARDS))
        ):
            if family == 1 and card >= 3:
                continue
            base = BASE + (" cordrift=0" if family == 2 else "")
            model = f".model active {'nmos' if pol == 1 else 'pmos'} level=73 version={'1.24' if family == 1 else '2.20'} {base} {CARDS[card]}"
            rows = list(
                product(
                    (False, True),
                    (2.0, 5.0, 8.0) if card != 4 else (-6.0, -3.0, 2.0, 5.0, 8.0),
                    (0.1, 2.0),
                    (0.0, -0.5),
                )
            )
            deck = [
                "* wrapper title",
                "* physical device residuals",
                model,
                f".temp {temp}",
                ".options reltol=1e-10 abstol=1e-17 vntol=1e-12 gmin=1e-16 itl1=500",
            ]
            groups = []
            for i, (reverse, vg, vd, vb) in enumerate(rows):
                dv, gv, bv = (-vd, vg - vd, vb - vd) if reverse else (vd, vg, vb)
                # Nonzero common-mode ensures the substrate-reference convention is exercised.
                common = 0.2 * pol
                externals = [
                    ("d", common + pol * dv),
                    ("g", common + pol * gv),
                    ("s", common),
                    ("b", common + pol * bv),
                ]
                if card == 3:
                    externals.append(
                        ("x", common + pol * (-0.3 - vd if reverse else -0.3))
                    )
                if card in (2, 3):
                    externals.append(("t", 5.0))
                for node, v in externals:
                    deck.append(f"V{node}{i} {node}{i} 0 {v}")
                terminal = " ".join(f"{node}{i}" for node, v in externals)
                deck.append(
                    f"M{i} {terminal} active l=3u w=30u m=2 nf=2 nrd=2 nrs=1 ad=30p as=20p pd=20u ps=15u ldrift1=1.2u ldrift2=1.5u ldrift1s=.8u ldrift2s=1.1u"
                )
                voltages = [f"v({node}{i})" for node, v in externals] + [
                    f"v(m{i}#{name})" for name in HIDDEN[card]
                ]
                currents = [f"i(v{node}{i})" for node, v in externals]
                groups.append((voltages, currents))
            deck.extend(
                (
                    ".control",
                    "set numdgt=16",
                    "save " + " ".join(n for vs, cs in groups for n in vs + cs),
                    "op",
                )
            )
            deck.extend("print " + " ".join(vs + cs) for vs, cs in groups)
            deck.extend(("quit", ".endc", ".end"))
            proc = subprocess.run(
                ["ngspice", "-b", "-n", "/dev/stdin"],
                check=False,
                input="\n".join(deck) + "\n",
                text=True,
                capture_output=True,
                cwd=tmp,
                timeout=120,
            )
            if proc.returncode or "No. of Data Rows : 1" not in proc.stdout:
                raise RuntimeError(
                    f"{family, pol, temp, card}\n{proc.stdout}\n{proc.stderr}"
                )
            if proc.stderr.strip():
                print(proc.stderr, file=sys.stderr)
            data = {
                name: float(v)
                for name, v in re.findall(r"(?m)^([^\s]+)\s*=\s*([^\s]+)", proc.stdout)
            }
            for (reverse, vg, vd, vb), (vs, cs) in zip(rows, groups, strict=True):
                values = [data[n] for n in vs] + [-data[n] for n in cs]
                if not all(map(math.isfinite, values)):
                    raise RuntimeError((family, pol, temp, card, values))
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
                                len(vs),
                                len(cs),
                                *values,
                            ),
                        )
                    )
                    + "\n"
                )


if __name__ == "__main__":
    main()
