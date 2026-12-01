"""Measure native HiSIM-HV gate/body branch conductances from DC currents and drops."""

import math
import re
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path

GATE = "gleak1=50 gleak2=1e7 gleak3=0.06 gleak4=4 gleak5=7500 gleak6=0.25 gleak7=1e-6 glkb1=5e-16 glkb2=1 glkb3=0.1 fn1=50 fn2=170e-6 fn3=0 fvbs=0.012 glksd1=2.5e-15 glksd2=1e3 glksd3=-1e3 glpart1=0.35"
CARDS = (
    (100.0, 50.0, 100.0, 200.0),
    (5.0, 10.0, 20.0, 30.0),
    (1e-5, 1e-4, 2e-4, 5e-4),
    (10.0, 0.02, 0.01, 0.005),
)
GEOMETRIES = (
    (3e-6, 10e-6, 1.0, 1.0, 1.0, 0.0, 0.0),
    (4e-6, 30e-6, 3.0, 3.0, 2.0, 0.1e-6, 0.15e-6),
)


def main() -> None:
    with (
        tempfile.TemporaryDirectory(prefix="hisim-gate-body-") as tmp,
        Path(sys.argv[1]).open("w", encoding="utf-8") as f,
    ):
        f.write(
            "# family polarity temp card L W M NF NGCON XGW XGL Vg Vd Vb; normalized G/B current, native junction currents, normalized prime/body/junction potentials\n"
        )
        for family, polarity, temp, config in product(
            (1, 2), (1, -1), (27.0, 100.0), range(len(CARDS))
        ):
            sheet, rbpb, rbpd, rbps = CARDS[config]
            model = (
                f".model xhv {'nmos' if polarity == 1 else 'pmos'} level=73 version={'1.24' if family == 1 else '2.20'} "
                f"corsrd=0 corg=1 corbnet=1 rshg={sheet} rbpb={rbpb} rbpd={rbpd} rbps={rbps} "
                "coiigs=1 cogidl=0 coisub=0 coisti=0 conqs=0 coadov=0 coovlp=0 tox=8n vfbc=-0.8 eg0=1.2 egig=0.06 igtemp2=110 igtemp3=1300 "
                "gbmin=1e-7 xwd=0.2u xl=0.1u xw=0.2u " + GATE
            )
            if family == 2:
                model += " cordrift=0"
            rows = list(product(GEOMETRIES, (5.0, 8.0), (0.05, 0.1), (0.65, 0.75)))
            deck = [
                "* wrapper title",
                "* gate and body network circuit",
                model,
                f".temp {temp}",
                ".options reltol=1e-10 abstol=1e-17 vntol=1e-12 gmin=1e-16",
            ]
            names = []
            for i, (
                (length, width, m, nf, contacts, xgw, xgl),
                vg,
                vd,
                vb,
            ) in enumerate(rows):
                deck.extend(
                    (
                        f"Vd{i} d{i} 0 {polarity * vd}",
                        f"Vg{i} g{i} 0 {polarity * vg}",
                        f"Vb{i} b{i} 0 {polarity * vb}",
                        f"M{i} d{i} g{i} 0 b{i} xhv l={length} w={width} m={m} nf={nf} ngcon={contacts} xgw={xgw} xgl={xgl} ad=30p as=30p pd=20u ps=20u",
                    )
                )
                names.append(
                    (
                        f"i(vg{i})",
                        f"i(vb{i})",
                        f"@m{i}[ibd]",
                        f"@m{i}[ibs]",
                        *(
                            f"v(m{i}#{node})"
                            for node in ("gate", "body", "dbody", "sbody")
                        ),
                    )
                )
            deck.extend(
                (
                    ".control",
                    "set numdgt=16",
                    "save " + " ".join(n for group in names for n in group),
                    "op",
                )
            )
            deck.extend("print " + " ".join(group) for group in names)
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
                raise RuntimeError(proc.stdout + proc.stderr)
            if proc.stderr.strip():
                print(proc.stderr, file=sys.stderr)
            values = {
                name: float(value)
                for name, value in re.findall(
                    r"(?m)^([^\s]+)\s*=\s*([^\s]+)", proc.stdout
                )
            }
            for row, group in zip(rows, names, strict=True):
                geom, vg, vd, vb = row
                raw = [values[n] for n in group]
                data = [
                    -polarity * raw[0],
                    -polarity * raw[1],
                    raw[2],
                    raw[3],
                    *(polarity * v for v in raw[4:]),
                ]
                if not all(map(math.isfinite, data)):
                    raise RuntimeError(row)
                f.write(
                    " ".join(
                        map(
                            str,
                            (family, polarity, temp, config, *geom, vg, vd, vb, *data),
                        )
                    )
                    + "\n"
                )


if __name__ == "__main__":
    main()
