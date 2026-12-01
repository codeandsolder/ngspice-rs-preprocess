"""Converged ngspice 47 gate/edge/GIDL/GISL branch current oracle."""

import argparse
import math
import re
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path

GATE = "gleak1=50 gleak2=1e7 gleak3=0.06 gleak4=4 gleak5=7500 gleak6=0.25 gleak7=1e-6 glkb1=5e-16 glkb2=1 glkb3=0.1 fn1=50 fn2=170e-6 fn3=0 fvbs=0.012 glksd1=2.5e-15 glksd2=1e3 glksd3=-1e3 glpart1=0.35"
GIDL = "gidl1=2 gidl2=3e7 gidl3=0.9 gidl4=0.15 gidl5=0.2 lgidl1=0.8 wgidl1=1.2 pgidl1=0.3 lgidl2=2e6 wgidl2=3e6 pgidl2=1e6"
OBSERVABLES = ("igd", "igs", "igb", "igidl", "igisl")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--depletion", action="store_true")
    parser.add_argument("--ngspice", default="ngspice")
    args = parser.parse_args()
    out = args.output
    families = (2,) if args.depletion else (1, 2)
    gates = (
        (-6.0, -3.0, -2.0, 0.0, 1.0, 2.0, 5.0, 8.0)
        if args.depletion
        else (-2.0, 0.0, 1.0, 2.0, 5.0, 8.0)
    )
    with (
        tempfile.TemporaryDirectory(prefix="hisim-leakage-circuit-") as tmp,
        out.open("w") as f,
    ):
        f.write(
            "# family polarity temp_C length_m width_m multiplicity NF config normalized_Vgs Vds Vbs; igd igs igb igidl igisl\n"
        )
        for family, polarity, temp, config in product(
            families, (1, -1), (27.0, 100.0), range(3)
        ):
            gate_enable = int(config in (0, 2))
            gidl_enable = int(config in (1, 2))
            rows = list(
                product(
                    ((3e-6, 10e-6, 2.0, 1.0), (4e-6, 30e-6, 3.0, 3.0)),
                    gates,
                    (0.0, 0.01, 1.0, 5.0, 15.0),
                    (0.0, -0.5),
                )
            )
            model = (
                f".model xhv {'nmos' if polarity == 1 else 'pmos'} level=73 version={'1.24' if family == 1 else '2.20'} corsrd=0 coisti=0 coisub=0 coadov=0 coovlp=0 conqs=0 coiigs={gate_enable} cogidl={gidl_enable} tox=8n vfbc=-0.8 eg0=1.2 egig=0.06 igtemp2=110 igtemp3=1300 "
                + GATE
                + " "
                + GIDL
            )
            if family == 2:
                model += " cordrift=0"
            if args.depletion:
                model += " codep=1"
            deck = [
                "* wrapper title",
                "* gate and junction leakage",
                model,
                f".temp {temp}",
            ]
            for i, ((length, width, m, nf), vg, vd, vb) in enumerate(rows):
                deck.extend(
                    (
                        f"Vd{i} d{i} 0 {polarity * vd}",
                        f"Vg{i} g{i} 0 {polarity * vg}",
                        f"Vb{i} b{i} 0 {polarity * vb}",
                        f"M{i} d{i} g{i} 0 b{i} xhv l={length} w={width} m={m} nf={nf}",
                    )
                )
            deck.extend((".control", "set numdgt=16", "op"))
            deck.extend(
                "print " + " ".join(f"@m{i}[{name}]" for name in OBSERVABLES)
                for i in range(len(rows))
            )
            deck.extend(("quit", ".endc", ".end"))
            proc = subprocess.run(
                [args.ngspice, "-b", "/dev/stdin"],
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
            data = {
                (int(i), name): float(value)
                for i, name, value in re.findall(
                    r"@m(\d+)\[(\w+)\]\s*=\s*([^\s]+)", proc.stdout
                )
            }
            assert len(data) == len(rows) * len(OBSERVABLES), (
                len(data),
                proc.stdout[-1000:],
            )
            for i, ((length, width, m, nf), vg, vd, vb) in enumerate(rows):
                values = [data[i, name] for name in OBSERVABLES]
                assert all(map(math.isfinite, values)), values
                f.write(
                    " ".join(
                        map(
                            str,
                            (
                                family,
                                polarity,
                                temp,
                                length,
                                width,
                                m,
                                nf,
                                config,
                                vg,
                                vd,
                                vb,
                                *values,
                            ),
                        )
                    )
                    + "\n"
                )


if __name__ == "__main__":
    main()
