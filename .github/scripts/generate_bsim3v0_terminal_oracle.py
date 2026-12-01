"""Measure native terminal OPs and the independently reconstructed Isub intercept."""

import argparse
import itertools
import re
import subprocess
from pathlib import Path

FIXTURES = (
    Path(__file__).resolve().parents[2]
    / "crates/model-compact-intrinsic/tests/fixtures/bsim3v0"
)


def witness(
    executable: str, oracle: Path, polarity: str, multiplier: int, temperature: float
) -> str:
    sign = -1 if polarity == "pmos" else 1
    model = f"vth0={sign * 0.65} k1=.55 k2=-.03 mobmod=2 alpha0=2e-6 beta0=.5"
    instance = f"l=.8u w=2u m={multiplier} ad=2e-12 as=1e-12"
    inputs = [f"t 300.15 {temperature + 273.15:.17g}", f"m {polarity} 1"]
    for word in model.split():
        name, value = word.split("=")
        inputs.append(f"m {name} {value}")
    inputs += ["i l 8e-7", "i w 2e-6", f"i m {multiplier}", "i ad 2e-12", "i as 1e-12"]
    text = "\n".join(inputs) + "\n"
    rows = [
        text.rstrip(),
        "--",
        "# VDS VGS VBS native_Id Ig Is Ib native_Isub_stamp exact_Isub native_excess_source_current",
    ]
    biases = list(
        itertools.product([0.03, 0.9, 1.5, -0.8], [0.8, 1.7, 2.7], [-0.8, -0.25, 0.1])
    )
    for vd, vg, vb in biases:
        source = 0.17
        deck = f"""BSIM3 v3.0 terminal current witness
vd d 0 {sign * (source + vd):.17g}
vg g 0 {sign * (source + vg):.17g}
vs s 0 {sign * source:.17g}
vb b 0 {sign * (source + vb):.17g}
m1 d g s b x {instance}
.model x {polarity} level=8 version=3.0 {model}
.temp {temperature}
.options gmin=0 reltol=1e-10 abstol=1e-18
.control
set numdgt=17
op
print i(vd) i(vg) i(vs) i(vb)
quit
.endc
.end
"""
        p = subprocess.run(
            [executable, "-b"], input=deck, text=True, capture_output=True, check=True
        )
        measured = dict(
            re.findall(r"^i\(v([dgsb])\)\s*=\s*(\S+)", p.stdout, re.MULTILINE)
        )
        native = [-float(measured[terminal]) for terminal in "dgsb"]
        direct = subprocess.run(
            [str(oracle), *(f"{v:.17g}" for v in (vd, vg, vb))],
            input=text,
            text=True,
            capture_output=True,
            check=True,
        )
        values = dict(
            line.split()
            for line in direct.stdout.splitlines()
            if line.startswith(("isub ", "native_substrate_stamp ", "gbd "))
        )
        row = [
            vd,
            vg,
            vb,
            *native,
            float(values["native_substrate_stamp"]),
            float(values["isub"]),
            float(values["gbd"]) * sign * (source + vd) * multiplier,
        ]
        rows.append(" ".join(f"{value:.17g}" for value in row))
    return "\n".join(rows) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ngspice", default="ngspice")
    parser.add_argument("--oracle", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=FIXTURES)
    args = parser.parse_args()
    for polarity, m, temp in [("nmos", 1, 27.0), ("pmos", 3, 65.0)]:
        data = witness(args.ngspice, args.oracle.resolve(), polarity, m, temp)
        (args.output / f"{polarity}-terminal.txt").write_text(data)
        print(polarity, "generated")


if __name__ == "__main__":
    main()
