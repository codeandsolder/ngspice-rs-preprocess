#!/usr/bin/env -S uv run --no-project python
"""Generate native ngspice-47 BSIM3 v3.3 DC/AC terminal witnesses.

Usage: uv run --no-project python generate_bsim3v33_oracle.py /path/to/ngspice
The only output is the deterministic, whitespace-separated fixture on stdout.
Pass the DC/AC fixture as a second argument to generate the independent C-V companion.
"""
import itertools
from pathlib import Path
import subprocess
import sys
import tempfile

TERMINALS = ("d", "g", "s", "b")
FREQUENCY = 2e8


def deck_prefix(sign, temp, squares, voltages, excited):
    family = "nmos" if sign == 1 else "pmos"
    sources = "\n".join(
        f"v{node} {node} 0 dc {voltage:.17g} ac {int(index == excited)}"
        for index, (node, voltage) in enumerate(zip(TERMINALS, voltages))
    )
    return f"""BSIM3 v3.3 independent witness
{sources}
m1 d g s b n l=1u w=5u m=2 ad=2p as=3p pd=7u ps=9u nrd={squares[0]} nrs={squares[1]}
.model n {family} level=8 version=3.3.0 rsh=25 vth0={sign*0.6} k1=0.5 k2=-0.02 tox=8n noimod=1 capmod=3 kf=1e-25 af=1 ef=1 alpha0=1e-8 beta0=0.1 cgso=3e-10 cgdo=2e-10 cjsw=1e-10 cjswg=2e-10
.options temp={temp} tnom=27 bypass=0 reltol=1e-10 abstol=1e-15 vntol=1e-12
.control
set numdgt=17
"""


def run_deck(binary, directory, deck, names):
    path = directory / "witness.cir"
    path.write_text(deck + "quit\n.endc\n.end\n")
    run = subprocess.run([binary, "-b", "-n", str(path)], cwd=directory, text=True, capture_output=True, check=True)
    if "ngspice-47 done" not in run.stdout or "aborted" in run.stdout.lower():
        raise RuntimeError(run.stdout + run.stderr)
    parsed = {}
    for line in run.stdout.splitlines():
        key, sep, value = line.partition(" = ")
        if sep and key.strip() in names:
            parsed[key.strip()] = float(value)
    return [parsed[name] for name in names]


def reference(binary, directory, sign, temp, squares, drain, excited, voltages=None):
    if voltages is None:
        voltages = [sign * v for v in (drain, 1.8, 0., min(drain, 0.) - 0.35)]
    op_names = [f"op_{node}" for node in TERMINALS]
    ac_names = [f"ac_{node}_{component}" for node in TERMINALS for component in ("r", "i")]
    op_assign = "\n".join(f"let op_{node}=i(v{node})" for node in TERMINALS)
    ac_assign = "\n".join(
        f"let ac_{node}_{component}={function}(i(v{node}))"
        for node in TERMINALS for component, function in (("r", "real"), ("i", "imag"))
    )
    deck = deck_prefix(sign, temp, squares, voltages, excited) + f"""op
{op_assign}
print {' '.join(op_names)}
ac lin 1 {FREQUENCY:.17g} {FREQUENCY:.17g}
{ac_assign}
print {' '.join(ac_names)}
"""
    return [sign, temp, *squares, *voltages, excited, FREQUENCY,
            *run_deck(binary, directory, deck, op_names + ac_names)]


def charge(binary, directory, sign, temp, voltages):
    names = ["q_d", "q_g", "q_b"]
    deck = deck_prefix(sign, temp, (0, 0), voltages, 0) + """op
let q_d=@m1[qd]
let q_g=@m1[qg]
let q_b=@m1[qb]
print q_d q_g q_b
"""
    qd, qg, qb = run_deck(binary, directory, deck, names)
    return [sign*qd, sign*qg, -sign*(qd+qg+qb), sign*qb]


def capacitance_reference(binary, directory, row):
    sign, temp, nrd, nrs, vd, vg, vs, vb = row[:8]
    intrinsic = [vd+row[10]*25*nrd/2, vg, vs+row[12]*25*nrs/2, vb]
    raw = [[0.]*4 for _ in range(4)]
    derivative = [[0.]*4 for _ in range(4)]
    step = 1e-4
    import math
    for column in range(4):
        ac = reference(binary, directory, sign, temp, (0,0), 0., column, intrinsic)
        plus, minus = intrinsic.copy(), intrinsic.copy()
        plus[column] += step
        minus[column] -= step
        high = charge(binary, directory, sign, temp, plus)
        low = charge(binary, directory, sign, temp, minus)
        for terminal in range(4):
            raw[terminal][column] = -ac[15+2*terminal]/(2*math.pi*FREQUENCY)
            derivative[terminal][column] = (high[terminal]-low[terminal])/(2*step)
    return [*row[:8], *(x for r in raw for x in r), *(x for r in derivative for x in r)]


def main():
    binary = str(Path(sys.argv[1]).resolve())
    if len(sys.argv) == 3:
        print("# native ngspice 47; sign temp_C nrd nrs D G S B; raw intrinsic AC C matrix; finite-difference OP Q C matrix")
        with tempfile.TemporaryDirectory(prefix="bsim3v33-cv-oracle-") as work:
            for line in Path(sys.argv[2]).read_text().splitlines():
                if line.startswith("#"):
                    continue
                row = [float(value) for value in line.split()]
                if row[8] != 0:
                    continue
                result = capacitance_reference(binary, Path(work), row)
                print(" ".join(f"{value:.17g}" for value in result))
        return
    print("# native ngspice 47; sign temp_C nrd nrs D G S B excitation frequency_Hz")
    print("# followed by supply DC currents D G S B and complex AC currents D G S B (real imag)")
    with tempfile.TemporaryDirectory(prefix="bsim3v33-oracle-") as work:
        for sign, temp, squares, drain, excited in itertools.product(
            (1, -1), (0, 85), ((0, 0), (2, 0), (0, 3), (2, 3)), (0.05, -0.05, 0.8, -0.8), range(4)
        ):
            row = reference(binary, Path(work), sign, temp, squares, drain, excited)
            print(" ".join(f"{value:.17g}" for value in row))


if __name__ == "__main__":
    main()
