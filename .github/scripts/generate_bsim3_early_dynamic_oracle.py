"""Generate native ngspice-47 early BSIM3 terminal AC and transient witnesses.

Run with uv run --no-project python <script> <ngspice> <scratch-dir> 3.0|3.1 ac|transient|transient-diffusion.
Use positive junction areas and JS=0, ALPHA0=0, GMIN=0 to independently
qualify the charge and channel dynamics without the separately measured
native junction and substrate Newton stamp defects.
"""

import itertools
import math
import re
import subprocess
import sys
import tempfile
from collections.abc import Iterator
from pathlib import Path

from generate_bsim3v33_oracle import TERMINALS, print_rows, run_deck


def prefix(
    revision: str,
    sign: int,
    temperature: int,
    capmod: int,
    xpart: float,
    nqs: int,
    sources: str,
    diffusion: bool = False,
) -> str:
    family = "nmos" if sign == 1 else "pmos"
    elm = "elm=0" if diffusion else ""
    return f"""BSIM3 v{revision} physical dynamic witness
{sources}
m1 d g s b n l=1u w=5u m=2 ad=2p as=3p pd=7u ps=9u nrd=0 nrs=0
.model n {family} level=8 version={revision} vth0={sign * 0.6} k1=0.5 k2=-0.02 tox=8n capmod={capmod} xpart={xpart} nqsmod={nqs} {elm} js=0 alpha0=0 cgso=3e-10 cgdo=2e-10 cjsw=1e-10
.options temp={temperature} tnom=27 bypass=0 gmin=0 reltol=1e-10 abstol=1e-18 vntol=1e-18 chgtol=1e-22
.control
set numdgt=17
set num_threads=1
"""


def ac_rows(binary: str, directory: Path, revision: str) -> Iterator[list[float]]:
    for capmod, xpart, nqs, sign, drain, excited, frequency in itertools.product(
        (0, 1, 2),
        (0.0, 0.5, 1.0),
        (0, 1),
        (1, -1),
        (0.8, -0.8),
        range(4),
        (1e6, 1e9, 1e12),
    ):
        # v3.1 CAPMOD=0 never activates NQS: the native hidden node has
        # zero DC coupling. Its layout is qualified by the direct C harness.
        if revision == "3.1" and capmod == 0 and nqs:
            continue
        volts = [sign * v for v in (drain, 1.8, 0.0, min(drain, 0.0) - 0.35)]
        sources = "\n".join(
            f"v{node} {node} 0 dc {v:.17g} ac {int(i == excited)}"
            for i, (node, v) in enumerate(zip(TERMINALS, volts, strict=True))
        )
        deck = prefix(revision, sign, 27, capmod, xpart, nqs, sources)
        names = [f"ac_{node}_{part}" for node in TERMINALS for part in ("r", "i")]
        deck += f"ac lin 1 {frequency:.17g} {frequency:.17g}\n"
        deck += "\n".join(
            f"let ac_{node}_{part}={function}(i(v{node}))"
            for node in TERMINALS
            for part, function in (("r", "real"), ("i", "imag"))
        )
        deck += f"\nprint {' '.join(names)}\n"
        values = run_deck(binary, directory, deck, names)
        yield [
            capmod,
            xpart,
            nqs,
            sign,
            27,
            *volts,
            excited,
            math.tau * frequency,
            *values,
        ]


def physical_ac_rows(oracle: str, directory: Path) -> Iterator[list[float]]:
    """Differentiate the native nonlinear charges, not the native Newton matrix."""
    for capmod, xpart, nqs, sign, drain in itertools.product(
        range(3), (0.0, 0.5, 1.0), (0, 1), (1, -1), (0.8, -0.8)
    ):
        if capmod == 0 and nqs:
            continue
        model = (
            f"{'nmos' if sign == 1 else 'pmos'}=1 vth0={sign * 0.6} "
            f"k1=.5 k2=-.02 tox=8e-9 capmod={capmod} xpart={xpart} nqsmod={nqs} "
            "js=0 alpha0=0 cgso=3e-10 cgdo=2e-10 cjsw=1e-10"
        )
        instance = "l=1e-6 w=5e-6 m=2 ad=2e-12 as=3e-12 pd=7e-6 ps=9e-6 nrd=0 nrs=0"
        inputs = "".join(
            f"{scope} {field.replace('=', ' ')}\n"
            for scope, fields in [("m", model), ("i", instance)]
            for field in fields.split()
        )
        volts = [sign * v for v in (drain, 1.8, 0.0, min(drain, 0.0) - 0.35)]

        def observe(
            v: list[float], polarity: int = sign, card: str = inputs
        ) -> tuple[list[float], float]:
            bias = [polarity * (v[i] - v[2]) for i in (0, 1, 3)]
            result = subprocess.run(
                [oracle, "300.15", *map(str, bias)],
                input=card,
                cwd=directory,
                text=True,
                capture_output=True,
                check=True,
            )
            data = {
                name: float(value)
                for name, value in re.findall(
                    r"^((?:dc|cv|j|nqs)_\w+)\t(\S+)$", result.stdout, re.MULTILINE
                )
            }
            ids = math.copysign(data["dc_ids"], bias[0])
            currents = [
                ids - data["j_ibd"],
                0.0,
                -ids - data["j_ibs"],
                data["j_ibd"] + data["j_ibs"],
            ]
            qd, qg, qb = (data[f"cv_q{terminal}"] for terminal in ("d", "g", "b"))
            charges = [qd, qg, -qd - qg - qb, qb]
            return [
                polarity * 2 * value
                for value in [*currents, *charges, data.get("nqs_qeq", 0.0)]
            ], data.get("nqs_rate", 0.0)

        _, relaxation = observe(volts)
        for col in range(4):
            derivatives = []
            for h in (1e-4, 5e-5):
                shifted = []
                for offset in (-2, -1, 1, 2):
                    v = volts.copy()
                    v[col] += h * offset
                    shifted.append(observe(v)[0])
                derivatives.append(
                    [
                        math.fsum((a, -8 * b, 8 * c, -d)) / (12 * h)
                        for a, b, c, d in zip(*shifted, strict=True)
                    ]
                )
            coarse, fine = derivatives
            # Verify step convergence in each physical derivative family.
            for i, (a, b) in enumerate(zip(coarse, fine, strict=True)):
                if abs(a - b) > 2e-8 * max(abs(a), abs(b)) + (
                    2e-13 if i < 4 else 2e-23
                ):
                    raise ValueError((capmod, xpart, nqs, sign, drain, col, i, a, b))
            for frequency in (1e6, 1e9, 1e12):
                omega = math.tau * frequency
                partition = (
                    (0.4, -1.0, 0.6, 0.0) if drain > 0 else (0.6, -1.0, 0.4, 0.0)
                )
                response = (
                    (1j * omega / (relaxation + 1j * omega)) * relaxation if nqs else 0j
                )
                admittance = [
                    complex(fine[i], omega * fine[4 + i])
                    + partition[i] * fine[8] * response
                    for i in range(4)
                ]
                yield [
                    capmod,
                    xpart,
                    nqs,
                    sign,
                    27,
                    *volts,
                    col,
                    omega,
                    *(
                        part
                        for value in admittance
                        for part in (-value.real, -value.imag)
                    ),
                ]


def transient_rows(
    binary: str, directory: Path, revision: str, diffusion: bool = False
) -> Iterator[list[float]]:
    for capmod, xpart, nqs, sign, temperature, direction in itertools.product(
        (0, 1, 2), (0.0, 0.5, 1.0), (0, 1), (1, -1), (0, 85), (1, -1)
    ):
        if (diffusion and not nqs) or (revision == "3.1" and capmod == 0 and nqs):
            continue
        # A nonzero source exposes both incorrect drift-dependent native stamps.
        start = [sign * (v + 0.17) for v in (0.1 * direction, 0.7, 0.0, -0.5)]
        end = [
            sign * (v + 0.17)
            for v in (0.8 * direction, 1.8, 0.0, min(0.0, 0.8 * direction) - 0.3)
        ]
        rate = [(b - a) / 1e-9 for a, b in zip(start, end, strict=True)]
        sources = "\n".join(
            f"v{node} {node} 0 pwl(0 {a:.17g} 1n {b:.17g} 2n {b:.17g})"
            for node, a, b in zip(TERMINALS, start, end, strict=True)
        )
        deck = prefix(
            revision, sign, temperature, capmod, xpart, nqs, sources, diffusion
        )
        state = " v(m1#charge)" if nqs else ""
        deck += (
            "set wr_singlescale\nset wr_vecnames\ntran 0.1p 1.1n 0 0.1p\n"
            f"wrdata transient.tsv v(d) v(g) v(s) v(b){state} i(vd) i(vg) i(vs) i(vb)\n"
        )
        run_deck(binary, directory, deck, [])
        lines = (directory / "transient.tsv").read_text().splitlines()[1:]
        rows = [[float(v) for v in line.split()] for line in lines]
        for fraction in (0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9):
            row = min(rows, key=lambda row: abs(row[0] - fraction * 1e-9))
            if not nqs:
                row.insert(5, 0.0)
            yield [capmod, xpart, nqs, sign, temperature, *row[:5], *rate, *row[5:]]


def main() -> None:
    binary, scratch, revision, mode = sys.argv[1:]
    if revision not in ("3.0", "3.1"):
        raise ValueError(revision)
    with tempfile.TemporaryDirectory(
        prefix="bsim3-early-dynamic-", dir=scratch
    ) as work:
        if mode == "ac":
            print(
                "# capmod xpart nqs sign temp_C D G S B excitation omega_rad_s Ivd.real Ivd.imag Ivg.real Ivg.imag Ivs.real Ivs.imag Ivb.real Ivb.imag"
            )
            print_rows(ac_rows(binary, Path(work), revision))
        elif mode == "physical-ac" and revision == "3.1":
            print(
                "# Same columns as ac.txt; independent C charge/current derivatives and analytical NQS elimination"
            )
            print_rows(physical_ac_rows(binary, Path(work)))
        elif mode in ("transient", "transient-diffusion"):
            print(
                "# capmod xpart nqs sign temp_C time D G S B dD/dt dG/dt dS/dt dB/dt native_qdef_C Ivd Ivg Ivs Ivb"
            )
            print_rows(
                transient_rows(
                    binary, Path(work), revision, mode == "transient-diffusion"
                )
            )
        else:
            raise ValueError(mode)


if __name__ == "__main__":
    main()
