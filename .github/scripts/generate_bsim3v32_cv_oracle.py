"""Generate independent ngspice-47 v3.2 quasi-static charge and AC witnesses.

Usage: uv run --no-project python generate_bsim3v32_cv_oracle.py /path/to/ngspice
"""

import itertools
import math
import sys
import tempfile
from pathlib import Path

from generate_bsim3v32_dc_oracle import BIASES, REVISIONS
from generate_bsim3v33_oracle import FREQUENCY, TERMINALS, run_deck

STEP = 1e-4


def one_sided(vds: float, sign: int, column: int) -> int:
    # At exactly zero drain voltage the native scalar selects forward mode.
    # Keep that side of the mode surface in the independent derivative.
    if not vds and column in (0, 2):
        return sign if column == 0 else -sign
    return 0


def append_device(
    lines: list[str], suffix: str, voltage: list[float], excited: int = -1
) -> None:
    nodes = [f"{node}{suffix}" for node in TERMINALS]
    lines.extend(
        f"v{node} {node} 0 dc {value:.17g} ac {int(j == excited)}"
        for j, (node, value) in enumerate(zip(nodes, voltage, strict=True))
    )
    lines.append(
        f"m{suffix} {' '.join(nodes)} mm l=1u w=5u ad=2p as=3p pd=7u ps=9u nrd=0 nrs=0 m=2"
    )


def physical_charge(sign: int, values: list[float]) -> list[float]:
    qd, qg, qb = values
    return [sign * q for q in (qd, qg, -(qd + qg + qb), qb)]


def difference_step(vds: float, capmod: int, column: int) -> float:
    # CAPMOD=1 has an unsmoothed saturation boundary which can be much
    # closer than 100 uV in weak inversion. Use the smaller step only
    # on the forward-mode drain/source derivatives at VDS=0.
    if not vds and column in (0, 2):
        return 1e-10 if capmod == 1 else 1e-6
    # Resolve the smoothed linear/saturation transition more finely than
    # the hard-partition modes. The smaller centered step reduces O(h²)
    # truncation error in the small cross-terminal charge derivatives.
    return 1e-5 if capmod >= 2 else STEP


def main(binary: str, directory: Path, subset: str = "") -> None:
    print("# ngspice 47 physical D G S B terminal charge and AC capacitance")
    print(
        "# revision sign temperature capmod xpart vds vgs vbs q[4] native_ac[4][4] differentiated_charge[4][4]"
    )
    for revision, sign, temp, capmod, xpart in itertools.product(
        REVISIONS, (1, -1), (27, 85), range(4), (0.0, 0.5, 1.0)
    ):
        if subset == "--smoothed-only" and capmod < 2:
            continue
        biases = tuple(
            bias for bias in BIASES if subset != "--zero-only" or not bias[0]
        )
        family = "nmos" if sign == 1 else "pmos"
        lines = ["BSIM3 v3.2 intrinsic QS witnesses"]
        charge_devices = []
        for index, (vd, vg, vb) in enumerate(biases):
            voltage = [sign * value for value in (vd, vg, 0.0, vb)]
            for column in range(4):
                append_device(lines, f"{index}_{column}", voltage, column)
            charge_devices.append(f"{index}_0")
            for column in range(4):
                side = one_sided(vd, sign, column)
                for sample, offset in enumerate((side, 2 * side) if side else (-1, 1)):
                    shifted = voltage.copy()
                    shifted[column] += offset * difference_step(vd, capmod, column)
                    suffix = f"{index}_{column}_{sample}"
                    append_device(lines, suffix, shifted)
                    charge_devices.append(suffix)
        lines += [
            f".model mm {family} level=8 version={revision} vth0={sign * 0.6} k1=0.5 k2=-0.02 tox=8n capmod={capmod} xpart={xpart} cgso=3e-10 cgdo=2e-10 cgsl=1e-10 cgdl=2e-10 cjsw=1e-10 cjswg=2e-10",
            f".options temp={temp} tnom=27 bypass=0 reltol=1e-10 abstol=1e-15 vntol=1e-12 gmin=1e-12",
            ".control",
            "set numdgt=17",
            "set num_threads=1",
            "op",
        ]
        charge_names = []
        for suffix in charge_devices:
            pairs = [(f"q{suffix}{node}", f"@m{suffix}[q{node}]") for node in "dgb"]
            for name, expr in pairs:
                lines.append(f"let {name}={expr}")
                charge_names.append(name)
            lines.append("print " + " ".join(name for name, _ in pairs))
        lines.append(f"ac lin 1 {FREQUENCY} {FREQUENCY}")
        ac_names = []
        for index in range(len(biases)):
            pairs = [
                (f"c{index}_{row}_{col}", f"-imag(i(v{node}{index}_{col}))")
                for row, node in enumerate(TERMINALS)
                for col in range(4)
            ]
            for name, expr in pairs:
                lines.append(f"let {name}={expr}")
                ac_names.append(name)
            for name, _ in pairs:
                lines.append(f"print {name}")
        output = run_deck(
            binary, directory, "\n".join(lines) + "\n", charge_names + ac_names
        )
        q_count = len(charge_names)
        for index, bias in enumerate(biases):
            start = index * 27
            charge = physical_charge(sign, output[start : start + 3])
            differentiated = [[0.0] * 4 for _ in range(4)]
            for col in range(4):
                offset = start + 3 + col * 6
                low = physical_charge(sign, output[offset : offset + 3])
                high = physical_charge(sign, output[offset + 3 : offset + 6])
                side = one_sided(bias[0], sign, col)
                step = difference_step(bias[0], capmod, col)
                for terminal in range(4):
                    if side:
                        # Second-order one-sided derivative, written using
                        # charge differences to avoid cancellation.
                        numerator = 4 * (low[terminal] - charge[terminal]) - (
                            high[terminal] - charge[terminal]
                        )
                        differentiated[terminal][col] = side * numerator / (2 * step)
                    else:
                        differentiated[terminal][col] = (
                            high[terminal] - low[terminal]
                        ) / (2 * step)
            ac = [
                v / (2 * math.pi * FREQUENCY)
                for v in output[q_count + 16 * index : q_count + 16 * (index + 1)]
            ]
            print(
                revision,
                sign,
                temp,
                capmod,
                xpart,
                *(
                    f"{v:.17g}"
                    for v in (
                        *bias,
                        *charge,
                        *ac,
                        *(v for row in differentiated for v in row),
                    )
                ),
            )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="bsim3v32-cv-") as temp_dir:
        main(sys.argv[1], Path(temp_dir), sys.argv[2] if len(sys.argv) > 2 else "")
