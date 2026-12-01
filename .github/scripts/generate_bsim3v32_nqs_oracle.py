"""Generate native ngspice-47 v3.2 NQS AC and transient witnesses.

The AC output records terminal currents, charge-node response and a QS
baseline from independent devices, with all four terminals driven explicitly.
"""

import itertools
import sys
import tempfile
from collections.abc import Sequence
from pathlib import Path

from generate_bsim3v32_dc_oracle import REVISIONS
from generate_bsim3v33_oracle import TERMINALS, ChargeCase, deck_prefix, run_deck

BIASES = ((-0.8, 0.7), (-0.8, 1.5), (0.9, 0.25), (0.9, 1.5))
FREQUENCIES = (1e6, 1e9, 1e12)


def prefix(
    revision: str,
    sign: int,
    temp: float,
    capmod: int,
    xpart: float,
    voltage: list[float],
    excitation: int,
) -> str:
    case = ChargeCase(
        capmod=capmod, xpart=xpart, drain_overlap=2e-10, source_overlap=1e-10
    )
    return deck_prefix(sign, temp, (0, 0), voltage, excitation, case).replace(
        "version=3.3.0", f"version={revision}"
    )


def ac_rows(binary: str, directory: Path) -> None:
    print(
        "# native ngspice 47 NQS and QS AC, currents into device, qnode in native scaled units"
    )
    print(
        "# revision sign temp capmod xpart normalized_vds vgs vbs column frequency nqs_complex_DGSB qnode_complex qs_complex_DGSB"
    )
    for revision, sign, temp, capmod, xpart in itertools.product(
        REVISIONS, (1, -1), (27, 85), range(4), (0.0, 0.5, 1.0)
    ):
        family = "nmos" if sign == 1 else "pmos"
        lines = ["BSIM3 v3.2 NQS independent witness"]
        for index, (vd, vg) in enumerate(BIASES):
            vb = min(vd, 0.0) - 0.2
            for col in range(4):
                for mode in (0, 1):
                    suffix = f"{index}_{col}_{mode}"
                    nodes = [f"{node}{suffix}" for node in TERMINALS]
                    lines.extend(
                        f"v{node} {node} 0 dc {sign * value:.17g} ac {int(j == col)}"
                        for j, (node, value) in enumerate(
                            zip(nodes, (vd, vg, 0.0, vb), strict=True)
                        )
                    )
                    lines.append(
                        f"m{suffix} {' '.join(nodes)} mm{mode} l=1u w=5u m=2 ad=2p as=3p pd=7u ps=9u nrd=0 nrs=0"
                    )
        lines.extend(
            f".model mm{mode} {family} level=8 version={revision} nqsmod={mode} vth0={sign * 0.6} k1=0.5 k2=-0.02 tox=8n capmod={capmod} xpart={xpart} cgso=3e-10 cgdo=2e-10 cgsl=1e-10 cgdl=2e-10 cjsw=1e-10 cjswg=2e-10 alpha0=1e-8 beta0=0.1"
            for mode in (0, 1)
        )
        lines.extend(
            [
                f".options temp={temp} tnom=27 bypass=0 reltol=1e-10 abstol=1e-15 vntol=1e-12 gmin=1e-12",
                ".control",
                "set numdgt=17",
                "set num_threads=1",
            ]
        )
        names = []
        for fi, freq in enumerate(FREQUENCIES):
            lines.append(f"ac lin 1 {freq} {freq}")
            for index in range(len(BIASES)):
                for col in range(4):
                    expressions = [f"-i(v{node}{index}_{col}_1)" for node in TERMINALS]
                    expressions.append(f"v(m{index}_{col}_1#charge)")
                    expressions.extend(
                        f"-i(v{node}{index}_{col}_0)" for node in TERMINALS
                    )
                    for j, expression in enumerate(expressions):
                        for part, func in enumerate(("real", "imag")):
                            name = f"x{fi}_{index}_{col}_{j}_{part}"
                            # Nutmeg unary minus is safest outside real()/imag().
                            if expression.startswith("-"):
                                rhs = f"-{func}({expression[1:]})"
                            else:
                                rhs = f"{func}({expression})"
                            lines.extend((f"let {name}={rhs}", f"print {name}"))
                            names.append(name)
        values = iter(run_deck(binary, directory, "\n".join(lines) + "\n", names))
        for freq in FREQUENCIES:
            for vd, vg in BIASES:
                vb = min(vd, 0.0) - 0.2
                for col in range(4):
                    data = [next(values) for _ in range(18)]
                    print(
                        revision,
                        sign,
                        temp,
                        capmod,
                        xpart,
                        *(f"{v:.17g}" for v in (vd, vg, vb, col, freq, *data)),
                    )


def differentiate(samples: Sequence[float], step: float) -> float:
    a, b, c, d = samples
    return ((a - d) + 8 * (c - b)) / (12 * step)


def derivative_rows(binary: str, directory: Path) -> None:
    """Independent derivatives of QS and instantaneous NQS terminal charges."""
    print("# native ngspice 47 differentiated NQS instantaneous and QS charge")
    print(
        "# revision sign temp capmod xpart vds vgs vbs column Qeq_gradient instantaneous_DGSB"
    )
    for revision, sign, temp, capmod, xpart in itertools.product(
        REVISIONS, (1, -1), (27, 85), range(4), (0.0, 0.5, 1.0)
    ):
        family = "nmos" if sign == 1 else "pmos"
        lines = ["BSIM3 v3.2 NQS charge difference"]
        names = []
        step = 1e-5
        for index, (vd, vg) in enumerate(BIASES):
            vb = min(vd, 0.0) - 0.2
            voltage = [sign * value for value in (vd, vg, 0.0, vb)]
            for col in range(4):
                for sample, offset in enumerate((-2, -1, 1, 2)):
                    shifted = voltage.copy()
                    shifted[col] += step * offset
                    for mode in (0, 1):
                        suffix = f"{index}_{col}_{sample}_{mode}"
                        nodes = [f"{node}{suffix}" for node in TERMINALS]
                        lines.extend(
                            f"v{node} {node} 0 {value:.17g}"
                            for node, value in zip(nodes, shifted, strict=True)
                        )
                        lines.append(
                            f"m{suffix} {' '.join(nodes)} mm{mode} l=1u w=5u m=2 ad=2p as=3p pd=7u ps=9u nrd=0 nrs=0"
                        )
        lines.extend(
            f".model mm{mode} {family} level=8 version={revision} nqsmod={mode} vth0={sign * 0.6} k1=0.5 k2=-0.02 tox=8n capmod={capmod} xpart={xpart} cgso=3e-10 cgdo=2e-10 cgsl=1e-10 cgdl=2e-10 cjsw=1e-10 cjswg=2e-10 alpha0=1e-8 beta0=0.1"
            for mode in (0, 1)
        )
        lines.extend(
            [
                f".options temp={temp} tnom=27 bypass=0 reltol=1e-10 abstol=1e-15 vntol=1e-12 gmin=1e-12",
                ".control",
                "set numdgt=17",
                "set num_threads=1",
                "op",
            ]
        )
        for index in range(len(BIASES)):
            for col in range(4):
                for sample in range(4):
                    for mode in (0, 1):
                        suffix = f"{index}_{col}_{sample}_{mode}"
                        for node in "dgb":
                            name = f"q{suffix}{node}"
                            lines.extend(
                                [f"let {name}=@m{suffix}[q{node}]", f"print {name}"]
                            )
                            names.append(name)
        values = iter(run_deck(binary, directory, "\n".join(lines) + "\n", names))
        for vd, vg in BIASES:
            vb = min(vd, 0.0) - 0.2
            for col in range(4):
                equilibrium, instantaneous = [], []
                for _ in range(4):
                    _d0, g0, b0, d1, g1, b1 = [sign * next(values) for _ in range(6)]
                    equilibrium.append((g1 + b1) - (g0 + b0))
                    instantaneous.append((d1, g1, -(d1 + g1 + b1), b1))

                print(
                    revision,
                    sign,
                    temp,
                    capmod,
                    xpart,
                    *(
                        f"{v:.17g}"
                        for v in (
                            vd,
                            vg,
                            vb,
                            col,
                            differentiate(equilibrium, step),
                            *(
                                differentiate(samples, step)
                                for samples in zip(*instantaneous, strict=True)
                            ),
                        )
                    ),
                )


def transient_rows(binary: str, directory: Path) -> None:
    print(
        "# native ngspice 47 NQS ramp trajectories, scaled deficit and supply currents"
    )
    print(
        "# revision sign temp capmod xpart direction time D G S B dD/dt dG/dt dS/dt dB/dt qnode Ivd Ivg Ivs Ivb"
    )
    for revision, sign, temp, capmod, xpart, direction in itertools.product(
        REVISIONS, (1, -1), (27, 85), range(4), (0.0, 0.5, 1.0), (1, -1)
    ):
        start = [sign * v for v in (0.1 * direction, 0.7, 0.0, -0.5)]
        end = [
            sign * v
            for v in (0.8 * direction, 1.8, 0.0, min(0.0, 0.8 * direction) - 0.3)
        ]
        rates = [
            (stop - initial) / 1e-9 for initial, stop in zip(start, end, strict=True)
        ]
        deck = prefix(revision, sign, temp, capmod, xpart, start, 0)
        deck = deck.replace("noimod=1", "noimod=1 nqsmod=1")
        for index, (node, initial, stop) in enumerate(
            zip(TERMINALS, start, end, strict=True)
        ):
            deck = deck.replace(
                f"v{node} {node} 0 dc {initial:.17g} ac {int(index == 0)}",
                f"v{node} {node} 0 pwl(0 {initial:.17g} 1n {stop:.17g} 2n {stop:.17g})",
            )
        deck += "set wr_singlescale\nset wr_vecnames\ntran 0.1p 1.1n 0 0.1p\nwrdata nqs-tran.tsv v(d) v(g) v(s) v(b) v(m1#charge) i(vd) i(vg) i(vs) i(vb)\n"
        run_deck(binary, directory, deck, [])
        rows = [
            [float(v) for v in line.split()]
            for line in (directory / "nqs-tran.tsv").read_text().splitlines()[1:]
        ]
        for fraction in (0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9):
            row = min(rows, key=lambda row: abs(row[0] - fraction * 1e-9))
            print(
                revision,
                sign,
                temp,
                capmod,
                xpart,
                direction,
                *(f"{v:.17g}" for v in (*row[:5], *rates, *row[5:])),
            )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="bsim3v32-nqs-") as directory:
        generate = (
            transient_rows
            if "--transient" in sys.argv[2:]
            else derivative_rows
            if "--derivatives" in sys.argv[2:]
            else ac_rows
        )
        generate(sys.argv[1], Path(directory))
