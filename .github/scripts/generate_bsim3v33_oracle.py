"""Generate native ngspice-47 BSIM3 v3.3 DC/AC terminal witnesses.

Usage: uv run --no-project python generate_bsim3v33_oracle.py /path/to/ngspice
The only output is the deterministic, whitespace-separated fixture on stdout.
Pass the DC/AC fixture as a second argument to generate the independent C-V companion.
"""

import dataclasses
import itertools
import math
import subprocess
import sys
import tempfile
from collections.abc import Iterable, Iterator, Sequence
from pathlib import Path

TERMINALS = ("d", "g", "s", "b")
FREQUENCY = 2e8


@dataclasses.dataclass(frozen=True)
class ChargeCase:
    capmod: int = 3
    xpart: float = 0.0
    length: float = 1e-6
    width: float = 5e-6
    drain_overlap: float = 0.0
    source_overlap: float = 0.0
    gate_doping: float = 0.0


DEFAULT_CHARGE = ChargeCase()


def deck_prefix(
    sign: float,
    temp: float,
    squares: tuple[float, float],
    voltages: list[float],
    excited: int,
    case: ChargeCase = DEFAULT_CHARGE,
) -> str:
    family = "nmos" if sign == 1 else "pmos"
    sources = "\n".join(
        f"v{node} {node} 0 dc {voltage:.17g} ac {int(index == excited)}"
        for index, (node, voltage) in enumerate(zip(TERMINALS, voltages, strict=True))
    )
    return f"""BSIM3 v3.3 independent witness
{sources}
m1 d g s b n l={case.length:.17g} w={case.width:.17g} m=2 ad=2p as=3p pd=7u ps=9u nrd={squares[0]} nrs={squares[1]}
.model n {family} level=8 version=3.3.0 rsh=25 vth0={sign * 0.6} k1=0.5 k2=-0.02 tox=8n noimod=1 capmod={case.capmod} xpart={case.xpart} cgdl={case.drain_overlap} cgsl={case.source_overlap} ngate={case.gate_doping} kf=1e-25 af=1 ef=1 alpha0=1e-8 beta0=0.1 cgso=3e-10 cgdo=2e-10 cjsw=1e-10 cjswg=2e-10
.options temp={temp} tnom=27 bypass=0 reltol=1e-10 abstol=1e-15 vntol=1e-12
.control
set numdgt=17
set num_threads=1
"""


def run_deck(binary: str, directory: Path, deck: str, names: list[str]) -> list[float]:
    path = directory / "witness.cir"
    path.write_text(deck + "quit\n.endc\n.end\n", encoding="utf-8")
    run = subprocess.run(
        [binary, "-b", "-n", str(path)],
        cwd=directory,
        text=True,
        capture_output=True,
        check=True,
    )
    if "ngspice-47 done" not in run.stdout or "aborted" in run.stdout.lower():
        raise RuntimeError(run.stdout + run.stderr)
    parsed = {}
    for line in run.stdout.splitlines():
        key, sep, value = line.partition(" = ")
        if sep and key.strip() in names:
            parsed[key.strip()] = float(value)
    return [parsed[name] for name in names]


def reference(
    binary: str,
    directory: Path,
    sign: float,
    temp: float,
    squares: tuple[float, float],
    drain: float,
    excited: int,
    voltages: list[float] | None = None,
    case: ChargeCase = DEFAULT_CHARGE,
) -> list[float]:
    if voltages is None:
        voltages = [sign * v for v in (drain, 1.8, 0.0, min(drain, 0.0) - 0.35)]
    op_names = [f"op_{node}" for node in TERMINALS]
    ac_names = [
        f"ac_{node}_{component}" for node in TERMINALS for component in ("r", "i")
    ]
    op_assign = "\n".join(f"let op_{node}=i(v{node})" for node in TERMINALS)
    ac_assign = "\n".join(
        f"let ac_{node}_{component}={function}(i(v{node}))"
        for node in TERMINALS
        for component, function in (("r", "real"), ("i", "imag"))
    )
    deck = (
        deck_prefix(sign, temp, squares, voltages, excited, case)
        + f"""op
{op_assign}
print {" ".join(op_names)}
ac lin 1 {FREQUENCY:.17g} {FREQUENCY:.17g}
{ac_assign}
print {" ".join(ac_names)}
"""
    )
    return [
        sign,
        temp,
        *squares,
        *voltages,
        excited,
        FREQUENCY,
        *run_deck(binary, directory, deck, op_names + ac_names),
    ]


def charge(
    binary: str,
    directory: Path,
    sign: float,
    temp: float,
    voltages: list[float],
    case: ChargeCase = DEFAULT_CHARGE,
) -> list[float]:
    names = ["q_d", "q_g", "q_b"]
    deck = (
        deck_prefix(sign, temp, (0, 0), voltages, 0, case)
        + """op
let q_d=@m1[qd]
let q_g=@m1[qg]
let q_b=@m1[qb]
print q_d q_g q_b
"""
    )
    qd, qg, qb = run_deck(binary, directory, deck, names)
    return [sign * qd, sign * qg, -sign * (qd + qg + qb), sign * qb]


def capacitance_reference(
    binary: str,
    directory: Path,
    row: list[float],
    case: ChargeCase = DEFAULT_CHARGE,
) -> list[float]:
    sign, temp, nrd, nrs, vd, vg, vs, vb = row[:8]
    intrinsic = [vd + row[10] * 25 * nrd / 2, vg, vs + row[12] * 25 * nrs / 2, vb]
    raw = [[0.0] * 4 for _ in range(4)]
    derivative = [[0.0] * 4 for _ in range(4)]
    step = 1e-4
    for column in range(4):
        ac = reference(
            binary, directory, sign, temp, (0, 0), 0.0, column, intrinsic, case
        )
        plus, minus = intrinsic.copy(), intrinsic.copy()
        plus[column] += step
        minus[column] -= step
        high = charge(binary, directory, sign, temp, plus, case)
        low = charge(binary, directory, sign, temp, minus, case)
        for terminal in range(4):
            raw[terminal][column] = -ac[15 + 2 * terminal] / (2 * math.pi * FREQUENCY)
            derivative[terminal][column] = (high[terminal] - low[terminal]) / (2 * step)
    return [*row[:8], *(x for r in raw for x in r), *(x for r in derivative for x in r)]


def noise_rows(
    binary: str, directory: Path, case: ChargeCase = DEFAULT_CHARGE
) -> Iterator[list[float]]:
    for sign, temp, mode, drain, frequency in itertools.product(
        (1, -1), (0, 85), range(1, 7), (0.05, -0.05, 0.8, -0.8), (100, 1000)
    ):
        voltages = [sign * v for v in (drain, 1.8, 0.0, min(drain, 0.0) - 0.35)]
        deck = deck_prefix(sign, temp, (0, 0), voltages, 0, case)
        deck = deck.replace("noimod=1", f"noimod={mode}")
        deck = deck.replace(".control", "hout out 0 vd 1\n.control")
        names = ["onoise.m1.id", "onoise.m1.1overf"]
        deck += f"set sqrnoise\nnoise v(out) vd lin 1 {frequency} {frequency} 1\nsetplot noise1\nprint {' '.join(names)}\n"
        yield [
            sign,
            temp,
            mode,
            frequency,
            *voltages,
            *run_deck(binary, directory, deck, names),
        ]


def transient_rows(
    binary: str, directory: Path, case: ChargeCase = DEFAULT_CHARGE
) -> Iterator[list[float]]:
    for sign, temp, direction in itertools.product((1, -1), (0, 85), (1, -1)):
        start = [sign * v for v in (0.1 * direction, 0.7, 0.0, -0.5)]
        end = [
            sign * v
            for v in (0.8 * direction, 1.8, 0.0, min(0.0, 0.8 * direction) - 0.3)
        ]
        rate = [
            (stop - initial) / 1e-9 for initial, stop in zip(start, end, strict=True)
        ]
        deck = deck_prefix(sign, temp, (0, 0), start, 0, case)
        for index, (node, initial, stop) in enumerate(
            zip(TERMINALS, start, end, strict=True)
        ):
            deck = deck.replace(
                f"v{node} {node} 0 dc {initial:.17g} ac {int(index == 0)}",
                f"v{node} {node} 0 pwl(0 {initial:.17g} 1n {stop:.17g} 2n {stop:.17g})",
            )
        deck += "set wr_singlescale\nset wr_vecnames\ntran 0.2p 1.1n 0 0.2p\nwrdata transient.tsv v(d) v(g) v(s) v(b) i(vd) i(vg) i(vs) i(vb)\n"
        run_deck(binary, directory, deck, [])
        data = (directory / "transient.tsv").read_text(encoding="utf-8").splitlines()
        rows = [[float(value) for value in line.split()] for line in data[1:]]
        # Sample well inside the linear ramp and away from initial transients.
        for fraction in (0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9):
            row = min(rows, key=lambda row: abs(row[0] - fraction * 1e-9))
            yield [sign, temp, *row[:5], *rate, *row[5:]]


def print_rows(rows: Iterable[Sequence[float]], prefix: Sequence[float] = ()) -> None:
    for row in rows:
        print(" ".join(f"{value:.17g}" for value in (*prefix, *row)))


def noise_reference(binary: str, directory: Path) -> None:
    print(
        "# ngspice 47: sign temp_C noimod frequency_Hz D G S B channel_A2_Hz flicker_A2_Hz"
    )
    print_rows(noise_rows(binary, directory))


def transient_reference(binary: str, directory: Path) -> None:
    print("# ngspice 47: sign temp_C t D G S B dD/dt dG/dt dS/dt dB/dt Ivd Ivg Ivs Ivb")
    print_rows(transient_rows(binary, directory))


def earlier_dynamic_reference(binary: str, directory: Path, kind: str) -> None:
    print(
        "# ngspice 47: capmod xpart L W CGDL CGSL NGATE; "
        + (
            "sign temp_C t D G S B dD/dt dG/dt dS/dt dB/dt Ivd Ivg Ivs Ivb"
            if kind == "--earlier-transient"
            else "sign temp_C noimod frequency_Hz D G S B channel_A2_Hz flicker_A2_Hz"
        )
    )
    generate = transient_rows if kind == "--earlier-transient" else noise_rows
    for capmod, xpart in itertools.product((0, 1, 2), (0.0, 0.5, 1.0)):
        case = ChargeCase(capmod, xpart, 0.25e-6, 2.5e-6, 1.1e-10, 2.7e-10, 2e20)
        print_rows(generate(binary, directory, case), dataclasses.astuple(case))


type EarlierCase = tuple[
    int,
    float,
    tuple[float, float, float, float, float],
    int,
    int,
    tuple[float, float, float],
]


def earlier_cases() -> Iterator[EarlierCase]:
    geometries = (
        (1e-6, 5e-6, 0.0, 0.0, 0.0),
        (0.25e-6, 2.5e-6, 1.1e-10, 2.7e-10, 2e20),
    )
    biases = (
        (0.05, -1.6, -0.3),
        (0.03, -0.35, -0.3),
        (0.07, 0.4, -0.2),
        (0.05, 1.8, -0.35),
        (1.0, 1.8, -0.35),
        (-0.8, 1.8, -0.5),
        (0.3, 1.3, 0.16),
        (0.04, 1.8, -3.0),
    )
    return itertools.product(
        (0, 1, 2), (0.0, 0.5, 1.0), geometries, (1, -1), (0, 85), biases
    )


def earlier_row(binary: str, directory: Path, entry: EarlierCase) -> list[float]:
    capmod, xpart, geometry, sign, temp, bias = entry
    case = ChargeCase(capmod, xpart, *geometry)
    drain, gate, body = bias
    voltages = [sign * v for v in (drain, gate, 0.0, min(drain, 0.0) + body)]
    deck = deck_prefix(sign, temp, (0.0, 0.0), voltages, 0, case)
    names: list[str] = []
    lines: list[str] = []

    def observation(name: str, expression: str) -> None:
        names.append(name)
        lines.extend((f"let {name}={expression}", f"print {name}"))

    lines.append("op")
    for node in TERMINALS:
        observation(f"op_{node}", f"i(v{node})")
    for node in ("d", "g", "b"):
        observation(f"q_0_{node}", f"@m1[q{node}]")
    for column, node in enumerate(TERMINALS):
        if column:
            lines.extend(
                (f"alter v{TERMINALS[column - 1]} acmag=0", f"alter v{node} acmag=1")
            )
        lines.append(f"ac lin 1 {FREQUENCY} {FREQUENCY}")
        for terminal in TERMINALS:
            for part, func in (("r", "real"), ("i", "imag")):
                observation(f"ac_{column}_{terminal}_{part}", f"{func}(i(v{terminal}))")

    step = 1e-4
    for column, node in enumerate(TERMINALS):
        for label, delta in (("p", step), ("m", -step)):
            lines.extend((f"alter v{node} dc={voltages[column] + delta:.17g}", "op"))
            for terminal in ("d", "g", "b"):
                observation(f"q_{column}_{label}_{terminal}", f"@m1[q{terminal}]")
        lines.append(f"alter v{node} dc={voltages[column]:.17g}")

    observed = dict(
        zip(
            names,
            run_deck(binary, directory, deck + "\n".join(lines) + "\n", names),
            strict=True,
        )
    )

    def terminal_charge(prefix: str) -> list[float]:
        d, g, b = [sign * observed[f"{prefix}_{node}"] for node in ("d", "g", "b")]
        return [d, g, -(d + g + b), b]

    charge_at_bias = terminal_charge("q_0")
    raw = [[0.0] * 4 for _ in range(4)]
    derivative = [[0.0] * 4 for _ in range(4)]
    real = [[0.0] * 4 for _ in range(4)]
    key = [sign, temp, 0.0, 0.0, *voltages]
    for column in range(4):
        plus, minus = terminal_charge(f"q_{column}_p"), terminal_charge(f"q_{column}_m")
        for terminal, node in enumerate(TERMINALS):
            raw[terminal][column] = -observed[f"ac_{column}_{node}_i"] / (
                2 * math.pi * FREQUENCY
            )
            derivative[terminal][column] = (plus[terminal] - minus[terminal]) / (
                2 * step
            )
            real[terminal][column] = observed[f"ac_{column}_{node}_r"]
    return [
        capmod,
        xpart,
        *geometry,
        *key,
        *charge_at_bias,
        *(x for r in raw for x in r),
        *(x for r in derivative for x in r),
        FREQUENCY,
        *[observed[f"op_{node}"] for node in TERMINALS],
        *(x for r in real for x in r),
    ]


def earlier_charge_reference(
    binary: str, directory: Path, start: int = 0, stop: int | None = None
) -> None:
    print(
        "# ngspice 47: capmod xpart L W CGDL CGSL NGATE sign temp_C nrd nrs D G S B; Q(D,G,S,B); native raw C; independent dQ/dV; frequency_Hz; supply DC currents; real supply AC matrix (row-major)"
    )
    for entry in itertools.islice(earlier_cases(), start, stop):
        row = earlier_row(binary, directory, entry)
        print(" ".join(f"{value:.17g}" for value in row))


def main() -> None:
    binary = str(Path(sys.argv[1]).resolve())
    if sys.argv[2:] in (["--earlier-transient"], ["--earlier-noise"]):
        with tempfile.TemporaryDirectory(prefix="bsim3v33-earlier-dynamic-") as work:
            earlier_dynamic_reference(binary, Path(work), sys.argv[2])
        return
    if sys.argv[2:3] == ["--earlier"]:
        with tempfile.TemporaryDirectory(prefix="bsim3v33-earlier-oracle-") as work:
            earlier_charge_reference(binary, Path(work), *map(int, sys.argv[3:]))
        return
    if sys.argv[2:] == ["--transient"]:
        with tempfile.TemporaryDirectory(prefix="bsim3v33-transient-oracle-") as work:
            transient_reference(binary, Path(work))
        return
    if sys.argv[2:] == ["--noise"]:
        with tempfile.TemporaryDirectory(prefix="bsim3v33-noise-oracle-") as work:
            noise_reference(binary, Path(work))
        return
    if len(sys.argv) == 3:
        print(
            "# native ngspice 47; sign temp_C nrd nrs D G S B; raw intrinsic AC C matrix; finite-difference OP Q C matrix"
        )
        with tempfile.TemporaryDirectory(prefix="bsim3v33-cv-oracle-") as work:
            for line in Path(sys.argv[2]).read_text(encoding="utf-8").splitlines():
                if line.startswith("#"):
                    continue
                row = [float(value) for value in line.split()]
                if row[8] != 0:
                    continue
                result = capacitance_reference(binary, Path(work), row)
                print(" ".join(f"{value:.17g}" for value in result))
        return
    print("# native ngspice 47; sign temp_C nrd nrs D G S B excitation frequency_Hz")
    print(
        "# followed by supply DC currents D G S B and complex AC currents D G S B (real imag)"
    )
    with tempfile.TemporaryDirectory(prefix="bsim3v33-oracle-") as work:
        for sign, temp, squares, drain, excited in itertools.product(
            (1, -1),
            (0, 85),
            ((0, 0), (2, 0), (0, 3), (2, 3)),
            (0.05, -0.05, 0.8, -0.8),
            range(4),
        ):
            row = reference(binary, Path(work), sign, temp, squares, drain, excited)
            print(" ".join(f"{value:.17g}" for value in row))


if __name__ == "__main__":
    main()
