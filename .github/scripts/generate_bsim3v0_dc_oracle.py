"""Generate BSIM3 v3.0 intrinsic DC witnesses from independent ngspice-47 OPs."""

import argparse
import itertools
import re
import subprocess
import tempfile
from collections.abc import Sequence
from pathlib import Path

FIXTURES = (
    Path(__file__).resolve().parents[2]
    / "crates/model-compact-intrinsic/tests/fixtures/bsim3v0"
)
STEP = 1e-5

# Every case is independent of the Rust model. Model and instance inputs
# are written verbatim in the fixture, not reconstructed from outputs.
CASES = {
    "nmos-default-dc": (27.0, "nmos", "l=1e-6 w=5e-6", ""),
    "nmos-mob2-dc": (
        65.0,
        "nmos",
        "l=0.8e-6 w=2e-6",
        "vth0=0.65 k1=0.55 k2=-0.03 mobmod=2 rdsw=150 prwg=0.1 prwb=0.2 a1=0.1 a2=0.7 ngate=1e19 alpha0=2e-6 beta0=0.5",
    ),
    "pmos-mob3-dc": (
        -10.0,
        "pmos",
        "l=1.2e-6 w=4e-6",
        "vth0=-0.7 k1=0.5 k2=-0.02 mobmod=3 rdsw=180 prwg=0.05 prwb=0.1 a1=-0.05 a2=0.8 ngate=5e19 alpha0=1e-6 beta0=0.6",
    ),
    "nmos-short-dc": (
        100.0,
        "nmos",
        "l=0.35e-6 w=1.8e-6",
        "vth0=0.55 k1=0.45 k2=-0.02 mobmod=1 lint=1e-8 wint=2e-8 ua=1e-9 ub=1e-19 dwg=1e-8 dwb=2e-8 ags=0.1 pdiblcb=0.1 pvag=0.2 rdsw=80 a2=0.95 alpha0=1e-6 beta0=0.2",
    ),
}


def generate(
    name: str, case: tuple[float, str, str, str], executable: str, tmp: Path
) -> str:
    temp, polarity, instance, model = case
    sign = -1 if polarity == "pmos" else 1
    biases = list(
        itertools.product([0.01, 0.3, 1.5], [0.2, 0.8, 1.5, 3.0], [-0.5, 0.1])
    )
    biases += [(0.0, 1.5, -0.3), (-0.3, 1.2, -0.8), (-1.0, 0.5, -1.3)]
    requests = []
    for bias in biases:
        requests.append(bias)
        for coordinate in range(3):
            for direction in [-1, 1]:
                shifted = list(bias)
                shifted[coordinate] += STEP * direction
                requests.append(shifted)
    deck = [
        "BSIM3 v3.0 DC reference",
        f".temp {temp}",
        ".options gmin=1e-16 abstol=1e-18 reltol=1e-10",
        f".model x {polarity} level=8 version=3.0 {model}",
    ]
    for index, (vd, vg, vb) in enumerate(requests):
        for terminal, volts in zip("dgb", (vd, vg, vb), strict=True):
            deck.append(f"v{terminal}{index} {terminal}{index} 0 {sign * volts:.17g}")
        deck.append(f"m{index} d{index} g{index} 0 b{index} x {instance}")
    deck += [".control", "set numdgt=17", "op"]
    for index in range(len(requests)):
        names = (
            ["id", "ibd", "gm", "gds", "gmbs", "vth", "vdsat"]
            if index % 7 == 0
            else ["id", "ibd"]
        )
        deck.append("print " + " ".join(f"@m{index}[{param}]" for param in names))
    deck += ["quit", ".endc", ".end"]
    path = tmp / f"{name}.cir"
    path.write_text("\n".join(deck) + "\n")
    result = subprocess.run(
        [executable, "-b", str(path)],
        cwd=tmp,
        capture_output=True,
        text=True,
        check=True,
    )
    (tmp / f"{name}.log").write_text(result.stdout + result.stderr)
    if (
        "ngspice-47 done" not in result.stdout
        or "No. of Data Rows : 1" not in result.stdout
    ):
        raise ValueError(f"{name}: operating point failed")
    values = {
        (int(idx), field): float(value)
        for idx, field, value in re.findall(
            r"^@m(\d+)\[(\w+)\]\s*=\s*(\S+)", result.stdout, re.MULTILINE
        )
    }

    def ids(i: int) -> float:
        return values[i, "id"] + values[i, "ibd"]

    rows = [f"t 300.15 {temp + 273.15:.17g}", f"m {polarity} 1"]
    for word in model.split():
        key, value = word.split("=")
        rows.append(f"m {key} {value}")
    for word in instance.split():
        key, value = word.split("=")
        rows.append(f"i {key} {value}")
    rows += [
        "--",
        "# VDS VGS VBS signed_Ids Vth Vdsat native_fd_dVds native_fd_dVgs native_fd_dVbs C_gds C_gm C_gmbs",
    ]
    for index, bias in enumerate(biases):
        i = 7 * index
        derivatives = [
            (ids(i + 2 * k + 2) - ids(i + 2 * k + 1)) / (2 * STEP) for k in range(3)
        ]
        row = [
            *bias,
            ids(i),
            values[i, "vth"],
            values[i, "vdsat"],
            *derivatives,
            values[i, "gds"],
            values[i, "gm"],
            values[i, "gmbs"],
        ]
        rows.append(" ".join(f"{value:.17g}" for value in row))
    return "\n".join(rows) + "\n"


def internal_witness(reference: str, oracle: Path) -> str:
    """Read the actual native load's non-public channel observables."""
    inputs, data = reference.split("\n--\n")
    rows = [
        inputs,
        "--",
        "# VDS VGS VBS mobility Qinv Isub native_fd_sub_dVds native_fd_sub_dVgs native_fd_sub_dVbs",
    ]

    def evaluate(bias: Sequence[float]) -> dict[str, float]:
        result = subprocess.run(
            [str(oracle.resolve()), *(f"{value:.17g}" for value in bias)],
            input=inputs + "\n",
            capture_output=True,
            text=True,
            check=True,
        )
        return {
            key: float(value)
            for key, value in re.findall(
                r"^(ids|mobility|qinv|isub)\s+(\S+)$", result.stdout, re.MULTILINE
            )
        }

    for line in data.splitlines():
        if line.startswith("#"):
            continue
        bias = [float(value) for value in line.split()[:3]]
        base = evaluate(bias)
        gradients = []
        for coordinate in range(3):
            lower, upper = bias.copy(), bias.copy()
            lower[coordinate] -= STEP
            upper[coordinate] += STEP
            gradients.append(
                (evaluate(upper)["isub"] - evaluate(lower)["isub"]) / (2 * STEP)
            )
        row = [*bias, base["mobility"], base["qinv"], base["isub"], *gradients]
        rows.append(" ".join(f"{value:.17g}" for value in row))
    return "\n".join(rows) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ngspice", default="ngspice")
    parser.add_argument("--output", type=Path, default=FIXTURES)
    parser.add_argument(
        "--internal-oracle",
        type=Path,
        required=True,
        help="compiled pinned C setup/load witness executable",
    )
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as directory:
        for name, case in CASES.items():
            output = generate(name, case, args.ngspice, Path(directory))
            (args.output / f"{name}.txt").write_text(output)
            (args.output / f"{name}-internal.txt").write_text(
                internal_witness(output, args.internal_oracle)
            )
            print(name, "generated")


if __name__ == "__main__":
    main()
