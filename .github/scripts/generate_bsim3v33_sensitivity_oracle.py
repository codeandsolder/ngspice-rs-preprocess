"""Generate independent raw-parameter perturbations of native BSIM3 v3.3."""

import argparse
import itertools
import re
import tempfile
from collections.abc import Iterator
from pathlib import Path

from generate_bsim3v33_oracle import ChargeCase, deck_prefix, run_deck

ASKS = (
    "id",
    "ibd",
    "ibs",
    "gm",
    "gds",
    "gmbs",
    "gbd",
    "gbs",
    "vth",
    "vdsat",
    "qg",
    "qd",
    "qb",
    "capbd",
    "capbs",
)
NAMES = [f"ask_{ask}" for ask in ASKS] + [f"term_{node}" for node in "dgsb"]


def sample(
    binary: str,
    directory: Path,
    sign: float,
    temp: float,
    capmod: int,
    bias: list[float],
    scope: str,
    name: str,
    value: float,
) -> list[float]:
    if scope == "temperature":
        temp = value - 273.15
    deck = deck_prefix(sign, temp, (0.0, 0.0), bias, 0, ChargeCase(capmod=capmod))
    if scope != "temperature":
        prefix = "m1 " if scope == "instance" else ".model "
        lines = deck.splitlines()
        for i, line in enumerate(lines):
            if line.startswith(prefix):
                lines[i], count = re.subn(
                    rf"(?<!\S){name}=\S+", f"{name}={value:.17g}", line
                )
                if count != 1:
                    raise RuntimeError(f"missing unique {scope} coordinate {name}")
                break
        else:
            raise RuntimeError(f"missing card {scope}")
        deck = "\n".join(lines) + "\n"
    commands = [f"let ask_{ask}=@m1[{ask}]" for ask in ASKS]
    commands += [f"let term_{node}=-i(v{node})" for node in "dgsb"]
    deck += "op\n" + "\n".join(commands) + "\nprint " + " ".join(NAMES) + "\n"
    return run_deck(binary, directory, deck, NAMES)


def rows(binary: str, directory: Path) -> Iterator[list[float | str]]:
    for sign, capmod, direction in itertools.product(
        (1.0, -1.0), range(4), (-1.0, 1.0)
    ):
        temp = 61.85
        drain = 0.8 * direction
        bias = [sign * v for v in (drain, 1.8, 0.0, min(drain, 0.0) - 0.35)]
        for scope, name, raw in (
            ("model", "vth0", sign * 0.6),
            ("model", "tox", 8e-9),
            ("model", "k1", 0.5),
            ("model", "cgdo", 2e-10),
            ("instance", "l", 1e-6),
            ("instance", "m", 2.0),
            ("instance", "ad", 2e-12),
            ("temperature", "temp", 335.0),
        ):
            h = abs(raw) * 2e-5
            low = sample(
                binary, directory, sign, temp, capmod, bias, scope, name, raw - h
            )
            high = sample(
                binary, directory, sign, temp, capmod, bias, scope, name, raw + h
            )
            yield [sign, temp, capmod, *bias, scope, name, raw, h, *low, *high]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ngspice", default="/usr/bin/ngspice")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with (
        tempfile.TemporaryDirectory(prefix="bsim3v33-sensitivity-") as tmp,
        args.output.open("w", encoding="utf-8") as out,
    ):
        print(
            "# sign temp_C capmod D G S B scope name raw h then low and high: "
            + " ".join(NAMES),
            file=out,
        )
        for row in rows(args.ngspice, Path(tmp)):
            print(
                " ".join(v if isinstance(v, str) else f"{v:.17g}" for v in row),
                file=out,
            )


if __name__ == "__main__":
    main()
