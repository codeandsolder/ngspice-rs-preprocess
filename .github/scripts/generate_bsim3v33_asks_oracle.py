"""Generate native BSIM3 v3.3 operating-point readbacks and terminal currents."""

import argparse
import functools
import itertools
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
    "vds",
    "vgs",
    "vbs",
    "vth",
    "vdsat",
    "qg",
    "qd",
    "qb",
    "cgg",
    "cgd",
    "cgs",
    "cdg",
    "cdd",
    "cds",
    "cbg",
    "cbd",
    "cbs",
    "capbd",
    "capbs",
)


def rows(binary: str, directory: Path) -> Iterator[list[float]]:
    @functools.cache
    def source_derivatives(
        sign: float, temperature: float, capmod: int, xpart: float, direction: float
    ) -> list[float]:
        # Independently differentiate isolated intrinsic charge with
        # respect to the mode-selected normalized source voltage.
        case = ChargeCase(capmod=capmod, xpart=xpart)
        drain = 0.8 * direction
        bias = [
            sign * x
            for x in (drain + 0.17, 1.8 + 0.17, 0.17, min(drain, 0.0) - 0.35 + 0.17)
        ]
        source_row = 2 if direction > 0 else 0
        h = 1e-5
        samples = []
        for delta in (-h, h):
            voltage = bias.copy()
            voltage[source_row] += sign * delta
            deck = deck_prefix(sign, temperature, (0.0, 0.0), voltage, 0, case)
            deck = deck.replace("m=2 ", "m=3 ")
            deck = deck.replace(
                "cgso=3e-10 cgdo=2e-10 cjsw=1e-10 cjswg=2e-10",
                "cgso=0 cgdo=0 cgbo=0 cf=0 cj=0 cjsw=0 cjswg=0",
            )
            names = ["qgate", "qdrain", "qbulk"]
            deck += "op\nlet qgate=@m1[qg]\nlet qdrain=@m1[qd]\nlet qbulk=@m1[qb]\nprint qgate qdrain qbulk\n"
            gate, drain, bulk = run_deck(binary, directory, deck, names)
            high = drain if direction > 0 else -(gate + drain + bulk)
            samples.append((gate, high, bulk))
        return [(hi - lo) / (2 * h) for lo, hi in zip(*samples, strict=True)]

    # All charge selectors, three partitions, both polarities and directions,
    # nonunit multiplicity, temperature, and the two independent NQS selectors.
    for sign, temperature, capmod, xpart, (nqs, acnqs), direction in itertools.product(
        (1.0, -1.0),
        (0.0, 85.0),
        range(4),
        (0.0, 0.5, 1.0),
        ((0, 0), (1, 0), (0, 1), (1, 1)),
        (1.0, -1.0),
    ):
        drain = 0.8 * direction
        bias = [
            sign * x
            for x in (drain + 0.17, 1.8 + 0.17, 0.17, min(drain, 0.0) - 0.35 + 0.17)
        ]
        case = ChargeCase(capmod=capmod, xpart=xpart)
        deck = deck_prefix(sign, temperature, (0.0, 0.0), bias, 0, case)
        deck = deck.replace("m=2 ", "m=3 ").replace(
            "nrd=0.0 ", f"nqsmod={nqs} acnqsmod={acnqs} nrd=0.0 "
        )
        # Check that the generated deck really selected the instance mode.
        if f"nqsmod={nqs} acnqsmod={acnqs}" not in deck:
            raise RuntimeError("missing NQS selectors")
        names = [f"ask_{ask}" for ask in ASKS] + [f"term_{node}" for node in "dgsb"]
        commands = [f"let ask_{ask}=@m1[{ask}]" for ask in ASKS]
        commands += [f"let term_{node}=-i(v{node})" for node in "dgsb"]
        deck += "op\n" + "\n".join(commands) + "\nprint " + " ".join(names) + "\n"
        yield [
            sign,
            temperature,
            capmod,
            xpart,
            nqs,
            acnqs,
            *bias,
            *run_deck(binary, directory, deck, names),
            *source_derivatives(sign, temperature, capmod, xpart, direction),
        ]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ngspice", default="/usr/bin/ngspice")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with (
        tempfile.TemporaryDirectory(prefix="bsim3v33-asks-") as tmp,
        args.output.open("w", encoding="utf-8") as out,
    ):
        print(
            "# sign temp_C capmod xpart nqs acnqs D G S B "
            + " ".join(ASKS)
            + " Id Ig Is Ib physical_cgs physical_cds physical_cbs",
            file=out,
        )
        for row in rows(args.ngspice, Path(tmp)):
            print(" ".join(f"{value:.17g}" for value in row), file=out)


if __name__ == "__main__":
    main()
