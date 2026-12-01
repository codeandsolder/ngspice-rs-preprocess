"""Native HiSIM-HV intrinsic overlap charge measured by paired identical OP decks."""

import sys
import tempfile
from itertools import product
from pathlib import Path

from reference_common import write_paired_charge_rows

CARDS = (
    "coovlp=1 coovlps=0 nover=0",
    "coovlp=0 coovlps=1 novers=0",
    "coovlp=1 coovlps=1 nover=1e17 novers=5e17 coqovsm=0",
    "coovlp=1 coovlps=1 nover=1e17 novers=5e17 coqovsm=1",
    "coovlp=1 coovlps=1 nover=1e17 novers=5e17 coqovsm=2",
    "coovlp=1 coovlps=1 nover=2e17 novers=3e17 coqovsm=1 cvdsover=0.3 qovadd=0.001",
)


def main() -> None:
    reverse = "--reverse" in sys.argv[2:]
    with (
        tempfile.TemporaryDirectory(prefix="hisim-overlap-") as tmp,
        Path(sys.argv[1]).open("w", encoding="utf-8") as f,
    ):
        f.write(
            "# family polarity temp length width M NF config Vgs Vds Vbs; delta qg qd qb\n"
        )
        for family, polarity, temp, config in product(
            (2,) if "--depletion" in sys.argv[2:] else (1, 2),
            (1, -1),
            (27.0, 100.0),
            range(len(CARDS)),
        ):
            gates = (
                (-2.0, 0.0, 1.0, 3.0, 8.0)
                if reverse
                else (-2.0, 0.0, 1.0, 2.0, 3.0, 5.0, 8.0)
            )
            drains = (0.01, 1.0, 5.0, 15.0) if reverse else (0.0, 0.01, 1.0, 5.0, 15.0)
            rows = list(
                product(
                    ((3e-6, 10e-6, 2.0, 1.0), (4e-6, 30e-6, 3.0, 3.0)),
                    gates,
                    drains,
                    (0.0, -0.5),
                )
            )
            model = f"{'nmos' if polarity == 1 else 'pmos'} level=73 version={'1.24' if family == 1 else '2.20'} corsrd=0 coisti=0 coisub=0 coadov=1 conqs=0 coiigs=0 cogidl=0 xqy=0 xqy1=0 cgdo=0 cgso=0 cgbo=0 tpoly=0 loverld=5e-7 lovers=3e-7"
            if family == 2:
                model += " cordrift=0"
            if "--depletion" in sys.argv[2:]:
                model += " codep=1"
            card = (
                CARDS[config]
                if family == 2
                else CARDS[config].replace(" qovadd=0.001", "")
            )
            deck = [
                "* wrapper title",
                "* paired overlap charge",
                f".model baseline {model} coovlp=0 coovlps=0",
                f".model active {model} {card}",
                f".temp {temp}",
            ]
            write_paired_charge_rows(
                f, deck, rows, (family, polarity, temp), config, tmp, reverse=reverse
            )


if __name__ == "__main__":
    main()
