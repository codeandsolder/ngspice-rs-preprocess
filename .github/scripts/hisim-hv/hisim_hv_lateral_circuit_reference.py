"""Native HiSIM-HV lateral charge measured by paired identical OP decks."""

import sys
import tempfile
from itertools import product
from pathlib import Path

from reference_common import write_paired_charge_rows

CARDS = (
    "xqy=1e-7 xqy1=0",
    "xqy=0 xqy1=1e-17 xqy2=0.8",
    "xqy=2e-7 xqy1=2e-17 xqy2=1.2 clm1=0.4",
)


def main() -> None:
    with (
        tempfile.TemporaryDirectory(prefix="hisim-lateral-") as tmp,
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
            rows = list(
                product(
                    ((3e-6, 10e-6, 2.0, 1.0), (4e-6, 30e-6, 3.0, 3.0)),
                    (-2.0, 0.0, 1.0, 2.0, 3.0, 5.0, 8.0),
                    (0.0, 0.01, 1.0, 5.0, 15.0),
                    (0.0, -0.5),
                )
            )
            model = f"{'nmos' if polarity == 1 else 'pmos'} level=73 version={'1.24' if family == 1 else '2.20'} corsrd=0 coisti=0 coisub=0 coadov=1 coovlp=0 coovlps=0 conqs=0 coiigs=0 cogidl=0"
            if family == 2:
                model += " cordrift=0"
            if "--depletion" in sys.argv[2:]:
                model += " codep=1"
            extra = " clm1=0.4" if config == 2 else ""
            deck = [
                "* wrapper title",
                "* paired lateral charge",
                f".model baseline {model}{extra} xqy=0 xqy1=0",
                f".model active {model} {CARDS[config]}",
                f".temp {temp}",
            ]
            write_paired_charge_rows(
                f, deck, rows, (family, polarity, temp), config, tmp
            )


if __name__ == "__main__":
    main()
