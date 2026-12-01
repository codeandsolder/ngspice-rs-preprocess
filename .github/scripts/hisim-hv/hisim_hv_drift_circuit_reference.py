"""HiSIM-HV2 nonlinear physical drift branch, with measured prime-node voltages."""

import sys
import tempfile
from itertools import product
from pathlib import Path

from reference_common import write_prime_series_rows

CARDS = (
    "rdrcx=0 rdrqover=0 rdrbb=1",
    "rdrcx=0.35 rdrqover=1e5 rdrbb=2",
    "rdrcx=0.5 rdrqover=3e4 rdrbb=1.5 rdrbbtmp=0.001 rdrmuetmp=1.2 rdrvtmp=0.6 rdrcar=2e-8 rdrmuel=0.3 rdrvmaxw=0.4 rdrvmaxl=0.2 rdrdl1=1e-7 rdrdl2=2e-7",
    "rdrcx=0.2 rdrqover=1e5 rdrbb=1 coadov=1 coqovsm=0",
    "rdrcx=0.2 rdrqover=1e5 rdrbb=1 coovlp=0",
)


def main() -> None:
    edge = "--zero-substrate" in sys.argv[2:]
    temperatures = (27.0,) if edge else (27.0, 100.0)
    cards = (1,) if edge else range(len(CARDS))
    substrates = (True,) if edge else (False, True)
    geometries = (
        ((3e-6, 10e-6, 2.0, 1.0),)
        if edge
        else ((3e-6, 10e-6, 2.0, 1.0), (4e-6, 30e-6, 3.0, 3.0))
    )
    with (
        tempfile.TemporaryDirectory(prefix="hisim-drift-") as tmp,
        Path(sys.argv[1]).open("w", encoding="utf-8") as f,
    ):
        f.write(
            "# polarity temp L W M NF card substrate reversed Vgs Vds Vbs Vsub; physical normalized prime D S, normalized external D/S currents, native normalized channel current\n"
        )
        for polarity, temp, config, substrate in product(
            (1, -1), temperatures, cards, substrates
        ):
            rows = list(
                product(
                    geometries,
                    (False, True),
                    (5.0, 8.0) if edge else (2.0, 3.0, 5.0, 8.0),
                    (1.0, 5.0) if edge else (0.1, 1.0, 5.0, 15.0),
                    (-0.5,) if edge else (0.0, -0.5),
                )
            )
            model = f"{'nmos' if polarity == 1 else 'pmos'} level=73 version=2.20 cordrift=1 corsrd=0 cosubnode={int(substrate)} nover=1e17 loverld=5e-7 coovlp=1 coadov=0 rsh=10 coisti=0 coisub=0 coiigs=0 cogidl=0 conqs=0 js0d=0 js0s=0 js0swd=0 js0sws=0 {CARDS[config]}"
            if edge:
                model += " nsubsub=0"
            deck = [
                "* wrapper title",
                "* physical drift circuit",
                f".model active {model}",
                f".temp {temp}",
                ".options reltol=1e-9 abstol=1e-16 vntol=1e-11",
            ]
            write_prime_series_rows(
                f,
                deck,
                rows,
                (polarity, temp),
                polarity,
                config,
                tmp,
                substrate=substrate,
            )


if __name__ == "__main__":
    main()
