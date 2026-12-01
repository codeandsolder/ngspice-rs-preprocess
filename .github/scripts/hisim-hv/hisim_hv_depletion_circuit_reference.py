"""Isolated native depletion-channel operating points, ngspice 47.

Disable access/drift resistors, extra channel currents and overlap additions.
Use normalized positive drain bias for both polarities. Stored intrinsic
charge and direct channel current observables are read at converged OP.
"""

import argparse
import math
import sys
import tempfile
from itertools import product
from pathlib import Path

from reference_common import clamped_op_devices, device_asks, run_single_point

OBSERVABLES = ("ids", "gm", "gds", "gmbs", "qb", "qg", "qd")
CARDS = (
    "",
    " ndepm=3e17 tndep=0.1u depeta=0.2 depvdsef1=1.5 depvdsef2=0.8 depleak=0.08 depmue0=600 depmue1=40 depmueback0=220 depmueback1=12 depmueph0=0.6 depbb=1.7",
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--ngspice", default="ngspice", help="native evaluator executable"
    )
    args = parser.parse_args()
    out = args.output
    with (
        tempfile.TemporaryDirectory(prefix="hisim-depletion-circuit-") as tmp,
        out.open("w") as f,
    ):
        f.write(
            "# family polarity temp_C length_m width_m multiplicity normalized_Vgs Vds Vbs; ids gm gds gmbs qb qg qd\n"
        )
        f.write("# trailing fields: depletion card selector, NF\n")
        configurations = product((1, -1), (0.0, 27.0, 100.0), range(len(CARDS)))
        for polarity, temp, config in configurations:
            family = 2
            geometry = (
                (3e-6, 10e-6, 2.0, 1.0),
                (10e-6, 50e-6, 1.0, 1.0),
                (4e-6, 30e-6, 3.0, 3.0),
            )
            rows = list(
                product(
                    geometry,
                    (-6.0, -3.0, -1.0, 0.0, 1.0, 3.0, 5.0, 8.0),
                    (0.01, 0.1, 1.0, 5.0),
                    (0.0, -0.5),
                )
            )
            card = (
                f".model xhv {'nmos' if polarity == 1 else 'pmos'} level=73 version=2.20 codep=1 corsrd=0 coisti=0 coisub=0 coadov=0 coovlp=0 conqs=0 cordrift=0"
                + CARDS[config]
            )
            deck = [
                "* wrapper title",
                "* native depletion channel",
                card,
                f".temp {temp}",
            ]
            clamped_op_devices(deck, rows, polarity, OBSERVABLES)
            proc = run_single_point(deck, tmp, args.ngspice)
            data = device_asks(proc.stdout)
            assert len(data) == len(rows) * len(OBSERVABLES), (
                len(data),
                proc.stdout[-1000:],
            )
            for i, ((length, width, m, nf), vg, vd, vb) in enumerate(rows):
                values = [data[i, name] for name in OBSERVABLES]
                if not all(map(math.isfinite, values)):
                    print(
                        "native nonfinite",
                        polarity,
                        temp,
                        config,
                        length,
                        width,
                        m,
                        nf,
                        vg,
                        vd,
                        vb,
                        values,
                        file=sys.stderr,
                    )
                    continue
                extra = (config, nf)
                f.write(
                    " ".join(
                        map(
                            str,
                            (
                                family,
                                polarity,
                                temp,
                                length,
                                width,
                                m,
                                vg,
                                vd,
                                vb,
                                *values,
                                *extra,
                            ),
                        )
                    )
                    + "\n"
                )


if __name__ == "__main__":
    main()
