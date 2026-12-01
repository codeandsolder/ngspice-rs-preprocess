"""HiSIM-HV conventional explicit series branches, with measured prime-node voltages."""

import sys
import tempfile
from itertools import product
from pathlib import Path

from reference_common import write_prime_series_rows

CARDS = (
    "cosym=0 rd=0.005 rs=0.003 rdvd=0 rdvg11=0 rdvb=0",
    "cosym=0 rd=0.005 rs=0.003 rdvd=0.015 rdvg11=0.4 rdvg12=5 rdvb=0.2",
    "cosym=1 rd=0.005 rs=0.005 rdvd=0.02 rdvg11=0.8 rdvg12=7 rdvb=0.15 rdtemp1=0.00002 rdtemp2=1e-8 rdvdtemp1=0.00003 rdvdtemp2=1e-8 rds=1.5 rdsp=0.7 rdvds=2 rdvdsp=0.8 rdvdl=0.02 rdvdlp=1.1 rdslp1=0.3 rdict1=0.7 rdslp2=0.8 rdict2=0.2 rdov11=0.4 rdov12=1.2 rdov13=0.6",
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
        tempfile.TemporaryDirectory(prefix="hisim-series-") as tmp,
        Path(sys.argv[1]).open("w", encoding="utf-8") as f,
    ):
        f.write(
            "# family corsrd polarity temp L W M NF card substrate reversed Vgs Vds Vbs Vsub; physical normalized prime D S, normalized external D/S currents, native normalized channel current\n"
        )
        for family, mode, polarity, temp, config, substrate in product(
            (1, 2), (1, 3), (1, -1), temperatures, cards, substrates
        ):
            rows = list(
                product(
                    geometries,
                    (False, True),
                    (4.0, 8.0) if edge else (2.0, 4.0, 8.0),
                    (2.0, 10.0) if edge else (0.1, 2.0, 10.0),
                    (-0.5,) if edge else (0.0, -0.5),
                )
            )
            family_options = (
                "cordrift=0 js0d=0 js0s=0 js0swd=0 js0sws=0"
                if family == 2
                else "js0=0 js0sw=0"
            )
            model = f"{'nmos' if polarity == 1 else 'pmos'} level=73 version={'1.24' if family == 1 else '2.20'} corsrd={mode} cosubnode={int(substrate)} nover=1e17 loverld=5e-7 lovers=3e-7 coovlp=0 coadov=0 rsh=10 coisti=0 coisub=0 coiigs=0 cogidl=0 conqs=0 {family_options} {CARDS[config]}"
            if edge:
                model += " nsubsub=0"
            deck = [
                "* wrapper title",
                "* conventional series circuit",
                f".model active {model}",
                f".temp {temp}",
                ".options reltol=1e-9 abstol=1e-16 vntol=1e-11 gmin=1e-16",
            ]
            write_prime_series_rows(
                f,
                deck,
                rows,
                (family, mode, polarity, temp),
                polarity,
                config,
                tmp,
                substrate=substrate,
                extra_instance=" ldrift1=1.2e-6 ldrift2=1.5e-6 ldrift1s=0.8e-6 ldrift2s=1.1e-6",
            )


if __name__ == "__main__":
    main()
