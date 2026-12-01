"""Generate native ngspice-47 ACM junction witnesses, including mixed presence."""

import itertools
import sys
import tempfile
from pathlib import Path

from generate_bsim3v32_dc_oracle import REVISIONS
from generate_bsim3v33_oracle import run_deck

# Model mode and CALCACM; 12 explicitly needs both branches.
MODES = ((0, 0), (1, 0), (2, 0), (3, 0), (11, 0), (12, 0), (12, 1), (13, 0))
GEOMETRIES = (
    "",
    "ad=12p ps=4u nrs=3",
    "ad=0 as=0 pd=0 ps=0 nrd=0 nrs=0",
    "ad=4p as=15p pd=3u ps=20u nrd=2 nrs=4",
)
BIASES = (-0.5, 0.0, 0.3, 0.6)
ASKS = ("capbd", "capbs", "ibd", "ibs", "gbd", "gbs", "vbs", "vds")
MODEL = (
    "wmlt=0.8 xw=1u hdif=2u ld=0.2u ldif=0.5u rsh=45 rd=90 rs=70 rdc=3 rsc=4 "
    "cj=0.001 cjsw=2e-10 cjswg=3e-10 js=0.1 jsw=2e-8 pb=0.9 pbsw=0.8 pbswg=0.7 "
    "mj=0.5 mjsw=0.3 mjswg=0.2 nj=1.2 xti=3 tcj=0.001 tcjsw=0.002 tcjswg=0.003 "
    "tpb=0.001 tpbsw=0.0015 tpbswg=0.002"
)


def generate(binary: str, directory: Path) -> None:
    print(
        "# native ngspice 47 ACM geometry and physical junction outputs; external D/S grounded"
    )
    print(
        "# revision sign temp acm calcacm ijth geo geometry vbody capbd capbs ibd ibs gbd gbs vbs vds id is"
    )
    for revision, sign, temp, (acm, calc), ijth in itertools.product(
        REVISIONS, (1, -1), (27, 85), MODES, (0.0, 1e-5)
    ):
        family = "nmos" if sign == 1 else "pmos"
        lines = ["BSIM3 v3.2 ACM independent witness"]
        cases = tuple(itertools.product(range(4), range(len(GEOMETRIES)), BIASES))
        for i, (geo, geometry, bias) in enumerate(cases):
            lines.extend(
                (
                    f"vd{i} d{i} 0 0",
                    f"vg{i} g{i} 0 {-0.6 * sign}",
                    f"vs{i} s{i} 0 0",
                    f"vb{i} b{i} 0 {bias * sign:.17g}",
                    f"m{i} d{i} g{i} s{i} b{i} mm l=2u w=10u m=2 geo={geo} {GEOMETRIES[geometry]}",
                )
            )
        lines.extend(
            (
                f".model mm {family} level=8 version={revision} acm={acm} calcacm={calc} ijth={ijth:.17g} {MODEL}",
                f".options temp={temp} tnom=27 bypass=0 gmin=1e-12 reltol=1e-10 abstol=1e-20 vntol=1e-12",
                ".control",
                "set numdgt=17",
                "set num_threads=1",
                "op",
            )
        )
        names = []
        for i in range(len(cases)):
            pairs = [(f"x{i}_{ask}", f"@m{i}[{ask}]") for ask in ASKS]
            pairs.extend((f"x{i}_i{node}", f"i(v{node}{i})") for node in "ds")
            for name, expr in pairs:
                lines.append(f"let {name}={expr}")
                names.append(name)
            lines.append("print " + " ".join(name for name, _ in pairs))
        values = iter(run_deck(binary, directory, "\n".join(lines) + "\n", names))
        for geo, geometry, bias in cases:
            result = [next(values) for _ in range(10)]
            print(
                revision,
                sign,
                temp,
                acm,
                calc,
                ijth,
                geo,
                geometry,
                *(f"{v:.17g}" for v in (bias, *result)),
            )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="bsim3v32-acm-") as directory:
        generate(sys.argv[1], Path(directory))
