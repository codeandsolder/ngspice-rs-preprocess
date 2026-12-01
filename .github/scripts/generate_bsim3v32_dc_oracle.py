"""Generate independent native ngspice-47 BSIM3 v3.2 intrinsic DC witnesses.

Usage: uv run --no-project python generate_bsim3v32_dc_oracle.py /path/to/ngspice
Outputs deterministic rows; independent devices share a native model.
"""

import itertools
import sys
import tempfile
from pathlib import Path

from generate_bsim3v33_oracle import run_deck

REVISIONS = ("3.2", "3.2.2", "3.2.3", "3.2.4")
BIASES = tuple(
    (vd, vg, min(vd, 0.0) - 0.2)
    for vd, vg in itertools.product((-0.8, 0.0, 0.05, 0.9), (0.25, 0.7, 1.5))
)
CASES = (
    (1e-6, 5e-6, 1.0, 1, 0.0, 0.0, 0.0),
    (0.6e-6, 2e-6, 1.2, 2, 150.0, 1e-8, 0.02),
    (2e-6, 8e-6, 0.8, 3, 80.0, 2e-8, -0.02),
)
ASKS = ("id", "gm", "gds", "gmbs", "vth", "vdsat", "ibd", "ibs", "gbd", "gbs")


def main(binary: str, directory: Path) -> None:
    print(
        "# ngspice 47 native intrinsic DC, terminal currents in physical D G S B order"
    )
    print(
        "# revision sign temperature case normalized_vds vgs vbs id gm gds gmbs von vdsat ibd ibs gbd gbs iD iG iS iB length"
    )
    for revision, sign, temp, case_index in itertools.product(
        REVISIONS, (1, -1), (27, 85), range(len(CASES))
    ):
        length, width, lmlt, mobility, rdsw, lint, shift = CASES[case_index]
        family = "nmos" if sign == 1 else "pmos"
        lines = ["BSIM3 v3.2 intrinsic DC witnesses"]
        for index, (vd, vg, vb) in enumerate(BIASES):
            lines.extend(
                f"v{node}{index} {node}{index} 0 {sign * value:.17g}"
                for node, value in zip("dgsb", (vd, vg, 0.0, vb), strict=True)
            )
            lines.append(
                f"m{index} d{index} g{index} s{index} b{index} mm "
                f"l={length:.17g} w={width:.17g} ad=2p as=3p pd=7u ps=9u "
                f"nrd=0 nrs=0 m=2 delvto={shift * sign:.17g} mulu0=0.9"
            )
        lines += [
            (
                f".model mm {family} level=8 version={revision} vth0={sign * 0.6} "
                f"k1=0.5 k2=-0.02 tox=8n mobmod={mobility} rdsw={rdsw} "
                f"lmlt={lmlt} lint={lint:.17g} wint=10n dlc=20n dwc=15n "
                "lvth0=0.03 wvth0=-0.02 pvth0=0.004 alpha0=1e-8 beta0=0.1 "
                "js=1e-4 jsw=2e-9 ijth=1e-5"
            ),
            (
                f".options temp={temp} tnom=27 bypass=0 reltol=1e-10 "
                "abstol=1e-15 vntol=1e-12 gmin=1e-12"
            ),
            ".control",
            "set numdgt=17",
            "set num_threads=1",
            "op",
        ]
        names = []
        for index in range(len(BIASES)):
            pairs = [(f"x{index}_{ask}", f"@m{index}[{ask}]") for ask in ASKS]
            pairs += [(f"x{index}_i{node}", f"-i(v{node}{index})") for node in "dgsb"]
            pairs.append((f"x{index}_l", f"@m{index}[l]"))
            for name, expr in pairs:
                lines.append(f"let {name}={expr}")
                names.append(name)
            lines.append("print " + " ".join(name for name, _ in pairs))
        outputs = run_deck(binary, directory, "\n".join(lines) + "\n", names)
        size = len(ASKS) + 5
        for index, bias in enumerate(BIASES):
            values = outputs[index * size : (index + 1) * size]
            print(
                revision,
                sign,
                temp,
                case_index,
                *(f"{v:.17g}" for v in (*bias, *values)),
            )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="bsim3v32-oracle-") as temp_dir:
        main(sys.argv[1], Path(temp_dir))
