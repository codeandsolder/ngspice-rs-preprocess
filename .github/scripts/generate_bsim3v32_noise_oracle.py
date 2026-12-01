"""Independent ngspice-47 full-device BSIM3 v3.2 noise witnesses.

Usage: uv run --no-project python generate_bsim3v32_noise_oracle.py /path/to/ngspice
"""

import itertools
import sys
import tempfile
from pathlib import Path

from generate_bsim3v32_dc_oracle import REVISIONS
from generate_bsim3v33_oracle import ChargeCase, deck_prefix, run_deck


def main(binary: str, directory: Path, nqs: bool) -> None:
    print("# ngspice 47 unit current-sense transfer channel and flicker spectra")
    print(
        "# revision sign temperature capmod noimod frequency normalized_vds vgs vbs channel flicker"
    )
    biases = ((0.05, 0.7), (-0.05, 0.7), (0.8, 1.8), (-0.8, 1.8))
    for revision, capmod, mode, sign, temp, (vd, vg), frequency in itertools.product(
        REVISIONS, range(4), range(1, 5), (1, -1), (27, 85), biases, (100, 1000)
    ):
        vb = min(vd, 0.0) - 0.35
        case = ChargeCase(capmod=capmod, drain_overlap=2e-10, source_overlap=1e-10)
        deck = deck_prefix(
            sign, temp, (0, 0), [sign * v for v in (vd, vg, 0.0, vb)], 0, case
        )
        deck = deck.replace("version=3.3.0", f"version={revision}").replace(
            "noimod=1", f"noimod={mode}"
        )
        if nqs:
            deck = deck.replace("noimod=", "nqsmod=1 noimod=")
        deck = deck.replace(".control", "hout out 0 vd 1\n.control")
        names = ["onoise.m1.id", "onoise.m1.1overf"]
        deck += f"set sqrnoise\nnoise v(out) vd lin 1 {frequency} {frequency} 1\nsetplot noise1\nprint {' '.join(names)}\n"
        values = run_deck(binary, directory, deck, names)
        print(
            revision,
            sign,
            temp,
            capmod,
            mode,
            frequency,
            *(f"{v:.17g}" for v in (vd, vg, vb, *values)),
        )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="bsim3v32-noise-") as temp_dir:
        main(sys.argv[1], Path(temp_dir), "--nqs" in sys.argv[2:])
