"""Generate independent ngspice-47 BSIM3 NQS four-terminal AC witnesses.

Usage: uv run --no-project python generate_bsim3v33_nqs_oracle.py /path/to/ngspice
"""

import itertools
import sys
import tempfile
from pathlib import Path

from generate_bsim3v33_oracle import TERMINALS, deck_prefix, run_deck


def main() -> None:
    print("# ngspice 47: nqsmod acnqsmod polarity temperature_C D G S B excitation frequency_Hz")
    print("# followed by complex supply AC currents D G S B (real imag)")
    with tempfile.TemporaryDirectory(prefix="bsim3v33-nqs-oracle-") as work:
        for nqs, acnqs, sign, drain, excited, frequency in itertools.product(
            (0, 1), (0, 1), (1, -1), (0.8, -0.8), range(4), (1e6, 1e9, 1e12)
        ):
            volts = [sign * value for value in (drain, 1.8, 0.0, min(drain, 0.0) - 0.35)]
            deck = deck_prefix(sign, 27, (0, 0), volts, excited)
            deck = deck.replace("noimod=1", f"noimod=1 nqsmod={nqs} acnqsmod={acnqs}")
            names = [f"ac_{node}_{part}" for node in TERMINALS for part in ("r", "i")]
            assignments = "\n".join(
                f"let ac_{node}_{part}={function}(i(v{node}))"
                for node in TERMINALS
                for part, function in (("r", "real"), ("i", "imag"))
            )
            deck += f"ac lin 1 {frequency:.17g} {frequency:.17g}\n{assignments}\nprint {' '.join(names)}\n"
            values = run_deck(sys.argv[1], Path(work), deck, names)
            print(" ".join(f"{value:.17g}" for value in (nqs, acnqs, sign, 27, *volts, excited, frequency, *values)))


if __name__ == "__main__":
    main()
