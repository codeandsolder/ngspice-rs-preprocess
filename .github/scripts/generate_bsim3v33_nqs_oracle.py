"""Generate independent ngspice-47 BSIM3 NQS four-terminal AC witnesses.

Usage: uv run --no-project python generate_bsim3v33_nqs_oracle.py /path/to/ngspice
"""

import itertools
import math
import sys
import tempfile
from pathlib import Path

from generate_bsim3v33_oracle import (
    TERMINALS,
    ChargeCase,
    capacitance_reference,
    deck_prefix,
    reference,
    run_deck,
)


def correction_rows(binary: str, directory: Path) -> None:
    """Independent charge Jacobians and relaxation extracted from C output."""
    print(
        "# sign temp_C D G S B excitation rate_per_s physical_drain_fraction gmbs_S dC_D dC_G dC_S dC_B"
    )
    omega = math.tau * 1e9
    for sign, drain in itertools.product((1, -1), (0.8, -0.8)):
        volts = [sign * value for value in (drain, 1.8, 0.0, min(drain, 0.0) - 0.35)]
        base = reference(binary, directory, sign, 27, (0, 0), drain, 0, volts)
        cv = capacitance_reference(binary, directory, base)
        # At a gate excitation the real and imaginary charge-node response
        # independently identify the native relaxation pole. The drain
        # fraction follows from the real relaxation currents, subtracting
        # the same-frequency static channel response of the QS device.
        prefix = deck_prefix(sign, 27, (0, 0), volts, 1)
        common = "ac lin 1 1e9 1e9\nlet idr=real(i(vd))\nlet igr=real(i(vg))\n"
        qs_drain, _ = run_deck(
            binary, directory, prefix + common + "print idr igr\n", ["idr", "igr"]
        )
        nqs_prefix = prefix.replace("noimod=1", "noimod=1 nqsmod=1 acnqsmod=0")
        nqs = (
            common
            + "let zr=real(v(m1#charge))\nlet zi=imag(v(m1#charge))\nprint idr igr zr zi\n"
        )
        nd, ng, zr, zi = run_deck(
            binary, directory, nqs_prefix + nqs, ["idr", "igr", "zr", "zi"]
        )
        rate = omega * zi / zr
        drain_fraction = -(nd - qs_drain) / ng
        assert math.isfinite(rate) and rate > 0
        (gmbs,) = run_deck(
            binary, directory, prefix + "op\nlet gmb=@m1[gmbs]\nprint gmb\n", ["gmb"]
        )
        for column in range(4):
            delta = [
                cv[24 + 4 * row + column] - cv[8 + 4 * row + column] for row in range(4)
            ]
            print(
                " ".join(
                    f"{v:.17g}"
                    for v in (
                        sign,
                        27,
                        *volts,
                        column,
                        rate,
                        drain_fraction,
                        gmbs,
                        *delta,
                    )
                )
            )


def transient_rows(binary: str, directory: Path) -> None:
    print(
        "# capmod xpart acnqsmod polarity temperature_C time_s D G S B dD/dt dG/dt dS/dt dB/dt qnode Ivd Ivg Ivs Ivb"
    )
    for capmod, xpart, sign, temp, direction in itertools.product(
        range(4), (0.0, 0.5, 1.0), (1, -1), (0, 85), (1, -1)
    ):
        acnqs = int(temp == 85)
        start = [sign * v for v in (0.1 * direction, 0.7, 0.0, -0.5)]
        end = [
            sign * v
            for v in (0.8 * direction, 1.8, 0.0, min(0.0, 0.8 * direction) - 0.3)
        ]
        rates = [
            (stop - initial) / 1e-9 for initial, stop in zip(start, end, strict=True)
        ]
        deck = deck_prefix(
            sign, temp, (0, 0), start, 0, ChargeCase(capmod=capmod, xpart=xpart)
        )
        deck = deck.replace("noimod=1", f"noimod=1 nqsmod=1 acnqsmod={acnqs}")
        for index, (node, initial, stop) in enumerate(
            zip(TERMINALS, start, end, strict=True)
        ):
            deck = deck.replace(
                f"v{node} {node} 0 dc {initial:.17g} ac {int(index == 0)}",
                f"v{node} {node} 0 pwl(0 {initial:.17g} 1n {stop:.17g} 2n {stop:.17g})",
            )
        deck += "set wr_singlescale\nset wr_vecnames\ntran 0.1p 1.1n 0 0.1p\nwrdata nqs-tran.tsv v(d) v(g) v(s) v(b) v(m1#charge) i(vd) i(vg) i(vs) i(vb)\n"
        run_deck(binary, directory, deck, [])
        rows = [
            [float(v) for v in line.split()]
            for line in (directory / "nqs-tran.tsv").read_text().splitlines()[1:]
        ]
        for fraction in (0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9):
            row = min(rows, key=lambda row: abs(row[0] - fraction * 1e-9))
            print(
                " ".join(
                    f"{v:.17g}"
                    for v in (
                        capmod,
                        xpart,
                        acnqs,
                        sign,
                        temp,
                        *row[:5],
                        *rates,
                        *row[5:],
                    )
                )
            )


def main() -> None:
    if len(sys.argv) == 3 and sys.argv[2] == "--transient":
        with tempfile.TemporaryDirectory(prefix="bsim3v33-nqs-transient-") as work:
            transient_rows(sys.argv[1], Path(work))
        return
    if len(sys.argv) == 3 and sys.argv[2] == "--correction":
        with tempfile.TemporaryDirectory(prefix="bsim3v33-nqs-correction-") as work:
            correction_rows(sys.argv[1], Path(work))
        return
    print(
        "# ngspice 47: nqsmod acnqsmod polarity temperature_C D G S B excitation frequency_Hz"
    )
    print("# followed by complex supply AC currents D G S B (real imag)")
    with tempfile.TemporaryDirectory(prefix="bsim3v33-nqs-oracle-") as work:
        for nqs, acnqs, sign, drain, excited, frequency in itertools.product(
            (0, 1), (0, 1), (1, -1), (0.8, -0.8), range(4), (1e6, 1e9, 1e12)
        ):
            volts = [
                sign * value for value in (drain, 1.8, 0.0, min(drain, 0.0) - 0.35)
            ]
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
            print(
                " ".join(
                    f"{value:.17g}"
                    for value in (
                        nqs,
                        acnqs,
                        sign,
                        27,
                        *volts,
                        excited,
                        frequency,
                        *values,
                    )
                )
            )


if __name__ == "__main__":
    main()
