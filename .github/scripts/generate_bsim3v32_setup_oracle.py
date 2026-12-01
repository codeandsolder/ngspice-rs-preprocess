"""Native ngspice 47: all density given-bit combinations, nominal temperature changes.

One model has two occurrences. Geometry isolates each capacitance density:
the first has bottom area and no sidewall; the second has no area and
perimeter exceeding the gate width. A third has gate-only perimeter.
"""

import itertools
import re
import subprocess
import sys
import tempfile
from pathlib import Path

REVISIONS = ("3.2", "3.2.2", "3.2.3", "3.2.4")
NAMES = ("@m1[capbd]", "@m2[capbd]", "@m3[capbd]")
# Actual setup events, including reset of circuit nominal when omitted.
EVENTS = ((27, 27), (77, 27), (77, 27), (27, 27), (77, 42), (77, 42), (27, 42))


def generate(binary: str, root: Path) -> None:
    print("# native ngspice 47, accepted setup then temperature events")
    print("# revision given_mask explicit_tnom step temp tnom bottom mixed gate")
    for revision, mask, explicit_tnom in itertools.product(REVISIONS, range(8), (0, 1)):
        setters = " ".join(
            field
            for bit, field in enumerate(("cj=1m", "cjsw=2e-10", "cjswg=3e-10"))
            if mask & (1 << bit)
        )
        if explicit_tnom:
            setters += " tnom=27"
        deck = f"""Native BSIM3 setup
vd d 0 0.1
vg g 0 1.5
m1 d g 0 0 mm l=5u w=5u ad=10p as=10p pd=0 ps=0 nrd=0 nrs=0
m2 d g 0 0 mm l=5u w=5u ad=0 as=0 pd=12u ps=12u nrd=0 nrs=0
m3 d g 0 0 mm l=5u w=5u ad=0 as=0 pd=3u ps=3u nrd=0 nrs=0
.model mm nmos level=8 version={revision} {setters} tcj=0.001 tcjsw=0.002 tcjswg=0.003
.options temp=27 tnom=27
.control
set num_threads=1
set numdgt=17
"""
        for temp, nominal in EVENTS:
            deck += (
                f"set temp={temp}\noption tnom={nominal}\nop\nprint {' '.join(NAMES)}\n"
            )
        deck += "quit\n.endc\n.end\n"
        (root / "reference.cir").write_text(deck)
        run = subprocess.run(
            [binary, "-b", "-n", "reference.cir"],
            cwd=root,
            capture_output=True,
            text=True,
            check=True,
            timeout=30,
        )
        columns = [
            [
                float(v)
                for v in re.findall(
                    rf"^{re.escape(name)}\s*=\s*(\S+)", run.stdout, re.MULTILINE
                )
            ]
            for name in NAMES
        ]
        assert all(len(column) == len(EVENTS) for column in columns), (
            revision,
            mask,
            run.stdout,
            run.stderr,
        )
        for step, ((temp, nominal), values) in enumerate(
            zip(EVENTS, zip(*columns, strict=True), strict=True)
        ):
            print(
                revision,
                mask,
                explicit_tnom,
                step,
                temp,
                nominal,
                *(f"{value:.17g}" for value in values),
            )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="native-bsim3-setup-") as directory:
        generate(sys.argv[1], Path(directory))
