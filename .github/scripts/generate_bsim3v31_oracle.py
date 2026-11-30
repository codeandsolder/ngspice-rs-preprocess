"""Generate BSIM3 v3.1 model/size witnesses using the native C47 references.

Usage: uv run --no-project python .github/scripts/generate_bsim3v31_oracle.py
       /path/to/ngspice /path/to/bsim3v31-oracle

The standalone oracle is compiled from the unmodified ngspice b3v1
setup, parameter, check and temperature functions; see the fixture README.
"""
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
CRATE = ROOT / "crates/model-compact-intrinsic"
DEST = CRATE / "tests/fixtures/bsim3v31"

MODEL_CASES = [
    ("default-n", "nmos", "1", "1.5", "", 27),
    ("default-p", "pmos", "-1", "-1.5", "", 27),
    (
        "explicit-n", "nmos", "0.1", "1.2",
        "tox=9n mobmod=3 capmod=1 tnom=55 drout=.8 lint=2n wint=5n "
        "dlc=10n cgsl=1e-10 cjsw=8e-10 pbsw=.9 mjsw=.4 nch=2e23 "
        "ngate=5e25 lnch=3e20 lngate=4e23 vth0=.6 vtho=.65", 45,
    ),
    (
        "explicit-p", "pmos", "-.1", "-1.2",
        "tox=12n mobmod=2 capmod=0 tnom=10 drout=.4 lint=1n wint=3n "
        "dwc=10n cgdo=2e-10 cf=7e-11", 85,
    ),
]

# Deliberately separate geometry/temperature cases from the model-only
# cards. Check actual HDIF/explicit-zero and binned thermal coefficients.
SIZE_CASES = [
    ("defaults", 300.15, "nmos=1", ""),
    ("hdif-zero", 300.15, "pmos=1 hdif=0", "l=1e-6 w=2e-6 ad=0 ps=0"),
    ("diffusion", 350.15, "nmos=1 hdif=3e-7 rsh=100", "l=7e-7 w=3e-6 m=2 ad=1e-12 ps=4e-6 nrd=0 nrs=2"),
    ("micron-bins", 375.15,
     "nmos=1 tox=9e-9 mobmod=3 tnom=40 lint=2e-8 wint=1e-8 dlc=1e-8 dwc=4e-8 "
     "ll=2e-15 lw=3e-15 lwl=1e-21 wl=4e-15 ww=5e-15 wwl=1e-21 "
     "lua1=2e-9 wub1=-1e-18 puc1=-.003 lu0=.01 wu0=.004 pu0=.002 "
     "lclc=2e-8 wcle=.02 lvsat=2000 wat=2000 rdsw=50 prt=10 lwr=.1",
     "l=1e-6 w=2e-6"),
    ("si-bins", 260.15,
     "pmos=1 binunit=2 tnom=15 lln=.9 lwn=1.1 wln=1.2 wwn=.8 "
     "ll=1e-15 lw=1e-15 wl=1e-15 ww=1e-15 "
     "lua1=2e-15 wub1=-1e-24 puc1=-3e-24 lu0=1e-8 wu0=2e-9 pu0=2e-15 "
     "lclc=1e-14 wcle=2e-8 lvsat=.001 rdsw=80 prt=5",
     "l=1.2e-6 w=4e-6 nrd=3 nrs=4"),
    ("mobility-units", 320.15, "nmos=1 u0=650 lu0=50 dlc=1e-7", "l=8e-7 w=1.5e-6"),
]


def native_model(ngspice: str, directory: Path) -> None:
    source = (CRATE / "src/catalog/legacy_bsim.rs").read_text()
    section = source.split("pub const BSIM3_V1_MODEL:")[1].split("];")[0]
    names = [name for name, kind in re.findall(
        r'spec!\("([^"]+)", \d+, (\w+)\)', section
    ) if kind in ("Real", "Integer")]
    for label, polarity, vd, vg, fields, temp in MODEL_CASES:
        deck = directory / (label + ".cir")
        deck.write_text(
            f"BSIM3v31 defaults\nVd d 0 {vd}\nVg g 0 {vg}\n"
            f"M1 d g 0 0 n L=1u W=2u AD=2p AS=2p PD=6u PS=6u\n"
            f".model n {polarity} level=49 version=3.1 {fields}\n.temp {temp}\n"
            ".control\nset numdgt=17\nop\n"
            + "\n".join(f"print @n[{name}]" for name in names)
            + "\nquit\n.endc\n.end\n"
        )
        result = subprocess.run(
            [ngspice, "-b", str(deck)], cwd=directory, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, text=True, check=True,
        )
        found = dict(re.findall(r"^@n\[([^]]+)\] =\s*(\S+)", result.stdout, re.M))
        assert set(names) - set(found) == {"hdif"}, (label, set(names) - set(found))
        (DEST / (label + ".tsv")).write_text(
            "".join(f"{name}\t{found[name]}\n" for name in names if name in found)
        )


def native_sizes(oracle: str, directory: Path) -> None:
    lines = []
    for label, kelvin, model, instance in SIZE_CASES:
        fields = [
            (scope, *field.split("=")) for scope, text in [("m", model), ("i", instance)]
            for field in text.split()
        ]
        lines.append(f"case {label} {kelvin}\n")
        inputs = "".join(" ".join(field) + "\n" for field in fields)
        lines.append(inputs)
        result = subprocess.run(
            [oracle, str(kelvin)], input=inputs, cwd=directory, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, text=True, check=True,
        )
        for name, value in re.findall(r"^(\w+)\t(\S+)$", result.stdout, re.M):
            lines.append(f"v {name} {value}\n")
        lines.append("end\n")
    (DEST / "sizes.txt").write_text("".join(lines))


if __name__ == "__main__":
    ngspice, oracle = (str(Path(arg).resolve()) for arg in sys.argv[1:])
    DEST.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="bsim3v31-oracle-") as directory:
        native_model(ngspice, Path(directory))
        native_sizes(oracle, Path(directory))
