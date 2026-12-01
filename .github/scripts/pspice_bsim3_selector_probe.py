"""Diagnostic of native and ngspice PSpice-compatible dispatch, not Cadence reference."""

import itertools
import math
import re
import subprocess
import tempfile
from pathlib import Path

SELECTORS = (
    None,
    "3.2",
    "3.20",
    "3.21",
    "3.22",
    "3.23",
    "3.24",
    "3.2.0",
    "3.2.1",
    "3.2.2",
    "3.2.3",
    "3.2.4",
    "3.3",
)
NAMES = ("id", "gm", "gds", "gmbs", "capbd")


def deck(level: int, version: str | None) -> str:
    selector = f" version={version}" if version is not None else ""
    return (
        f"""BSIM3 selector characterization
Vd d 0 0.1
Vg g 0 0.8
Vb b 0 -0.2
M1 d g 0 b mm l=1u w=5u ad=10p as=10p pd=12u ps=12u nrd=0 nrs=0 m=2
.model mm nmos level={level}{selector} vth0=.6 k1=.5 k2=-.02 tox=8n capmod=3 mobmod=1 rdsw=150 cj=1m cjsw=2e-10 cjswg=3e-10 tcj=.001 tcjsw=.002 tcjswg=.003 noimod=4 kf=1e-25
.options temp=27 tnom=27 bypass=0 reltol=1e-10 abstol=1e-15 vntol=1e-12
.control
set numdgt=17
set num_threads=1
"""
        + "".join(
            f"set temp={t}\nop\nprint " + " ".join(f"@m1[{n}]" for n in NAMES) + "\n"
            for t in (27, 77, 77, 27)
        )
        + "showmod m1\nquit\n.endc\n.end\n"
    )


def sample(
    root: Path, mode: str, level: int, version: str | None
) -> tuple[list[float] | None, str]:
    (root / "probe.cir").write_text(deck(level, version))
    (root / ".spiceinit").write_text("set ngbehavior=psa\n" if mode == "psa" else "")
    result = subprocess.run(
        ["ngspice", *(["-n"] if mode == "native" else []), "-b", "probe.cir"],
        cwd=root,
        text=True,
        capture_output=True,
        timeout=30,
        check=False,
    )
    text = result.stdout + result.stderr
    if result.returncode or text.count("No. of Data Rows : 1") != 4:
        return None, text
    values = []
    for name in NAMES:
        matches = re.findall(
            rf"^@m1\[{name}\]\s*=\s*(\S+)", result.stdout, re.MULTILINE
        )
        if len(matches) != 4:
            return None, text
        values.extend(map(float, matches))
    return values, text


def same(a: list[float], b: list[float]) -> bool:
    return all(
        math.isclose(x, y, rel_tol=1e-9, abs_tol=1e-22)
        for x, y in zip(a, b, strict=True)
    )


with tempfile.TemporaryDirectory(prefix="pspice-bsim3-selector-") as tmp:
    root = Path(tmp)
    references = {}
    for version in ("3.2", "3.2.2", "3.2.3", "3.2.4", "3.3"):
        v, log = sample(root, "native", 8, version)
        assert v is not None, log
        references[version] = v
        print(
            "native",
            version,
            "capbd",
            *[f"{x:.14e}" for x in v[-4:]],
            "gm",
            f"{v[4]:.14e}",
        )
    for level, version in itertools.product((6, 7), SELECTORS):
        v, log = sample(root, "psa", level, version)
        matches = (
            [] if v is None else [rev for rev, r in references.items() if same(v, r)]
        )
        print(
            "psa",
            level,
            version or "omitted",
            ",".join(matches) or ("ERROR" if v is None else "distinct"),
            *([] if v is None else [f"{x:.14e}" for x in v[-4:]]),
        )
