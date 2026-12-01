"""Generate BSIM3 v3.1 model/size witnesses using the native C47 references.

Usage: uv run --no-project python .github/scripts/generate_bsim3v31_oracle.py
       /path/to/ngspice /path/to/bsim3v31-oracle /path/to/bsim3v31-stable-oracle

The standalone oracle is compiled from the unmodified ngspice b3v1
setup, parameter, check and temperature functions; see the fixture README.
"""

import re
import subprocess
import sys
import tempfile
from collections.abc import Sequence
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRATE = ROOT / "crates/model-compact-intrinsic"
DEST = CRATE / "tests/fixtures/bsim3v31"

MODEL_CASES = [
    ("default-n", "nmos", "1", "1.5", "", 27),
    ("default-p", "pmos", "-1", "-1.5", "", 27),
    (
        "explicit-n",
        "nmos",
        "0.1",
        "1.2",
        (
            "tox=9n mobmod=3 capmod=1 tnom=55 drout=.8 lint=2n wint=5n "
            "dlc=10n cgsl=1e-10 cjsw=8e-10 pbsw=.9 mjsw=.4 nch=2e23 "
            "ngate=5e25 lnch=3e20 lngate=4e23 vth0=.6 vtho=.65"
        ),
        45,
    ),
    (
        "explicit-p",
        "pmos",
        "-.1",
        "-1.2",
        (
            "tox=12n mobmod=2 capmod=0 tnom=10 drout=.4 lint=1n wint=3n "
            "dwc=10n cgdo=2e-10 cf=7e-11"
        ),
        85,
    ),
]

# Deliberately separate geometry/temperature cases from the model-only
# cards. Check actual HDIF/explicit-zero and binned thermal coefficients.
SIZE_CASES = [
    ("defaults", 300.15, "nmos=1", ""),
    ("hdif-zero", 300.15, "pmos=1 hdif=0", "l=1e-6 w=2e-6 ad=0 ps=0"),
    (
        "diffusion",
        350.15,
        "nmos=1 hdif=3e-7 rsh=100",
        "l=7e-7 w=3e-6 m=2 ad=1e-12 ps=4e-6 nrd=0 nrs=2",
    ),
    (
        "micron-bins",
        375.15,
        (
            "nmos=1 tox=9e-9 mobmod=3 tnom=40 lint=2e-8 wint=1e-8 dlc=1e-8 dwc=4e-8 "
            "ll=2e-15 lw=3e-15 lwl=1e-21 wl=4e-15 ww=5e-15 wwl=1e-21 "
            "lua1=2e-9 wub1=-1e-18 puc1=-.003 lu0=.01 wu0=.004 pu0=.002 "
            "lclc=2e-8 wcle=.02 lvsat=2000 wat=2000 rdsw=50 prt=10 lwr=.1"
        ),
        "l=1e-6 w=2e-6",
    ),
    (
        "si-bins",
        260.15,
        (
            "pmos=1 binunit=2 tnom=15 lln=.9 lwn=1.1 wln=1.2 wwn=.8 "
            "ll=1e-15 lw=1e-15 wl=1e-15 ww=1e-15 "
            "lua1=2e-15 wub1=-1e-24 puc1=-3e-24 lu0=1e-8 wu0=2e-9 pu0=2e-15 "
            "lclc=1e-14 wcle=2e-8 lvsat=.001 rdsw=80 prt=5"
        ),
        "l=1.2e-6 w=4e-6 nrd=3 nrs=4",
    ),
    ("mobility-units", 320.15, "nmos=1 u0=650 lu0=50 dlc=1e-7", "l=8e-7 w=1.5e-6"),
]


CHECK_CASES = [
    *SIZE_CASES,
    (
        "a2-upper",
        325.15,
        "nmos=1 paramchk=1 a2=2 a1=.2 rdsw=-10 cgso=-1e-10 cgdo=-2e-10 cgbo=-3e-10 k1=.6 vbm=-4 gamma1=.45 nsub=3e16 js=4e-4 jsw=2e-9 pb=.03 pbsw=.05 pbswg=.09",
        "l=1e-6 w=2e-6 pd=1e-6 ps=0",
    ),
    (
        "a2-lower",
        280.15,
        "pmos=1 paramchk=1 a2=.003 a1=.1 rdsw=.0001 k2=-.03 vth0=-.6 lvth0=-.1 rsh=20 cjsw=0 cjswg=0 js=-1e-4 jsw=-1e-9",
        "l=8e-7 w=2e-6 nrd=2 nrs=4 pd=0 ps=0",
    ),
    (
        "doping-derived",
        340.15,
        "nmos=1 gamma1=.65 gamma2=.3 vbx=.1 vbm=2 nsub=4e16 tox=1e-8 js=2e-4 jsw=4e-10 tnom=55 nj=1.3 xti=2.2",
        "l=3e-7 w=1e-6",
    ),
    (
        "explicit-no-check",
        300.15,
        "pmos=1 paramchk=0 a2=2 a1=.1 rdsw=-1 cgdo=-2e-10 vth0=-.5",
        "l=1e-6 w=2e-6",
    ),
]

FATAL_CASES = [
    ("zero-tox", "tox=0"),
    ("zero-nch", "nch=0"),
    ("negative-dvt1", "dvt1=-1"),
    ("negative-dsub", "dsub=-1"),
    ("negative-delta", "delta=-1"),
    ("negative-clc", "clc=-1e-7"),
    ("zero-u0", "u0=0"),
    ("zero-vsat", "vsat=0"),
    ("zero-pclm", "pclm=0"),
    ("negative-drout", "drout=-1"),
]


JUNCTION_CASES = [
    (
        "asymmetric-n",
        300.15,
        "nmos=1 js=2e-4 jsw=3e-9 cj=6e-4 cjsw=4e-10 cjswg=9e-10 pb=.8 pbsw=.7 pbswg=.9 mj=.45 mjsw=.31 mjswg=.2",
        "l=1e-6 w=2e-6 ad=1e-12 as=3e-12 pd=5e-6 ps=9e-6",
    ),
    (
        "hot-p",
        375.15,
        (
            "pmos=1 js=2e-4 jsw=1e-9 nj=1.6 xti=2.1 tnom=55 "
            "cj=9e-4 cjsw=3e-10 cjswg=8e-10 pb=.03 pbsw=.05 pbswg=.09 mj=.4 mjsw=.3 mjswg=.6"
        ),
        "l=6e-7 w=3e-6 ad=5e-12 as=1e-12 pd=9e-6 ps=2e-6 m=3",
    ),
    (
        "cold-n",
        240.15,
        (
            "nmos=1 js=1e-3 jsw=8e-9 tnom=27 nj=1.2 xti=3.5 wint=1e-7 "
            "cj=8e-4 cjsw=1e-9 cjswg=2e-10 pb=.6 pbsw=.8 pbswg=1.2 mj=.25 mjsw=.2 mjswg=.35"
        ),
        "l=8e-7 w=4e-6 ad=3e-12 as=6e-12 pd=7e-6 ps=8e-6",
    ),
    ("zero-geometry", 300.15, "nmos=1 cjsw=0 cjswg=0 js=0 jsw=0", "l=1e-6 w=2e-6"),
    (
        "zero-weighted",
        320.15,
        "pmos=1 js=0 jsw=0",
        "l=1e-6 w=2e-6 ad=2e-12 as=3e-12 pd=3e-6 ps=5e-6",
    ),
    (
        "edge-only",
        330.15,
        "nmos=1 cj=0 cjsw=0 cjswg=5e-10 js=0 jsw=8e-9",
        "l=9e-7 w=3e-6 ad=0 as=0 pd=1e-6 ps=8e-6",
    ),
    (
        "hdif",
        355.15,
        "pmos=1 hdif=3e-7 js=4e-4 jsw=3e-9 cj=1e-3",
        "l=1e-6 w=4e-6 pd=8e-6 as=2e-12",
    ),
    (
        "negative-density",
        280.15,
        "nmos=1 js=-1e-4 jsw=-1e-9",
        "l=1e-6 w=2e-6 ad=1e-12 as=2e-12 pd=4e-6 ps=5e-6",
    ),
]

# Independent drain/source biases, including exact forward knees and
# opposite polarities of VDS. All biases are normalized to device polarity.
JUNCTION_BIASES = [
    (-3.0, -1.0),
    (-0.5, -0.8),
    (-1e-8, 1e-8),
    (0.0, 0.0),
    (1e-8, -1e-8),
    (0.1, -0.2),
    (-0.2, 0.1),
    (0.499999, 0.500001),
    (0.5, 0.5),
    (0.500001, 0.499999),
    (0.8, 0.2),
    (0.2, 0.8),
]


def native_model(ngspice: str, directory: Path) -> None:
    source = (CRATE / "src/catalog/legacy_bsim.rs").read_text()
    section = source.split("pub const BSIM3_V1_MODEL:")[1].split("];")[0]
    names = [
        name
        for name, kind in re.findall(r'spec!\("([^"]+)", \d+, (\w+)\)', section)
        if kind in ("Real", "Integer")
    ]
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
            [ngspice, "-b", str(deck)],
            cwd=directory,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=True,
        )
        found = dict(
            re.findall(r"^@n\[([^]]+)\] =\s*(\S+)", result.stdout, re.MULTILINE)
        )
        assert set(names) - set(found) == {"hdif"}, (label, set(names) - set(found))
        (DEST / (label + ".tsv")).write_text(
            "".join(f"{name}\t{found[name]}\n" for name in names if name in found)
        )


def native_sizes(oracle: str, directory: Path, checked: bool = False) -> None:
    lines = []
    for label, kelvin, model, instance in CHECK_CASES if checked else SIZE_CASES:
        fields = [
            (scope, *field.split("="))
            for scope, text in [("m", model), ("i", instance)]
            for field in text.split()
        ]
        lines.append(f"case {label} {kelvin}\n")
        inputs = "".join(" ".join(field) + "\n" for field in fields)
        lines.append(inputs)
        result = subprocess.run(
            [oracle, str(kelvin)],
            input=inputs,
            cwd=directory,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=True,
        )
        for name, value in re.findall(r"^(\w+)\t(\S+)$", result.stdout, re.MULTILINE):
            if (
                checked
                or not name.startswith("checked_")
                or name in {"checked_pd", "checked_ps"}
            ):
                lines.append(f"v {name} {value}\n")
        if checked:
            lines.extend(
                f"warning {line}\n"
                for line in result.stdout.splitlines()
                if line.startswith("Warning:")
            )
        lines.append("end\n")
    (DEST / ("checked-sizes.txt" if checked else "sizes.txt")).write_text(
        "".join(lines)
    )


def native_fatal(oracle: str, directory: Path) -> None:
    lines = []
    for label, assignment in FATAL_CASES:
        keyword, value = assignment.split("=")
        result = subprocess.run(
            [oracle, "300.15"],
            input=f"m nmos 1\nm {keyword} {value}\n",
            cwd=directory,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
        assert result.returncode != 0, (label, result.stdout)
        lines.append(f"{label} {keyword} {value}\n")
    (DEST / "fatal-sizes.txt").write_text("".join(lines))


def native_junctions(oracle: str, directory: Path) -> None:
    lines = []
    output_names = [
        "j_vbd",
        "j_vbs",
        "j_ibd",
        "j_gbd",
        "j_qbd",
        "j_capbd",
        "j_ibs",
        "j_gbs",
        "j_qbs",
        "j_capbs",
    ]
    for label, kelvin, model, instance in JUNCTION_CASES:
        fields = [
            (scope, *field.split("="))
            for scope, text in [("m", model), ("i", instance)]
            for field in text.split()
        ]
        lines.append(f"case {label} {kelvin}\n")
        inputs = "".join(" ".join(field) + "\n" for field in fields)
        lines.append(inputs)
        for vbd, vbs in JUNCTION_BIASES:
            result = subprocess.run(
                [oracle, str(kelvin), str(vbs - vbd), "1.0", str(vbs)],
                input=inputs,
                cwd=directory,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                check=True,
            )
            found = dict(re.findall(r"^(j_\w+)\t(\S+)$", result.stdout, re.MULTILINE))
            assert set(found) == set(output_names), (label, vbd, vbs, result.stdout)
            lines.append(
                "sample " + " ".join(found[name] for name in output_names) + "\n"
            )
        lines.append("end\n")
    (DEST / "junctions.txt").write_text("".join(lines))


CHANNEL_CASES = [
    ("default-n", 300.15, "nmos=1", "l=1e-6 w=2e-6"),
    ("default-p", 300.15, "pmos=1", "l=7e-7 w=3e-6"),
    (
        "mob2-cold",
        245.15,
        (
            "nmos=1 mobmod=2 ua=1e-9 ub=3e-19 uc=-.03 rdsw=100 prwg=.1 prwb=.1 "
            "alpha0=1e-7 beta0=15 pclm=1.5 pdiblc1=.2 pdiblc2=.005"
        ),
        "l=4e-7 w=2e-6",
    ),
    (
        "mob3-hot",
        370.15,
        (
            "pmos=1 mobmod=3 ngate=1e20 ua=1e-9 ub=3e-19 uc=-.03 "
            "alpha0=2e-7 beta0=7 eta0=.1 etab=-.04 pdiblcb=.1 a1=.15 a2=.7 "
            "lua1=2e-9 wub1=-1e-18 puc1=-.003"
        ),
        "l=8e-7 w=4e-6",
    ),
    (
        "bulk-continuation",
        300.15,
        (
            "nmos=1 k1=.5 k2=-.03 a0=1.5 ags=3 b0=-1e-6 b1=1e-6 "
            "keta=-.1 alpha0=3e-7 beta0=1"
        ),
        "l=7e-7 w=2e-6",
    ),
    (
        "short-channel",
        330.15,
        (
            "nmos=1 tox=5e-9 nch=4e17 ngate=5e19 dvt0=2 dvt1=.4 dvt2=-.04 "
            "rdsw=200 prwg=.3 prwb=.2 a1=-.2 a2=.8 alpha0=1e-6 beta0=5"
        ),
        "l=2e-7 w=1e-6",
    ),
]


def native_channel(oracle: str, directory: Path) -> None:
    lines = []
    output_names = [
        "dc_ids",
        "dc_gm",
        "dc_gds",
        "dc_gmbs",
        "dc_isub",
        "dc_gbgs",
        "dc_gbds",
        "dc_gbbs",
        "dc_von",
        "dc_vdsat",
        "dc_ueff",
        "dc_qinv",
    ]
    for label, kelvin, model, instance in CHANNEL_CASES:
        fields = [
            (scope, *field.split("="))
            for scope, text in [("m", model), ("i", instance)]
            for field in text.split()
        ]
        lines.append(f"case {label} {kelvin}\n")
        inputs = "".join(" ".join(field) + "\n" for field in fields)
        lines.append(inputs)
        for vg in [-1.0, 0.2, 0.7, 1.4, 3.0]:
            for vd in [-1.2, -0.02, 0.0, 0.02, 1.2]:
                for vb in [-1.2, -0.2, 0.1]:
                    result = subprocess.run(
                        [oracle, str(kelvin), str(vd), str(vg), str(vb)],
                        input=inputs,
                        cwd=directory,
                        stdout=subprocess.PIPE,
                        stderr=subprocess.STDOUT,
                        text=True,
                        check=True,
                    )
                    found = dict(
                        re.findall(r"^(dc_\w+)\t(\S+)$", result.stdout, re.MULTILINE)
                    )
                    assert set(found) == set(output_names), (
                        label,
                        vd,
                        vg,
                        vb,
                        result.stdout,
                    )
                    lines.append(
                        "sample "
                        + " ".join(
                            [str(vd), str(vg), str(vb)]
                            + [found[name] for name in output_names]
                        )
                        + "\n"
                    )
        lines.append("end\n")
    (DEST / "channel.txt").write_text("".join(lines))


def native_charge(oracle: str, stable_oracle: str, directory: Path) -> None:
    lines: list[str] = []
    output_names = [
        "cv_qgate",
        "cv_qbulk",
        "cv_qdrn",
        "cv_qg",
        "cv_qd",
        "cv_qb",
        "cv_cgdo",
        "cv_cgso",
        "cv_cggb",
        "cv_cgdb",
        "cv_cgsb",
        "cv_cdgb",
        "cv_cddb",
        "cv_cdsb",
        "cv_cbgb",
        "cv_cbdb",
        "cv_cbsb",
    ]

    def observe(
        kelvin: float, inputs: str, bias: Sequence[float], binary: str = oracle
    ) -> list[float]:
        result = subprocess.run(
            [binary, str(kelvin), *map(str, bias)],
            input=inputs,
            cwd=directory,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=True,
        )
        found = dict(
            re.findall(r"^((?:cv_\w+|j_capbd))\t(\S+)$", result.stdout, re.MULTILINE)
        )
        names = [*output_names, "cv_vdsat", "j_capbd"]
        assert set(found) == set(names), (bias, result.stdout)
        return [float(found[name]) for name in names]

    for capmod in range(3):
        for xpart in [0.0, 0.5, 1.0, -1.0]:
            for polarity, kelvin in [("nmos", 300.15), ("pmos", 345.15)]:
                label = f"{polarity}-cap{capmod}-x{xpart}"
                model = (
                    f"{polarity}=1 capmod={capmod} xpart={xpart} "
                    "tox=8e-9 k1=.5 k2=-.02 ngate=5e19 dvt0=2 dvt1=.4 "
                    "cgso=1e-10 cgdo=2e-10 cgbo=1e-10 cgsl=3e-10 cgdl=4e-10 "
                    "ckappa=.6 dlc=2e-8 dwc=3e-8 clc=1e-7 cle=.6"
                )
                instance = "l=7e-7 w=2e-6 ad=2e-12 as=3e-12 pd=5e-6 ps=6e-6"
                inputs = "".join(
                    f"{scope} {field.replace('=', ' ')}\n"
                    for scope, fields in [("m", model), ("i", instance)]
                    for field in fields.split()
                )
                lines.extend([f"case {label} {kelvin}\n", inputs])
                for vg in [-1.5, -0.2, 0.8, 2.5]:
                    for vd in [-1.2, -0.04, 0.0, 0.04, 1.2]:
                        for vb in [-0.8, 0.13]:
                            bias = (vd, vg, vb)
                            values = observe(kelvin, inputs, bias)
                            # Independent local derivatives of native terminal charge, not
                            # the historical Newton capacitance approximations.
                            derivatives = []
                            step = 1e-5
                            for column in range(3):
                                local_step = step
                                if (
                                    column == 0
                                    and not vd
                                    and capmod == 1
                                    and xpart >= 0.0
                                ):
                                    # Do not cross the hard CAPMOD=1 saturation
                                    # boundary. At very small overdrive the
                                    # perturbation cannot resolve the charge
                                    # difference in double precision; compare
                                    # the native analytic drain column instead.
                                    local_step = min(step, values[17] / 8.0)
                                    if local_step < 1e-8:
                                        stable = observe(
                                            kelvin, inputs, bias, stable_oracle
                                        )
                                        cgdo = stable[6]
                                        capbd = stable[18]
                                        derivatives.extend(
                                            [
                                                stable[9] - cgdo,
                                                stable[12] + cgdo + capbd,
                                                stable[15] - capbd,
                                            ]
                                        )
                                        continue
                                plus = list(bias)
                                plus[column] += local_step
                                high = observe(kelvin, inputs, plus)
                                if column == 0 and not vd:
                                    # Native mode selection is right-sided at
                                    # zero VDS. Its dynamic flatband makes the
                                    # mode boundary a genuine sided surface.
                                    plus[column] += local_step
                                    higher = observe(kelvin, inputs, plus)
                                    derivatives.extend(
                                        (-3 * a + 4 * b - c) / (2 * local_step)
                                        for a, b, c in zip(
                                            values[3:6],
                                            high[3:6],
                                            higher[3:6],
                                            strict=True,
                                        )
                                    )
                                else:
                                    minus = list(bias)
                                    minus[column] -= local_step
                                    low = observe(kelvin, inputs, minus)
                                    derivatives.extend(
                                        (a - b) / (2 * local_step)
                                        for a, b in zip(
                                            high[3:6], low[3:6], strict=True
                                        )
                                    )
                            lines.append(
                                "sample "
                                + " ".join(
                                    map(
                                        str,
                                        [
                                            *bias,
                                            *values[:17],
                                            *derivatives,
                                            *values[17:],
                                        ],
                                    )
                                )
                                + "\n"
                            )
                lines.append("end\n")
    (DEST / "charge.txt").write_text("".join(lines))


def native_nqs(oracle: str, directory: Path) -> None:
    lines: list[str] = []
    names = [
        "nqs_qeq",
        "nqs_rate",
        "nqs_qg",
        "nqs_qd",
        "nqs_qb",
        "nqs_ac_rate",
        "nqs_ac_mass",
        "nqs_d_col",
        "nqs_g_col",
        "nqs_s_col",
        "nqs_b_col",
    ]

    def observe(kelvin: float, inputs: str, bias: Sequence[float]) -> list[float]:
        result = subprocess.run(
            [oracle, str(kelvin), *map(str, bias)],
            input=inputs,
            cwd=directory,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=True,
        )
        found = dict(re.findall(r"^(nqs_\w+)\t(\S+)$", result.stdout, re.MULTILINE))
        assert set(found) == set(names), (bias, result.stdout)
        return [float(found[name]) for name in names]

    for capmod in range(3):
        for xpart in [0.0, 0.5, 1.0, -1.0]:
            for polarity, kelvin in [("nmos", 300.15), ("pmos", 345.15)]:
                label = f"{polarity}-cap{capmod}-x{xpart}"
                model = (
                    f"{polarity}=1 capmod={capmod} xpart={xpart} nqsmod=1 "
                    "tox=8e-9 k1=.5 k2=-.02 ngate=5e19 dvt0=2 dvt1=.4 elm=4 "
                    "cgso=1e-10 cgdo=2e-10 cgbo=1e-10 cgsl=3e-10 cgdl=4e-10 ckappa=.6"
                )
                instance = "l=7e-7 w=2e-6 m=3 ad=2e-12 as=3e-12 pd=5e-6 ps=6e-6"
                inputs = "".join(
                    f"{scope} {field.replace('=', ' ')}\n"
                    for scope, fields in [("m", model), ("i", instance)]
                    for field in fields.split()
                )
                lines.extend([f"case {label} {kelvin}\n", inputs])
                for vg in [-1.0, 0.8, 2.5]:
                    for vd in [-1.2, -0.04, 0.04, 1.2]:
                        for vb in [-0.8, 0.13]:
                            bias = (vd, vg, vb)
                            values = observe(kelvin, inputs, bias)
                            derivatives = []
                            step = 1e-5
                            for column in range(3):
                                plus, minus = list(bias), list(bias)
                                plus[column] += step
                                minus[column] -= step
                                high, low = (
                                    observe(kelvin, inputs, plus),
                                    observe(kelvin, inputs, minus),
                                )
                                derivatives.extend(
                                    (a - b) / (2 * step)
                                    for a, b in zip(high[:2], low[:2], strict=True)
                                )
                            lines.append(
                                "sample "
                                + " ".join(map(str, [*bias, *values, *derivatives]))
                                + "\n"
                            )
                lines.append("end\n")
    (DEST / "nqs.txt").write_text("".join(lines))


def native_noise(oracle: str, directory: Path) -> None:
    lines: list[str] = []
    names = ["noise_rd", "noise_rs", "noise_id", "noise_flicker"]
    for mode in range(1, 5):
        for polarity, kelvin in [("nmos", 300.15), ("pmos", 345.15)]:
            for field, multiplicity in [(4.1e7, 1.0), (4.1e7, 3.0), (-1e6, 3.0)]:
                label = f"{polarity}-noi{mode}-em{field}-m{multiplicity}"
                model = (
                    f"{polarity}=1 noimod={mode} em={field} kf=2e-25 af=1.2 ef=.9 "
                    "tox=8e-9 k1=.5 k2=-.02 ngate=5e19 dvt0=2 dvt1=.4 "
                    "noia=1e20 noib=5e4 noic=1e-12 rsh=100 js=1e-4"
                )
                instance = f"l=7e-7 w=2e-6 m={multiplicity} ad=2e-12 as=3e-12 pd=5e-6 ps=6e-6 nrd=2 nrs=3"
                inputs = "".join(
                    f"{scope} {field.replace('=', ' ')}\n"
                    for scope, fields in [("m", model), ("i", instance)]
                    for field in fields.split()
                )
                lines.extend([f"case {label} {kelvin}\n", inputs])
                for vg in [-1.0, 0.8, 2.5]:
                    for vd in [-1.2, -0.04, 0.04, 1.2]:
                        for vb in [-0.8, 0.13]:
                            for frequency in [13.0, 1234.0, 1e6]:
                                args = [vd, vg, vb, frequency]
                                result = subprocess.run(
                                    [oracle, str(kelvin), *map(str, args)],
                                    input=inputs,
                                    cwd=directory,
                                    stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT,
                                    text=True,
                                    check=True,
                                )
                                found = dict(
                                    re.findall(
                                        r"^(noise_\w+)\t(\S+)$",
                                        result.stdout,
                                        re.MULTILINE,
                                    )
                                )
                                assert set(found) == set(names), (args, result.stdout)
                                values = [float(found[name]) for name in names]
                                lines.append(
                                    "sample "
                                    + " ".join(map(str, [*args, *values]))
                                    + "\n"
                                )
                lines.append("end\n")
    (DEST / "noise.txt").write_text("".join(lines))


if __name__ == "__main__":
    ngspice, oracle, stable_oracle = (str(Path(arg).resolve()) for arg in sys.argv[1:])
    DEST.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="bsim3v31-oracle-") as directory:
        native_model(ngspice, Path(directory))
        native_sizes(oracle, Path(directory))
        native_sizes(oracle, Path(directory), checked=True)
        native_fatal(oracle, Path(directory))
        native_junctions(oracle, Path(directory))
        native_channel(oracle, Path(directory))
        native_charge(oracle, stable_oracle, Path(directory))
        native_nqs(oracle, Path(directory))
        native_noise(oracle, Path(directory))
