"""Generate independent C witnesses for the BSIM4 thermal transport stage."""

import re
import subprocess
import tempfile
from collections.abc import Iterator
from pathlib import Path

from generate_bsim4_model import Assignments, ModelTable, setter_table, setup_text
from generate_bsim4_size import COMPILER, ROOT, binning, geometry_equations, source

COMMON = [
    ("ua", 1.8e-9),
    ("ub", 4e-19),
    ("uc", -4e-11),
    ("ud", 0.02),
    ("ua1", 1.5e-10),
    ("ub1", 1e-20),
    ("uc1", -1e-12),
    ("ud1", 0.001),
    ("u0", 400.0),
    ("ute", -1.6),
    ("up", 0.35),
    ("lp", 0.6e-6),
    ("vsat", 95000.0),
    ("at", 0.002),
    ("prt", 0.025),
    ("rdw", 24.0),
    ("rsw", 17.0),
    ("rdsw", 70.0),
    ("rdwmin", 5.0),
    ("rswmin", 6.0),
    ("rdswmin", 7.0),
    ("wr", 0.65),
    ("eu", -0.5),
    ("vfbsdoff", 0.1),
    ("tvfbsdoff", 0.002),
    ("voff", -0.15),
    ("tvoff", -0.001),
    ("nfactor", 1.4),
    ("voffcv", 0.03),
    ("eta0", 0.09),
    ("clc", 2e-8),
    ("cle", 0.7),
    ("lint", 1e-8),
    ("wint", 2e-8),
    ("dwj", 3e-8),
    ("dlc", 4e-8),
    ("lua", 1e-10),
    ("wrdw", 0.5),
    ("pvsat", 200.0),
    ("ucs", 0.9),
    ("ucste", -0.3),
    ("tnfactor", 0.2),
    ("tvoffcv", 0.004),
    ("teta0", -0.015),
]
OUTPUTS = [
    "abulkCVfactor",
    "ua",
    "ub",
    "uc",
    "ud",
    "vsattemp",
    "rds0",
    "rdswmin",
    "rd0",
    "rdwmin",
    "rs0",
    "rswmin",
    "u0",
    "u0temp",
    "eu",
    "vfbsdoff",
    "voff",
    "nfactor",
    "voffcv",
    "eta0",
    "tfactor",
    "lc",
]


def cases(
    version: int, table: ModelTable
) -> Iterator[tuple[float, float, float, float, Assignments]]:
    for mode in range(3 if version == 5 else 4):
        for rds in (0, 1):
            for temperature_index, temperature in enumerate((230.0, 315.15, 400.0)):
                params = [*COMMON, ("tempmod", mode), ("rdsmod", rds)]
                if mode == 0:
                    params += [("at", 10000.0), ("prt", 80.0)]
                if rds:
                    params += [("vtl", 1.7e5), ("xn", 2.5), ("lc", -1e-8)]
                if temperature_index == 0:
                    params += [("ucs", -0.5), ("u0", 0.047)]
                if temperature_index == 2:
                    params += [("rdw", -4.0), ("rswmin", -7.0)]
                yield (
                    temperature,
                    0.38e-6,
                    3.2e-6,
                    3.0,
                    [(k, v) for k, v in params if k in table],
                )
    yield (315.15, 1e-6, 1e-6, 1.0, [])
    yield (400.0, 2e-6, 9e-6, 4.0, [("pmos", 1)])


def witness(version: int) -> str:
    temp = source(version, "temp")
    setup = setup_text(version)
    table = setter_table(version)
    fields = {v[0] for v in table.values()}
    fields |= {k.removesuffix("Given") for k in re.findall(r"model->(\w+)", setup)}
    fragment = temp[
        temp.index("pParam->abulkCVfactor =") : temp.index("pParam->cgdo =")
    ]
    rows = binning(temp)
    geometry = geometry_equations(temp)
    fields |= {
        k.removesuffix("Given")
        for k in re.findall(r"model->(\w+)", fragment + geometry)
    }
    size_fields = {k for k, _ in rows} | set(
        re.findall(r"pParam->(\w+)", fragment + geometry)
    )
    text = [
        "#include <math.h>",
        "#include <stdio.h>",
        "#define NMOS 1",
        "#define PMOS -1",
        "#define TRUE 1",
        "#define CONSTCtoK 273.15",
        "#define EPS0 8.85418e-12",
        "#define PI 3.141592654",
        "#define copy(x) (x)",
        "#define printf(...) ((void)0)",
        "struct Model {double " + ",".join(sorted(fields - {"version"})) + ";",
        "int "
        + ",".join(k + "Given" for k in sorted(fields))
        + "; const char *version;};",
        "struct Size {double " + ",".join(sorted(size_fields)) + ";};",
        "struct Here {double l,w,nf;}; struct Circuit {double CKTnomTemp;};",
        "struct Value {double rValue;int iValue;const char *sValue;};",
        "int main(void) { struct Circuit c={315.15},*ckt=&c;",
    ]
    outputs = OUTPUTS + (["ucs"] if version >= 6 else [])
    for i, (temperature, length, w, nf, params) in enumerate(cases(version, table)):
        text.extend(
            [
                "{struct Model m={0},*model=&m,*mod=&m; struct Size p={0},*pParam=&p;",
                "struct Value v={0},*value=&v;",
                f"struct Here h={{{length:.17g},{w:.17g},{nf:.17g}}},*here=&h;",
                f"double Temp={temperature:.17g},Tnom,delTemp,TRatio,Lnew,Wnew,T0,T1,T2,T3,T4,T5,T10,tmp1,tmp2,Inv_L,Inv_W,Inv_LW,PowWeffWr;",
                f'fprintf(stdout,"case {version} {i} %.17g %.17g %.17g %.17g\\n",Temp,here->l,here->w,here->nf);',
            ]
        )
        for key, val in params:
            _, kind, _, body = table[key]
            value_field = "rValue" if kind == "Real" else "iValue"
            text.extend((f"value->{value_field}={val:.17g};", "{" + body + "}"))
            raw_kind = (
                "real"
                if kind == "Real"
                else "flag"
                if kind in ("Nmos", "Pmos")
                else "integer"
            )
            text.append(
                f'fprintf(stdout,"input {key} {raw_kind} %.17g\\n",(double)({val:.17g}));'
            )
        text.extend(
            [setup, "Tnom=model->tnom; TRatio=Temp/Tnom; delTemp=Temp-Tnom;", geometry]
        )
        text.extend(f"pParam->{name}={expr};" for name, expr in rows)
        text.append(fragment)
        text.extend(
            f'fprintf(stdout,"field {key.lower()} %.17g\\n",pParam->{key});'
            for key in outputs
        )
        text.append("}")
    text.append("return 0;}")
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory)
        (path / "oracle.c").write_text("\n".join(text))
        subprocess.run(
            [
                *COMPILER,
                "-std=c99",
                "-O1",
                "-ffp-contract=off",
                str(path / "oracle.c"),
                "-lm",
                "-o",
                str(path / "oracle"),
            ],
            check=True,
        )
        return subprocess.check_output([str(path / "oracle")], text=True)


if __name__ == "__main__":
    (ROOT / "tests/fixtures/bsim4/transport.tsv").write_text(
        "".join(witness(v) for v in (5, 6, 7))
    )
