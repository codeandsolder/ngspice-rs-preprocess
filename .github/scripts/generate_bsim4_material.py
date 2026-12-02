"""Generate material-stage witnesses directly from pinned BSIM4 C sources."""

import re
import subprocess
import tempfile
from collections.abc import Iterator
from pathlib import Path

from generate_bsim4_model import Assignments, setter_table, setup_text
from generate_bsim4_size import COMPILER, ROOT, source


def cases(version: int) -> Iterator[tuple[float, Assignments]]:
    ordinary: list[Assignments] = [
        [],
        [("toxe", 2e-9), ("dtox", 0.2e-9)],
        [("toxp", 2e-9), ("dtox", 0.2e-9)],
        [("toxp", 2e-9), ("dtox", 0.2e-9), ("toxm", 4e-9)],
        [("toxe", 3e-9), ("toxp", 2e-9), ("dtox", 0.2e-9)],
        [("toxe", 3e-9), ("toxp", 2e-9)],
        [
            ("epsrox", 5.0),
            ("dlc", 2e-8),
            ("dwc", 1e-8),
            ("cgdl", 1e-11),
            ("cgsl", 2e-11),
        ],
        [("dlc", 0.0), ("lint", 2e-8), ("cgdo", 0.0), ("cgbo", 0.0)],
        [("tnom", 80.0), ("xj", 8e-8), ("lint", 2e-8), ("wint", 1e-8)],
    ]
    if version >= 6:
        material: Assignments = [
            ("mtrlmod", 1),
            ("epsrox", 11.7),
            ("epsrsub", 13.2),
            ("ni0sub", 1.7e10),
            ("bg0sub", 1.25),
            ("tbgasub", 0.0008),
            ("tbgbsub", 900.0),
        ]
        ordinary.extend([material, [*material, ("eot", 1.3e-09), ("tnom", -40.0)]])
        if version == 7:
            compatibility = [*material, ("mtrlcompatmod", 1)]
            ordinary.extend(
                [
                    compatibility + extra
                    for extra in (
                        [("eot", 1.5e-9), ("dtox", 0.3e-9)],
                        [("toxp", 3e-9), ("dtox", 0.3e-9)],
                        [("eot", 1.5e-9), ("toxp", 4e-9), ("dtox", 0.5e-9)],
                        [("eot", 1.5e-9), ("toxp", 3e-9), ("dtox", 0.5e-9)],
                        [("toxp", 3e-9), ("toxm", 2e-9)],
                    )
                ]
            )
    for parameters in ordinary:
        for temperature in (230.0, 315.15, 400.0):
            yield temperature, parameters


def witness(version: int) -> str:
    setup = setup_text(version)
    table = setter_table(version)
    temp = source(version, "temp")
    begin = (
        temp.index("if ((model->toxeGiven)")
        if version == 5
        else temp.index("if(model->mtrlMod == 0)")
    )
    oxide = temp[begin : temp.index("struct bsim4", begin)]
    semiconductor = temp[
        temp.index("Tnom = model->tnom;") : temp.index("if (Temp != Tnom)")
    ]
    fragment = oxide + semiconductor
    fields = {v[0] for v in table.values()}
    fields |= {
        k.removesuffix("Given") for k in re.findall(r"model->(\w+)", setup + fragment)
    }
    text = [
        "#include <math.h>",
        "#include <stdio.h>",
        "#define NMOS 1",
        "#define PMOS -1",
        "#define TRUE 1",
        "#define CONSTCtoK 273.15",
        "#define EPS0 8.85418e-12",
        "#define EPSSI 1.03594e-10",
        "#define PI 3.141592654",
        "#define KboQ 8.617087e-5",
        "#define CONSTvt0 (1.38064852e-23 * 300.15 / 1.6021766208e-19)",
        "#define CONSTroot2 1.4142135623730950488016887242097",
        "#define ABS fabs",
        "#define copy(x) (x)",
        "#define printf(...) ((void)0)",
        "struct Model {double " + ",".join(sorted(fields - {"version"})) + ";",
        "int "
        + ",".join(k + "Given" for k in sorted(fields))
        + "; const char *version;};",
        "struct Circuit {double CKTnomTemp;};",
        "struct Value {double rValue;int iValue;const char *sValue;};",
        "int main(void) { struct Circuit c={315.15},*ckt=&c;",
    ]
    for i, (temperature, params) in enumerate(cases(version)):
        text.extend(
            [
                "{struct Model m={0},*model=&m,*mod=&m; struct Value v={0},*value=&v;",
                f"double Temp={temperature:.17g},Tnom,TRatio,T0,Vtm0,Eg0,Eg,ni,epsrox,toxe,epssub;",
                f'fprintf(stdout,"case {version} {i} %.17g\\n",Temp);',
            ]
        )
        for key, val in params:
            _, kind, _, body = table[key]
            value_field = "rValue" if kind == "Real" else "iValue"
            text.extend(
                (
                    f"value->{value_field}={val:.17g};",
                    "{" + body + "}",
                    f'fprintf(stdout,"input {key} {kind.lower()} %.17g\\n",(double)({val:.17g}));',
                )
            )
        text.extend([setup, fragment])
        if version == 5:
            text.append("epsrox=model->epsrox;toxe=model->toxe;epssub=EPSSI;")
        output = {
            "electrical": "toxe",
            "reference": "model->toxm",
            "physical": "model->toxp",
            "coxe": "model->coxe",
            "coxp": "model->coxp",
            "epsrox": "epsrox*EPS0",
            "epssub": "epssub",
            "ni": "ni",
            "eg0": "Eg0",
            "eg": "Eg",
            "vtm0": "Vtm0",
            "vtm": "model->vtm",
            "factor": "model->factor1",
            "cgdo": "model->cgdo",
            "cgso": "model->cgso",
            "cgbo": "model->cgbo",
        }
        for name, expr in output.items():
            if name in ("physical", "coxp") and version > 5:
                condition = "model->mtrlMod == 0" + (
                    " || model->mtrlCompatMod != 0" if version == 7 else ""
                )
                text.append(
                    f'if ({condition}) fprintf(stdout,"field {name} %.17g\\n",{expr});'
                )
            else:
                text.append(f'fprintf(stdout,"field {name} %.17g\\n",{expr});')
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
    (ROOT / "tests/fixtures/bsim4/material.tsv").write_text(
        "".join(witness(v) for v in (5, 6, 7))
    )
