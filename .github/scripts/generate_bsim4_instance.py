"""Generate exact native instance input facts and independent C setup witnesses."""

import collections
import re
import subprocess
import tempfile
from itertools import starmap
from pathlib import Path

from generate_bsim4_size import COMPILER, REVISION, ROOT, source

type InstanceTable = dict[str, tuple[str, str, int, str, bool]]

KINDS = {
    "IF_REAL": "Real",
    "IF_INTEGER": "Integer",
    "IF_FLAG": "Flag",
    "IF_REALVEC": "RealVector",
}
INHERITED = {
    "rbdb": 51.0,
    "rbsb": 52.0,
    "rbpb": 53.0,
    "rbps": 54.0,
    "rbpd": 55.0,
    "xgw": 1.5e-7,
    "ngcon": 2.0,
    "rbodyMod": 2.0,
    "rgateMod": 3.0,
    "geoMod": 5.0,
    "rgeoMod": 1.0,
    "trnqsMod": 1.0,
    "acnqsMod": 1.0,
    "dmcg": 2e-7,
}


def inputs(version: int) -> InstanceTable:
    table = source(version, "")
    table = table[table.index("pTable[]") :]
    table = table[: table.index("};")]
    par = source(version, "par")
    matches = list(re.finditer(r"case\s+(_\w+)\s*:", par))
    bodies = {}
    for i, match in enumerate(matches):
        end = matches[i + 1].start() if i + 1 < len(matches) else par.rindex("default:")
        bodies[match[1]] = par[match.end() : end].strip()
    result: InstanceTable = {}
    for typ, name, ident, kind in re.findall(
        r'\b(\w+)\s*\(\s*"([^"]+)"\s*,\s*(\w+)\s*,\s*(IF_\w+)', table
    ):
        if typ == "OP":
            continue
        assert typ in ("IOP", "IOPR", "IOPU", "IP"), typ
        body = bodies[ident]
        if name == "ic":
            assert "switch (value->v.numValue)" in body
            result[name] = ("ic", KINDS[kind], 0, body, False)
            continue
        match = re.search(r"here->(\w+)\s*=\s*value->([ri]Value)([^;]*);", body)
        assert match, (name, body)
        field, value, suffix = match.groups()
        assert value == ("rValue" if kind == "IF_REAL" else "iValue")
        scale = suffix.replace(" ", "")
        assert scale in ("", "*scale", "*scale*scale")
        given = f"here->{field}Given = TRUE" in body
        assert given or name == "off"
        body = re.sub(r"(?:break;|return\(OK\);)\s*$", "", body)
        result[name] = (field, KINDS[kind], scale.count("*scale"), body, given)
    assert len(result) == (38 if version == 7 else 37), len(result)
    return result


def setup(version: int) -> str:
    text = source(version, "set")
    start = text.index("if (!here->lGiven)")
    stop = text.index("createNode = 0;", start)
    return text[start:stop]


def canonical(table: InstanceTable, field: str) -> str:
    if field in ("icVDS", "icVGS", "icVBS"):
        return field.lower()
    return next(
        name for name, row in table.items() if row[0] == field and name != "delvt0"
    )


def generate(tables: dict[int, InstanceTable]) -> None:
    rows: dict[tuple[str, str, str, int, bool], int] = collections.defaultdict(int)
    for version, table in tables.items():
        for name, (field, kind, scale, _, given) in table.items():
            rows[name, canonical(table, field), kind, scale, given] |= 1 << (
                version - 5
            )
    text = [
        f"//! Input facts from ngspice {REVISION}.",
        "//! Regenerate with `.github/scripts/generate_bsim4_instance.py`.",
        "use super::{Input, ParameterType};",
        "pub(super) static INPUTS: &[Input] = &[",
    ]
    for (name, key, kind, scale, given), mask in sorted(rows.items()):
        text.append(
            f'    Input("{name}", "{key}", ParameterType::{kind}, {scale}, {str(given).lower()}, {mask}),'
        )
    text += ["];"]
    folder = ROOT / "src/bsim4_instance"
    folder.mkdir(exist_ok=True)
    (folder / "catalog.rs").write_text("\n".join(text) + "\n")


def witness(version: int, table: InstanceTable) -> str:
    fragment = setup(version)
    fields = {row[0] for row in table.values()} - {"ic"}
    fields |= {"icVDS", "icVGS", "icVBS"}
    given_fields = {row[0] for row in table.values() if row[4]}
    given_fields |= {"icVDS", "icVGS", "icVBS"}
    assert set(re.findall(r"model->(\w+)", fragment)) <= INHERITED.keys()
    cases: list[tuple[str, float, list[tuple[str, float | list[float]]]]] = [
        ("default", 1.0, []),
        (
            "explicit",
            1e-6,
            [
                ("l", 1.3),
                ("w", 5.2),
                ("nf", 2.5),
                ("m", 3.0),
                ("ad", 0.0),
                ("as", 4.2),
                ("pd", 1.7),
                ("ps", 2.1),
                ("nrd", 0.0),
                ("sa", 2.3),
                ("sb", 3.4),
                ("sd", 0.0),
                ("sc", 4.5),
                ("off", 1),
                ("delvto", 0.08),
                ("delvt0", -0.03),
                ("dtemp", 15.0),
                ("wnflag", 1),
            ],
        ),
        (
            "resets",
            1.0,
            [(name, 99) for name, row in table.items() if row[1] == "Integer"],
        ),
        (
            "all",
            2.0,
            [
                (
                    name,
                    2
                    if row[1] == "Integer"
                    else 1
                    if row[1] == "Flag"
                    else 0.25 * (i + 1),
                )
                for i, (name, row) in enumerate(table.items())
                if row[1] != "RealVector"
            ],
        ),
        ("ic1", 1.0, [("ic", [1.2])]),
        ("ic2", 1.0, [("ic", [1.2, -0.7])]),
        ("ic3", 1.0, [("ic", [1.2, -0.7, 0.1]), ("ic", [0.4])]),
    ]
    text = [
        "#include <stdio.h>",
        "#define TRUE 1",
        "#define printf(...) ((void)0)",
        "struct Here {double "
        + ",".join(sorted(fields))
        + "; int "
        + ",".join(k + "Given" for k in sorted(given_fields))
        + ";};",
        "struct Model {double " + ",".join(INHERITED) + ";};",
        "struct Value {double rValue; int iValue; struct {int numValue; struct {double *rVec;} vec;} v;};",
        "int main(void) { struct Model m={0},*model=&m; struct Value v={0},*value=&v;",
    ]
    for field, val in INHERITED.items():
        text.append(f"model->{field}={val:.17g};")
    for label, scale, assignments in cases:
        text.extend(
            (
                f"{{struct Here h={{0}},*here=&h; double scale={scale:.17g};",
                f'fprintf(stdout,"case {version} {label} %.17g\\n",scale);',
            )
        )
        for name, val in assignments:
            if name not in table:
                continue
            field, kind, _, body, _ = table[name]
            if kind == "RealVector":
                assert isinstance(val, list)
                # Execute the actual nested IC switch, with error return
                # only relevant to invalid vectors, which the Rust API rejects.
                body = body.replace("return(E_BADPARM);", "return 2;")
                body = re.sub(r"\bbreak;\s*$", "", body)
                text.extend(
                    (
                        "{double ic[]={" + ",".join(map(str, val)) + "};",
                        f"value->v.numValue={len(val)}; value->v.vec.rVec=ic;",
                        body,
                        "}",
                        f'fprintf(stdout,"input {name} vector {" ".join(map(str, val))}\\n");',
                    )
                )
            else:
                assert not isinstance(val, list)
                value_field = "rValue" if kind == "Real" else "iValue"
                text.extend(
                    (
                        f"value->{value_field}={val:.17g};",
                        body,
                        f'fprintf(stdout,"input {name} {kind.lower()} %.17g\\n",(double)({val:.17g}));',
                    )
                )
        # Remove diagnostic prints (they do not affect parameter values).
        text.append(re.sub(r"printf\([^;]*\);", "", fragment))
        for field in sorted(fields):
            given = f"here->{field}Given" if field in given_fields else "0"
            text.append(
                f'fprintf(stdout,"field {canonical(table, field)} %.17g %d\\n",here->{field},{given});'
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
                str(path / "oracle.c"),
                "-o",
                str(path / "oracle"),
            ],
            check=True,
        )
        return subprocess.check_output([str(path / "oracle")], text=True)


if __name__ == "__main__":
    tables = {version: inputs(version) for version in (5, 6, 7)}
    generate(tables)
    (ROOT / "tests/fixtures/bsim4/instance.tsv").write_text(
        "".join(starmap(witness, tables.items()))
    )
