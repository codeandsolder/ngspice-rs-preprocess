"""Generate typed setup facts and native model-only C witnesses.

The generator recognizes only the limited setup grammar used by the pinned
BSIM4 references. Unrecognized statements/conditions are errors. No C
implementation is checked in or invoked by the Rust physical kernel.
"""

import collections
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Literal

from generate_bsim4_size import COMPILER, REVISION, ROOT, source

NUM = r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
TOKEN = re.compile(
    r'model->\w+|ckt->CKTnomTemp|"(?:[^"\\]|\\.)*"|'
    + NUM
    + r"|&&|\|\||==|!=|[a-zA-Z_]\w*|[{}();!?=:,+*/-]"
)
type Conversion = str | tuple[Literal["Doping"], float]
type ModelTable = dict[str, tuple[str, str, Conversion, str]]
type Assignments = list[tuple[str, float]]
type Predicate = (
    tuple[Literal["Given"], str]
    | tuple[Literal["Equal"], str, int]
    | tuple[Literal["Not"], Predicate]
    | tuple[Literal["Or", "And"], Predicate, Predicate]
)
type Value = (
    tuple[Literal["Nominal", "Fringe"]]
    | tuple[Literal["Copy"], str]
    | tuple[Literal["Literal"], float]
    | tuple[Literal["Choose"], Predicate, float, float]
)
type SetRule = tuple[Literal["Set"], str, Value]
type Statement = (
    SetRule | tuple[Literal["If"], Predicate, list[Statement], list[Statement]]
)
type Instruction = (
    SetRule | tuple[Literal["Unless"], Predicate, int] | tuple[Literal["Skip"], int]
)

KINDS = {"rValue": "Real", "iValue": "Integer", "sValue": "Version"}


def setup_text(version: int) -> str:
    s = source(version, "set")
    return s[s.index("if (!model->typeGiven)") : s.index("DMCGeff = model->")]


def setter_table(version: int) -> ModelTable:
    table = source(version, "")
    table = table[table.index("mPTable[]") :]
    table = table[: table.index("};")]
    cases = dict(
        re.findall(
            r"case\s+(_MOD_\w+)\s*:\s*(.*?)\bbreak\s*;",
            source(version, "mpar"),
            flags=re.DOTALL,
        )
    )
    result: ModelTable = {}
    for typ, name, ident, kind in re.findall(
        r'\b(\w+)\s*\(\s*"([^"]+)"\s*,\s*(\w+)\s*,\s*(IF_\w+)', table
    ):
        assert typ in ("IOP", "IOPR", "IP"), typ
        body = cases[ident]
        if name in ("nmos", "pmos"):
            assert kind == "IF_FLAG" and "typeGiven = TRUE" in body
            result[name] = ("type", name.capitalize(), "None", body)
            continue
        match = re.search(r"mod->(\w+)\s*=\s*value->([ris]Value)([^;]*);", body)
        assert match, (name, body)
        field, value, suffix = match.groups()
        assert (
            kind
            == {"rValue": "IF_REAL", "iValue": "IF_INTEGER", "sValue": "IF_STRING"}[
                value
            ]
        )
        assert f"mod->{field}Given = TRUE" in body
        transform: Conversion = "None"
        if suffix.strip():
            assert suffix.strip() == "+ CONSTCtoK" and field == "tnom"
            transform = "Celsius"
        if "if (" in body and value != "sValue":
            threshold = re.search(
                r"if\s*\(mod->(\w+)\s*>\s*(" + NUM + r")\)\s*mod->\1\s*\*=\s*1\.0e-6;",
                body,
            )
            assert threshold and threshold[1] == field, (name, body)
            transform = ("Doping", float(threshold[2]))
        result[name] = (field, KINDS[value], transform, body)
    assert len(result) == {5: 758, 6: 836, 7: 892}[version]
    return result


def numeric(value: str) -> float:
    if value == "NMOS":
        return 1.0
    if value == "PMOS":
        return -1.0
    return float(value)


def strip_parens(tokens: list[str]) -> list[str]:
    while tokens[:1] == ["("] and tokens[-1:] == [")"]:
        depth = 0
        for index, token in enumerate(tokens):
            depth += (token == "(") - (token == ")")
            if depth == 0:
                if index != len(tokens) - 1:
                    return tokens
                break
        else:
            raise ValueError(f"Unmatched parentheses: {tokens}")
        tokens = tokens[1:-1]
    return tokens


def split_top(tokens: list[str], operator: str) -> tuple[list[str], list[str]] | None:
    depth = 0
    for index, token in enumerate(tokens):
        depth += (token == "(") - (token == ")")
        if depth == 0 and token == operator:
            return tokens[:index], tokens[index + 1 :]
    return None


def predicate(tokens: list[str]) -> Predicate:
    tokens = strip_parens(tokens)
    if parts := split_top(tokens, "||"):
        return ("Or", predicate(parts[0]), predicate(parts[1]))
    if parts := split_top(tokens, "&&"):
        return ("And", predicate(parts[0]), predicate(parts[1]))
    if tokens[0] == "!":
        return ("Not", predicate(tokens[1:]))
    if (
        len(tokens) == 1
        and tokens[0].startswith("model->")
        and tokens[0].endswith("Given")
    ):
        return ("Given", tokens[0][7:-5])
    if (
        len(tokens) == 3
        and tokens[0].startswith("model->")
        and tokens[1] in ("==", "!=")
    ):
        result: Predicate = ("Equal", tokens[0][7:], int(numeric(tokens[2])))
        return ("Not", result) if tokens[1] == "!=" else result
    raise ValueError(f"Unknown predicate {tokens}")


def value(tokens: list[str]) -> Value:
    if tokens == ["ckt->CKTnomTemp"]:
        return ("Nominal",)
    if tokens == TOKEN.findall(
        "2.0 * model->epsrox * EPS0 / PI * log(1.0 + 0.4e-6 / model->toxe)"
    ):
        return ("Fringe",)
    if parts := split_top(tokens, "?"):
        test, alternatives = parts
        branches = split_top(alternatives, ":")
        if branches is None:
            raise ValueError(f"Unmatched ternary: {tokens}")
        yes, no = branches
        return ("Choose", predicate(test), numeric("".join(yes)), numeric("".join(no)))
    if len(tokens) == 1 and tokens[0].startswith("model->"):
        return ("Copy", tokens[0][7:])
    return ("Literal", numeric("".join(tokens)))


class Parser:
    def __init__(self, source_text: str) -> None:
        self.tokens = [match.group() for match in TOKEN.finditer(source_text)]
        assert re.sub(r"\s+", "", source_text) == re.sub(
            r"\s+", "", "".join(self.tokens)
        ), "unrecognized C token"
        self.i = 0

    def peek(self) -> str | None:
        return self.tokens[self.i] if self.i < len(self.tokens) else None

    def pop(self, expected: str | None = None) -> str:
        token = self.peek()
        if token is None or (expected is not None and token != expected):
            raise ValueError(f"expected {expected}, found {token}, index {self.i}")
        self.i += 1
        return token

    def parenthesized(self) -> list[str]:
        self.pop("(")
        start = self.i
        depth = 1
        while depth:
            token = self.pop()
            depth += (token == "(") - (token == ")")
        return self.tokens[start : self.i - 1]

    def statement(self) -> list[Statement]:
        token = self.pop()
        if token == "{":
            statements: list[Statement] = []
            while self.peek() != "}":
                statements += self.statement()
            self.pop("}")
            return statements
        if token == "if":
            cond = predicate(self.parenthesized())
            yes = self.statement()
            no: list[Statement] = []
            if self.peek() == "else":
                self.pop("else")
                no = self.statement()
            conditional: Statement = ("If", cond, yes, no)
            return [conditional]
        if token == ";":
            return []
        if token in ("printf", "fprintf"):
            self.parenthesized()
            self.pop(";")
            return []
        assert token.startswith("model->"), token
        fields = [token[7:]]
        self.pop("=")
        while (
            (next_token := self.peek()) is not None
            and next_token.startswith("model->")
            and self.tokens[self.i + 1] == "="
        ):
            fields.append(self.pop()[7:])
            self.pop("=")
        start = self.i
        while self.peek() != ";":
            self.pop()
        rhs = self.tokens[start : self.i]
        self.pop(";")
        if fields == ["version"]:
            assert rhs in (['"4.5.0"'], ['"4.6.4"'], ["copy", "(", '"4.7.0"', ")"])
            return []  # Explicit typed revision selects the version independently.
        expr = value(rhs)
        setters: list[Statement] = [("Set", field, expr) for field in reversed(fields)]
        return setters

    def program(self) -> list[Statement]:
        statements: list[Statement] = []
        while self.peek() is not None:
            statements += self.statement()
        return statements


def instructions(statements: list[Statement]) -> list[Instruction]:
    result: list[Instruction] = []
    for statement in statements:
        match statement:
            case ("Set", field, val):
                result.append(("Set", field, val))
            case ("If", cond, yes, no):
                a, b = instructions(yes), instructions(no)
                if not a and not b:
                    continue
                if b:
                    result.extend(
                        [("Unless", cond, len(a) + 1), *a, ("Skip", len(b)), *b]
                    )
                else:
                    result.extend([("Unless", cond, len(a)), *a])
    return result


def literal(number: float) -> str:
    # Roundtrip decimal spelling, with groups to satisfy generated Rust lints.
    s = repr(float(number))
    whole, sep, exponent = s.partition("e")
    integer, dot, fractional = whole.partition(".")
    if len(fractional) > 4:
        fractional = "_".join(
            fractional[i : i + 3] for i in range(0, len(fractional), 3)
        )
    if len(integer.lstrip("-")) > 4:
        sign = "-" if integer.startswith("-") else ""
        integer = sign + f"{abs(int(integer)):_}"
    return integer + dot + fractional + (sep + exponent if sep else "")


def generate_catalog(releases: dict[int, tuple[ModelTable, str]]) -> dict[str, int]:
    mask_fields: dict[str, int] = collections.defaultdict(int)
    mask_inputs: dict[str, tuple[str, str, Conversion, int]] = {}
    programs: dict[int, list[Instruction]] = {}
    for version, (table, setup) in releases.items():
        mask = 1 << (version - 5)
        for field in re.findall(r"model->(\w+)", setup):
            mask_fields[field.removesuffix("Given")] |= mask
        for name, (field, kind, conversion, _) in table.items():
            mask_fields[field] |= mask
            old = mask_inputs.get(name, (field, kind, conversion, 0))
            assert old[:3] == (field, kind, conversion), (
                name,
                old,
                (field, kind, conversion),
            )
            mask_inputs[name] = (field, kind, conversion, old[3] | mask)
        programs[version] = instructions(Parser(setup).program())
    field_names = sorted(mask_fields, key=str.lower)
    assert len(set(map(str.lower, field_names))) == len(field_names)
    ids = {field: index for index, field in enumerate(field_names)}
    preds: list[str] = []
    pred_ids: dict[Predicate, int] = {}
    ops: list[str] = []
    op_ids: dict[Instruction, int] = {}

    def intern_pred(cond: Predicate) -> int:
        if cond not in pred_ids:
            match cond:
                case ("Given", field):
                    args = [ids[field]]
                case ("Equal", field, number):
                    args = [ids[field], number]
                case ("Not", child):
                    args = [intern_pred(child)]
                case ("Or" | "And", left, right):
                    args = [intern_pred(left), intern_pred(right)]
            pred_ids[cond] = len(preds)
            preds.append(f"Predicate::{cond[0]}({', '.join(map(str, args))})")
        return pred_ids[cond]

    def expr(rule: Value) -> str:
        match rule:
            case ("Literal", number):
                return f"ValueRule::Literal({literal(number)})"
            case ("Copy", field):
                return f"ValueRule::Copy({ids[field]})"
            case ("Choose", cond, yes, no):
                return f"ValueRule::Choose({intern_pred(cond)}, {literal(yes)}, {literal(no)})"
            case ("Fringe",):
                return f"ValueRule::Fringe({ids['epsrox']}, {ids['toxe']})"
            case ("Nominal",):
                return "ValueRule::Nominal"

    def intern_op(rule: Instruction) -> int:
        if rule not in op_ids:
            match rule:
                case ("Set", field, val):
                    rendered = f"Rule::Set({ids[field]}, {expr(val)})"
                case ("Unless", cond, count):
                    rendered = f"Rule::Unless({intern_pred(cond)}, {count})"
                case ("Skip", count):
                    rendered = f"Rule::Skip({count})"
            op_ids[rule] = len(ops)
            ops.append(rendered)
        return op_ids[rule]

    compiled = {
        version: [intern_op(op) for op in program]
        for version, program in programs.items()
    }
    text = [
        f"//! Generated setup facts from ngspice {REVISION}.",
        "//! Regenerate with `.github/scripts/generate_bsim4_model.py`.",
        "use super::{Conversion, Field, Input, InputKind, Predicate, Rule, ValueRule};",
        f"pub(super) const TYPE: usize = {ids['type']};",
        f"pub(super) const VERSION: usize = {ids['version']};",
        "pub(super) static FIELDS: &[Field] = &[",
    ]
    text += [
        f'    Field("{field.lower()}", {mask_fields[field]}),' for field in field_names
    ]
    text += ["];", "pub(super) static INPUTS: &[Input] = &["]
    for name, (field, kind, conversion, mask) in sorted(mask_inputs.items()):
        c = (
            f"Conversion::Doping({literal(conversion[1])})"
            if isinstance(conversion, tuple)
            else f"Conversion::{conversion}"
        )
        text.append(
            f'    Input("{name}", {ids[field]}, InputKind::{kind}, {c}, {mask}),'
        )
    text += ["];", "pub(super) static PREDICATES: &[Predicate] = &["]
    text += ["    " + entry + "," for entry in preds]
    text += ["];", "pub(super) static RULES: &[Rule] = &["]
    text += ["    " + entry + "," for entry in ops]
    text += ["];"]
    for version, program in compiled.items():
        text.append(f"pub(super) static V{version}: &[u16] = &[")
        text += [
            "    " + ", ".join(map(str, program[i : i + 20])) + ","
            for i in range(0, len(program), 20)
        ]
        text.append("];")
    (ROOT / "src/bsim4_model/catalog.rs").write_text("\n".join(text) + "\n")
    print(
        "shared fields",
        len(ids),
        "inputs",
        len(mask_inputs),
        "predicates",
        len(preds),
        "unique rules",
        len(ops),
        "program lengths",
        {v: len(p) for v, p in compiled.items()},
    )
    return mask_fields


def witness_cases(version: int, table: ModelTable) -> list[tuple[str, Assignments]]:
    cases: list[tuple[str, Assignments]] = [
        ("default_n", []),
        ("default_p", [("pmos", 1)]),
        (
            "override",
            [
                ("pmos", 1),
                ("mobmod", 2),
                ("vth0", -0.52),
                ("vtho", -0.6),
                ("ndep", 2e23),
                ("lnsd", 4e24),
                ("pngate", 2e24),
                ("tnom", 80),
                ("lint", 1e-8),
                ("dlc", 0),
                ("wint", 2e-8),
                ("dwj", 0),
                ("drout", 0.9),
                ("ckappas", 0.8),
                ("toxe", 2e-9),
            ],
        ),
        (
            "invalid_selectors",
            [
                (name, 99)
                for name, (_, kind, _, _) in table.items()
                if kind == "Integer"
            ],
        ),
        (
            "gate_combined",
            [
                ("aigsd", 0.022),
                ("aigs", 0.05),
                ("aigd", 0.07),
                ("laigsd", 0.0004),
                ("laigs", 0.0009),
                ("waigd", 0.001),
                ("bgidl", 4e9),
                ("lbgidl", 0.0002),
                ("wbgisl", 0.0),
            ],
        ),
        (
            "gate_separate",
            [
                ("aigs", 0.012),
                ("aigd", 0.016),
                ("laigs", 0.001),
                ("laigsd", 0.002),
                ("paigd", 0.0001),
                ("agidl", 0.001),
                ("lagidl", 0.04),
                ("bgisl", 0.0),
                ("mobmod", 3),
            ],
        ),
        (
            "all_explicit",
            [
                (name, ((i % 7) + 1) * 0.125 if kind == "Real" else (i % 4))
                for i, (name, (_, kind, _, _)) in enumerate(table.items())
                if kind in ("Real", "Integer")
            ],
        ),
    ]
    return [
        (label, [(name, val) for name, val in inputs if name in table])
        for label, inputs in cases
    ]


def oracle(
    version: int, table: ModelTable, setup: str, mask_fields: dict[str, int]
) -> str:
    fields = sorted(
        field for field, mask in mask_fields.items() if mask & (1 << (version - 5))
    )
    numeric_fields = [field for field in fields if field != "version"]
    lines = [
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
        "struct Model { double " + ",".join(numeric_fields) + ";",
        "int " + ",".join(f + "Given" for f in fields) + ";",
        "const char *version; };",
        "struct Circuit { double CKTnomTemp; };",
        "struct Value { double rValue; int iValue; const char *sValue; };",
        "int main(void) { struct Circuit c={315.15},*ckt=&c;",
    ]
    for label, inputs in witness_cases(version, table):
        lines += [
            "{struct Model m={0},*model=&m,*mod=&m; struct Value v={0},*value=&v;"
        ]
        for name, val in inputs:
            _, kind, _, body = table[name]
            if kind == "Real":
                lines.append(f"value->rValue={val:.17g};")
                raw_kind = "real"
            else:
                lines.append(f"value->iValue={int(val)};")
                raw_kind = "flag" if kind in ("Nmos", "Pmos") else "integer"
            lines.append("{" + body + "}")
            lines.append(
                f'fprintf(stdout,"input {version} {label} {name} {raw_kind} {val:.17g}\\n");'
            )
        lines.append(setup)
        for field in numeric_fields:
            lines.append(
                f'fprintf(stdout,"field {version} {label} {field.lower()} %.17g %d\\n",model->{field},model->{field}Given);'
            )
        lines.append(
            f'fprintf(stdout,"version {version} {label} %s %d\\n",model->version,model->versionGiven);'
        )
        lines.append("}")
    lines.append("return 0;}")
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory)
        (path / "oracle.c").write_text("\n".join(lines))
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


def main() -> None:
    releases = {
        version: (setter_table(version), setup_text(version)) for version in (5, 6, 7)
    }
    fields = generate_catalog(releases)
    outputs = [
        oracle(version, table, setup, fields)
        for version, (table, setup) in releases.items()
    ]
    (ROOT / "tests/fixtures/bsim4/model.tsv").write_text("".join(outputs))


if __name__ == "__main__":
    main()
