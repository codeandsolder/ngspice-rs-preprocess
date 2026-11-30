"""Generate typed setup facts and native model-only C witnesses.

The generator recognizes only the limited setup grammar used by the pinned
BSIM4 references. Unrecognized statements/conditions are errors. No C
implementation is checked in or invoked by the Rust physical kernel.
"""
import collections
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
from generate_bsim4_size import REVISION, ROOT, source

NUM = r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
TOKEN = re.compile(r'model->\w+|ckt->CKTnomTemp|"(?:[^"\\]|\\.)*"|' + NUM + r'|&&|\|\||==|!=|[a-zA-Z_]\w*|[{}();!?=:,+*/-]')
KINDS = {"rValue": "Real", "iValue": "Integer", "sValue": "Version"}


def setup_text(version):
    s = source(version, "set")
    return s[s.index("if (!model->typeGiven)"):s.index("DMCGeff = model->")]


def setter_table(version):
    table = source(version, "")
    table = table[table.index("mPTable[]"):]
    table = table[:table.index("};")]
    cases = dict(re.findall(r"case\s+(_MOD_\w+)\s*:\s*(.*?)\bbreak\s*;", source(version, "mpar"), flags=re.S))
    result = {}
    for typ, name, ident, kind in re.findall(r'\b(\w+)\s*\(\s*"([^"]+)"\s*,\s*(\w+)\s*,\s*(IF_\w+)', table):
        assert typ in ("IOP", "IOPR", "IP"), typ
        body = cases[ident]
        if name in ("nmos", "pmos"):
            assert kind == "IF_FLAG" and "typeGiven = TRUE" in body
            result[name] = ("type", name.capitalize(), "None", body)
            continue
        match = re.search(r"mod->(\w+)\s*=\s*value->([ris]Value)([^;]*);", body)
        assert match, (name, body)
        field, value, suffix = match.groups()
        assert kind == {"rValue":"IF_REAL","iValue":"IF_INTEGER","sValue":"IF_STRING"}[value]
        assert f"mod->{field}Given = TRUE" in body
        transform = "None"
        if suffix.strip():
            assert suffix.strip() == "+ CONSTCtoK" and field == "tnom"
            transform = "Celsius"
        if "if (" in body and value != "sValue":
            threshold = re.search(r"if\s*\(mod->(\w+)\s*>\s*("+NUM+r")\)\s*mod->\1\s*\*=\s*1\.0e-6;", body)
            assert threshold and threshold[1] == field, (name, body)
            transform = ("Doping", float(threshold[2]))
        result[name] = (field, KINDS[value], transform, body)
    assert len(result) == {5:758,6:836,7:892}[version]
    return result


def numeric(value):
    if value == "NMOS":
        return 1.
    if value == "PMOS":
        return -1.
    return float(value)


def strip_parens(tokens):
    while tokens[:1] == ["("] and tokens[-1:] == [")"]:
        depth = 0
        for index, token in enumerate(tokens):
            depth += (token == "(") - (token == ")")
            if depth == 0:
                break
        if index != len(tokens)-1:
            break
        tokens = tokens[1:-1]
    return tokens


def split_top(tokens, operator):
    depth = 0
    for index, token in enumerate(tokens):
        depth += (token == "(") - (token == ")")
        if depth == 0 and token == operator:
            return tokens[:index], tokens[index+1:]
    return None


def predicate(tokens):
    tokens = strip_parens(tokens)
    for symbol, op in (("||","Or"),("&&","And")):
        if parts := split_top(tokens, symbol):
            return (op, predicate(parts[0]), predicate(parts[1]))
    if tokens[0] == "!":
        return ("Not", predicate(tokens[1:]))
    if len(tokens) == 1 and tokens[0].startswith("model->") and tokens[0].endswith("Given"):
        return ("Given", tokens[0][7:-5])
    if len(tokens) == 3 and tokens[0].startswith("model->") and tokens[1] in ("==","!="):
        result = ("Equal", tokens[0][7:], int(numeric(tokens[2])))
        return ("Not",result) if tokens[1] == "!=" else result
    raise ValueError(f"Unknown predicate {tokens}")


def value(tokens):
    if tokens == ["ckt->CKTnomTemp"]:
        return ("Nominal",)
    if tokens == TOKEN.findall("2.0 * model->epsrox * EPS0 / PI * log(1.0 + 0.4e-6 / model->toxe)"):
        return ("Fringe",)
    if parts := split_top(tokens, "?"):
        test, alternatives = parts
        yes, no = split_top(alternatives, ":")
        return ("Choose", predicate(test), numeric("".join(yes)), numeric("".join(no)))
    if len(tokens) == 1 and tokens[0].startswith("model->"):
        return ("Copy", tokens[0][7:])
    return ("Literal", numeric("".join(tokens)))


class Parser:
    def __init__(self, source_text):
        self.tokens = TOKEN.findall(source_text)
        assert re.sub(r"\s+", "", source_text) == re.sub(r"\s+", "", "".join(self.tokens)), "unrecognized C token"
        self.i = 0

    def peek(self):
        return self.tokens[self.i] if self.i < len(self.tokens) else None

    def pop(self, expected=None):
        token = self.peek()
        if token is None or expected is not None and token != expected:
            raise ValueError(f"expected {expected}, found {token}, index {self.i}")
        self.i += 1
        return token

    def parenthesized(self):
        self.pop("(")
        start = self.i
        depth = 1
        while depth:
            token = self.pop()
            depth += (token == "(") - (token == ")")
        return self.tokens[start:self.i-1]

    def statement(self):
        token = self.pop()
        if token == "{":
            statements = []
            while self.peek() != "}":
                statements += self.statement()
            self.pop("}")
            return statements
        if token == "if":
            cond = predicate(self.parenthesized())
            yes = self.statement()
            no = []
            if self.peek() == "else":
                self.pop("else")
                no = self.statement()
            return [("If",cond,yes,no)]
        if token == ";":
            return []
        if token in ("printf","fprintf"):
            self.parenthesized()
            self.pop(";")
            return []
        assert token.startswith("model->"), token
        fields = [token[7:]]
        self.pop("=")
        while self.peek().startswith("model->") and self.tokens[self.i+1] == "=":
            fields.append(self.pop()[7:])
            self.pop("=")
        start = self.i
        while self.peek() != ";":
            self.pop()
        rhs = self.tokens[start:self.i]
        self.pop(";")
        if fields == ["version"]:
            assert rhs in (['"4.5.0"'], ['"4.6.4"'], ['copy','(','"4.7.0"',')'])
            return []  # Explicit typed revision selects the version independently.
        expr = value(rhs)
        return [("Set",field,expr) for field in reversed(fields)]

    def program(self):
        statements = []
        while self.peek() is not None:
            statements += self.statement()
        return statements


def instructions(statements):
    result = []
    for statement in statements:
        if statement[0] == "Set":
            result.append(statement)
            continue
        _, cond, yes, no = statement
        a, b = instructions(yes), instructions(no)
        if not a and not b:
            continue
        if b:
            result += [("Unless",cond,len(a)+1), *a, ("Skip",len(b)), *b]
        else:
            result += [("Unless",cond,len(a)), *a]
    return result


def literal(number):
    # Roundtrip decimal spelling, with groups to satisfy generated Rust lints.
    s = repr(float(number))
    whole, sep, exponent = s.partition("e")
    integer, dot, fractional = whole.partition(".")
    if len(fractional) > 4:
        fractional = "_".join(fractional[i:i+3] for i in range(0,len(fractional),3))
    if len(integer.lstrip("-")) > 4:
        sign = "-" if integer.startswith("-") else ""
        integer = sign + f"{abs(int(integer)):_}"
    return integer + dot + fractional + (sep+exponent if sep else "")


def generate_catalog(releases):
    mask_fields = collections.defaultdict(int)
    mask_inputs = {}
    programs = {}
    for version, (table, setup) in releases.items():
        mask = 1 << (version-5)
        for field in re.findall(r"model->(\w+)", setup):
            mask_fields[field.removesuffix("Given")] |= mask
        for name, (field, kind, conversion, _) in table.items():
            mask_fields[field] |= mask
            old = mask_inputs.get(name, (field,kind,conversion,0))
            assert old[:3] == (field,kind,conversion), (name,old,(field,kind,conversion))
            mask_inputs[name] = (field,kind,conversion,old[3]|mask)
        programs[version] = instructions(Parser(setup).program())
    field_names = sorted(mask_fields, key=str.lower)
    assert len(set(map(str.lower, field_names))) == len(field_names)
    ids = {field:index for index,field in enumerate(field_names)}
    preds = []
    pred_ids = {}
    ops = []
    op_ids = {}

    def intern_pred(cond):
        if cond not in pred_ids:
            op,*args = cond
            if op == "Given": args = [ids[args[0]]]
            elif op == "Equal": args = [ids[args[0]],args[1]]
            else: args = [intern_pred(arg) for arg in args]
            pred_ids[cond] = len(preds)
            preds.append(f"Predicate::{op}({', '.join(map(str,args))})")
        return pred_ids[cond]

    def expr(rule):
        op,*args = rule
        if op == "Literal": return f"ValueRule::Literal({literal(args[0])})"
        if op == "Copy": return f"ValueRule::Copy({ids[args[0]]})"
        if op == "Choose": return f"ValueRule::Choose({intern_pred(args[0])}, {literal(args[1])}, {literal(args[2])})"
        if op == "Fringe": return f"ValueRule::Fringe({ids['epsrox']}, {ids['toxe']})"
        return f"ValueRule::{op}"

    def intern_op(rule):
        if rule not in op_ids:
            op,*args = rule
            if op == "Set": rendered = f"Rule::Set({ids[args[0]]}, {expr(args[1])})"
            elif op == "Unless": rendered = f"Rule::Unless({intern_pred(args[0])}, {args[1]})"
            else: rendered = f"Rule::Skip({args[0]})"
            op_ids[rule] = len(ops)
            ops.append(rendered)
        return op_ids[rule]

    compiled = {version:[intern_op(op) for op in program] for version,program in programs.items()}
    text = [
        f"//! Generated setup facts from ngspice {REVISION}.",
        "//! Regenerate with `tools/generate_bsim4_model.py`.",
        "use super::{Conversion, Field, Input, InputKind, Predicate, Rule, ValueRule};",
        f"pub(super) const TYPE: usize = {ids['type']};",
        f"pub(super) const VERSION: usize = {ids['version']};",
        "pub(super) static FIELDS: &[Field] = &[",
    ]
    text += [f'    Field("{field.lower()}", {mask_fields[field]}),' for field in field_names]
    text += ["];","pub(super) static INPUTS: &[Input] = &["]
    for name,(field,kind,conversion,mask) in sorted(mask_inputs.items()):
        c = f"Conversion::Doping({literal(conversion[1])})" if isinstance(conversion,tuple) else f"Conversion::{conversion}"
        text.append(f'    Input("{name}", {ids[field]}, InputKind::{kind}, {c}, {mask}),')
    text += ["];","pub(super) static PREDICATES: &[Predicate] = &["]
    text += ["    "+entry+"," for entry in preds]
    text += ["];","pub(super) static RULES: &[Rule] = &["]
    text += ["    "+entry+"," for entry in ops]
    text += ["];"]
    for version,program in compiled.items():
        text.append(f"pub(super) static V{version}: &[u16] = &[")
        text += ["    "+", ".join(map(str,program[i:i+20]))+"," for i in range(0,len(program),20)]
        text.append("];")
    (ROOT/"src/bsim4_model/catalog.rs").write_text("\n".join(text)+"\n")
    print("shared fields",len(ids),"inputs",len(mask_inputs),"predicates",len(preds),"unique rules",len(ops),"program lengths", {v:len(p) for v,p in compiled.items()})
    return mask_fields


def witness_cases(version, table):
    cases = [
        ("default_n", []),
        ("default_p", [("pmos",1)]),
        ("override", [("pmos",1),("mobmod",2),("vth0",-0.52),("vtho",-0.6),
                      ("ndep",2e23),("lnsd",4e24),("pngate",2e24),("tnom",80),
                      ("lint",1e-8),("dlc",0),("wint",2e-8),("dwj",0),
                      ("drout",0.9),("ckappas",0.8),("toxe",2e-9)]),
        ("invalid_selectors", [(name,99) for name,(_,kind,_,_) in table.items() if kind=="Integer"]),
        ("gate_combined", [("aigsd",0.022),("aigs",0.05),("aigd",0.07),
                            ("laigsd",0.0004),("laigs",0.0009),("waigd",0.001),
                            ("bgidl",4e9),("lbgidl",0.0002),("wbgisl",0.)]),
        ("gate_separate", [("aigs",0.012),("aigd",0.016),("laigs",0.001),
                            ("laigsd",0.002),("paigd",0.0001),("agidl",0.001),
                            ("lagidl",0.04),("bgisl",0.),("mobmod",3)]),
        ("all_explicit", [(name, ((i % 7)+1)*0.125 if kind=="Real" else (i%4))
                          for i,(name,(_,kind,_,_)) in enumerate(table.items())
                          if kind in ("Real","Integer")]),
    ]
    return [(label, [(name,val) for name,val in inputs if name in table]) for label,inputs in cases]


def oracle(version, table, setup, mask_fields):
    fields = sorted(field for field,mask in mask_fields.items() if mask & (1 << (version-5)))
    numeric_fields = [field for field in fields if field != "version"]
    lines = [
        "#include <math.h>", "#include <stdio.h>",
        "#define NMOS 1", "#define PMOS -1", "#define TRUE 1",
        "#define CONSTCtoK 273.15", "#define EPS0 8.85418e-12", "#define PI 3.141592654",
        "#define copy(x) (x)", "#define printf(...) ((void)0)",
        "struct Model { double " + ",".join(numeric_fields) + ";",
        "int " + ",".join(f+"Given" for f in fields) + ";",
        "const char *version; };",
        "struct Circuit { double CKTnomTemp; };",
        "struct Value { double rValue; int iValue; const char *sValue; };",
        "int main(void) { struct Circuit c={315.15},*ckt=&c;",
    ]
    fixture_inputs = []
    for label, inputs in witness_cases(version, table):
        lines += ["{struct Model m={0},*model=&m,*mod=&m; struct Value v={0},*value=&v;"]
        for name,val in inputs:
            _,kind,_,body = table[name]
            if kind == "Real":
                lines.append(f"value->rValue={val:.17g};")
                raw_kind = "real"
            else:
                lines.append(f"value->iValue={int(val)};")
                raw_kind = "flag" if kind in ("Nmos","Pmos") else "integer"
            lines.append("{"+body+"}")
            lines.append(f'fprintf(stdout,"input {version} {label} {name} {raw_kind} {val:.17g}\\n");')
        lines.append(setup)
        for field in numeric_fields:
            lines.append(f'fprintf(stdout,"field {version} {label} {field.lower()} %.17g %d\\n",model->{field},model->{field}Given);')
        lines.append(f'fprintf(stdout,"version {version} {label} %s %d\\n",model->version,model->versionGiven);')
        lines.append("}")
    lines.append("return 0;}")
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory)
        (path/"oracle.c").write_text("\n".join(lines))
        subprocess.run(["cc","-std=c99","-O1","-ffp-contract=off",str(path/"oracle.c"),"-lm","-o",str(path/"oracle")],check=True)
        return subprocess.check_output([str(path/"oracle")],text=True)


def main():
    releases = {version:(setter_table(version),setup_text(version)) for version in (5,6,7)}
    fields = generate_catalog(releases)
    outputs = [oracle(version, table, setup, fields) for version,(table,setup) in releases.items()]
    (ROOT/"tests/fixtures/bsim4/model.tsv").write_text("".join(outputs))


if __name__ == "__main__":
    main()
