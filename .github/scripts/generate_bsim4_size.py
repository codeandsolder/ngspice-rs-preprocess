"""Generate exact-release binning facts and independent native C witnesses.

Run with uv run --no-project python <script> <ngspice-checkout>.
Only the generated field-membership facts and numeric outputs are retained.
The temporary C oracle executes the original source expressions.
"""

import collections
import pathlib
import re
import subprocess
import sys
import tempfile

REVISION = "059066b532f7073fccf4173ef269309eafdc7f0c"
ROOT = pathlib.Path(__file__).resolve().parents[2] / "crates/model-compact-intrinsic"
SOURCE = pathlib.Path(sys.argv[1]).resolve()
COMPILER = sys.argv[2:] or ["cc"]

# Geometry defaults are identical across the three releases.
GEOMETRY = [
    "Lint",
    "Ll",
    "Lln",
    "Lw",
    "Lwn",
    "Lwl",
    "Llc",
    "Lwc",
    "Lwlc",
    "Wint",
    "Wl",
    "Wln",
    "Ww",
    "Wwn",
    "Wwl",
    "Wlc",
    "Wwc",
    "Wwlc",
    "dlc",
    "dwc",
    "dwj",
    "xl",
    "xw",
]
OUTPUT = ["leff", "weff", "leffCV", "weffCV", "weffCJ"]
GEOMETRY_CASES: list[tuple[float, float, float, int, dict[str, float]]] = [
    (1e-6, 8e-6, 4, 1, {}),
    (
        2e-6,
        7e-6,
        2,
        0,
        {
            "Lint": 2e-8,
            "Wint": -1e-8,
            "Ll": 3e-15,
            "Lw": 5e-15,
            "Lwl": -1e-21,
            "Wl": 8e-15,
            "Ww": -4e-15,
            "Wwl": 3e-21,
            "xl": 1e-8,
            "xw": -2e-8,
        },
    ),
    (
        0.18e-6,
        1.6e-6,
        3,
        1,
        {
            "Lint": 1e-8,
            "Wint": 2e-8,
            "Lln": 0.5,
            "Lwn": 0.75,
            "Wln": 1.25,
            "Wwn": 0.5,
            "Ll": 1e-12,
            "Lw": -1e-13,
            "Lwl": 1e-17,
            "Wl": 1e-17,
            "Ww": 2e-12,
            "Wwl": -2e-21,
            "dlc": 0.0,
            "dwc": 0.0,
            "dwj": -1e-8,
            "Llc": 0.0,
            "Lwc": 3e-13,
            "Lwlc": 0.0,
            "Wlc": 0.0,
            "Wwc": 0.0,
            "Wwlc": 0.0,
        },
    ),
    (
        0.6e-6,
        1.7e-6,
        1.5,
        0,
        {
            "Lint": -3e-9,
            "Wint": 8e-9,
            "dwc": 15e-9,
            "Wlc": 2e-15,
            "Wwc": 4e-15,
            "Wwlc": 1e-21,
        },
    ),
]


def source(version: int, suffix: str) -> str:
    path = f"src/spicelib/devices/bsim4v{version}/b4v{version}{suffix}.c"
    raw = subprocess.check_output(
        ["git", "-C", str(SOURCE), "show", f"{REVISION}:{path}"], text=True
    )
    return re.sub(r"/\*.*?\*/", "", raw, flags=re.DOTALL).replace(
        f"BSIM4v{version}", ""
    )


def binning(text: str) -> list[tuple[str, str]]:
    section = text[text.index("pParam->cdsc =") : text.index("PowWeffWr =")]
    rows = []
    for match in re.finditer(r"pParam->(\w+)\s*=\s*([^;]+);", section):
        name, expr = str(match[1]), str(match[2])
        if "Inv_" not in expr:
            continue
        expected = f"model->{name} + model->l{name} * Inv_L + model->w{name} * Inv_W + model->p{name} * Inv_LW"
        assert " ".join(expr.split()) == expected, (name, expr)
        rows.append((name, expr))
    assert len({name for name, _ in rows}) == len(rows)
    return rows


def geometry_defaults(text: str) -> list[tuple[str, str]]:
    result = []
    for match in re.finditer(
        r"if\s*\(!model->(\w+)Given\)\s*model->\1\s*=\s*([^;]+);", text
    ):
        name, expr = str(match[1]), str(match[2])
        if name in GEOMETRY:
            result.append((name, expr))
    assert {name for name, _ in result} == set(GEOMETRY)
    return result


def geometry_equations(text: str) -> str:
    section = text[text.index("Lnew = here->l") : text.index("pParam->cdsc =")]
    # Preserve the C arithmetic and conditional BINUNIT branches. Exclude
    # simulator diagnostic callbacks; the chosen fixture dimensions are valid.
    section = re.sub(r"if\s*\(pParam->\w+ <= 0\.0\)\s*\{[^}]*\}", "", section)
    assert "SPfrontEnd" not in section
    return section


def witness(version: int, temp: str, setup: str, rows: list[tuple[str, str]]) -> str:
    names = {name for name, _ in rows}
    model_fields = set(GEOMETRY) | {"binUnit"}
    for name in names:
        model_fields.update([name, "l" + name, "w" + name, "p" + name])
    p_fields = names | set(OUTPUT) | {"dl", "dw", "dlc", "dwc", "dwj"}
    lines = [
        "#include <math.h>",
        "#include <stdio.h>",
        "struct Model { double " + ",".join(sorted(model_fields)) + "; };",
        "struct Size { double " + ",".join(sorted(p_fields)) + "; };",
        "struct Here { double l,w,nf; };",
        "int main(void) {",
    ]
    for case, (length, width, fingers, unit, given) in enumerate(GEOMETRY_CASES):
        lines += [
            "{ struct Model m={0},*model=&m; struct Size p={0},*pParam=&p;",
            f"struct Here h={{{length:.17g},{width:.17g},{fingers:.17g}}},*here=&h;",
            "double Lnew,Wnew,T0,T1,T2,T3,tmp1,tmp2,Inv_L,Inv_W,Inv_LW;",
            f"model->binUnit={unit};",
        ]
        for name, value in given.items():
            lines.append(f"model->{name}={value:.17g};")
        for name, expr in geometry_defaults(setup):
            if name not in given:
                lines.append(f"model->{name}={expr};")
        lines.append(geometry_equations(temp))
        lines.append(f'printf("size {version} {case}");')
        for name in [*OUTPUT, "Inv_L", "Inv_W", "Inv_LW"]:
            expr = name if name.startswith("Inv_") else f"pParam->{name}"
            lines.append(f'printf(" %.17g",{expr});')
        lines.append('puts("");')
        # All coefficients are nonzero and the L/W/P dependencies are distinct.
        # SI coefficients are scaled to the corresponding physical units.
        scale = 1.0 if unit else 1e-6
        for index, (name, expr) in enumerate(rows):
            base = (index + 1) * 0.125
            terms = [base, -0.75 * scale, 0.375 * scale, -0.0625 * scale * scale]
            for member, value in zip(
                [name, "l" + name, "w" + name, "p" + name], terms, strict=False
            ):
                lines.append(f"model->{member}={value:.17g};")
            lines.append(f"pParam->{name}={expr};")
            lines.append(
                f'printf("bin {version} {case} {name} %.17g %.17g %.17g %.17g %.17g\\n",'
                + ",".join(f"(double)({v:.17g})" for v in terms)
                + f",pParam->{name});"
            )
        lines.append("}")
    lines.append("return 0; }")
    with tempfile.TemporaryDirectory() as directory:
        path = pathlib.Path(directory)
        (path / "oracle.c").write_text("\n".join(lines))
        subprocess.run(
            [
                *COMPILER,
                "-std=c99",
                "-O2",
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
    masks: dict[str, int] = collections.defaultdict(int)
    fixtures = []
    for version, count in [(5, 133), (6, 143), (7, 155)]:
        temp, setup = source(version, "temp"), source(version, "set")
        rows = binning(temp)
        assert len(rows) == count
        for name, _ in rows:
            masks[name] |= 1 << (version - 5)
        fixtures.append(witness(version, temp, setup, rows))
    (ROOT / "src/bsim4_size/catalog.rs").write_text(
        f"//! Generated field facts from ngspice {REVISION}, b4v5/v6/v7temp.c.\n"
        "//! Regenerate with `.github/scripts/generate_bsim4_size.py`.\n"
        "pub(super) const BINNED: &[(&str, u8)] = &[\n"
        + "".join(f'    ("{name}", {mask}),\n' for name, mask in sorted(masks.items()))
        + "];\n"
    )
    (ROOT / "tests/fixtures/bsim4/size.tsv").write_text("".join(fixtures))


if __name__ == "__main__":
    main()
