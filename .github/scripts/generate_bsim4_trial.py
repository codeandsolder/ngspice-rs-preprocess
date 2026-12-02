"""Generate native limiter witnesses from each exact pinned BSIM4 load."""

import random
import subprocess
import tempfile
from pathlib import Path

from generate_bsim4_size import COMPILER, REVISION, ROOT, SOURCE, source

VOLTAGES = ("vds", "vgs", "vbs", "vges", "vgms", "vdbs", "vsbs", "vdes", "vses")


def limiter_functions() -> str:
    text = subprocess.check_output(
        ["git", "-C", str(SOURCE), "show", f"{REVISION}:src/spicelib/devices/devsup.c"],
        text=True,
    )
    start = text.index("double\nDEVlimvds")
    end = text.index("/* DEVlimitlog", start)
    return text[start:end]


def native_block(version: int) -> str:
    text = source(version, "ld")
    start = text.index("von = here->von;")
    end = text.index("vgb = vgs - vbs;", start)
    end = text.rindex("vbd = vbs - vds;", start, end)
    end = text.rindex("}", start, end)
    block = text[start:end]
    assert block.count("{") == block.count("}")
    assert "vsbd = vsbs - vds;" in block
    return block


def witness(version: int) -> str:
    state = ", ".join((*VOLTAGES, "vbd", "vdbd"))
    code = [
        "#include <math.h>",
        "#include <stdio.h>",
        "#define MAX(a,b) ((a) > (b) ? (a) : (b))",
        "#define MIN(a,b) ((a) < (b) ? (a) : (b))",
        "#define CONSTvt0 (1.38064852e-23 * 300.15 / 1.6021766208e-19)",
        limiter_functions(),
        f"struct Here {{int {state}; int rgateMod, rbodyMod; double von;}};",
        "struct Model {int rdsMod; double vcrit;};",
        "struct Circuit {double *CKTstate0;};",
        "static void run(int series, double threshold, double *old, double *raw) {",
        "double previous[11];",
        "for(int i=0;i<9;i++) previous[i]=old[i];",
        "previous[9]=old[2]-old[0]; previous[10]=old[5]-old[0];",
        "struct Here h={0,1,2,3,4,5,6,7,8,9,10,3,1,threshold},*here=&h;",
        "struct Model m={series,CONSTvt0*log(CONSTvt0/(sqrt(2.)*1e-14))},*model=&m;",
        "struct Circuit c={previous},*ckt=&c;",
        "int Check=0,Check1=0,Check2=0;",
        "double "
        + ",".join(f"{name}=raw[{i}]" for i, name in enumerate(VOLTAGES))
        + ";",
        "double von, vgd=vgs-vds, vged=vges-vds, vgmd=vgms-vds, vbd=vbs-vds, vdbd=vdbs-vds, vsbd, vsbdo;",
        "double vgdo=old[1]-old[0], vgedo=old[3]-old[0], vgmdo=old[4]-old[0];",
        native_block(version),
        f'printf("{version} %d %.17g",series,threshold);',
        'for(int i=0;i<9;i++) printf(" %.17g",old[i]);',
        'for(int i=0;i<9;i++) printf(" %.17g",raw[i]);',
        'printf(" ' + " ".join(["%.17g"] * 9) + '\\n",' + ",".join(VOLTAGES) + ");",
        "}",
        "int main(void) {",
    ]
    rng = random.Random(140)
    for series in (0, 1):
        for case in range(256):
            old = [rng.uniform(-5.0, 5.0) for _ in VOLTAGES]
            raw = [v + rng.uniform(-20.0, 20.0) for v in old]
            threshold = rng.uniform(-0.5, 2.0)
            if case % 8 == 0:
                raw = [v + rng.uniform(-0.04, 0.04) for v in old]
            initial = ",".join(format(v, ".17g") for v in old)
            proposed = ",".join(format(v, ".17g") for v in raw)
            code.append(
                f"{{double old[]={{{initial}}}, raw[]={{{proposed}}}; run({series},{threshold:.17g},old,raw);}}"
            )
    code.append("return 0;}")
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory)
        (path / "oracle.c").write_text("\n".join(code))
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
    target = ROOT.parent / "model-kernel-bsim/tests/fixtures/bsim4/trial.tsv"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("".join(witness(v) for v in (5, 6, 7)))


if __name__ == "__main__":
    main()
