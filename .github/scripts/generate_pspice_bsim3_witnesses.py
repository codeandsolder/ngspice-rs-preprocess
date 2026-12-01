"""Generate small independently authored PSpice selector and physical witnesses.

No ngspice-specific control commands. Each deck uses a single MOSFET and
terminal voltage sources; printed currents have the voltage-source sign.
"""

import argparse
import json
from itertools import product
from pathlib import Path

from capture_pspice_bsim3_witnesses import DeckCase


def generate(output: Path) -> list[DeckCase]:
    root = output.resolve() / "decks"
    root.mkdir(parents=True, exist_ok=True)
    selectors = (
        None,
        "3.1",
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
    base = "TOX=8N K1=.5 K2=-.02 MOBMOD=1"
    model32 = (
        " CAPMOD=3 XPART=0.5 RDSW=150 LINT=10N WINT=10N"
        " CJ=1M CJSW=2E-10 CJSWG=3E-10 TCJ=.001 TCJSW=.002 TCJSWG=.003"
        " CGSO=3E-10 CGDO=2E-10 NOIMOD=4 KF=1E-25"
    )
    cases: list[DeckCase] = []
    for level, selector, sign in product((6, 7), selectors, (1, -1)):
        label = "default" if selector is None else selector.replace(".", "_")
        family = "NMOS" if sign == 1 else "PMOS"
        version = "" if selector is None else f" VERSION={selector}"
        # The minimal deck separates selector admission from advanced model fields.
        card = f".MODEL MOD {family} LEVEL={level}{version} VTH0={sign * 0.6:g} {base}"
        initial, final, step = sign * 0.1, sign * 1.9, sign * 0.1
        deck = f"""Selector admission level={level} version={label} {family}
VD D 0 {sign * 0.1:g}
VG G 0 {sign * 0.8:g}
VS S 0 0
VB B 0 {-sign * 0.2:g}
M1 D G S B MOD L=1U W=5U AD=2P AS=3P PD=7U PS=9U NRD=0 NRS=0
{card}
.OPTIONS NUMDGT=8 TNOM=27 RELTOL=1E-7 ABSTOL=1E-14 VNTOL=1E-9
.TEMP 27 77
.DC VG {initial:g} {final:g} {step:g}
.PRINT DC I(VD) I(VS) I(VB)
.END
"""
        stem = f"l{level}_{label}_{family.lower()}"
        (root / f"{stem}_admission.cir").write_text(deck)
        cases.append(
            {
                "file": f"{stem}_admission.cir",
                "level": level,
                "selector": selector,
                "polarity": family,
                "analysis": "admission",
            }
        )
        if level != 7:
            continue
        for geom, (length, width) in enumerate(((1, 5), (0.6, 2))):
            for excited in ("D", "G", "S", "B"):
                voltages = {"D": sign * 0.1, "G": sign * 0.8, "S": 0, "B": -sign * 0.2}
                sources = "\n".join(
                    f"V{t} {t} 0 DC {v:g} AC {int(t == excited)}"
                    for t, v in voltages.items()
                )
                deck = f"""Complex terminal response {stem} geometry={geom} excitation={excited}
{sources}
M1 D G S B MOD L={length:g}U W={width:g}U AD=2P AS=3P PD=7U PS=9U NRD=0 NRS=0
{card}{model32}
.OPTIONS NUMDGT=8 TNOM=27 RELTOL=1E-7 ABSTOL=1E-14 VNTOL=1E-9
.TEMP 27 77
.AC LIN 3 1MEG 1G
.PRINT AC IR(VD) II(VD) IR(VG) II(VG)
.PRINT AC IR(VS) II(VS) IR(VB) II(VB)
.END
"""
                file = f"{stem}_g{geom}_ac{excited.lower()}.cir"
                (root / file).write_text(deck)
                cases.append(
                    {
                        "file": file,
                        "level": level,
                        "selector": selector,
                        "polarity": family,
                        "analysis": "ac",
                        "geometry": geom,
                        "excited": excited,
                    }
                )
        deck = f"""Transient terminal response {stem}
VD D 0 {sign * 0.1:g}
VG G 0 PWL(0 {sign * 0.2:g} 1N {sign * 0.2:g} 3N {sign * 1.8:g} 5N {sign * 1.8:g})
VS S 0 0
VB B 0 {-sign * 0.2:g}
M1 D G S B MOD L=1U W=5U AD=2P AS=3P PD=7U PS=9U NRD=0 NRS=0
{card}{model32}
.OPTIONS NUMDGT=8 TNOM=27 RELTOL=1E-7 ABSTOL=1E-14 VNTOL=1E-9
.TEMP 27 77
.TRAN .1N 5N 0 .025N
.PRINT TRAN I(VD) I(VG) I(VS) I(VB)
.END
"""
        file = f"{stem}_transient.cir"
        (root / file).write_text(deck)
        cases.append(
            {
                "file": file,
                "level": level,
                "selector": selector,
                "polarity": family,
                "analysis": "transient",
            }
        )
    (root.parent / "manifest.json").write_text(json.dumps(cases, indent=2) + "\n")
    return cases


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "output", type=Path, help="external directory for generated witnesses"
    )
    args = parser.parse_args()
    cases = generate(args.output)
    print(f"{len(cases)} decks")


if __name__ == "__main__":
    main()
