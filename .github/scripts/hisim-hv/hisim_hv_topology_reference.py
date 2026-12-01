"""HiSIM-HV setup topology oracle from actual native ngspice 47 OP node inventories."""

import re
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path

NODES = (
    "drain",
    "source",
    "gate",
    "body",
    "dbody",
    "sbody",
    "temp",
    "qi_nqs",
    "qb_nqs",
)
# RD, RS, RDVD, RSH, LRD/LRS: distinguish raw setup from size binning.
CARDS = (
    (0, 0, 0, 0, 0),
    (0.002, 0.003, 0, 0, 0),
    (0, 0, 0, 10, 0),
    (0, 0, 0.002, 0, 0.01),
    (0, 0, 0, 0, 0.01),
)
# Terminal encodings: 0 absent, 1 ground, 2 connected.
TERMINALS = ((0, 0), (1, 0), (2, 0), (1, 1), (1, 2), (2, 1), (2, 2))
# Correlate neither gate nor body network with thermal enable or substrate selector.
OCCURRENCES = (
    (0, 0, 0, 0, 1, 1),
    (1, 0, 1, 1, 2, 1),
    (0, 1, 1, 0, 1, 0),
    (1, 1, 0, 1, 0, 2),
    (1, 1, 1, 1, 2, 2),
    (0, 0, 1, 0, 0, 0),
)


def main() -> None:
    with (
        tempfile.TemporaryDirectory(prefix="hisim-topology-") as tmp,
        Path(sys.argv[1]).open("w", encoding="utf-8") as f,
    ):
        f.write(
            "# family corsrd cordrift card gate_sheet conqs; cosubnode coselfheat corg corbnet nrd nrs fifth sixth; native internal node bitmask\n"
        )
        for family, mode, drift, card, switches in product(
            (1, 2), range(4), (0, 1), range(len(CARDS)), (0, 1)
        ):
            if (family == 1 and drift) or (drift and mode not in (1, 3)):
                continue
            rd, rs, rdvd, rsh, binning = CARDS[card]
            extra = f"cordrift={drift} nover=1e17 loverld=5e-7" if family == 2 else ""
            model = (
                f"nmos level=73 version={'1.24' if family == 1 else '2.20'} corsrd={mode} "
                f"rd={rd} rs={rs} rdvd={rdvd} rsh={rsh} lrd={binning} lrs={binning} "
                f"rdict1=1 rdict2=1 rdslp1=0 rdslp2=0 rshg={10 * switches} conqs={switches} "
                f"cosym=0 coisti=0 coisub=0 coovlp=0 coadov=0 corg=1 corbnet=1 {extra}"
            )
            rows = [
                (occ, terms)
                for occ, terms in product(OCCURRENCES, TERMINALS)
                if occ[0] or terms[1] == 0
            ]
            deck = [
                "* wrapper title",
                "* native topology inventory",
                f".model xhv {model}",
            ]
            for i, ((sub, heat, gate, body, nrd, nrs), (fifth, sixth)) in enumerate(
                rows
            ):
                deck.extend(
                    f"V{node}{i} {node}{i} 0 0"
                    for node in ("d", "g", "s", "b", "x", "t")
                )
                optional = "".join(
                    " 0" if t == 1 else f" {node}{i}"
                    for t, node in ((fifth, "x"), (sixth, "t"))
                    if t
                )
                deck.append(
                    f"M{i} d{i} g{i} s{i} b{i}{optional} xhv l=3u w=30u nf=3 "
                    f"cosubnode={sub} coselfheat={heat} corg={gate} corbnet={body} nrd={nrd} nrs={nrs}"
                )
            saves = [f"v(m{i}#{node})" for i in range(len(rows)) for node in NODES]
            deck.extend(
                (
                    ".control",
                    "save v(d0) " + " ".join(saves),
                    "op",
                    "display",
                    "quit",
                    ".endc",
                    ".end",
                )
            )
            proc = subprocess.run(
                ["ngspice", "-b", "-n", "/dev/stdin"],
                check=False,
                input="\n".join(deck) + "\n",
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=120,
            )
            if proc.returncode or "No. of Data Rows : 1" not in proc.stdout:
                raise RuntimeError(
                    f"{family, mode, drift, card, switches}\n{proc.stdout}\n{proc.stderr}"
                )
            vectors = {
                (int(i), node)
                for i, node in re.findall(
                    r"(?m)^\s*m(\d+)#(\w+)\s+: voltage", proc.stdout
                )
            }
            for i, (occ, terms) in enumerate(rows):
                mask = sum(
                    1 << bit for bit, node in enumerate(NODES) if (i, node) in vectors
                )
                f.write(
                    " ".join(
                        map(
                            str,
                            (
                                family,
                                mode,
                                drift,
                                card,
                                10 * switches,
                                switches,
                                *occ,
                                *terms,
                                mask,
                            ),
                        )
                    )
                    + "\n"
                )
            if proc.stderr.strip():
                print(proc.stderr, file=sys.stderr)


if __name__ == "__main__":
    main()
