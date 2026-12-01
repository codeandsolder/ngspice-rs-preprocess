"""Common execution and extraction primitives for independent native oracles."""

import math
import re
import subprocess
import sys
from collections.abc import Callable, Iterator, Sequence
from decimal import Decimal
from itertools import product
from pathlib import Path
from typing import TextIO

REVISION = "972dbf45db1e47d18bc4fda5d8bb829aff2d0e05"


def c_rows(
    source: str, directory: str | Path, cases: Sequence[Sequence[float]]
) -> list[str]:
    """Compile the supplied C source with managed sccache and evaluate every case."""
    c, exe = Path(directory) / "oracle.c", Path(directory) / "oracle"
    c.write_text(source)
    subprocess.run(
        ["sccache", "cc", "-std=c11", "-O2", str(c), "-lm", "-o", str(exe)],
        check=True,
    )
    result = subprocess.run(
        [str(exe)],
        input="".join(" ".join(map(str, row)) + "\n" for row in cases),
        text=True,
        capture_output=True,
        check=True,
    )
    rows = result.stdout.splitlines()
    assert len(rows) == len(cases)
    return rows


def write_c_rows(
    file: TextIO,
    version: int,
    source: str,
    directory: str | Path,
    cases: Sequence[Sequence[float]],
    *,
    strip: bool = False,
) -> None:
    for case, row in zip(cases, c_rows(source, directory, cases), strict=True):
        assert all(math.isfinite(float(x)) for x in row.split()), (case, row)
        file.write(
            " ".join(map(str, (version, *case)))
            + " "
            + (row.strip() if strip else row)
            + "\n"
        )


def differential_rows[T: (float, Decimal)](
    source: str,
    directory: str | Path,
    cases: Sequence[Sequence[float]],
    gradients: Sequence[Sequence[float]],
    steps: Sequence[float],
    width: int,
    parse: Callable[[str], T],
    derivative: Callable[[T, T, int], T],
) -> Iterator[tuple[T, ...]]:
    """Evaluate the same central stencil used by the independent source witnesses."""
    queries: list[Sequence[float]] = []
    for case in cases:
        queries.append(case)
        for axis, step in enumerate(steps):
            queries.extend(
                tuple(
                    value + sign * step * gradients[i][axis]
                    if i < len(gradients)
                    else value
                    for i, value in enumerate(case)
                )
                for sign in (-1, 1)
            )
    rows = [
        tuple(map(parse, row.split())) for row in c_rows(source, directory, queries)
    ]
    stride = 1 + 2 * len(steps)
    for i, case in enumerate(cases):
        values = rows[i * stride : (i + 1) * stride]
        result = (
            *values[0],
            *(
                derivative(values[2 * a + 2][j], values[2 * a + 1][j], a)
                for j in range(width)
                for a in range(len(steps))
            ),
        )
        assert all(map(math.isfinite, result)), (case, result)
        yield result


def source_file(root: Path, version: int, name: str) -> str:
    return subprocess.check_output(
        [
            "git",
            "-C",
            str(root),
            "show",
            f"{REVISION}:src/spicelib/devices/hisimhv{version}/{name}",
        ],
        text=True,
    )


def evaluation_source(root: Path, version: int) -> str:
    base = "hsmhv" if version == 1 else "hsmhv2"
    return source_file(root, version, base + "eval.c")


def extract_macros(source: str, names: Sequence[str]) -> list[str]:
    macros = []
    for name in names:
        start = source.index("#define " + name + "(")
        match = re.search(r"(?m)^\s*}[^\S\n]*$", source[start:])
        assert match is not None, "Pinned C source block not found"
        end = match.end() + start
        macros.append(source[start:end].replace("sqrt (", "sqrtl ("))
    return macros


def depletion_sources(root: Path) -> tuple[str, str]:
    dep = source_file(root, 2, "hsmhv2eval_dep.h")
    eval_c = evaluation_source(root, 2)
    macros = eval_c[
        eval_c.index("#define Fn_CP(") : eval_c.index(
            "/*---------------------------------------------------*",
            eval_c.index("#define Fn_SL_CP("),
        )
    ]
    return dep, macros


def source_endpoint_code(dep: str, *, postsolve: bool) -> str:
    code = dep[
        dep.index("/* define local variavles */") : dep.index(
            "       if( flg_conv == 0 )"
        )
    ]
    if postsolve:
        code += (
            '\nif (!flg_conv) { puts("0"); continue; }\n'
            + dep[
                dep.index("      /* caluculate derivative */") : dep.index(
                    "Qn_delta_dT =  cnst0_dT"
                )
                + len("Qn_delta_dT =  cnst0_dT * T5 + here->HSMHV2_cnst0 * T5_dT ;")
            ]
        )
    return code


def drain_endpoint_code(dep: str) -> tuple[str, int]:
    code = source_endpoint_code(dep, postsolve=True)
    start = dep.index("       if( Vds <= 0.0e0 )")
    end = dep.index("         if( flg_conv == 0 )", start)
    # Native drain loop starts after the source charge solve. Supply its
    # already-conditioned effective quasi-Fermi potential directly.
    code += "\n" + dep[start:end]
    return code, end


def source_endpoint_cases() -> list[tuple[float, ...]]:
    return list(
        product(
            (-8.0, -4.0, -2.0, -1.0, -0.3, 0.0, 0.3, 1.0, 3.0, 8.0),
            (-0.1, -0.8, -3.0),
            (27.0, 38.0, 44.0),
            (0.0015, 0.004),
            (5e22, 1e23, 3e23),
            (5e22, 2e23),
            (1e16,),
            (1e-7, 2e-7, 5e-7),
        )
    )


def drain_endpoint_cases() -> list[tuple[float, ...]]:
    return list(
        product(
            (-6.0, -2.0, -0.3, 0.0, 0.5, 2.0, 5.0, 8.0),
            (-0.1, -0.8, -3.0),
            (27.0, 44.0),
            (0.0015, 0.004),
            (5e22, 1e23, 3e23),
            (5e22, 2e23),
            (1e16,),
            (1e-7, 2e-7, 5e-7),
            (0.01, 0.3, 1.0, 3.0),
        )
    )


def run_single_point(
    deck: Sequence[str],
    directory: str | Path,
    executable: str = "ngspice",
    *,
    no_init: bool = False,
) -> subprocess.CompletedProcess[str]:
    args = [executable, "-b", *(["-n"] if no_init else []), "/dev/stdin"]
    proc = subprocess.run(
        args,
        check=False,
        input="\n".join(deck) + "\n",
        text=True,
        capture_output=True,
        cwd=directory,
        timeout=120,
    )
    if proc.returncode or "No. of Data Rows : 1" not in proc.stdout:
        raise RuntimeError(proc.stdout + proc.stderr)
    if proc.stderr.strip():
        print(proc.stderr, file=sys.stderr)
    return proc


def device_asks(stdout: str) -> dict[tuple[int, str], float]:
    return {
        (int(i), name): float(value)
        for i, name, value in re.findall(r"@m(\d+)\[(\w+)\]\s*=\s*([^\s]+)", stdout)
    }


def scalar_prints(stdout: str) -> dict[str, float]:
    return {
        name: float(value)
        for name, value in re.findall(r"(?m)^([^\s]+)\s*=\s*([^\s]+)", stdout)
    }


type Geometry = tuple[float, float, float, float]
type BiasRow = tuple[Geometry, float, float, float]
type OrientedBiasRow = tuple[Geometry, bool, float, float, float]


def clamped_op_devices(
    deck: list[str],
    rows: Sequence[BiasRow],
    polarity: int,
    observables: Sequence[str],
) -> None:
    for i, ((length, width, m, nf), vg, vd, vb) in enumerate(rows):
        deck.extend(
            (
                f"Vd{i} d{i} 0 {polarity * vd}",
                f"Vg{i} g{i} 0 {polarity * vg}",
                f"Vb{i} b{i} 0 {polarity * vb}",
                f"M{i} d{i} g{i} 0 b{i} xhv l={length} w={width} m={m} nf={nf}",
            )
        )
    deck.extend((".control", "set numdgt=16", "op"))
    deck.extend(
        "print " + " ".join(f"@m{i}[{name}]" for name in observables)
        for i in range(len(rows))
    )
    deck.extend(("quit", ".endc", ".end"))


def paired_charge_rows(
    deck: list[str],
    rows: Sequence[BiasRow],
    polarity: int,
    directory: str,
    *,
    reverse: bool = False,
) -> Iterator[tuple[float, ...]]:
    for i, ((length, width, m, nf), vg, vd, vb) in enumerate(rows):
        dv, gv, bv = (-vd, vg - vd, vb - vd) if reverse else (vd, vg, vb)
        deck.extend(
            (
                f"Vd{i} d{i} 0 {polarity * dv}",
                f"Vg{i} g{i} 0 {polarity * gv}",
                f"Vb{i} b{i} 0 {polarity * bv}",
            )
        )
        for k, card in enumerate(("baseline", "active")):
            deck.append(
                f"M{2 * i + k} d{i} g{i} 0 b{i} {card} l={length} w={width} m={m} nf={nf}"
            )
    deck.extend((".control", "set numdgt=16", "op"))
    deck.extend(
        "print " + " ".join(f"@m{i}[{name}]" for name in ("qg", "qd", "qb"))
        for i in range(2 * len(rows))
    )
    deck.extend(("quit", ".endc", ".end"))
    values = device_asks(run_single_point(deck, directory).stdout)
    assert len(values) == len(rows) * 6
    for i in range(len(rows)):
        yield tuple(
            values[2 * i + 1, name] - values[2 * i, name] for name in ("qg", "qd", "qb")
        )


def prime_series_rows(
    deck: list[str],
    rows: Sequence[OrientedBiasRow],
    polarity: int,
    directory: str,
    *,
    substrate: bool,
    extra_instance: str = "",
) -> Iterator[tuple[float, ...]]:
    saves = []
    for i, ((length, width, m, nf), reverse, vg, vd, vb) in enumerate(rows):
        dv, gv, bv = (-vd, vg - vd, vb - vd) if reverse else (vd, vg, vb)
        sub = -0.3 if not reverse else -vd - 0.3
        deck.extend(
            (
                f"Vd{i} d{i} 0 {polarity * dv}",
                f"Vg{i} g{i} 0 {polarity * gv}",
                f"Vb{i} b{i} 0 {polarity * bv}",
                f"Vs{i} s{i} 0 0",
                f"Vsub{i} sub{i} 0 {polarity * sub}",
            )
        )
        terminal = f" sub{i}" if substrate else ""
        deck.append(
            f"M{i} d{i} g{i} s{i} b{i}{terminal} active l={length} w={width} m={m} nf={nf} nrd=2 nrs=1{extra_instance}"
        )
        saves.extend(
            (
                f"v(m{i}#drain)",
                f"v(m{i}#source)",
                f"@m{i}[ids]",
                f"i(vd{i})",
                f"i(vs{i})",
            )
        )
    deck.extend((".control", "set numdgt=16", "save " + " ".join(saves), "op"))
    deck.extend("print " + item for item in saves)
    deck.extend(("quit", ".endc", ".end"))
    proc = run_single_point(deck, directory, no_init=True)
    values = scalar_prints(proc.stdout)
    assert all(name in values for name in saves), (
        len(values),
        proc.stdout[-1000:],
        proc.stderr[-1000:],
    )
    for i, (_, reverse, _, vd, _) in enumerate(rows):
        yield (
            -0.3 if not reverse else -vd - 0.3,
            polarity * values[f"v(m{i}#drain)"],
            polarity * values[f"v(m{i}#source)"],
            -polarity * values[f"i(vd{i})"],
            -polarity * values[f"i(vs{i})"],
            values[f"@m{i}[ids]"],
        )


def write_paired_charge_rows(
    file: TextIO,
    deck: list[str],
    rows: Sequence[BiasRow],
    prefix: tuple[int, int, float],
    config: int,
    directory: str,
    *,
    reverse: bool = False,
) -> None:
    charges = paired_charge_rows(deck, rows, prefix[1], directory, reverse=reverse)
    file.writelines(
        " ".join(map(str, (*prefix, *geometry, config, vg, vd, vb, *charge))) + "\n"
        for (geometry, vg, vd, vb), charge in zip(rows, charges, strict=True)
    )


def write_prime_series_rows(
    file: TextIO,
    deck: list[str],
    rows: Sequence[OrientedBiasRow],
    prefix: tuple[float, ...],
    polarity: int,
    config: int,
    directory: str,
    *,
    substrate: bool,
    extra_instance: str = "",
) -> None:
    results = prime_series_rows(
        deck,
        rows,
        polarity,
        directory,
        substrate=substrate,
        extra_instance=extra_instance,
    )
    file.writelines(
        " ".join(
            map(
                str,
                (
                    *prefix,
                    *geometry,
                    config,
                    int(substrate),
                    int(reverse),
                    vg,
                    vd,
                    vb,
                    *result,
                ),
            )
        )
        + "\n"
        for (geometry, reverse, vg, vd, vb), result in zip(rows, results, strict=True)
    )


def write_stencil_rows(
    file: TextIO,
    version: int,
    source: str,
    directory: str | Path,
    cases: Sequence[Sequence[float]],
    gradients: Sequence[Sequence[float]],
    width: int,
    *,
    decimal: bool,
) -> None:
    if decimal:
        values = differential_rows(
            source,
            directory,
            cases,
            gradients,
            (1e-5, 1e-5, 1e-5, 1e-3),
            width,
            Decimal,
            lambda high, low, axis: (
                (high - low) / Decimal("0.002" if axis == 3 else "0.00002")
            ),
        )
    else:
        values = differential_rows(
            source,
            directory,
            cases,
            gradients,
            (1e-6,) * 4,
            width,
            float,
            lambda high, low, axis: (high - low) / 2e-6,
        )
    file.writelines(
        " ".join(map(str, (version, *case, *result))) + "\n"
        for case, result in zip(cases, values, strict=True)
    )
