#!/usr/bin/env python3
"""Capture native source-position topology using the shared occurrence driver.

Usage: uv run --no-project python tools/capture_bsim3_soi_topology.py SOURCE CONFIG_INCLUDE BUILD FIXTURES
"""
from itertools import product
from pathlib import Path
import subprocess
import sys

source, include, build, fixtures = map(lambda value: Path(value).resolve(), sys.argv[1:])
build.mkdir(parents=True, exist_ok=True)
fixtures.mkdir(parents=True, exist_ok=True)
harness = Path(__file__).with_name('bsim3_soi_occurrence_oracle.c').resolve()
header = 'nodes\tbody\tthermal\tseries\tdebug\ttnodeout\tdrain\tsource\tbody_node\tcontact\ttemp_node\tbody_mode\tfloat\trbody\talloc'
fields = ('drain', 'source', 'body', 'contact', 'thermal', 'mode', 'float', 'rbody')
for level, family in [(55, 'fd'), (56, 'dd'), (57, 'pd')]:
    device = source / 'src/spicelib/devices' / ('bsim3soi_' + family)
    executable = build / f'topology-{level}'
    command = [
        'sccache', 'cc', '-std=gnu11', '-O2', '-ffp-contract=off',
        '-ffunction-sections', '-fdata-sections', '-Wl,--gc-sections',
        f'-DSOI_LEVEL={level}', '-DBSIM3_SOI_TOPOLOGY',
        '-I', str(include), '-I', str(source / 'src/include'), '-I', str(device),
        str(harness),
    ]
    command.extend(str(device / f'b3soi{family}{suffix}.c') for suffix in ('', 'mpar', 'par', 'set'))
    command.extend(['-lm', '-o', str(executable)])
    subprocess.run(command, cwd=build, check=True)
    cases = list(product(range(4, 8), range(3), range(3), range(4), [0], [None, False, True] if level == 57 else [None]))
    cases.extend((4, 0, 0, 0, debug, None) for debug in (-1, 1, 2))
    rows = [header]
    for nodes, body, thermal, series, debug, tnodeout in sorted(cases, key=lambda x: (*x[:5], -1 if x[5] is None else int(x[5]))):
        card = f'm rbody {12 if body == 1 else 0}\nm rbsh {20 if body == 2 else 0}\nm shmod {int(thermal != 0)}\nm rth0 {1000 if thermal == 2 else 0}\nm rsh {10 if series else 0}\ni nrd {int(bool(series & 1))}\ni nrs {int(bool(series & 2))}\ni debug {debug}\n'
        if tnodeout is not None:
            card += f'i tnodeout {int(tnodeout)}\n'
        result = subprocess.run([str(executable), str(nodes)], input=card, text=True, capture_output=True, cwd=build, check=True)
        observed, allocated = {}, []
        for line in result.stdout.splitlines():
            if line.startswith('topology:'):
                key, value = line.removeprefix('topology:').split('\t')
                observed[key] = value
            elif line.startswith('alloc:'):
                name, index = line.removeprefix('alloc:').split('\t')
                assert int(index) == 8 + len(allocated)
                allocated.append(name)
        assert set(observed) == set(fields)
        rows.append('\t'.join(map(str, (nodes, body, thermal, series, debug, '-' if tnodeout is None else int(tnodeout), *(observed[k] for k in fields), ','.join(allocated)))))
    (fixtures / f'{level}-topology.tsv').write_text('\n'.join(rows)+'\n')
    print(level, len(rows)-1, flush=True)
