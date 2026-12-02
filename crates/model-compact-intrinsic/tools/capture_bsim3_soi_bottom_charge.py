#!/usr/bin/env python3
"""Capture the unchanged native extrinsic bottom-charge block of each load routine.

Usage: uv run --no-project python tools/capture_bsim3_soi_bottom_charge.py SOURCE CONFIG_INCLUDE BUILD FIXTURES
"""
from pathlib import Path
import math
import re
import subprocess
import sys

source, include, build, fixtures = map(lambda value: Path(value).resolve(), sys.argv[1:])
build.mkdir(parents=True, exist_ok=True)
harness = Path(__file__).with_name('bsim3_soi_occurrence_oracle.c').resolve()
for level, family in [(55, 'fd'), (56, 'dd'), (57, 'pd')]:
    device = source / 'src/spicelib/devices' / ('bsim3soi_' + family)
    native = (device / f'b3soi{family}ld.c').read_text()
    start = native.index('/* Extrinsic Bottom S/D to substrate charge */')
    end = re.search(r'here->B3SOI\w+qde \*= model->B3SOI\w+type;', native[start:])
    assert end is not None
    (build / 'bottom-charge.inc').write_text(native[start:start+end.end()]+'\n')
    executable = build / f'bottom-{level}'
    command = [
        'sccache', 'cc', '-std=gnu11', '-O2', '-ffp-contract=off',
        '-ffunction-sections', '-fdata-sections', '-Wl,--gc-sections',
        f'-DSOI_LEVEL={level}', '-DBSIM3_SOI_BOTTOM_CHARGE',
        '-I', str(build), '-I', str(include), '-I', str(source / 'src/include'), '-I', str(device),
        str(harness),
    ]
    command.extend(str(device / f'b3soi{family}{suffix}.c') for suffix in ('', 'mpar', 'par', 'set', 'temp', 'check'))
    command.extend(['-lm', '-o', str(executable)])
    subprocess.run(command, cwd=build, check=True)
    for fixture in sorted(fixtures.glob('57-*.txt' if level == 57 else 'fd-dd-*.txt')):
        source_card, previous = fixture.read_text().split('---\n',1)
        header, *inputs = source_card.splitlines()
        assert header.startswith('# ambient Kelvin ')
        result = subprocess.run([str(executable), header.removeprefix('# ambient Kelvin ')], input='\n'.join(inputs)+'\n', text=True, capture_output=True, cwd=build, check=True)
        rows = [line for line in result.stdout.splitlines() if '\t' in line]
        assert len(rows)==28 and all(len(row.split('\t'))==6 and all(math.isfinite(float(x)) for x in row.split('\t')) for row in rows), (fixture,result.stdout)
        output='\n'.join(rows)+'\n'
        if level==56:
            assert output==previous, (fixture,'FD/DD native bottom charge differs')
        else:
            fixture.write_text(source_card+'---\n'+output)
        print(level,fixture.name,len(rows),flush=True)
