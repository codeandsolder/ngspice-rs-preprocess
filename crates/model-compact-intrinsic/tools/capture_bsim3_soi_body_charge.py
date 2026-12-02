#!/usr/bin/env python3
"""Extract the unchanged intrinsic body-junction charge equations.
Run with native diffusion-current inputs zero to isolate depletion storage.
Usage: uv run --no-project python capture_bsim3_soi_body_charge.py SOURCE CONFIG_INCLUDE BUILD FIXTURES
"""
from pathlib import Path
import math
import subprocess
import sys

source, include, build, fixtures = map(lambda value: Path(value).resolve(), sys.argv[1:])
build.mkdir(parents=True, exist_ok=True)
harness = Path(__file__).with_name('bsim3_soi_occurrence_oracle.c').resolve()
for level, family in [(55, 'fd'), (56, 'dd'), (57, 'pd')]:
    device = source / 'src/spicelib/devices' / ('bsim3soi_' + family)
    native = (device / f'b3soi{family}ld.c').read_text()
    start = native.index('qjs = qjd = 0.0;', native.index('finished: /* returning Values to Calling Routine */')) if level == 55 else native.index('/* Intrinsic S/D junction charge */')
    end = native.index('qdrn -= qjd;', start)
    (build / 'body-charge.inc').write_text(native[start:end])
    executable = build / f'body-{level}'
    command = [
        'sccache', 'cc', '-std=gnu11', '-O2', '-ffp-contract=off',
        '-ffunction-sections', '-fdata-sections', '-Wl,--gc-sections',
        f'-DSOI_LEVEL={level}', '-DBSIM3_SOI_BODY_CHARGE',
        '-I', str(build), '-I', str(include), '-I', str(source / 'src/include'), '-I', str(device),
        str(harness),
    ]
    command.extend(str(device / f'b3soi{family}{suffix}.c') for suffix in ('', 'mpar', 'par', 'set', 'temp', 'check'))
    command.extend(['-lm', '-o', str(executable)])
    subprocess.run(command, cwd=build, check=True)
    for fixture in sorted(fixtures.glob(f'{level}-*.txt')):
        source_card, _ = fixture.read_text().split('---\n',1)
        header, *inputs = source_card.splitlines()
        result = subprocess.run([str(executable), header.removeprefix('# ambient Kelvin ')], input='\n'.join(inputs)+'\n', text=True, capture_output=True, cwd=build, check=True)
        rows = [line for line in result.stdout.splitlines() if '\t' in line]
        assert len(rows)==11 and all(len(row.split('\t'))==6 and all(math.isfinite(float(x)) for x in row.split('\t')) for row in rows), (fixture,result.stdout)
        fixture.write_text(source_card+'---\n'+'\n'.join(rows)+'\n')
        print(level,fixture.name,len(rows),flush=True)
