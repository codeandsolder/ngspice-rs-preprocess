#!/usr/bin/env python3
"""Replay source cards against the original native setup/temp/check routines.

Usage: uv run --no-project python tools/capture_bsim3_soi_temperature.py SOURCE CONFIG_INCLUDE BUILD FIXTURES
Inputs are the checked-in source cards and ambient temperatures in FIXTURES.
Rewrites the observed portion only after checking completeness and finiteness.
"""
import math
from pathlib import Path
import subprocess
import sys

source, include, build, fixtures = map(lambda value: Path(value).resolve(), sys.argv[1:])
build.mkdir(parents=True, exist_ok=True)
harness = Path(__file__).with_name('bsim3_soi_occurrence_oracle.c').resolve()

for level, family in [(55, 'fd'), (56, 'dd'), (57, 'pd')]:
    device = source / 'src/spicelib/devices' / ('bsim3soi_' + family)
    executable = build / f'temperature-{level}'
    command = [
        'sccache', 'cc', '-std=gnu11', '-O2', '-ffp-contract=off',
        '-ffunction-sections', '-fdata-sections', '-Wl,--gc-sections',
        f'-DSOI_LEVEL={level}', '-DBSIM3_SOI_TEMPERATURE',
        '-I', str(include), '-I', str(source / 'src/include'), '-I', str(device),
        str(harness),
    ]
    command.extend(str(device / f'b3soi{family}{suffix}.c') for suffix in ('', 'mpar', 'par', 'set', 'temp', 'check'))
    command.extend(['-lm', '-o', str(executable)])
    subprocess.run(command, cwd=build, check=True)
    for fixture in sorted(fixtures.glob('57-*.txt' if level == 57 else 'fd-dd-*.txt')):
        source_card, previous = fixture.read_text().split('---\n', 1)
        header, *inputs = source_card.splitlines()
        assert header.startswith('# ambient Kelvin '), fixture
        result = subprocess.run(
            [str(executable), header.removeprefix('# ambient Kelvin ')],
            input='\n'.join(inputs)+'\n', text=True, capture_output=True,
            cwd=build, check=True,
        )
        records = [line for line in result.stdout.splitlines() if '\t' in line]
        assert len(records) == (89 if level == 57 else 86), (fixture, result.stdout)
        assert all(math.isfinite(float(line.split('\t')[1])) for line in records), fixture
        output = '\n'.join(records)+'\n'
        if level == 56:
            assert output == previous, (fixture, 'FD and DD native observations differ')
        else:
            fixture.write_text(source_card+'---\n'+output)
        print(level, fixture.name, len(records), flush=True)
