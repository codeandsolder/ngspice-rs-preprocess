#!/usr/bin/env python3
"""Extract the unchanged intrinsic body-junction charge equations.
Include the original ambient/self-heating diffusion and high-injection blocks.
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
    if level != 55:
        lines = native.splitlines(keepends=True)
        constants = ''.join(line for line in lines if line.startswith(('#define KboQ ', '#define Eg300 ', '#define MAX_EXPL ', '#define MIN_EXPL ', '#define EXPL_THRESHOLD ')))
        if level == 57:
            macro_start = native.index('#define DEXP(')
            macro_end = native.index('#define FLOG', macro_start)
            constants += native[macro_start:macro_end]
            thermal_start = native.index('T3 = TempRatio - 1.0;')
            thermal_end = native.index('T7 = model->B3SOIPDxtun', thermal_start)
            exp_start = native.index('NVtm1 = Vtm * pParam->B3SOIPDndiode;', native.index('/* calculate diode and BJT current */'))
            exp_end = native.index('/* Ibs1 / Ibd1 : diffusion current */', exp_start)
            neutral_start = native.index('WTsi = pParam->B3SOIPDweff / here->B3SOIPDnseg', exp_end)
            neutral_end = native.index('/* Ic: Bjt collector current */', neutral_start)
            diffusion = native[exp_start:exp_end] + native[neutral_start:neutral_end] + '}\n'
        else:
            thermal_start = native.index('T8 = 1 / model->B3SOIDDtnom;')
            thermal_end = native.index('T7 = model->B3SOIDDxtun', thermal_start)
            exp_start = native.index('WTsi = pParam->B3SOIDDweff * model->B3SOIDDtsi;', native.index('/* calculate diode and BJT current */'))
            exp_end = native.index('if (jtun > 0.0)', exp_start)
            current_start = native.index('/* Ibs1 / Ibd1 */', exp_end)
            current_end = native.index('/* Ibs2 */', current_start)
            diffusion = native[exp_start:exp_end] + native[current_start:current_end]
        (build / 'body-constants.inc').write_text(constants)
        (build / 'body-thermal.inc').write_text(native[thermal_start:thermal_end])
        (build / 'body-diffusion.inc').write_text(diffusion)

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
        rise = '0'
        if inputs and inputs[0].startswith('# temperature rise Kelvin '):
            rise = inputs.pop(0).removeprefix('# temperature rise Kelvin ')
        def evaluate(at_rise):
            result = subprocess.run([str(executable), header.removeprefix('# ambient Kelvin '), str(at_rise)], input='\n'.join(inputs)+'\n', text=True, capture_output=True, cwd=build, check=True)
            rows = [line for line in result.stdout.splitlines() if '\t' in line]
            assert len(rows)==11 and all(len(row.split('\t'))==6 and all(math.isfinite(float(x)) for x in row.split('\t')) for row in rows), (fixture,result.stdout)
            return [tuple(map(float,row.split('\t'))) for row in rows]

        rows = evaluate(rise)
        slopes = [(0.0,0.0)] * len(rows)
        if 'm shmod 1' in inputs:
            # Independent Richardson derivative of native physical charge.
            # Do not use the historical PD hand-coded temperature Jacobian,
            # which omits part of the linear continuation above DioMax.
            rise = float(rise)
            h = 0.02
            large_plus,large_minus = evaluate(rise+h),evaluate(rise-h)
            small_plus,small_minus = evaluate(rise+h/2),evaluate(rise-h/2)
            slopes = [
                tuple((4*(sp[j]-sm[j])/h-(lp[j]-lm[j])/(2*h))/3 for j in (2,4))
                for lp,lm,sp,sm in zip(large_plus,large_minus,small_plus,small_minus)
            ]
        fixture.write_text(source_card+'---\n'+'\n'.join('\t'.join(format(v,'.17g') for v in (*row,*slope)) for row,slope in zip(rows,slopes))+'\n')
        print(level,fixture.name,len(rows),flush=True)
