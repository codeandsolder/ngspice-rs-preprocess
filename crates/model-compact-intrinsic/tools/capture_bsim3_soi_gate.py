#!/usr/bin/env python3
"""Capture untouched native gate depletion and GIDL blocks in physical coordinates."""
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
    start = native.index('/* Poly Gate Si Depletion Effect */')
    end = native.index('Leff =', start)
    (build / 'gate-poly.inc').write_text(native[start:end])
    constants = ''.join(line for line in native.splitlines(keepends=True) if line.startswith(('#define Charge_q ', '#define EPSSI ', '#define MIN_EXP ', '#define EXP_THRESHOLD ', '#define MIN_EXPL ', '#define EXPL_THRESHOLD ')))
    (build / 'gate-constants.inc').write_text(constants)
    thermal_start=native.index('Vtm = KboQ * Temp;',native.index('/*  Calculate temperature dependent values for self-heating effect  */'))
    thermal_end=native.index('T0 = log(1.0e20 * pParam->',thermal_start)
    kboq=next(line for line in native.splitlines(keepends=True) if line.startswith('#define KboQ '))
    (build/'gate-thermal.inc').write_text(kboq+native[thermal_start:thermal_end])
    predictor_start=native.index(f'here->B3SOI{family.upper()}phi = 2.0 * here->')
    predictor_end=native.index(';',predictor_start)+1
    (build/'gate-predictor.inc').write_text(native[predictor_start:predictor_end])

    if level == 55:
        start = native.index('Idgidl = Gdgidld = Gdgidlg = 0.0;', native.index('/* Poly Gate Si Depletion Effect */'))
        end = native.index('Isgidl = Gsgidlg = 0;', start)+len('Isgidl = Gsgidlg = 0;')
    else:
        start = native.index('/*  calculate GIDL current  */')
        end = native.index('/* calculate diode and BJT current */',start)
    (build / 'gate-gidl.inc').write_text(native[start:end])
    executable = build / f'gate-{level}'
    command = ['sccache','cc','-std=gnu11','-O2','-ffp-contract=off','-ffunction-sections','-fdata-sections','-Wl,--gc-sections',f'-DSOI_LEVEL={level}','-DBSIM3_SOI_GATE','-I',str(build),'-I',str(include),'-I',str(source/'src/include'),'-I',str(device),str(harness)]
    command.extend(str(device/f'b3soi{family}{suffix}.c') for suffix in ('','mpar','par','set','temp','check'))
    command.extend(['-lm','-o',str(executable)])
    subprocess.run(command,cwd=build,check=True)
    for fixture in sorted(fixtures.glob(f'{level}-*.txt')):
        card,_=fixture.read_text().split('---\n',1)
        header,*inputs=card.splitlines()
        arguments=[str(executable),header.split()[-1]]
        if inputs and inputs[0].startswith('# temperature rise Kelvin '):
            arguments.append(inputs.pop(0).split()[-1])
        result=subprocess.run(arguments,input='\n'.join(inputs)+'\n',text=True,capture_output=True,cwd=build,check=True)
        rows=[line for line in result.stdout.splitlines() if '\t' in line]
        assert len(rows)==51 and all(len(row.split('\t'))==10 and all(math.isfinite(float(x)) for x in row.split('\t')) for row in rows),(fixture,result.stdout)
        fixture.write_text(card+'---\n'+'\n'.join(rows)+'\n')
        print(level,fixture.name,len(rows),flush=True)
