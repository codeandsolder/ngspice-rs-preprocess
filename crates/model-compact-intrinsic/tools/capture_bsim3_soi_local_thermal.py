#!/usr/bin/env python3
"""Native local electrothermal electrostatics with independent temperature differences."""
from pathlib import Path
import math
import subprocess
import sys
source, include, build, fixtures = map(lambda value: Path(value).resolve(), sys.argv[1:])
build.mkdir(parents=True, exist_ok=True)
harness = Path(__file__).with_name('bsim3_soi_occurrence_oracle.c').resolve()
for level, family in [(55, 'fd'), (56, 'dd'), (57, 'pd')]:
    device=source/'src/spicelib/devices'/('bsim3soi_'+family)
    native=(device/f'b3soi{family}ld.c').read_text()
    constants=''.join(line for line in native.splitlines(keepends=True) if line.startswith(('#define KboQ ', '#define EPSSI ', '#define Charge_q ')))
    (build/'thermal-constants.inc').write_text(constants)
    start=native.index('Vtm = KboQ * Temp;',native.index('/*  Calculate temperature dependent values for self-heating effect  */'))
    end=native.index('T0 = log(1.0e20 * pParam->',start)
    (build/'thermal-carriers.inc').write_text(native[start:end])
    ambient=(device/f'b3soi{family}temp.c').read_text()
    ambient_start=ambient.index('Eg = 1.16',ambient.index('model->B3SOI'))
    ambient_end=ambient.index(';',ambient.index('ni = 1.45e10',ambient_start))+1
    (build/'thermal-ambient.inc').write_text(ambient[ambient_start:ambient_end])

    end=native.index(';',native.index(f'here->B3SOI{family.upper()}ni = ni;',end))+1
    (build/'thermal-local.inc').write_text(native[start:end])
    transport_start=native.index('u0temp = pParam->',end)
    transport_end=native.index(';',native.index('duc_dT =',transport_start))+1
    (build/'thermal-transport.inc').write_text(native[transport_start:transport_end])
    density_start=native.index('T8 = 1 / model->',end) if level!=57 else native.index('T3 = TempRatio - 1.0;',end)
    (build/'thermal-density.inc').write_text(native[density_start:transport_start])
    if level==57:
        macro_start=native.index('#define DEXP(')
        macro_end=native.index('\n\n',macro_start)
        constants=''.join(line for line in native.splitlines(keepends=True) if line.startswith(('#define MAX_EXPL ', '#define MIN_EXPL ', '#define EXPL_THRESHOLD ')))
        (build/'thermal-density-constants.inc').write_text(constants+native[macro_start:macro_end]+'\n')
    else:
        (build/'thermal-density-constants.inc').write_text('')

    ambient_start=native.index(f'u0temp = pParam->B3SOI{family.upper()}u0temp;',transport_end)
    ambient_end=native.index(';',native.index('uc = pParam->',ambient_start))+1
    (build/'thermal-transport-ambient.inc').write_text(native[ambient_start:ambient_end])
    density_ambient_start=native.index(f'jbjt = pParam->B3SOI{family.upper()}jbjt;',transport_end)
    (build/'thermal-density-ambient.inc').write_text(native[density_ambient_start:ambient_start])


    start=native.index(f'here->B3SOI{family.upper()}phi = 2.0 * here->')
    end=native.index(';',start)+1
    (build/'thermal-predictor.inc').write_text(native[start:end])
    executable=build/f'thermal-{level}'
    command=['sccache','cc','-std=gnu11','-O2','-ffp-contract=off','-ffunction-sections','-fdata-sections','-Wl,--gc-sections',f'-DSOI_LEVEL={level}','-DBSIM3_SOI_LOCAL_THERMAL','-I',str(build),'-I',str(include),'-I',str(source/'src/include'),'-I',str(device),str(harness)]
    command.extend(str(device/f'b3soi{family}{suffix}.c') for suffix in ('','mpar','par','set','temp','check'))
    command.extend(['-lm','-o',str(executable)])
    subprocess.run(command,cwd=build,check=True)
    for fixture in sorted(fixtures.glob(f'{level}-*.txt')):
        card,_=fixture.read_text().split('---\n',1)
        header,*inputs=card.splitlines()
        result=subprocess.run([str(executable),header.split()[-1]],input='\n'.join(inputs)+'\n',text=True,capture_output=True,cwd=build,check=True)
        rows=[line for line in result.stdout.splitlines() if '\t' in line]
        assert len(rows)==18 and all(len(row.split('\t'))==39 and all(math.isfinite(float(x)) for x in row.split('\t')) for row in rows),(fixture,result.stdout)
        fixture.write_text(card+'---\n'+'\n'.join(rows)+'\n')
        print(level,fixture.name,len(rows),flush=True)
