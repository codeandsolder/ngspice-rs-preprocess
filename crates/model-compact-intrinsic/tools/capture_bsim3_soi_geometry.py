#!/usr/bin/env python3
"""Instrument native temp only at the end of size binning, then capture its raw fields.

Usage: uv run --no-project python tools/capture_bsim3_soi_geometry.py SOURCE CONFIG_INCLUDE BUILD FIXTURES
The original source is read-only. Compiled copies live only under BUILD.
"""
import pathlib
import re
import subprocess
import sys

source, include, build, fixtures = map(lambda value: pathlib.Path(value).resolve(), sys.argv[1:])
build.mkdir(parents=True, exist_ok=True)
fixtures.mkdir(parents=True, exist_ok=True)
harness = pathlib.Path(__file__).with_name('bsim3_soi_occurrence_oracle.c').resolve()


def mapping(family, device):
    """Resolve public names through native IFparm IDs and mParam storage fields."""
    prefix = 'B3SOI' + family.upper()
    table = (device / f'b3soi{family}.c').read_text()
    setter = (device / f'b3soi{family}mpar.c').read_text()
    names = {}
    for name, cid in re.findall(r'\b(?:IOP|IOPR|IP|OP)\s*\(\s*"([^"\n]+)"\s*,\s*(' + prefix + r'_MOD_\w+)', table):
        names.setdefault(cid, name)
    fields = {}
    for cid, block in re.findall(r'case\s+(' + prefix + r'_MOD_\w+)\s*:\s*(.*?)(?=\bcase\s|\Z)', setter, re.S):
        match = re.search(r'mod->' + prefix + r'(\w+)\s*=\s*value->', block)
        if match and cid in names:
            fields[match[1]] = names[cid]
    return fields


def capture_source(family, device):
    prefix = 'B3SOI' + family.upper()
    original = (device / f'b3soi{family}temp.c').read_text()
    fields = mapping(family, device)
    start = original.index('Added for binning - START')
    end = original.index('Added for binning - END', start)
    # Inspect the actual complete assignment block, including all family-specific terms.
    raw = original[start:end]
    bins = re.findall(r'pParam->' + prefix + r'(\w+)\s*=\s*model->' + prefix + r'(\w+)\s*\+\s*model->' + prefix + r'(\w+)\s*\*\s*Inv_L\s*\+\s*model->' + prefix + r'(\w+)\s*\*\s*Inv_W\s*\+\s*model->' + prefix + r'(\w+)\s*\*\s*Inv_LW\s*;', raw)
    assert len(bins) == len(re.findall(r'pParam->\w+\s*=', raw)) == (89 if family == 'pd' else 79)
    print_fields = {
        'drawn_l': 'Length', 'drawn_w': 'Width', 'dc_l': prefix+'leff', 'dc_w':prefix+'weff',
        'cv_l':prefix+'leffCV', 'cv_w':prefix+'weffCV', 'bulk_cv_factor':prefix+'abulkCVfactor',
    }
    if family == 'pd':
        print_fields.update({name: prefix+field for name,field in [('diode_d','wdiod'),('diode_s','wdios'),('diode_cv_d','wdiodCV'),('diode_cv_s','wdiosCV'),('body_cv_l','leffCVb'),('backgate_cv_l','leffCVbg')]})
    print_fields.update({'bin:'+fields[base]: prefix+target for target,base,*_ in bins})
    output = '\n'.join(f'printf("{key}\\t%.17g\\n", pParam->{field});' for key,field in print_fields.items())
    # Native occurrence defaults, directly observed before model checking.
    instance_fields = {'l':'l','w':'w','m':'m','ad':'drainArea','as':'sourceArea','pd':'drainPerimeter','ps':'sourcePerimeter','nrd':'drainSquares','nrs':'sourceSquares','nrb':'bodySquares','rth0':'rth0','cth0':'cth0','bjtoff':'bjtoff','debug':'debugMod','off':'off'}
    if family=='pd': instance_fields.update({name:name for name in ('nbc','nseg','pdbcp','psbcp','agbcp','aebcp','frbody')})
    output += '\n' + '\n'.join(f'printf("inst:{name}\\t%.17g\\n", (double)here->{prefix}{field});' for name,field in instance_fields.items())
    marker = original.index('*/',end)+2
    instrumented = original[:marker]+'\n'+output+'\nreturn 0; /* Stop after observing the native raw bins. */\n'+original[marker:]
    path = build / f'{family}-temp-capture.c'
    path.write_text(instrumented)
    return path, [[fields[f] for f in row[1:]] for row in bins]


def cases(family, bins, baseline):
    # Deliberately distinct L/W/P perturbations for every coefficient, not just
    # the usual MOS mobility/threshold subset. Stop before native model checks.
    common = [('m','lint',8e-9),('m','wint',12e-9),('m','dlc',4e-9),('m','dwc',6e-9),
              ('m','ll',2e-15),('m','lw',4e-15),('m','lwl',3e-21),('m','wl',7e-15),('m','ww',9e-15),('m','wwl',2e-21),('m','cle',0.55),('m','clc',8e-8),('m','rth0',3e-4),('m','cth0',2e-6),
              ('i','l',1.8e-6),('i','w',4.2e-6),('i','m',2.5),('i','ad',2e-12),('i','as',3e-12),('i','pd',8e-6),('i','ps',9e-6),('i','nrd',2),('i','nrs',3),('i','nrb',4),('i','cth0',9e-6),('i','bjtoff',1),('i','off',1)]
    if family=='pd': common += [('m','llc',5e-15),('m','lwc',1e-15),('m','lwlc',7e-21),('m','wlc',8e-15),('m','wwc',4e-15),('m','wwlc',5e-21),('m','dwbc',7e-8),('m','dlcb',12e-9),('m','dlbg',9e-9),('i','nbc',1),('i','nseg',2),('i','pdbcp',2e-7),('i','psbcp',3e-7),('i','agbcp',4e-12),('i','aebcp',5e-12),('i','frbody',0.7)]
    yield 'default', []
    yield 'layout', common
    for binunit in [0,1]:
        dense = common + [('m','binunit',binunit),('m','pmos',1),('m','lln',1.1),('m','lwn',0.9),('m','wln',0.8),('m','wwn',1.15),('i','rth0',8e-4)]
        if family=='pd': dense += [('i','nbc',2),('i','nseg',3)]
        for index, (base,l,w,p) in enumerate(bins,1):
            # Keep perturbations visible even at high doping densities.
            scale = max(abs(baseline[base]), 1.0)*index*1e-4
            dense.extend([('m',l,scale*(1 if binunit else 1e-6)),('m',w,-3*scale*(1 if binunit else 1e-6)),('m',p,7*scale*(1 if binunit else 1e-12))])
        yield f'dense{binunit}', dense


for level, family in [(55,'fd'),(56,'dd'),(57,'pd')]:
    device = source / 'src/spicelib/devices' / ('bsim3soi_'+family)
    instrumented,bins = capture_source(family,device)
    executable=build / f'geometry-{level}'
    cmd=['sccache','cc','-std=gnu11','-O2','-ffp-contract=off','-ffunction-sections','-fdata-sections','-Wl,--gc-sections',f'-DSOI_LEVEL={level}','-I',str(include),'-I',str(source/'src/include'),'-I',str(device),str(harness)]
    cmd += [str(device/f'b3soi{family}{suffix}.c') for suffix in ('','mpar','par','set')]
    cmd += [str(instrumented),'-lm','-o',str(executable)]
    subprocess.run(cmd,check=True,cwd=build)
    baseline = {}
    for name, rows in cases(family,bins,baseline):
        inputs=''.join(f'{scope} {key} {value:.17g}\n' for scope,key,value in rows)
        run=subprocess.run([str(executable)],input=inputs,text=True,cwd=build,stdout=subprocess.PIPE,check=True)
        output=[line for line in run.stdout.splitlines() if '\t' in line]
        assert len(output)==(124 if family=='pd' else 101), (level,name,len(output),run.stdout)
        if name == 'default':
            baseline.update((key[4:],float(value)) for key,value in (row.split('\t') for row in output) if key.startswith('bin:'))
        (fixtures/f'{level}-{name}.txt').write_text(inputs+'---\n'+'\n'.join(output)+'\n')
        print(level,name,len(output),flush=True)
for name in ['default','layout','dense0','dense1']:
    fd=fixtures/f'55-{name}.txt';dd=fixtures/f'56-{name}.txt'
    assert fd.read_bytes()==dd.read_bytes(), name
    dd.unlink();fd.rename(fixtures/f'fd-dd-{name}.txt')
