"""Generate exact-release size-level electrostatics from original C arithmetic."""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
from generate_bsim4_size import ROOT, source, binning, geometry_equations
from generate_bsim4_model import setter_table, setup_text
from generate_bsim4_instance import inputs as instance_inputs, setup as instance_setup

OUTPUT = [
    "cgdo", "cgso", "cgbo", "ndep", "phi", "sqrtPhi", "phis3", "Xdep0",
    "sqrtXdep0", "litl", "vbi", "vfbsd", "cdep0", "ldeb", "acde",
    "gamma1", "gamma2", "vbx", "vbm", "k1", "k2", "vfb", "vth0",
    "k1ox", "theta0vb0", "thetaRout", "mstar", "voffcbn", "vfbzbfactor",
    "ToxRatio", "ToxRatioEdge", "Aechvb", "Bechvb", "BechvbEdge",
]


def cases(version, table):
    common = [("toxe", 2.8e-9), ("toxm", 3.1e-9), ("lint", 1.5e-8),
              ("wint", 2e-8), ("dwc", 1e-8), ("dlc", 3e-8),
              ("cf", 1.2e-11), ("cgdl", 1e-11), ("cgsl", 2e-11),
              ("nsd", 3e19), ("ngate", 4e19), ("phin", .06),
              ("ntox", 1.3), ("poxedge", 1.2), ("toxref", 3.2e-9),
              ("dlcig", 1.8e-8), ("dlcigd", 3e-8),
              ("dvt0", 1.3), ("dvt1", .4), ("dvt0w", .2), ("dvt1w", 4e6),
              ("drout", .8), ("dsub", .3), ("pdibl1", .2), ("pdibl2", .03),
              ("k3", 15.), ("lpe0", 2e-8), ("kt1", -.12), ("kt1l", 1e-9),
              ("minv", .25), ("minvcv", -.2), ("voffl", 2e-9), ("voffcvl", 3e-9),
              ("voffcv", .03), ("voff", -.15), ("tvoff", -.002),
              ("acde", 1.1), ("nsub", 2e17), ("xt", 1.2e-7),
              ("lvth0", .002), ("wk1", .02), ("pndep", 1e16)]
    combinations = [
        [], [("pmos", 1)], common,
        common + [("pmos",1),("vth0",-.45)],
        common + [("k1",.62),("vth0",.7)],
        common + [("k2",-.03),("vfb",-.8)],
        common + [("k1",.5),("k2",-.02),("vth0",.6),("vfb",-.9)],
        common + [("gamma1",.6),("gamma2",.3),("vbx",.8),("vbm",2.)],
        common + [("gamma1",.6),("ndep",2e17)],
        common + [("tempmod",2),("epsrox",5.),("ngate",0.)],
        common + [("tempmod",3),("dvt1",10.),("dsub",10.),("drout",10.)],
        common + [("toxp",2e-9),("dtox",.2e-9)],
    ]
    if version >= 6:
        custom = [("mtrlmod",1),("epsrox",12.),("epsrsub",13.),
                  ("phig",4.45),("easub",4.05),("eot",1.3e-9),("bg0sub",1.2)]
        combinations += [common + custom, common + custom + [("pmos",1)],
                         common + custom + [("vth0",.6),("tnom",80.)]]
        if version == 7:
            combinations += [common + custom + [("mtrlcompatmod",1)]]
    for i, params in enumerate(combinations):
        for temperature, geometry in [(230.,(.38e-6,3.2e-6,3.)),
                                      (400.,(2e-6,9e-6,4.))]:
            yield temperature, geometry, [(key,val) for key,val in params if key in table]


def native_cases(version, table):
    common = [("toxe",2.5e-9), ("lint",1e-8), ("wint",2e-8), ("xl",2e-8), ("xw",3e-8),
              ("ku0",2e-7), ("kvsat",.3), ("kvth0",1.5e-8), ("stk2",2e-9), ("steta0",3e-9),
              ("lodk2",.7), ("lodeta0",1.3), ("llodku0",.5), ("wlodku0",.5),
              ("lku0",1e-5), ("wku0",2e-5), ("pku0",3e-9), ("llodvth",.5), ("wlodvth",.5),
              ("lkvth0",4e-5), ("wkvth0",2e-5), ("pkvth0",1e-9), ("tku0",.2),
              ("saref",1e-6), ("sbref",1.3e-6), ("wlod",1e-7), ("dmcg",1e-7)]
    well = [("wpemod",1), ("scref",1e-6), ("web",.3), ("wec",.2),
            ("kvth0we",.03), ("k2we",.02), ("ku0we",-.1)]
    stress = [("sa",.2e-6), ("sb",.4e-6), ("sd",.3e-6)]
    variants = [
        ([], [], 1.),
        (common, stress, 1.),
        (common, stress, 3.),
        (common, stress+[("mulu0",1.3),("delvto",.08)], 2.5),
        (common+[("kvsat",1.7),("wlod",-1e-7)], stress, 4.),
        (common+[("kvsat",-1.7)], stress, 2.),
        (common, [("sa",0.),("sb",.4e-6)], 3.),
        (common, stress+[("sd",0.)], 3.),
        (common+well, stress+[("sc",.4e-6)], 3.),
        (common+well, stress+[("sc",.4e-6),("sca",0.)], 3.),
        (common+well+[("pmos",1)], stress+[("sca",.4),("scb",.2),("scc",.1),("delvto",-.12)], 2.),
        (common+well, [("sca",-.4),("scb",-.2),("scc",.1),("sc",-1e-6)], 1.),
        (common+well+[("ku0we",-3.)], [("sca",1.)], 1.),
        (common+well+[("k2",.02),("k1",.5)], [("sca",.2),("mulu0",0.)], 1.),
        (common+well+[("vbm",-40.)], [("sca",.2)], 1.),
    ]
    for model, instance, nf in variants:
        for temperature in (230.,400.):
            geometry=(.38e-6,3.2e-6,nf)
            yield temperature, geometry, [(k,v) for k,v in model if k in table], instance


def witness(version, native=False):
    temp = source(version, "temp")
    setup = setup_text(version)
    table = setter_table(version)
    begin = temp.index("if ((model->toxeGiven)") if version == 5 else temp.index("if(model->mtrlMod == 0)")
    oxide = temp[begin:temp.index("struct bsim4", begin)]
    semiconductor = temp[temp.index("Tnom = model->tnom;"):temp.index("if (Temp != Tnom)")]
    geometry = geometry_equations(temp)
    thermal = temp[temp.index("pParam->abulkCVfactor ="):temp.index("pParam->cgdo =")]
    electrostatic = temp[temp.index("pParam->cgdo ="):temp.index("wlod = model->wlod;")]
    electrostatic = re.sub(r'fprintf\([^;]*\);', '(void)0;', electrostatic)
    layout = ""
    if native:
        start = temp.index("wlod = model->wlod;")
        stop = temp.index("here->cgso = pParam->cgso;", start)
        layout = temp[start:stop]
        layout, count = re.subn(r"\}\s*(?=if\s*\(\s*\(here->sa)", "", layout, count=1)
        assert count == 1
        layout = re.sub(r"//[^\n]*", "", layout)
        layout = re.sub(r'fprintf\([^;]*\);', '(void)0;', layout)
        # Capture ephemeral reference factors before the C routine reuses
        # the temporaries. These assignments affect only witness outputs.
        layout = layout.replace("here->u0temp = pParam->u0temp * T0;", "here->u0temp = pParam->u0temp * T0; witness_stress_mobility=T0; witness_stress_active=1;")
        layout = layout.replace("here->vsattemp = pParam->vsattemp * T1;", "here->vsattemp = pParam->vsattemp * T1; witness_stress_velocity=T1;")
        layout = layout.replace("here->u0temp *= T3;", "here->u0temp *= T3; witness_well_mobility=T3;")
    instance_table = instance_inputs(version) if native else {}
    instance_fragment = instance_setup(version) if native else ""
    fragment = oxide + semiconductor + geometry + thermal + electrostatic + layout + instance_fragment
    rows = binning(temp)
    fields = {v[0] for v in table.values()}
    fields |= {k.removesuffix("Given") for k in re.findall(r"model->(\w+)", setup + fragment)}
    size_fields = {k for k,_ in rows} | set(re.findall(r"pParam->(\w+)", fragment))
    here_fields = {k.removesuffix("Given") for k in re.findall(r"here->(\w+)", fragment)}
    here_fields |= {"l","w","nf"}
    if native:
        here_fields |= {row[0] for row in instance_table.values()} - {"ic"}
        here_fields |= {"icVDS","icVGS","icVBS"}
    text = [
        "#include <math.h>", "#include <stdio.h>",
        "#define NMOS 1", "#define PMOS -1", "#define TRUE 1",
        "#define CONSTCtoK 273.15", "#define EPS0 8.85418e-12", "#define EPSSI 1.03594e-10",
        "#define PI 3.141592654", "#define KboQ 8.617087e-5", "#define Charge_q 1.60219e-19",
        "#define CONSTvt0 (1.38064852e-23 * 300.15 / 1.6021766208e-19)",
        "#define CONSTroot2 1.4142135623730950488016887242097", "#define ABS fabs",
        "#define MAX_EXP 5.834617425e14", "#define MIN_EXP 1.713908431e-15", "#define EXP_THRESHOLD 34.0", "#define DELTA 1e-9",
        "#define copy(x) (x)", "#define printf(...) ((void)0)",
        "struct Model {double "+",".join(sorted(fields-{"version"}))+";",
        "int "+",".join(k+"Given" for k in sorted(fields))+"; const char *version;};",
        "struct Size {double "+",".join(sorted(size_fields))+";};",
        "struct Here {double "+",".join(sorted(here_fields))+"; int "+",".join(k+"Given" for k in sorted(here_fields))+";}; struct Job {int JOBtype;};",
        "struct Circuit {double CKTnomTemp;struct Job *CKTcurJob;};",
        "struct Value {double rValue;int iValue;const char *sValue;};",
        "int main(void) { struct Circuit c={315.15,0},*ckt=&c;",
    ]
    outputs = OUTPUT + (["AechvbEdge"] if version == 5 else ["AechvbEdgeS", "AechvbEdgeD", "mstarcv", "voffcbncv"])
    case_rows = native_cases(version,table) if native else (
        (temperature,geometry,params,[]) for temperature,geometry,params in cases(version,table))
    for i,(temperature,(l,w,nf),params,instance_params) in enumerate(case_rows):
        text.extend(["{struct Model m={0},*model=&m,*mod=&m; struct Size p={0},*pParam=&p;",
                     "struct Value v={0},*value=&v;",
                     f"struct Here h={{.l={l:.17g},.w={w:.17g},.nf={nf:.17g},.lGiven=1,.wGiven=1,.nfGiven=1}},*here=&h;",
                     f"double Temp={temperature:.17g},Tnom,delTemp,TRatio,Lnew,Wnew,T0,T1,T2,T3,T4,T5,T8,T9,T10,tmp,tmp1,tmp2,Inv_L,Inv_W,Inv_LW,PowWeffWr,Vtm0,Eg0,Eg,ni,epsrox,toxe,epssub;",
                     f'fprintf(stdout,"case {version} {i} %.17g %.17g %.17g %.17g\\n",Temp,here->l,here->w,here->nf);'])
        for key,val in params:
            _,kind,_,body = table[key]
            value_field = "rValue" if kind == "Real" else "iValue"
            text.append(f"value->{value_field}={val:.17g};")
            text.append("{"+body+"}")
            raw_kind = "real" if kind=="Real" else "flag" if kind in ("Nmos","Pmos") else "integer"
            text.append(f'fprintf(stdout,"input {key} {raw_kind} %.17g\\n",(double)({val:.17g}));')
        text.append(setup)
        if native:
            text.append("double scale=1.;")
            for key,val in instance_params:
                _,kind,_,body,_=instance_table[key]
                text.append(f"value->rValue={val:.17g};")
                text.append(body)
                text.append(f'fprintf(stdout,"instance {key} {kind.lower()} %.17g\\n",(double)({val:.17g}));')
            text.append(instance_fragment)
            text.append("double Ldrn=here->l,Wdrn=here->w/here->nf;")
        text.extend([oxide, semiconductor, "delTemp=Temp-Tnom;", geometry])
        text.extend(f"pParam->{name}={expr};" for name,expr in rows)
        text.extend([thermal, electrostatic])
        if native:
            text.append("double wlod,W_tmp,Inv_saref,Inv_sbref,Inv_sa,Inv_sb,kvsat,Inv_ODeff,rho,OD_offset,dvth0_lod,dk2_lod,deta0_lod,sceff; int i;")
            text.append("double witness_stress_mobility=1.,witness_stress_velocity=1.,witness_well_mobility=1.,witness_stress_active=0.;")
            text.append(layout)
            for key in ["vth0","vfb","k2","eta0","vsattemp","u0temp","k2ox","vbsc","vtfbphi1","vtfbphi2","vfbzb","sca","scb","scc","sc"]:
                text.append(f'fprintf(stdout,"field {key.lower()} %.17g\\n",here->{key});')
            for key in ["stress_mobility","stress_velocity","well_mobility","stress_active"]:
                text.append(f'fprintf(stdout,"field {key} %.17g\\n",witness_{key});')
        else:
            for key in outputs:
                text.append(f'fprintf(stdout,"field {key.lower()} %.17g\\n",pParam->{key});')
        text.append("}")
    text.append("return 0;}")
    with tempfile.TemporaryDirectory() as directory:
        path=Path(directory)
        (path/"oracle.c").write_text("\n".join(text))
        subprocess.run(["cc","-std=c99","-O1","-ffp-contract=off",str(path/"oracle.c"),"-lm","-o",str(path/"oracle")],check=True)
        return subprocess.check_output([str(path/"oracle")],text=True)


if __name__ == "__main__":
    (ROOT/"tests/fixtures/bsim4/electrostatics.tsv").write_text("".join(witness(v) for v in (5,6,7)))
    (ROOT/"tests/fixtures/bsim4/native_channel.tsv").write_text("".join(witness(v, native=True) for v in (5,6,7)))
