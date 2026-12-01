"""Native HiSIM-HV2 depletion drain endpoint oracle, including postsolve charge smoothing.

Extract the original coupled Poisson iteration and initialization from ngspice 47.
"""

import math
import sys
import tempfile
from pathlib import Path

from hisim_hv_depletion_endpoint_reference import stable_transport
from reference_common import (
    c_rows,
    depletion_sources,
    drain_endpoint_cases,
    drain_endpoint_code,
)


def program(root: Path) -> str:
    dep, macros = depletion_sources(root)
    code, end = drain_endpoint_code(dep)
    # Retain the native converged raw endpoint even if its direct
    # exponential remainder loses the small postsolve transport density.
    code += '\nif (!flg_conv) { puts("0"); continue; }\n'
    code += dep[
        dep.index("/* caluculate derivative */", end) : dep.rfind(
            "/*", end, dep.index("* Assign Pds.", end)
        )
    ]
    return f"""#include <math.h>
#include <stdio.h>
#include <float.h>
#define C_QE 1.6021918e-19
#define C_ESI 1.034943e-10
#define Fn_Pow pow
#define Fn_Sgn(x) ((x)>0?1.:((x)<0?-1.:0.))
{macros}
struct Instance {{double HSMHV2_Vbipn,HSMHV2_ndepm,HSMHV2_nsub,HSMHV2_cnst0,HSMHV2_cnst1,HSMHV2_nin,HSMHV2_Pb2n;}};
struct Model {{double HSMHV2_tndep;}};
int main(void) {{
 double Vgp,Vbscl,beta,Cox,nd,ns,ni,thickness,Vds;
 while(scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf",&Vgp,&Vbscl,&beta,&Cox,&nd,&ns,&ni,&thickness,&Vds)==9) {{
 struct Instance instance={{log(nd*ns/(ni*ni))/beta,nd,ns,sqrt(2*C_ESI*C_QE*nd/beta),pow(ni/nd,2),ni,2*log(nd/ni)/beta}};
 struct Model m={{thickness}}; struct Instance *here=&instance; struct Model *model=&m;
 double q_Nsub,T0,T1,T2,T3,T4,T5,T6,T7,T8,T9,T10,T11,TMF0,TMF1,TMF2;
 double Vdseff_dVgs=0,Vdseff_dVds=1,Vdseff_dVbs=0,Vdseff_dT=0;
 double Vbscl_dVbs=1,Vbscl_dT=0,Vbipn_dT=0,beta_dT=0,cnst0_dT=0,cnst1_dT=0;
 double Cox_dVg=0,Cox_dVd=0,Cox_dVb=0,Cox_dT=0,Vgp_dVgs=1,Vgp_dVds=0,Vgp_dVbs=0,Vgp_dT=0,T1_dT,T2_dT,T3_dT,T4_dT,T5_dT,T6_dT;
 const double ps_conv=1e-12,ps_conv2=1e-10,epsm10=10*DBL_EPSILON;
 const int lp_se_max=150,lp_s0_max=20;
 int lp_s0,flg_conv;
 {code}
 printf("%d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\\n",flg_conv,depmode,phi_sL_DEP,phi_bL_DEP,phi_jL_DEP,Q_sL,Q_bL_dep,Q_subL_dep,Q_nL,Q_subL,Q_sL_dep,Q_nL_cur);
 }}
}}
"""


def main() -> None:
    root, output = Path(sys.argv[1]), Path(sys.argv[2])
    cases = drain_endpoint_cases()
    with tempfile.TemporaryDirectory(prefix="hisim-dep-") as tmp:
        rows = c_rows(program(root), tmp, cases)
        valid = 0
        with output.open("w", encoding="utf-8") as f:
            f.write(
                "# gate body beta cox depletion_doping substrate_doping ni thickness qf native_mode surface buried junction surface_charge buried_charge substrate_charge accumulation_charge substrate_inversion surface_depletion transport_carrier stable_transport_carrier\n"
            )
            for case, row in zip(cases, rows, strict=True):
                words = row.split()
                if words[0] != "1" or not all(
                    math.isfinite(float(x)) for x in words[:-1]
                ):
                    print("native rejected", case, row, file=sys.stderr)
                    continue
                valid += 1
                precise = stable_transport(case[2], case[4], words[2], case[8])
                f.write(
                    " ".join(map(str, case))
                    + " "
                    + " ".join(words[1:])
                    + f" {precise:.20g}\n"
                )
        print(f"{valid}/{len(cases)} native converged cases")


if __name__ == "__main__":
    main()
