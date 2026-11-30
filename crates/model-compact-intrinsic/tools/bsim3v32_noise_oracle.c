#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "bsim3v32def.h"
#include "ngspice/noisedef.h"
#include <stdlib.h>
#include <stdio.h>
#include <math.h>

extern int BSIM3v32noise(int,int,GENmodel*,CKTcircuit*,Ndata*,double*);
IFfrontEnd *SPfrontEnd;
void *trealloc(const void *p,size_t n) { (void)p;(void)n;abort(); }
void txfree(const void *p) { (void)p;abort(); }
char *tprintf(const char *fmt,...) { (void)fmt;abort(); }
void NevalSrc(double *density,double *log_density,CKTcircuit *ckt,int type,int a,int b,double value) {
    (void)ckt;(void)a;(void)b;
    if(type==THERMNOISE) *density=value; /* return the input conductance, unit transfer */
    else if(type==N_GAIN) *density=1.;
    else abort();
    if(log_density) *log_density=log(fmax(*density,N_MINLOG));
}
double Nintegrate(double a,double b,double c,Ndata *d) { (void)a;(void)b;(void)c;(void)d;abort(); }
int main(void) {
    const int revisions[]={BSIM3v32V32,BSIM3v32V322,BSIM3v32V323,BSIM3v32V324};
    for (int r=0;r<4;r++) for(int mode=1;mode<=4;mode++) for(int gate=0;gate<3;gate++) for(int drain=0;drain<3;drain++) for(int field=0;field<3;field++) for(int direction=0;direction<2;direction++) {
        BSIM3v32model model={0}; BSIM3v32instance inst={0}; struct bsim3v32SizeDependParam size={0};
        NOISEAN job={0}; CKTcircuit circuit={0}; Ndata data={0}; double state[64]={0}, out[5]={0}, total=0.;
        model.gen.GENinstances=(GENinstance*)&inst;
        inst.pParam=&size;
        model.BSIM3v32intVersion=revisions[r]; model.BSIM3v32noiMod=mode;
        model.BSIM3v32cox=0.004; model.BSIM3v32oxideTrapDensityA=1e20;
        model.BSIM3v32oxideTrapDensityB=5e4; model.BSIM3v32oxideTrapDensityC=-1.4e-12;
        model.BSIM3v32kf=2e-25; model.BSIM3v32af=1.2; model.BSIM3v32ef=0.9;
        model.BSIM3v32em=(double[]){-1e6,1e5,4.1e7}[field];
        size.BSIM3v32leff=0.9e-6; size.BSIM3v32weff=5e-6; size.BSIM3v32litl=1e-7; size.BSIM3v32vsattemp=8e4;
        inst.BSIM3v32m=2.; inst.BSIM3v32cd=3e-5; inst.BSIM3v32gm=1e-4; inst.BSIM3v32gds=2e-6; inst.BSIM3v32gmbs=1e-5;
        inst.BSIM3v32ueff=0.05; inst.BSIM3v32qinv=-2e-15; inst.BSIM3v32rds=2000.;
        inst.BSIM3v32von=0.6; inst.BSIM3v32vdsat=0.25;
        inst.BSIM3v32Vgsteff=(double[]){0.01,0.12,0.5}[gate];
        double vgs=(double[]){0.5,0.7,1.1}[gate], vds=(double[]){0.03,0.3,1.0}[drain];
        inst.BSIM3v32Vdseff=fmin(vds,0.2); inst.BSIM3v32Abulk=1.15; inst.BSIM3v32AbovVgst2Vtm=1.1;
        inst.BSIM3v32drainConductance=0.02; inst.BSIM3v32sourceConductance=0.03;
        state[inst.BSIM3v32vgs]=direction?vgs-vds:vgs; state[inst.BSIM3v32vds]=direction?-vds:vds;
        circuit.CKTstates[0]=state; circuit.CKTtemp=330.; circuit.CKTcurJob=(JOB*)&job;
        data.freq=1234.; data.prtSummary=1; data.outpVector=out; job.NstartFreq=data.freq;
        if(BSIM3v32noise(N_DENS,N_CALC,(GENmodel*)&model,&circuit,&data,&total)) return 1;
        printf("%d %d %d %d %d %d %.17g %.17g %.17g %.17g %.17g\n",r,mode,gate,drain,field,direction,out[0],out[1],out[2],out[3],total);
    }
}
