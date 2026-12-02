/* Shared native BSIM3SOI occurrence driver.
 * Geometry capture links an instrumented temp routine, full temperature
 * capture links the untouched routine and enables BSIM3_SOI_TEMPERATURE.
 * Topology capture uses BSIM3_SOI_TOPOLOGY and the terminal count argument.
 * No model equations are reproduced. Use one device per invocation.
 */
#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "ngspice/const.h"
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if SOI_LEVEL == 55
#include "b3soifddef.h"
#undef B3SOIFD
#define FAMILY B3SOIFD
#elif SOI_LEVEL == 56
#include "b3soidddef.h"
#undef B3SOIDD
#define FAMILY B3SOIDD
#elif SOI_LEVEL == 57
#include "b3soipddef.h"
#undef B3SOIPD
#define FAMILY B3SOIPD
#else
#error Select an exact SOI_LEVEL (55, 56 or 57)
#endif
#define JOIN_(a,b) a##b
#define JOIN(a,b) JOIN_(a,b)
#define SYM(name) JOIN(FAMILY,name)
extern IFparm SYM(mPTable)[], SYM(pTable)[];
extern int SYM(mPTSize), SYM(pTSize);
extern int SYM(mParam)(int, IFvalue *, GENmodel *);
extern int SYM(param)(int, IFvalue *, GENinstance *, IFvalue *);
extern int SYM(setup)(SMPmatrix *, GENmodel *, CKTcircuit *, int *);
extern int SYM(temp)(GENmodel *, CKTcircuit *);

IFfrontEnd *SPfrontEnd;
double CONSTvt0=CONSTboltz*REFTEMP/CHARGE;
double CONSTroot2=1.4142135623730950488;
void *tmalloc(size_t size) { return calloc(1,size); }
void txfree(const void *p) { free((void *)p); }
double *SMPmakeElt(SMPmatrix *matrix, int row, int col) {
    (void)matrix; (void)row; (void)col; static double element; return &element;
}
int CKTmkVolt(CKTcircuit *ckt, CKTnode **node, IFuid name, char *suffix) {
    (void)ckt; (void)name; (void)suffix;
    static CKTnode nodes[128]; static int used;
    if (used==128) abort();
    *node=&nodes[used]; (*node)->number=8+used++;
#ifdef BSIM3_SOI_TOPOLOGY
    printf("alloc:%s\t%d\n", suffix, (*node)->number);
#endif
    return 0;
}
int CKTinst2Node(CKTcircuit *ckt, void *inst, int terminal, CKTnode **node, IFuid *name) {
    (void)ckt; (void)inst; (void)terminal; (void)node; (void)name; abort();
}
static void errorf(int error, const char *fmt, ...) {
    (void)error; va_list ap; va_start(ap,fmt); vfprintf(stderr,fmt,ap); va_end(ap);
}
static const IFparm *find(const IFparm *table, int count, const char *name) {
    for(int i=0;i<count;++i) if(!strcmp(table[i].keyword,name)) return &table[i];
    return NULL;
}
static int inputs(GENmodel *model, GENinstance *device) {
    char scope,name[128]; double scalar; int read;
    while((read=scanf(" %c %127s %lf",&scope,name,&scalar))==3) {
        const IFparm *spec=scope=='m' ? find(SYM(mPTable),SYM(mPTSize),name)
            : scope=='i' ? find(SYM(pTable),SYM(pTSize),name) : NULL;
        if(!spec) { fprintf(stderr,"Unknown input %c %s\n",scope,name); return 1; }
        IFvalue v={0};
        switch(spec->dataType & IF_VARTYPES) {
            case IF_REAL: v.rValue=scalar; break;
            case IF_INTEGER: v.iValue=(int)scalar; break;
            case IF_FLAG: v.iValue=scalar!=0.; break;
            default: return 1;
        }
        if(scope=='m' ? SYM(mParam)(spec->id,&v,model) : SYM(param)(spec->id,&v,device,NULL)) {
            fprintf(stderr,"Setter rejected %c %s\n",scope,name); return 1;
        }
    }
    return read==EOF ? 0 : 1;
}
int main(int argc, char **argv) {
#ifdef BSIM3_SOI_TOPOLOGY
    if (argc != 2) return 1;
    int count=atoi(argv[1]);
    if (count<4 || count>7) return 1;
#else
#if defined(BSIM3_SOI_BODY_CHARGE) || defined(BSIM3_SOI_GATE)
    if (argc > 3) return 1;
#else
    if (argc > 2) return 1;
#endif
    int count=4;
#endif
    SYM(model) model={0};
    SYM(instance) device={.SYM(dNode)=1,.SYM(gNode)=2,.SYM(sNode)=3,.SYM(eNode)=4,
        .SYM(bNodeExt)=count>=5 ? 5 : -1,.SYM(pNodeExt)=count>=7 ? 7 : -1,.SYM(tempNodeExt)=count>=6 ? 6 : -1};
    CKTcircuit ckt={0}; IFfrontEnd frontend={0};
    frontend.IFerrorf=errorf; SPfrontEnd=&frontend;
    ckt.CKTnomTemp=300.15;
#ifdef BSIM3_SOI_TOPOLOGY
    ckt.CKTtemp=ckt.CKTnomTemp;
#else
    ckt.CKTtemp=argc>=2 ? strtod(argv[1],NULL) : ckt.CKTnomTemp;
#endif
    model.gen.GENinstances=(GENinstance *)&device;
    model.SYM(modName)="model"; device.SYM(name)="device";
    device.gen.GENmodPtr=(GENmodel *)&model;
    if(inputs((GENmodel *)&model,(GENinstance *)&device)) return 1;
    int states=0;
    if(SYM(setup)(NULL,(GENmodel *)&model,&ckt,&states)) return 1;
#ifdef BSIM3_SOI_TOPOLOGY
    printf("topology:drain\t%d\n",device.SYM(dNodePrime));
    printf("topology:source\t%d\n",device.SYM(sNodePrime));
    printf("topology:body\t%d\n",device.SYM(bNode));
    printf("topology:contact\t%d\n",device.SYM(pNode));
    printf("topology:thermal\t%d\n",device.SYM(tempNode));
    printf("topology:mode\t%d\n",device.SYM(bodyMod));
    printf("topology:float\t%d\n",device.SYM(float));
    printf("topology:rbody\t%.17g\n",model.SYM(rbody));
#else
    if(SYM(temp)((GENmodel *)&model,&ckt)) return 1;
#ifdef BSIM3_SOI_BOTTOM_CHARGE
    /* Sample the true S/D-to-E voltages around native interpolation boundaries.
     * The generated include is the original load routine's charge block. */
    SYM(instance) *here = &device;
    __typeof__(here->pParam) pParam=here->pParam;
    SYM(model) *native_model = &model;
    double low=fmin(pParam->SYM(vsdfb),pParam->SYM(vsdth));
    double high=fmax(pParam->SYM(vsdfb),pParam->SYM(vsdth));
    double mid=pParam->SYM(sdt1);
    double points[]={low-2, nextafter(low,-INFINITY), low, nextafter(low,INFINITY),
        (low+mid)/2, nextafter(mid,-INFINITY), mid, nextafter(mid,INFINITY),
        (mid+high)/2, nextafter(high,-INFINITY), high, nextafter(high,INFINITY), high+2,0};
    size_t count_points=sizeof(points)/sizeof(points[0]);
    for(size_t i=0;i<count_points;++i) for(int asymmetric=0;asymmetric<2;++asymmetric) {
        double T0,T1,T10,T11;
        double ves=-native_model->SYM(type)*points[i];
        double vds=asymmetric ? native_model->SYM(type)*(points[count_points-1-i]-points[i]) : 0;
        /* Native block expects pointer named model. */
        SYM(model) *model=native_model;
#include "bottom-charge.inc"
        printf("%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n",
            T11,T10,here->SYM(qde)*model->SYM(type),here->SYM(gcde),here->SYM(qse)*model->SYM(type),here->SYM(gcse));
    }
#endif
#ifdef BSIM3_SOI_OVERLAP
    __typeof__(device.pParam) pParam=device.pParam;
    int polarity=model.SYM(type);
    double points[]={-10,-3,-1,-0.2,-0.02,0,0.02,0.2,1,3,10};
    size_t count_points=sizeof(points)/sizeof(points[0]);
    for(size_t i=0;i<count_points;++i) {
        double T0,T1,T2,T3,T4,cgdo,cgso,qgdo,qgso,qge;
        double vgd=polarity*points[i],vgs=polarity*points[count_points-1-i],vge=polarity*points[(i+3)%count_points];
#include "overlap-charge.inc"
        printf("%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n",polarity*vgd,polarity*vgs,polarity*vge,polarity*qgdo,cgdo,polarity*qgso,cgso,polarity*qge,pParam->SYM(cgeo));
    }
#endif
#ifdef BSIM3_SOI_BODY_CHARGE
    SYM(model) *native_model=&model;
    __typeof__(device.pParam) pParam=device.pParam;
    int polarity=model.SYM(type);
    double points[]={-4,-1,-0.1,-1e-7,0,1e-7,0.1,0.5,0.9,1.5,3.0};
    for(size_t i=0;i<sizeof(points)/sizeof(points[0]);++i) {
        double Vbs=points[i], Vbd=points[sizeof(points)/sizeof(points[0])-1-i];
        double qjs=0,qjd=0,gcjsbs=0,gcjdbs=0,gcjdds=0,gcjsT=0,gcjdT=0;
        double PhiBSWG,MJSWG,cjsbs,cjdbs,arg,T3,dT3_dVb,dT3_dVd;
        double dPhiBSWG_dT,dcjsbs_dT,dcjdbs_dT,DioMax,darg_dT,ddT3_dVb_dT,dT3_dT;
        double Temp=ckt.CKTtemp + (argc==3 ? strtod(argv[2],NULL) : 0.0);
        int selfheat=(native_model->SYM(shMod)==1 && device.SYM(rth0)!=0.0);
        if (!selfheat) Temp=ckt.CKTtemp;
        double Ibs1=0,Ibd1=0,dIbs1_dVb=0,dIbd1_dVb=0,dIbd1_dVd=0,dIbs1_dT=0,dIbd1_dT=0;
        double Ibsdif=0,Ibddif=0,dIbsdif_dVb=0,dIbddif_dVb=0,dIbddif_dVd=0,dIbsdif_dT=0,dIbddif_dT=0;
#if SOI_LEVEL == 57
        double wdiosCV=pParam->SYM(wdiosCV),wdiodCV=pParam->SYM(wdiodCV);
#endif
        SYM(model) *model=native_model;
        SYM(instance) *here=&device;
#if SOI_LEVEL != 55
#include "body-constants.inc"
        double TempRatio=Temp/model->SYM(tnom),Vtm=selfheat ? KboQ*Temp : model->SYM(vtm);
        double jbjt=pParam->SYM(jbjt),jdif=pParam->SYM(jdif),jrec=pParam->SYM(jrec);
        double djbjt_dT=0,djdif_dT=0,djrec_dT=0,dVtm_dT=selfheat ? KboQ : 0.0;
        double T0,T1,T2,T4,T5,T6,T7,T8;
        double dT0_dVe,dT1_dVe,dT2_dVe,dT4_dVe,dT5_dVe,dT6_dVe;
        double dT4_dT,dT7_dT,dT0_dT7,dT1_dT7,dT2_dT7,dT0_dT,dT1_dT,dT2_dT;
#if SOI_LEVEL == 57
        double Ahli=pParam->SYM(ahli0),dAhli_dT=0;
        double NVtm1,dNVtm1_dT,dT0_dVb,dT0_dVd,ExpVbsNVtm,ExpVbdNVtm;
        double dExpVbsNVtm_dVb,dExpVbdNVtm_dVb,dExpVbdNVtm_dVd,dExpVbsNVtm_dT,dExpVbdNVtm_dT;
        double WTsi,Ien,dIen_dT,Iendif,dIendif_dT,Ibs3,Ibd3,dIbs3_dVb,dIbs3_dVd,dIbs3_dT,dIbd3_dVb,dIbd3_dVd,dIbd3_dT,Ic,Gcd,Gcb,GcT;
        double Ehlis,Ehlid,EhlisFactor,EhlidFactor,dEhlis_dVb,dEhlis_dT,dEhlid_dVb,dEhlid_dVd,dEhlid_dT,dEhlisFactor_dVb,dEhlisFactor_dT,dEhlidFactor_dVb,dEhlidFactor_dVd,dEhlidFactor_dT;
#else
        double WTsi,NVtm1,NVtm2,ExpVbs1,ExpVbd1,dExpVbs1_dVb,dExpVbd1_dVb,dExpVbs1_dT,dExpVbd1_dT;
#endif
        if(selfheat) {
#include "body-thermal.inc"
        }
#include "body-diffusion.inc"
#endif
#include "body-charge.inc"
        printf("%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n",polarity*Vbd,polarity*Vbs,polarity*qjd,gcjdbs,polarity*qjs,gcjsbs);
    }
#endif
#ifdef BSIM3_SOI_GATE
    SYM(model) *native_model=&model;
    __typeof__(device.pParam) pParam=device.pParam;
    int polarity=model.SYM(type);
    double surface_phi=pParam->SYM(phi);
    if(argc==3 && native_model->SYM(shMod)==1 && device.SYM(rth0)!=0.0) {
        double Temp=ckt.CKTtemp+strtod(argv[2],NULL);
        double Vtm,Eg,ni,dni_dT,T0,T1,T2,T3,T4,T5;
        SYM(instance) *here=&device;
#include "gate-thermal.inc"
        here->SYM(vtm)=Vtm;
        here->SYM(ni)=ni;
#include "gate-predictor.inc"
        surface_phi=here->SYM(phi);
    }
    double threshold=pParam->SYM(vfb)+surface_phi;
    double onset=-pParam->SYM(ngidl);
    double tail=onset-3*native_model->SYM(tox)*pParam->SYM(bgidl)/(SOI_LEVEL==57?100.0:34.0);
    double delta=1e-8*fmax(1.0,fabs(tail));
    double points[]={-10,-3,-1,-0.1,0,threshold-1e-8,threshold,threshold+1e-8,0.5,1,3,10,
        onset-1e-8,onset,onset+1e-8,tail-delta,tail+delta};
    for(size_t i=0;i<sizeof(points)/sizeof(points[0]);++i) {
      for(int mode=0;mode<3;++mode) {
        int inverse=mode==1;
        double Vgs=points[i],Vds=mode==2?0.0:0.25+(double)(i%4);
        double physical_vgs=polarity*(inverse?Vgs-Vds:Vgs);
        double physical_vds=polarity*(inverse?-Vds:Vds);
        /* Reconstruct the native local bias from the actual physical inputs,
           so inverse-mode cancellation does not change the witness branch. */
        Vgs=polarity*physical_vgs;
        if(inverse) Vgs-=polarity*physical_vds;
        double phi=surface_phi,Vgs_eff,dVgs_eff_dVg,T0,T1,T2,T3,T4,T5,T6,T7;
        double Idgidl=0,Isgidl=0,Gdgidld=0,Gdgidlg=0,Gsgidlg=0,dT1_dVd,dT1_dVg;
        SYM(model) *model=native_model;
        SYM(instance) *here=&device;
#if SOI_LEVEL == 57
        double wdiod=inverse?pParam->SYM(wdios):pParam->SYM(wdiod);
        double wdios=inverse?pParam->SYM(wdiod):pParam->SYM(wdios);
#endif
#include "gate-constants.inc"
#include "gate-poly.inc"
#include "gate-gidl.inc"
        printf("%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n",
            physical_vgs,physical_vds,polarity*Vgs_eff,dVgs_eff_dVg,
            polarity*(inverse?Isgidl:Idgidl),polarity*(inverse?Idgidl:Isgidl),
            inverse?Gsgidlg:Gdgidlg,inverse?Gdgidlg:Gsgidlg,Gdgidld,surface_phi);
      }
    }
#endif
#ifdef BSIM3_SOI_LOCAL_THERMAL
    SYM(model) *native_model=&model;
    __typeof__(device.pParam) pParam=device.pParam;
    SYM(instance) *here=&device;
    int selfheat=(native_model->SYM(shMod)==1 && here->SYM(rth0)!=0.0);
    double accepted_rises[]={0,35,90};
    double trial_rises[]={-60,-20,0,20,75,150};
    for(size_t a=0;a<sizeof(accepted_rises)/sizeof(accepted_rises[0]);++a) {
      double frozen_phi=pParam->SYM(phi);
      if(selfheat) {
        double Temp=ckt.CKTtemp+accepted_rises[a];
        double Vtm,Eg,ni,dni_dT,T0,T1,T2,T3,T4,T5;
#include "thermal-constants.inc"
#include "thermal-carriers.inc"
        here->SYM(vtm)=Vtm;
        here->SYM(ni)=ni;
#include "thermal-predictor.inc"
        frozen_phi=here->SYM(phi);
      }
      for(size_t b=0;b<sizeof(trial_rises)/sizeof(trial_rises[0]);++b) {
        double trial=trial_rises[b];
        double vals[5][18];
        for(int k=0;k<5;++k) {
          double Temp=ckt.CKTtemp+(selfheat?trial+(k==0?0.0:k==1?0.01:k==2?-0.01:k==3?0.02:-0.02):0.0);
          double Vtm,Eg,ni,dni_dT,T0,T1,T2,T3,T4,T5,vbi,dvbi_dT,vfbb,dvfbb_dT,phi,sqrtPhi,Xdep0;
          double T8=1.0/native_model->SYM(tnom);
          double TempRatio=SOI_LEVEL==57?Temp*T8:Temp/native_model->SYM(tnom);
          double u0temp,vsattemp,rds0,ua,ub,uc,du0temp_dT,dvsattemp_dT,drds0_dT,dua_dT,dub_dT,duc_dT;
          double Eg300=1.115;
          double T7,dT0_dVe,dT1_dVe,dT2_dVe,dT4_dVe,dT5_dVe,dT6_dVe,T6;
          double dT4_dT,dT7_dT,dT0_dT7,dT1_dT7,dT2_dT7,dT0_dT,dT1_dT,dT2_dT;
          double jbjt,jdif,jrec,jtun,Ahli=0,djbjt_dT,djdif_dT,djrec_dT,djtun_dT,dAhli_dT;
          SYM(model) *model=native_model;
          here->SYM(phi)=frozen_phi;
          if(selfheat) {
#include "thermal-local.inc"
#include "thermal-density-constants.inc"
#include "thermal-density.inc"
            T3=TempRatio-1.0;
#include "thermal-transport.inc"
          } else {
            Vtm=model->SYM(vtm);
#include "thermal-ambient.inc"
            vbi=pParam->SYM(vbi);
            vfbb=pParam->SYM(vfbb);
            phi=pParam->SYM(phi);
            sqrtPhi=pParam->SYM(sqrtPhi);
            Xdep0=pParam->SYM(Xdep0);
#include "thermal-density-ambient.inc"
#include "thermal-transport-ambient.inc"
          }
          vals[k][0]=Temp;
          vals[k][1]=Vtm;
          vals[k][2]=TempRatio;
          vals[k][3]=ni;
          vals[k][4]=vbi;
          vals[k][5]=vfbb;
          vals[k][6]=Xdep0;
          vals[k][7]=u0temp;
          vals[k][8]=vsattemp;
          vals[k][9]=rds0;
          vals[k][10]=ua;
          vals[k][11]=ub;
          vals[k][12]=uc;
          vals[k][13]=jbjt;
          vals[k][14]=jdif;
          vals[k][15]=jrec;
          vals[k][16]=jtun;
          vals[k][17]=Ahli;
        }
        printf("%.17g\t%.17g\t%.17g",accepted_rises[a],trial,frozen_phi);
        for(int i=0;i<18;++i) printf("\t%.17g",vals[0][i]);
        for(int i=0;i<18;++i) printf("\t%.17g",(8.0*(vals[1][i]-vals[2][i])-(vals[3][i]-vals[4][i]))/0.12);
        puts("");
      }
    }
#endif
#ifdef BSIM3_SOI_TEMPERATURE
#define FIELD(label, object, name) printf(label "\t%.17g\n", (double)(object).SYM(name))
#define SIZE(label, name) printf(label "\t%.17g\n", device.pParam->SYM(name))
    FIELD("model:cox",model,cox);
    FIELD("model:cbox",model,cbox);
    FIELD("model:csi",model,csi);
    FIELD("model:qsi",model,qsi);
    FIELD("model:eg0",model,eg0);
    FIELD("model:vtm",model,vtm);
    FIELD("model:vcrit",model,vcrit);
    FIELD("model:factor1",model,factor1);
    FIELD("model:csdmin",model,csdmin);
    FIELD("model:GatesidewallJctPotential",model,GatesidewallJctPotential);
    FIELD("model:cgdo",model,cgdo);
    FIELD("model:cgso",model,cgso);
    FIELD("model:cgeo",model,cgeo);
#if SOI_LEVEL != 57
    FIELD("model:csieff",model,csieff);
    FIELD("model:qsieff",model,qsieff);
    FIELD("model:csit",model,csit);
    FIELD("model:cboxt",model,cboxt);
    FIELD("model:nfb",model,nfb);
    FIELD("model:adice",model,adice);
#endif
    SIZE("size:uatemp",uatemp);
    SIZE("size:ubtemp",ubtemp);
    SIZE("size:uctemp",uctemp);
    SIZE("size:ua",ua);
    SIZE("size:ub",ub);
    SIZE("size:uc",uc);
    SIZE("size:u0",u0);
    SIZE("size:u0temp",u0temp);
    SIZE("size:vsattemp",vsattemp);
    SIZE("size:rds0denom",rds0denom);
    SIZE("size:rds0",rds0);
    SIZE("size:rth",rth);
    SIZE("size:cth",cth);
    SIZE("size:rbody",rbody);
    SIZE("size:a1",a1);
    SIZE("size:a2",a2);
    SIZE("size:rdsw",rdsw);
    SIZE("size:cgdo",cgdo);
    SIZE("size:cgso",cgso);
    SIZE("size:cgeo",cgeo);
    SIZE("size:jbjt",jbjt);
    SIZE("size:jdif",jdif);
    SIZE("size:jrec",jrec);
    SIZE("size:jtun",jtun);
    SIZE("size:npeak",npeak);
    SIZE("size:nsub",nsub);
    SIZE("size:vfbb",vfbb);
    SIZE("size:vsdfb",vsdfb);
    SIZE("size:vsdth",vsdth);
    SIZE("size:phi",phi);
    SIZE("size:sqrtPhi",sqrtPhi);
    SIZE("size:phis3",phis3);
    SIZE("size:Xdep0",Xdep0);
    SIZE("size:sqrtXdep0",sqrtXdep0);
    SIZE("size:litl",litl);
    SIZE("size:vbi",vbi);
    SIZE("size:cdep0",cdep0);
    SIZE("size:gamma1",gamma1);
    SIZE("size:gamma2",gamma2);
    SIZE("size:vbx",vbx);
    SIZE("size:vbm",vbm);
    SIZE("size:k1",k1);
    SIZE("size:k2",k2);
    SIZE("size:vbsc",vbsc);
    SIZE("size:vfb",vfb);
    SIZE("size:vth0",vth0);
    SIZE("size:theta0vb0",theta0vb0);
    SIZE("size:thetaRout",thetaRout);
    SIZE("size:sdt1",sdt1);
    SIZE("size:st2",st2);
    SIZE("size:st3",st3);
    SIZE("size:dt2",dt2);
    SIZE("size:dt3",dt3);
#if SOI_LEVEL != 57
    SIZE("size:csesw",csesw);
    SIZE("size:cdesw",cdesw);
    FIELD("inst:minIsub",device,minIsub);
#else
    SIZE("size:oxideRatio",oxideRatio);
    SIZE("size:ahli0",ahli0);
    SIZE("size:k1eff",k1eff);
    SIZE("size:arfabjt",arfabjt);
    SIZE("size:lratio",lratio);
    SIZE("size:lratiodif",lratiodif);
    SIZE("size:vearly",vearly);
    SIZE("size:vfbzb",vfbzb);
    SIZE("size:ldeb",ldeb);
    SIZE("size:acde",acde);
    FIELD("inst:csesw",device,csesw);
    FIELD("inst:cdesw",device,cdesw);
#endif
    FIELD("inst:rbodyext",device,rbodyext);
    FIELD("inst:drainConductance",device,drainConductance);
    FIELD("inst:sourceConductance",device,sourceConductance);
    FIELD("inst:drainPerimeter",device,drainPerimeter);
    FIELD("inst:sourcePerimeter",device,sourcePerimeter);
    FIELD("inst:csbox",device,csbox);
    FIELD("inst:csmin",device,csmin);
    FIELD("inst:cdbox",device,cdbox);
    FIELD("inst:cdmin",device,cdmin);
    FIELD("inst:st4",device,st4);
    FIELD("inst:dt4",device,dt4);
#endif
#endif
    return 0;
}
