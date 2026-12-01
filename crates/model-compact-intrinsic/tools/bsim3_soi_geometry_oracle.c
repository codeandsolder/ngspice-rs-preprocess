/* Standalone occurrence driver for the native BSIM3SOI setup and binning.
 * Compile with the original setters, setup, and instrumented temp source
 * produced by the accompanying oracle capture script. No model equations
 * are reproduced here. One device is used per run to avoid native cache keys.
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
    *node=&nodes[used]; (*node)->number=8+used++; return 0;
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
int main(void) {
    SYM(model) model={0};
    SYM(instance) device={.SYM(dNode)=1,.SYM(gNode)=2,.SYM(sNode)=3,.SYM(eNode)=4,
        .SYM(bNodeExt)=-1,.SYM(pNodeExt)=-1,.SYM(tempNodeExt)=-1};
    CKTcircuit ckt={0}; IFfrontEnd frontend={0};
    frontend.IFerrorf=errorf; SPfrontEnd=&frontend;
    ckt.CKTtemp=ckt.CKTnomTemp=300.15;
    model.gen.GENinstances=(GENinstance *)&device;
    model.SYM(modName)="model"; device.SYM(name)="device";
    device.gen.GENmodPtr=(GENmodel *)&model;
    if(inputs((GENmodel *)&model,(GENinstance *)&device)) return 1;
    int states=0;
    if(SYM(setup)(NULL,(GENmodel *)&model,&ckt,&states)) return 1;
    if(SYM(temp)((GENmodel *)&model,&ckt)) return 1;
    return 0;
}
