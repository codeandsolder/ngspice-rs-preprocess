/* Exercise the original ngspice model setters and setup, with no instances.
 * Compile separately for each SOI family (55, 56, 57). No model equations are
 * copied into this harness. Read actual fields where native mAsk is incorrect.
 */
#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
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
extern IFparm SYM(mPTable)[];
extern int SYM(mPTSize);
extern int SYM(mParam)(int, IFvalue *, GENmodel *);
extern int SYM(mAsk)(CKTcircuit *, GENmodel *, int, IFvalue *);
extern int SYM(setup)(SMPmatrix *, GENmodel *, CKTcircuit *, int *);

/* A model without instances must never allocate nodes or matrix entries. */
double *SMPmakeElt(SMPmatrix *matrix, int row, int col) {
    (void)matrix; (void)row; (void)col; abort();
}
int CKTmkVolt(CKTcircuit *ckt, CKTnode **node, IFuid name, char *suffix) {
    (void)ckt; (void)node; (void)name; (void)suffix; abort();
}

int CKTinst2Node(CKTcircuit *ckt, void *inst, int terminal, CKTnode **node, IFuid *name) {
    (void)ckt; (void)inst; (void)terminal; (void)node; (void)name; abort();
}

static const IFparm *find(const char *keyword) {
    for (int i=0; i<SYM(mPTSize); ++i)
        if (!strcmp(SYM(mPTable)[i].keyword, keyword)) return &SYM(mPTable)[i];
    return NULL;
}

static int read_inputs(GENmodel *model) {
    char name[128];
    double scalar;
    int read;
    while ((read=scanf("%127s %lf",name,&scalar))==2) {
        const IFparm *spec=find(name);
        if (!spec) return 1;
        IFvalue v={0};
        switch (spec->dataType & IF_VARTYPES) {
            case IF_REAL: v.rValue=scalar; break;
            case IF_INTEGER: v.iValue=(int)scalar; break;
            case IF_FLAG: v.iValue=scalar!=0.; break;
            default: return 1;
        }
        if (SYM(mParam)(spec->id,&v,model)) return 1;
    }
    return read==EOF ? 0 : 1;
}

int main(void) {
    SYM(model) model={0};
    CKTcircuit ckt={0};
    ckt.CKTnomTemp=300.15;
    if (read_inputs((GENmodel *)&model)) return 1;
    int states=0;
    if (SYM(setup)(NULL,(GENmodel *)&model,&ckt,&states)) return 1;
    if (states!=0) return 1;
    for (int i=0; i<SYM(mPTSize); ++i) {
        const IFparm *spec=&SYM(mPTable)[i];
        IFvalue value={0};
        if (SYM(mAsk)(&ckt,(GENmodel *)&model,spec->id,&value)) continue;
        switch (spec->dataType & IF_VARTYPES) {
            case IF_REAL:
#if SOI_LEVEL != 57
                /* Upstream FD/DD mAsk returns dvbd0/1 instead of the six
                 * registered binning fields. Observe actual setup storage. */
                switch (spec->id) {
                    case SYM(_MOD_LDVBD0): value.rValue=model.SYM(ldvbd0); break;
                    case SYM(_MOD_LDVBD1): value.rValue=model.SYM(ldvbd1); break;
                    case SYM(_MOD_WDVBD0): value.rValue=model.SYM(wdvbd0); break;
                    case SYM(_MOD_WDVBD1): value.rValue=model.SYM(wdvbd1); break;
                    case SYM(_MOD_PDVBD0): value.rValue=model.SYM(pdvbd0); break;
                    case SYM(_MOD_PDVBD1): value.rValue=model.SYM(pdvbd1); break;
                }
#endif
                printf("%s\t%.17g\n",spec->keyword,value.rValue); break;
            case IF_INTEGER: printf("%s\t%d\n",spec->keyword,value.iValue); break;
        }
    }
    /* Registered setup fields missing from the native mAsk switch. */
    printf("xj\t%.17g\n",model.SYM(xj));
#if SOI_LEVEL != 57
    printf("agidl\t%.17g\n",model.SYM(agidl));
    printf("bgidl\t%.17g\n",model.SYM(bgidl));
    printf("ngidl\t%.17g\n",model.SYM(ngidl));
#endif
    printf("@diffusion_temperature_exponent\t%.17g\n",model.SYM(xdif));
    return 0;
}
