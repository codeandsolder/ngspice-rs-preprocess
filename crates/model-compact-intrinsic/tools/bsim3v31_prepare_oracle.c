/*
 * Independent preparation witness: invoke unmodified ngspice bsim3v1
 * setters, setup, checks and temperature functions without a load matrix.
 * Compile against a configured native reference source tree.
 * Input: m/i keyword scalar per line; argument: absolute circuit Kelvin.
 */
#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "ngspice/const.h"
#include "ngspice/cpextern.h"
#include "ngspice/sperror.h"
#include "ngspice/smpdefs.h"
#include "bsim3v1def.h"
#include "bsim3v1ext.h"
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

extern IFparm BSIM3v1mPTable[], BSIM3v1pTable[];
extern int BSIM3v1mPTSize, BSIM3v1pTSize;
double CONSTvt0 = CONSTboltz * REFTEMP / CHARGE;
double CONSTroot2 = CONSTsqrt2;
static void errorf(int level, const char *fmt, ...) {
    (void)level;
    va_list args;
    va_start(args, fmt);
    vfprintf(stderr, fmt, args);
    va_end(args);
    fputc('\n', stderr);
}
static IFfrontEnd front = {.IFerrorf = errorf};
IFfrontEnd *SPfrontEnd = &front;
void *tmalloc(size_t size) { return calloc(1, size); }
void txfree(const void *p) { free((void *)p); }
bool cp_getvar(char *name, enum cp_types type, void *retval, size_t rsize) {
    (void)name; (void)type; (void)retval; (void)rsize;
    return false;
}
/* Topology is deliberately inert; no residual or load evaluation is called. */
double *SMPmakeElt(SMPmatrix *matrix, int row, int col) {
    (void)matrix; (void)row; (void)col;
    static double dummy;
    return &dummy;
}
int CKTmkVolt(CKTcircuit *ckt, CKTnode **node, IFuid name, char *suffix) {
    (void)ckt; (void)name; (void)suffix;
    static CKTnode nodes[4];
    static unsigned used;
    if (used == 4) return E_BADPARM;
    *node = &nodes[used];
    (*node)->number = (int)++used;
    return OK;
}
int CKTinst2Node(CKTcircuit *ckt, void *instance, int index, CKTnode **node, IFuid *name) {
    (void)ckt; (void)instance; (void)index; (void)node; (void)name;
    return E_BADPARM;
}
int CKTdltNNum(CKTcircuit *ckt, int node) { (void)ckt; (void)node; return OK; }

static const IFparm *find(const IFparm *table, int count, const char *name) {
    for (int i = 0; i < count; ++i)
        if (!strcmp(table[i].keyword, name)) return &table[i];
    return NULL;
}
static int inputs(BSIM3v1model *model, BSIM3v1instance *device) {
    char scope, keyword[128];
    double scalar;
    int read;
    while ((read = scanf(" %c %127s %lf", &scope, keyword, &scalar)) == 3) {
        const IFparm *spec = scope == 'm' ? find(BSIM3v1mPTable, BSIM3v1mPTSize, keyword)
            : scope == 'i' ? find(BSIM3v1pTable, BSIM3v1pTSize, keyword) : NULL;
        if (!spec) return 1;
        IFvalue v = {0};
        switch (spec->dataType & IF_VARTYPES) {
            case IF_REAL: v.rValue = scalar; break;
            case IF_INTEGER: v.iValue = (int)scalar; break;
            case IF_FLAG: v.iValue = scalar != 0.; break;
            default: return 1;
        }
        int result = scope == 'm' ? BSIM3v1mParam(spec->id, &v, (GENmodel *)model)
            : BSIM3v1param(spec->id, &v, (GENinstance *)device, NULL);
        if (result) return 1;
    }
    return read == EOF ? 0 : 1;
}
#define OUT(name, value) printf("%s\t%.17g\n", name, (double)(value))
#define DEVICE(name, field) OUT(name, device.BSIM3v1##field)
#define PARAM(name, field) OUT(name, p->BSIM3v1##field)

int main(int argc, char **argv) {
    if (argc != 2) return 1;
    BSIM3v1model model = {0};
    BSIM3v1instance device = {0};
    CKTcircuit ckt = {0};
    model.gen.GENinstances = (GENinstance *)&device;
    model.gen.GENmodName = "witness";
    device.gen.GENname = "m1";
    ckt.CKTtemp = strtod(argv[1], NULL);
    ckt.CKTnomTemp = 300.15;
    int states = 0;
    if (inputs(&model, &device) || BSIM3v1setup(NULL, (GENmodel *)&model, &ckt, &states)) return 1;
    DEVICE("l", l); DEVICE("w", w); DEVICE("m", m);
    DEVICE("ad", drainArea); DEVICE("as", sourceArea);
    DEVICE("pd", drainPerimeter); DEVICE("ps", sourcePerimeter);
    DEVICE("nrd", drainSquares); DEVICE("nrs", sourceSquares);
    if (BSIM3v1temp((GENmodel *)&model, &ckt)) return 1;
    const struct bsim3v1SizeDependParam *p = device.pParam;
    DEVICE("checked_pd", drainPerimeter); DEVICE("checked_ps", sourcePerimeter);
    PARAM("leff", leff); PARAM("weff", weff);
    PARAM("leff_cv", leffCV); PARAM("weff_cv", weffCV);
    PARAM("abulkcvfactor", abulkCVfactor); PARAM("u0temp", u0temp);
    PARAM("vsattemp", vsattemp); PARAM("rds0", rds0);
    PARAM("ua", ua); PARAM("ub", ub); PARAM("uc", uc);
    PARAM("ua1", ua1); PARAM("ub1", ub1); PARAM("uc1", uc1);
    PARAM("u0", u0); PARAM("ute", ute); PARAM("at", at);
    PARAM("clc", clc); PARAM("cle", cle); PARAM("rdsw", rdsw);
    PARAM("prt", prt); PARAM("wr", wr); PARAM("cdsc", cdsc);
    PARAM("nfactor", nfactor); PARAM("vsat", vsat);
    PARAM("cgsl", cgsl); PARAM("cgdl", cgdl); PARAM("cf", cf);
    return 0;
}
