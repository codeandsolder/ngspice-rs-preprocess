/*
 * Independent BSIM3 v3.0 setup/temperature oracle.
 * Link the original device table, setters, setup, temperature and load routines
 * from a configured ngspice checkout. Matrix/node callbacks only provide
 * inert storage for setup; all physical fields are produced by native C.
 */
#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "ngspice/const.h"
#include "ngspice/cpextern.h"
#include "ngspice/smpdefs.h"
#include "ngspice/noisedef.h"
#include "ngspice/stringutil.h"
#include "bsim3v0def.h"
#include "bsim3v0ext.h"
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

extern IFparm BSIM3v0mPTable[], BSIM3v0pTable[];
extern int BSIM3v0mPTSize, BSIM3v0pTSize;

double CONSTvt0 = CONSTboltz * REFTEMP / CHARGE;
double CONSTroot2 = CONSTsqrt2;
void *tmalloc(size_t size) { return calloc(1, size); }
void txfree(const void *p) { free((void *)p); }

static void report(int level, const char *format, ...) {
    (void)level;
    va_list ap;
    va_start(ap, format);
    vfprintf(stderr, format, ap);
    va_end(ap);
    fputc('\n', stderr);
}
static IFfrontEnd frontend = { .IFerrorf = report };
IFfrontEnd *SPfrontEnd = &frontend;

bool cp_getvar(char *name, enum cp_types type, void *value, size_t size) {
    (void)name; (void)type; (void)value; (void)size;
    return false;
}
double *SMPmakeElt(SMPmatrix *matrix, int row, int column) {
    static double storage;
    (void)matrix; (void)row; (void)column;
    return &storage;
}
int CKTmkVolt(CKTcircuit *ckt, CKTnode **node, IFuid name, char *suffix) {
    static CKTnode nodes[4];
    static size_t count;
    (void)ckt; (void)name; (void)suffix;
    if (count >= sizeof(nodes) / sizeof(nodes[0])) return 1;
    nodes[count].number = 5 + (int)count;
    *node = &nodes[count++];
    return 0;
}
int CKTinst2Node(CKTcircuit *ckt, void *instance, int terminal, CKTnode **node, IFuid *uid) {
    (void)ckt; (void)instance; (void)terminal; (void)node; (void)uid;
    return 1;
}
int CKTdltNNum(CKTcircuit *ckt, int number) {
    (void)ckt; (void)number;
    return 0;
}

static const IFparm *find(const IFparm *table, int count, const char *name) {
    for (int i = 0; i < count; ++i)
        if (!strcmp(table[i].keyword, name)) return &table[i];
    return NULL;
}
static int read_inputs(BSIM3v0model *model, BSIM3v0instance *instance, CKTcircuit *ckt) {
    char line[512];
    while (fgets(line, sizeof(line), stdin)) {
        char scope, keyword[128];
        double scalar, vector[3];
        int length;
        if (line[0] == '#') continue;
        if (sscanf(line, " t %lf %lf", &ckt->CKTnomTemp, &ckt->CKTtemp) == 2) continue;
        if (sscanf(line, " %c %127s %lf", &scope, keyword, &scalar) != 3) return 1;
        const IFparm *spec = scope == 'm' ? find(BSIM3v0mPTable, BSIM3v0mPTSize, keyword)
            : scope == 'i' ? find(BSIM3v0pTable, BSIM3v0pTSize, keyword) : NULL;
        if (!spec) { fprintf(stderr, "Unknown input: %c %s\n", scope, keyword); return 1; }
        IFvalue v = {0};
        switch (spec->dataType & IF_VARTYPES) {
            case IF_REAL: v.rValue = scalar; break;
            case IF_INTEGER: v.iValue = (int)scalar; break;
            case IF_FLAG: v.iValue = scalar != 0.; break;
            case IF_REALVEC:
                length = sscanf(line, " %c %127s %lf %lf %lf", &scope, keyword,
                                &vector[0], &vector[1], &vector[2]) - 2;
                if (length < 1 || length > 3) return 1;
                v.v.numValue = length;
                v.v.vec.rVec = vector;
                break;
            default: return 1;
        }
        int result = scope == 'm'
            ? BSIM3v0mParam(spec->id, &v, (GENmodel *)model)
            : BSIM3v0param(spec->id, &v, (GENinstance *)instance, NULL);
        if (result) { fprintf(stderr, "Setter failed: %s\n", keyword); return 1; }
    }
    return ferror(stdin);
}
#define OUT(name, value) printf("%s %.17g\n", name, (double)(value))
#define P(name, field) OUT(name, p->BSIM3v0##field)
#define I(name, field) OUT(name, instance.BSIM3v0##field)
#define M(name, field) OUT(name, model.BSIM3v0##field)

/* Direct small-signal initialization evaluates the native physical law at
 * the supplied normalized state. Iteration limiting must never run. */
double DEVfetlim(double a, double b, double c) { (void)a; (void)b; (void)c; abort(); }
double DEVlimvds(double a, double b) { (void)a; (void)b; abort(); }
double DEVpnjlim(double a, double b, double c, double d, int *check) {
    (void)a; (void)b; (void)c; (void)d; (void)check; abort();
}
int NIintegrate(CKTcircuit *ckt, double *geq, double *ceq, double cap, int state) {
    /* The native NQS MODEINITSMSIG path calls integration before
     * returning its state values. No time-domain companion is needed. */
    if (ckt->CKTmode != MODEINITSMSIG || state < 0 || state >= BSIM3v0numStates ||
        (cap != 0. && cap != 1.)) abort();
    *geq = *ceq = 0.;
    return 0;
}

/* Source-level noise measurement: unity transfer for N_GAIN and the
 * standard native thermal source conversion for THERMNOISE. No noise
 * integration, allocation or circuit adjoint computation is exercised. */
void NevalSrc(double *density, double *log_density, CKTcircuit *ckt,
              int type, int node1, int node2, double param) {
    (void)node1; (void)node2;
    if (type == N_GAIN) *density = 1.;
    else if (type == THERMNOISE) *density = 4. * CONSTboltz * ckt->CKTtemp * param;
    else abort();
    if (log_density) *log_density = log(fmax(*density, N_MINLOG));
}
double Nintegrate(double a, double b, double c, Ndata *data) {
    (void)a; (void)b; (void)c; (void)data; abort();
}
void *trealloc(const void *p, size_t size) { (void)p; (void)size; abort(); }
char *tprintf(const char *format, ...) { (void)format; abort(); }

static int noise_at(BSIM3v0model *model, CKTcircuit *ckt, double frequency) {
    double density[BSIM3v0NSRCS] = {0};
    NOISEAN job = {0};
    Ndata data = {0};
    double total = 0.;
    job.NstartFreq = frequency;
    ckt->CKTcurJob = (JOB *)&job;
    data.freq = frequency;
    data.prtSummary = 1;
    data.outpVector = density;
    if (BSIM3v0noise(N_DENS, N_CALC, (GENmodel *)model, ckt, &data, &total)) return 1;
    if (data.outNumber != BSIM3v0NSRCS) return 1;
    OUT("noise_rd", density[BSIM3v0RDNOIZ]);
    OUT("noise_rs", density[BSIM3v0RSNOIZ]);
    OUT("noise_id", density[BSIM3v0IDNOIZ]);
    OUT("noise_flicker", density[BSIM3v0FLNOIZ]);
    OUT("noise_total", total);
    return 0;
}

static int channel(BSIM3v0model *model, BSIM3v0instance *instance, CKTcircuit *ckt, int argc, char **args) {
    double state[BSIM3v0numStates] = {0};
    ckt->CKTstate0 = state;
    ckt->CKTmode = MODEINITSMSIG;
    ckt->CKTgmin = 0.;
    double vds = strtod(args[1], NULL);
    double vgs = strtod(args[2], NULL);
    double vbs = strtod(args[3], NULL);
    state[instance->BSIM3v0vds] = vds;
    state[instance->BSIM3v0vgs] = vgs;
    state[instance->BSIM3v0vbs] = vbs;
    state[instance->BSIM3v0vbd] = vbs - vds;
    if (BSIM3v0load((GENmodel *)model, ckt)) return 1;
    double selected_d = vds >= 0. ? vds : -vds;
    double selected_g = vds >= 0. ? vgs : vgs - vds;
    double selected_b = vds >= 0. ? vbs : vbs - vds;
    double vbsc = instance->pParam->BSIM3v0vbsc;
    double t = selected_b - vbsc - .001;
    double vbseff = vbsc + .5 * (t + sqrt(t * t - .004 * vbsc));
    /* Undo the native stored substrate current's linearization intercept. */
    double isub = instance->BSIM3v0csub + instance->BSIM3v0gbbs * vbseff
        + instance->BSIM3v0gbds * selected_d + instance->BSIM3v0gbgs * selected_g;
    OUT("ids", instance->BSIM3v0cd + instance->BSIM3v0cbd);
    OUT("isub", isub);
    OUT("native_substrate_stamp", isub + instance->BSIM3v0gbbs * (selected_b - vbseff));
    OUT("mobility", instance->BSIM3v0ueff);
    OUT("qinv", instance->BSIM3v0qinv);
    OUT("vth", instance->BSIM3v0von);
    OUT("vdsat", instance->BSIM3v0vdsat);
    OUT("qg", state[instance->BSIM3v0qg]);
    OUT("qd", state[instance->BSIM3v0qd]);
    OUT("qb", state[instance->BSIM3v0qb]);
    /* The direct load uses zero circuit Gmin, not a physical shunt. */
    OUT("ibd", instance->BSIM3v0cbd);
    OUT("ibs", instance->BSIM3v0cbs);
    OUT("gbd", instance->BSIM3v0gbd);
    OUT("capbd", instance->BSIM3v0capbd);
    OUT("capbs", instance->BSIM3v0capbs);
    OUT("qbd", state[instance->BSIM3v0qbd]);
    OUT("qbs", state[instance->BSIM3v0qbs]);
    OUT("qcheq", state[instance->BSIM3v0qcheq]);
    OUT("gtau", instance->BSIM3v0gtau);
    OUT("tconst", instance->BSIM3v0tconst);
    return argc == 5 ? noise_at(model, ckt, strtod(args[4], NULL)) : 0;
}

int main(int argc, char **argv) {
    BSIM3v0model model = {0};
    BSIM3v0instance instance = { .BSIM3v0dNode = 1, .BSIM3v0gNode = 2,
        .BSIM3v0sNode = 3, .BSIM3v0bNode = 4 };
    CKTcircuit ckt = {0};
    int states = 0;
    ckt.CKTtemp = ckt.CKTnomTemp = REFTEMP;
    model.gen.GENmodName = "reference";
    model.gen.GENinstances = (GENinstance *)&instance;
    instance.gen.GENname = "m1";
    instance.gen.GENmodPtr = (GENmodel *)&model;
    if (read_inputs(&model, &instance, &ckt)) return 1;
    if (BSIM3v0setup(NULL, (GENmodel *)&model, &ckt, &states)) return 1;
    if (BSIM3v0temp((GENmodel *)&model, &ckt)) return 1;
    struct bsim3v0SizeDependParam *p = instance.pParam;
    if (!p) return 1;
    if (argc == 4 || argc == 5) return channel(&model, &instance, &ckt, argc, argv);
    if (argc != 1) return 1;
    P("cdsc", cdsc);
    P("cdscb", cdscb);
    P("cdscd", cdscd);
    P("cit", cit);
    P("nfactor", nfactor);
    P("xj", xj);
    P("vsat", vsat);
    P("at", at);
    P("a0", a0);
    P("ags", ags);
    P("a1", a1);
    P("a2", a2);
    P("keta", keta);
    P("nsub", nsub);
    P("nch", npeak);
    P("ngate", ngate);
    P("gamma1", gamma1);
    P("gamma2", gamma2);
    P("vbx", vbx);
    P("vbm", vbm);
    P("xt", xt);
    P("k1", k1);
    P("kt1", kt1);
    P("kt1l", kt1l);
    P("k2", k2);
    P("kt2", kt2);
    P("k3", k3);
    P("k3b", k3b);
    P("w0", w0);
    P("nlx", nlx);
    P("dvt0", dvt0);
    P("dvt1", dvt1);
    P("dvt2", dvt2);
    P("dvt0w", dvt0w);
    P("dvt1w", dvt1w);
    P("dvt2w", dvt2w);
    P("drout", drout);
    P("dsub", dsub);
    P("vth0", vth0);
    P("ua", ua);
    P("ua1", ua1);
    P("ub", ub);
    P("ub1", ub1);
    P("uc", uc);
    P("uc1", uc1);
    P("u0", u0);
    P("ute", ute);
    P("voff", voff);
    P("delta", delta);
    P("rdsw", rdsw);
    P("prwg", prwg);
    P("prwb", prwb);
    P("prt", prt);
    P("eta0", eta0);
    P("etab", etab);
    P("pclm", pclm);
    P("pdiblc1", pdibl1);
    P("pdiblc2", pdibl2);
    P("pdiblcb", pdiblb);
    P("pscbe1", pscbe1);
    P("pscbe2", pscbe2);
    P("pvag", pvag);
    P("wr", wr);
    P("dwg", dwg);
    P("dwb", dwb);
    P("b0", b0);
    P("b1", b1);
    P("alpha0", alpha0);
    P("beta0", beta0);
    P("elm", elm);
    P("cgsl", cgsl);
    P("cgdl", cgdl);
    P("ckappa", ckappa);
    P("cf", cf);
    P("clc", clc);
    P("cle", cle);
    P("dl", dl); P("dw", dw); P("dlc", dlc); P("dwc", dwc);
    P("leff", leff); P("weff", weff); P("leffcv", leffCV); P("weffcv", weffCV);
    P("phi", phi); P("sqrtphi", sqrtPhi); P("phis3", phis3);
    P("xdep0", Xdep0); P("sqrtxdep0", sqrtXdep0); P("litl", litl);
    P("vbi", vbi); P("cdep0", cdep0); P("vbsc", vbsc); P("vfb", vfb);
    P("theta0vb0", theta0vb0); P("thetarout", thetaRout);
    P("abulkcvfactor", abulkCVfactor); P("u0temp", u0temp); P("vsattemp", vsattemp);
    P("rds0", rds0); P("cgdo", cgdo); P("cgso", cgso); P("cgbo", cgbo);
    I("length", l); I("width", w); I("multiplier", m); I("nqsmod", nqsMod);
    I("ad", drainArea); I("as", sourceArea); I("pd", drainPerimeter);
    I("ps", sourcePerimeter); I("nrd", drainSquares); I("nrs", sourceSquares);
    I("drain_conductance", drainConductance); I("source_conductance", sourceConductance);
    I("icvds", icVDS); I("icvgs", icVGS); I("icvbs", icVBS); I("off", off);
    M("polarity", type); M("pb", bulkJctPotential); M("pbsw", sidewallJctPotential);
    M("vtm", vtm); M("vcrit", vcrit); M("factor1", factor1);
    free(p);
    return 0;
}
