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
#include "ngspice/noisedef.h"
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
/* A single occurrence's real/imaginary small-signal matrix. */
static double matrix_entries[16][16][2];
double *SMPmakeElt(SMPmatrix *matrix, int row, int col) {
    (void)matrix;
    if (row < 0 || row >= 16 || col < 0 || col >= 16) abort();
    return matrix_entries[row][col];
}
int CKTmkVolt(CKTcircuit *ckt, CKTnode **node, IFuid name, char *suffix) {
    (void)ckt; (void)name; (void)suffix;
    static CKTnode nodes[4];
    static unsigned used;
    if (used == 4) return E_BADPARM;
    *node = &nodes[used];
    (*node)->number = 4 + (int)++used;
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

/* MODEINITSMSIG uses the supplied state without trial limiting.
 * Only NQS's small-signal preparation calls the integrator; no transient
 * history is involved. Return zero integration coefficients in that mode. */
double DEVfetlim(double a, double b, double c) { (void)a; (void)b; (void)c; abort(); }
double DEVlimvds(double a, double b) { (void)a; (void)b; abort(); }
double DEVpnjlim(double a, double b, double c, double d, int *check) {
    (void)a; (void)b; (void)c; (void)d; (void)check; abort();
}
int NIintegrate(CKTcircuit *ckt, double *geq, double *ceq, double cap, int state) {
    if (ckt->CKTmode != MODEINITSMSIG || (cap != 0. && cap != 1.) || state < 0)
        abort();
    *geq = *ceq = 0.;
    return OK;
}

/* Observation-only instrumentation in a temporary copy of b3v1ld.c. */
static double captured_ids, captured_isub;
void bsim3v31_capture_channel(double ids, double isub) {
    captured_ids = ids;
    captured_isub = isub;
}

static double captured_qgate, captured_qbulk, captured_qdrn;
void bsim3v31_capture_charge(double gate, double bulk, double drain) {
    captured_qgate = gate;
    captured_qbulk = bulk;
    captured_qdrn = drain;
}

static double captured_cv_sat;
void bsim3v31_capture_cv_sat(double saturation) { captured_cv_sat = saturation; }

/* Source-level observation: unity transfer and unscaled thermal
 * conductance. Native flicker evaluation retains its actual frequency. */
void NevalSrc(double *density, double *log_density, CKTcircuit *ckt,
              int type, int node1, int node2, double param) {
    (void)ckt; (void)node1; (void)node2;
    if (type == N_GAIN) *density = 1.;
    else if (type == THERMNOISE) *density = param;
    else abort();
    if (log_density) *log_density = log(fmax(*density, N_MINLOG));
}
double Nintegrate(double a, double b, double c, Ndata *data) {
    (void)a; (void)b; (void)c; (void)data; abort();
}
void *trealloc(const void *p, size_t size) { (void)p; (void)size; abort(); }
char *tprintf(const char *format, ...) { (void)format; abort(); }

static int noise_at(BSIM3v1model *model, CKTcircuit *ckt, double frequency) {
    double density[BSIM3v1NSRCS] = {0};
    NOISEAN job = {0};
    Ndata data = {0};
    double total = 0.;
    job.NstartFreq = frequency;
    ckt->CKTcurJob = (JOB *)&job;
    data.freq = frequency;
    data.prtSummary = 1;
    data.outpVector = density;
    if (BSIM3v1noise(N_DENS, N_CALC, (GENmodel *)model, ckt, &data, &total)) return 1;
    if (data.outNumber != BSIM3v1NSRCS) return 1;
    OUT("noise_rd", density[BSIM3v1RDNOIZ]);
    OUT("noise_rs", density[BSIM3v1RSNOIZ]);
    OUT("noise_id", density[BSIM3v1IDNOIZ]);
    OUT("noise_flicker", density[BSIM3v1FLNOIZ]);
    return 0;
}

static int load_at(BSIM3v1model *model, BSIM3v1instance *device, CKTcircuit *ckt, int argc, char **argv) {
    double state[BSIM3v1numStates] = {0};
    ckt->CKTstate0 = state;
    ckt->CKTmode = MODEINITSMSIG;
    ckt->CKTgmin = 0.;
    const double vds = strtod(argv[2], NULL);
    const double vgs = strtod(argv[3], NULL);
    const double vbs = strtod(argv[4], NULL);
    state[device->BSIM3v1vds] = vds;
    state[device->BSIM3v1vgs] = vgs;
    state[device->BSIM3v1vbs] = vbs;
    state[device->BSIM3v1vbd] = vbs - vds;
    if (BSIM3v1load((GENmodel *)model, ckt)) return 1;
    if (argc == 6) return noise_at(model, ckt, strtod(argv[5], NULL));
    OUT("dc_ids", captured_ids);
    OUT("dc_gm", device->BSIM3v1gm); OUT("dc_gds", device->BSIM3v1gds);
    OUT("dc_gmbs", device->BSIM3v1gmbs);
    OUT("dc_isub", captured_isub);
    OUT("dc_gbgs", device->BSIM3v1gbgs); OUT("dc_gbds", device->BSIM3v1gbds);
    OUT("dc_gbbs", device->BSIM3v1gbbs);
    OUT("dc_von", device->BSIM3v1von); OUT("dc_vdsat", device->BSIM3v1vdsat);
    OUT("dc_ueff", device->BSIM3v1ueff); OUT("dc_qinv", device->BSIM3v1qinv);
    OUT("cv_vdsat", captured_cv_sat);
    OUT("cv_qgate", captured_qgate); OUT("cv_qbulk", captured_qbulk);
    OUT("cv_qdrn", captured_qdrn);
    OUT("cv_qg", state[device->BSIM3v1qg]); OUT("cv_qd", state[device->BSIM3v1qd]);
    OUT("cv_qb", state[device->BSIM3v1qb]);
    OUT("cv_cgdo", device->BSIM3v1cgdo); OUT("cv_cgso", device->BSIM3v1cgso);
    OUT("cv_cggb", device->BSIM3v1cggb); OUT("cv_cgdb", device->BSIM3v1cgdb);
    OUT("cv_cgsb", device->BSIM3v1cgsb); OUT("cv_cdgb", device->BSIM3v1cdgb);
    OUT("cv_cddb", device->BSIM3v1cddb); OUT("cv_cdsb", device->BSIM3v1cdsb);
    OUT("cv_cbgb", device->BSIM3v1cbgb); OUT("cv_cbdb", device->BSIM3v1cbdb);
    OUT("cv_cbsb", device->BSIM3v1cbsb);
    OUT("j_vbd", vbs - vds); OUT("j_vbs", vbs);
    OUT("j_ibd", device->BSIM3v1cbd); OUT("j_ibs", device->BSIM3v1cbs);
    OUT("j_gbd", device->BSIM3v1gbd); OUT("j_gbs", device->BSIM3v1gbs);
    OUT("j_qbd", state[device->BSIM3v1qbd]); OUT("j_qbs", state[device->BSIM3v1qbs]);
    OUT("j_capbd", device->BSIM3v1capbd); OUT("j_capbs", device->BSIM3v1capbs);
    if (device->BSIM3v1nqsMod) {
        const int node = device->BSIM3v1qNode;
        OUT("nqs_qeq", state[device->BSIM3v1qcheq]);
        OUT("nqs_rate", device->BSIM3v1gtau);
        OUT("nqs_qg", state[device->BSIM3v1qg]);
        OUT("nqs_qd", state[device->BSIM3v1qd]);
        OUT("nqs_qb", state[device->BSIM3v1qb]);
        memset(matrix_entries, 0, sizeof matrix_entries);
        ckt->CKTomega = 1.;
        if (BSIM3v1acLoad((GENmodel *)model, ckt)) return 1;
        OUT("nqs_ac_rate", matrix_entries[node][node][0]);
        OUT("nqs_ac_mass", matrix_entries[node][node][1]);
        OUT("nqs_d_col", matrix_entries[device->BSIM3v1dNodePrime][node][0]);
        OUT("nqs_g_col", matrix_entries[device->BSIM3v1gNode][node][0]);
        OUT("nqs_s_col", matrix_entries[device->BSIM3v1sNodePrime][node][0]);
        OUT("nqs_b_col", matrix_entries[device->BSIM3v1bNode][node][0]);
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc != 2 && argc != 5 && argc != 6) return 1;
    BSIM3v1model model = {0};
    BSIM3v1instance device = { .BSIM3v1dNode = 1, .BSIM3v1gNode = 2,
        .BSIM3v1sNode = 3, .BSIM3v1bNode = 4 };
    CKTcircuit ckt = {0};
    model.gen.GENinstances = (GENinstance *)&device;
    model.gen.GENmodName = "witness";
    device.gen.GENname = "m1";
    device.gen.GENmodPtr = (GENmodel *)&model;
    ckt.CKTtemp = strtod(argv[1], NULL);
    ckt.CKTnomTemp = 300.15;
    int states = 0;
    if (inputs(&model, &device) || BSIM3v1setup(NULL, (GENmodel *)&model, &ckt, &states)) return 1;
    DEVICE("l", l); DEVICE("w", w); DEVICE("m", m);
    DEVICE("ad", drainArea); DEVICE("as", sourceArea);
    DEVICE("pd", drainPerimeter); DEVICE("ps", sourcePerimeter);
    DEVICE("nrd", drainSquares); DEVICE("nrs", sourceSquares);
    if (BSIM3v1temp((GENmodel *)&model, &ckt)) return 1;
    if (argc >= 5) return load_at(&model, &device, &ckt, argc, argv);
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
    PARAM("checked_npeak", npeak);
    PARAM("checked_phi", phi); PARAM("checked_sqrtphi", sqrtPhi);
    PARAM("checked_phis3", phis3); PARAM("checked_xdep0", Xdep0);
    PARAM("checked_sqrtxdep0", sqrtXdep0); PARAM("checked_litl", litl);
    PARAM("checked_vbi", vbi); PARAM("checked_cdep0", cdep0);
    PARAM("checked_k1", k1); PARAM("checked_k2", k2);
    PARAM("checked_vbx", vbx); PARAM("checked_vbm", vbm);
    PARAM("checked_gamma1", gamma1); PARAM("checked_gamma2", gamma2);
    PARAM("checked_vfb", vfb); PARAM("checked_vth0", vth0);
    PARAM("checked_vbsc", vbsc); PARAM("checked_theta0vb0", theta0vb0);
    PARAM("checked_thetarout", thetaRout);
    PARAM("checked_a1", a1); PARAM("checked_a2", a2);
    PARAM("checked_cgso", cgso); PARAM("checked_cgdo", cgdo);
    PARAM("checked_cgbo", cgbo);
    DEVICE("checked_drain_conductance", drainConductance);
    DEVICE("checked_source_conductance", sourceConductance);
#define MODEL(name, field) OUT("checked_temp_" name, model.BSIM3v1##field)
    MODEL("pb", bulkJctPotential); MODEL("pbsw", sidewallJctPotential);
    MODEL("pbswg", GatesidewallJctPotential);
    MODEL("jct_temp_sat_cur_density", jctTempSatCurDensity);
    MODEL("jct_sidewall_temp_sat_cur_density", jctSidewallTempSatCurDensity);
    MODEL("unit_area_temp_jct_cap", unitAreaJctCap);
    MODEL("unit_length_sidewall_temp_jct_cap", unitLengthSidewallJctCap);
    MODEL("unit_length_gate_sidewall_temp_jct_cap", unitLengthGateSidewallJctCap);
    MODEL("vcrit", vcrit); MODEL("factor1", factor1); MODEL("vtm", vtm);
    return 0;
}
