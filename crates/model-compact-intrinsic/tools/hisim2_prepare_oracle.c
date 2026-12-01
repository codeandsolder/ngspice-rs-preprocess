/* Independent reference harness for the original HiSIM2 setup and temperature
 * routines. Compile with the configured upstream source, not a copied model.
 * Matrix allocation and node allocation are stubs: no circuit is solved.
 */
#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "ngspice/cpextern.h"
#include "ngspice/const.h"
#include "hsm2def.h"
#include "hisim2.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

extern IFparm HSM2mPTable[], HSM2pTable[];
extern int HSM2mPTSize, HSM2pTSize;
extern int HSM2mParam(int, IFvalue *, GENmodel *);
extern int HSM2param(int, IFvalue *, GENinstance *, IFvalue *);
extern int HSM2setup(SMPmatrix *, GENmodel *, CKTcircuit *, int *);
extern int HSM2temp(GENmodel *, CKTcircuit *);

double CONSTvt0 = CONSTboltz * REFTEMP / CHARGE;
double CONSTroot2 = 1.4142135623730950488;
IFfrontEnd *SPfrontEnd;
void *tmalloc(size_t size) { return calloc(1, size); }
bool cp_getvar(char *name, enum cp_types type, void *retval, size_t rsize) {
    (void)name; (void)type; (void)retval; (void)rsize;
    return false;
}
double *SMPmakeElt(SMPmatrix *matrix, int row, int col) {
    (void)matrix; (void)row; (void)col;
    static double element;
    return &element;
}
int CKTmkVolt(CKTcircuit *ckt, CKTnode **node, IFuid name, char *suffix) {
    (void)ckt; (void)name; (void)suffix;
    static CKTnode nodes[32];
    static int used;
    if (used == 32) return 1;
    *node = &nodes[used];
    (*node)->number = 5 + used++;
    return 0;
}
static void errorf(int error, const char *fmt, ...) {
    (void)error;
    fprintf(stderr, "Native setup failed: %s\n", fmt);
}
static const IFparm *find(const IFparm *table, int count, const char *name) {
    for (int i = 0; i < count; ++i)
        if (strcmp(table[i].keyword, name) == 0) return &table[i];
    return NULL;
}
#define OUT(name, value) printf("VALUE %s %.17g\n", name, (double)(value))
int main(int argc, char **argv) {
    if (argc != 2 && argc != 8) return 1;
    HSM2model model = {0};
    HSM2instance device = {.HSM2dNode = 1, .HSM2gNode = 2, .HSM2sNode = 3, .HSM2bNode = 4};
    CKTcircuit circuit = {0};
    IFfrontEnd frontend = {0};
    frontend.IFerrorf = errorf;
    SPfrontEnd = &frontend;
    model.gen.GENinstances = (GENinstance *)&device;
    model.HSM2modName = "model";
    device.gen.GENmodPtr = (GENmodel *)&model;
    device.HSM2name = "device";
    circuit.CKTtemp = strtod(argv[1], NULL);
    char scope, keyword[128];
    double scalar;
    int read;
    while ((read = scanf(" %c %127s %lf", &scope, keyword, &scalar)) == 3) {
        const IFparm *spec = scope == 'm' ? find(HSM2mPTable, HSM2mPTSize, keyword)
            : scope == 'i' ? find(HSM2pTable, HSM2pTSize, keyword) : NULL;
        if (!spec) { fprintf(stderr, "Unknown input %c %s\n", scope, keyword); return 1; }
        IFvalue value = {0};
        switch (spec->dataType & IF_VARTYPES) {
            case IF_REAL: value.rValue = scalar; break;
            case IF_INTEGER: value.iValue = (int)scalar; break;
            case IF_FLAG: value.iValue = scalar != 0.; break;
            default: return 1;
        }
        int result = scope == 'm' ? HSM2mParam(spec->id, &value, (GENmodel *)&model)
            : HSM2param(spec->id, &value, (GENinstance *)&device, NULL);
        if (result) return 1;
    }
    if (read != EOF) return 1;
    int states = 0;
    if (HSM2setup(NULL, (GENmodel *)&model, &circuit, &states)) return 1;
    OUT("gate_length_m", device.HSM2_lgate);
    OUT("gate_width_per_finger_m", device.HSM2_wgate);
    /* Size coefficients are captured immediately after setup, before temp. */
    OUT("bin:vmax", device.pParam.HSM2_vmax);
    OUT("bin:bgtmp1", device.pParam.HSM2_bgtmp1);
    OUT("bin:bgtmp2", device.pParam.HSM2_bgtmp2);
    OUT("bin:eg0", device.pParam.HSM2_eg0);
    OUT("bin:lover", device.pParam.HSM2_lover);
    OUT("bin:vfbover", device.pParam.HSM2_vfbover);
    OUT("bin:nover", device.pParam.HSM2_nover);
    OUT("bin:wl2", device.pParam.HSM2_wl2);
    OUT("bin:vfbc", device.pParam.HSM2_vfbc);
    OUT("bin:nsubc", device.pParam.HSM2_nsubc);
    OUT("bin:nsubp", device.pParam.HSM2_nsubp);
    OUT("bin:scp1", device.pParam.HSM2_scp1);
    OUT("bin:scp2", device.pParam.HSM2_scp2);
    OUT("bin:scp3", device.pParam.HSM2_scp3);
    OUT("bin:sc1", device.pParam.HSM2_sc1);
    OUT("bin:sc2", device.pParam.HSM2_sc2);
    OUT("bin:sc3", device.pParam.HSM2_sc3);
    OUT("bin:sc4", device.pParam.HSM2_sc4);
    OUT("bin:pgd1", device.pParam.HSM2_pgd1);
    OUT("bin:ndep", device.pParam.HSM2_ndep);
    OUT("bin:ninv", device.pParam.HSM2_ninv);
    OUT("bin:muecb0", device.pParam.HSM2_muecb0);
    OUT("bin:muecb1", device.pParam.HSM2_muecb1);
    OUT("bin:mueph1", device.pParam.HSM2_mueph1);
    OUT("bin:vtmp", device.pParam.HSM2_vtmp);
    OUT("bin:wvth0", device.pParam.HSM2_wvth0);
    OUT("bin:muesr1", device.pParam.HSM2_muesr1);
    OUT("bin:muetmp", device.pParam.HSM2_muetmp);
    OUT("bin:sub1", device.pParam.HSM2_sub1);
    OUT("bin:sub2", device.pParam.HSM2_sub2);
    OUT("bin:svds", device.pParam.HSM2_svds);
    OUT("bin:svbs", device.pParam.HSM2_svbs);
    OUT("bin:svgs", device.pParam.HSM2_svgs);
    OUT("bin:nsti", device.pParam.HSM2_nsti);
    OUT("bin:wsti", device.pParam.HSM2_wsti);
    OUT("bin:scsti1", device.pParam.HSM2_scsti1);
    OUT("bin:scsti2", device.pParam.HSM2_scsti2);
    OUT("bin:vthsti", device.pParam.HSM2_vthsti);
    OUT("bin:muesti1", device.pParam.HSM2_muesti1);
    OUT("bin:muesti2", device.pParam.HSM2_muesti2);
    OUT("bin:muesti3", device.pParam.HSM2_muesti3);
    OUT("bin:nsubpsti1", device.pParam.HSM2_nsubpsti1);
    OUT("bin:nsubpsti2", device.pParam.HSM2_nsubpsti2);
    OUT("bin:nsubpsti3", device.pParam.HSM2_nsubpsti3);
    OUT("bin:nsubcsti1", device.pParam.HSM2_nsubcsti1);
    OUT("bin:nsubcsti2", device.pParam.HSM2_nsubcsti2);
    OUT("bin:nsubcsti3", device.pParam.HSM2_nsubcsti3);
    OUT("bin:cgso", device.pParam.HSM2_cgso);
    OUT("bin:cgdo", device.pParam.HSM2_cgdo);
    OUT("bin:js0", device.pParam.HSM2_js0);
    OUT("bin:js0sw", device.pParam.HSM2_js0sw);
    OUT("bin:nj", device.pParam.HSM2_nj);
    OUT("bin:cisbk", device.pParam.HSM2_cisbk);
    OUT("bin:clm1", device.pParam.HSM2_clm1);
    OUT("bin:clm2", device.pParam.HSM2_clm2);
    OUT("bin:clm3", device.pParam.HSM2_clm3);
    OUT("bin:wfc", device.pParam.HSM2_wfc);
    OUT("bin:gidl1", device.pParam.HSM2_gidl1);
    OUT("bin:gidl2", device.pParam.HSM2_gidl2);
    OUT("bin:gleak1", device.pParam.HSM2_gleak1);
    OUT("bin:gleak2", device.pParam.HSM2_gleak2);
    OUT("bin:gleak3", device.pParam.HSM2_gleak3);
    OUT("bin:gleak6", device.pParam.HSM2_gleak6);
    OUT("bin:glksd1", device.pParam.HSM2_glksd1);
    OUT("bin:glksd2", device.pParam.HSM2_glksd2);
    OUT("bin:glkb1", device.pParam.HSM2_glkb1);
    OUT("bin:glkb2", device.pParam.HSM2_glkb2);
    OUT("bin:nftrp", device.pParam.HSM2_nftrp);
    OUT("bin:nfalp", device.pParam.HSM2_nfalp);
    OUT("bin:vdiffj", device.pParam.HSM2_vdiffj);
    OUT("bin:ibpc1", device.pParam.HSM2_ibpc1);
    OUT("bin:ibpc2", device.pParam.HSM2_ibpc2);
    if (HSM2temp((GENmodel *)&model, &circuit)) return 1;
    OUT("effective_length_m", device.HSM2_leff);
    OUT("effective_width_per_finger_m", device.HSM2_weff);
    OUT("effective_width_m", device.HSM2_weff_nf);
    OUT("drain_prime", device.HSM2dNodePrime != device.HSM2dNode);
    OUT("source_prime", device.HSM2sNodePrime != device.HSM2sNode);
    OUT("gate_prime", device.HSM2gNodePrime != device.HSM2gNode);
    OUT("body_network", device.HSM2bNodePrime != device.HSM2bNode);
    OUT("rd", device.HSM2_rd);
    OUT("rs", device.HSM2_rs);
    OUT("gd", device.HSM2drainConductance);
    OUT("gs", device.HSM2sourceConductance);
    OUT("internal_gd", device.HSM2internalGd);
    OUT("internal_gs", device.HSM2internalGs);
    OUT("gg", device.HSM2_grg);
    OUT("gbdb", device.HSM2_grbdb);
    OUT("gbpb", device.HSM2_grbpb);
    OUT("gbps", device.HSM2_grbps);
    OUT("gbsb", device.HSM2_grbsb);
    OUT("gbpd", device.HSM2_grbpd);
    OUT("nominal_kelvin", model.HSM2_ktnom);
    OUT("thermal_voltage_v", device.HSM2_beta_inv);
    OUT("nominal_thermal_voltage_v", 1.0 / device.HSM2_betatnom);
    OUT("nominal_bandgap_ev", device.HSM2_egtnom);
    OUT("bandgap_ev", device.HSM2_eg);
    OUT("sqrt_bandgap", device.HSM2_sqrt_eg);
    OUT("gate_tunneling_sqrt", device.HSM2_egp12);
    OUT("gate_tunneling_power", device.HSM2_egp32);
    OUT("intrinsic_carrier_density_m3", device.HSM2_nin);
    OUT("saturation_velocity_m_s", device.HSM2_vmax);
    OUT("drain_saturation_a", device.HSM2_isbd);
    OUT("source_saturation_a", device.HSM2_isbs);
    OUT("drain_secondary_saturation_a", device.HSM2_isbd2);
    OUT("source_secondary_saturation_a", device.HSM2_isbs2);
    OUT("drain_forward_knee_v", device.HSM2_vbdt);
    OUT("source_forward_knee_v", device.HSM2_vbst);
    OUT("drain_forward_knee_exp", device.HSM2_jd_expcd);
    OUT("source_forward_knee_exp", device.HSM2_jd_expcs);
    OUT("junction_inverse_thermal_voltage", device.HSM2_jd_nvtm_inv);
    OUT("junction_temperature_factor", device.HSM2_exptemp);
    OUT("channel:nsubc", device.HSM2_nsubc);
    OUT("channel:nsubp", device.HSM2_nsubp);
    OUT("channel:nsub", device.HSM2_nsub);
    OUT("channel:ptovr0", device.HSM2_ptovr0);
    OUT("channel:muecb0", device.HSM2_muecb0);
    OUT("channel:muecb1", device.HSM2_muecb1);
    OUT("channel:mueph1", device.HSM2_mueph1);
    OUT("channel:mueph", device.HSM2_mueph);
    OUT("channel:mphn0", device.HSM2_mphn0);
    OUT("channel:mphn1", device.HSM2_mphn1);
    OUT("channel:muesr", device.HSM2_muesr);
    OUT("channel:ndep_o_esi", device.HSM2_ndep_o_esi);
    OUT("channel:ninv_o_esi", device.HSM2_ninv_o_esi);
    OUT("channel:ninvd", device.HSM2_ninvd);
    OUT("channel:qnsub", device.HSM2_qnsub);
    OUT("channel:qnsub_esi", device.HSM2_qnsub_esi);
    OUT("channel:cnst0", device.HSM2_cnst0);
    OUT("channel:cnst1", device.HSM2_cnst1);
    OUT("channel:pb2", device.HSM2_pb2);
    OUT("channel:pb20", device.HSM2_pb20);
    OUT("channel:pb2c", device.HSM2_pb2c);
    OUT("channel:pb2over", device.HSM2_pb2over);
    OUT("channel:cnst0over", device.HSM2_cnst0over);
    OUT("channel:wdpl", device.HSM2_wdpl);
    OUT("channel:wdplp", device.HSM2_wdplp);
    OUT("channel:ptovr", device.HSM2_ptovr);
    OUT("channel:costi00", device.HSM2_costi00);
    OUT("channel:costi0", device.HSM2_costi0);
    OUT("channel:costi1", device.HSM2_costi1);
    OUT("channel:cecox", device.HSM2_cecox);
    OUT("channel:cnstpgd", device.HSM2_cnstpgd);
    OUT("channel:ndepm", device.HSM2_ndepm);
    OUT("channel:Pb2n", device.HSM2_Pb2n);
    OUT("channel:Vbipn", device.HSM2_Vbipn);
    OUT("channel:depmphn0", device.HSM2_depmphn0);
    OUT("channel:depmphn1", device.HSM2_depmphn1);
    OUT("channel:depvmax", device.HSM2_depvmax);
    OUT("channel:depleak", device.HSM2_depleak);
    OUT("channel:depmue0", device.HSM2_depmue0);
    OUT("channel:depmue1", device.HSM2_depmue1);
    OUT("channel:depmueback0", device.HSM2_depmueback0);
    OUT("channel:depmueback1", device.HSM2_depmueback1);
    OUT("channel:depvdsef1", device.HSM2_depvdsef1);
    OUT("channel:depvdsef2", device.HSM2_depvdsef2);
    OUT("transport:clmmod", device.HSM2_clmmod);
    OUT("transport:lgatesm", device.HSM2_lgatesm);
    OUT("transport:dVthsm", device.HSM2_dVthsm);
    OUT("transport:wsti", device.HSM2_wsti);
    OUT("transport:ddlt", device.HSM2_ddlt);
    OUT("transport:vg2const", device.HSM2_vg2const);
    OUT("transport:xvbs", device.HSM2_xvbs);
    OUT("transport:xgate", device.HSM2_xgate);
    OUT("transport:xsub1", device.HSM2_xsub1);
    OUT("transport:xsub2", device.HSM2_xsub2);
    OUT("transport:cfrng", device.HSM2_cfrng);
    OUT("transport:cqyb0", device.HSM2_cqyb0);
    OUT("transport:ptl0", device.HSM2_ptl0);
    OUT("transport:pt40", device.HSM2_pt40);
    OUT("transport:gdl0", device.HSM2_gdl0);
    OUT("transport:sc3", device.pParam.HSM2_sc3);
    if (argc == 8) {
        double state[128] = {0.0};
        circuit.CKTstate0 = state;
        circuit.CKTgmin = strtod(argv[2], NULL);
        circuit.CKTmode = MODEDCOP;
        const double vds = strtod(argv[3], NULL);
        const double vgs = strtod(argv[4], NULL);
        const double vbs = strtod(argv[5], NULL);
        const double vbd_jct = strtod(argv[6], NULL);
        const double vbs_jct = strtod(argv[7], NULL);
        device.HSM2_mode = vds >= 0.0 ? HiSIM_NORMAL_MODE : HiSIM_REVERSE_MODE;
        if (states > 128) return 1;
        if (HSM2evaluate(fabs(vds), vds >= 0.0 ? vgs : vgs - vds,
                         vds >= 0.0 ? vbs : vbs - vds, vbs_jct, vbd_jct,
                         &device, &model, &circuit) == HiSIM_ERROR) return 1;
        OUT("ibd", device.HSM2_ibd);
        OUT("ibs", device.HSM2_ibs);
        OUT("gbd", device.HSM2_gbd);
        OUT("gbs", device.HSM2_gbs);
        OUT("qbd", state[device.HSM2qbd]);
        OUT("qbs", state[device.HSM2qbs]);
        OUT("capbd", device.HSM2_capbd);
        OUT("capbs", device.HSM2_capbs);
    }
    return 0;
}
