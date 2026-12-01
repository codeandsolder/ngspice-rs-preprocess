/* Shared inert callbacks and native noise observation for early BSIM3 oracles.
 * Include after the native release definitions and define BSIM3_ORACLE_STATES.
 * No constitutive calculations are substituted here. */
#ifndef BSIM3_ORACLE_COMMON_H
#define BSIM3_ORACLE_COMMON_H

/* Only NQS small-signal initialization may call the integrator. */
double DEVfetlim(double a, double b, double c) { (void)a; (void)b; (void)c; abort(); }
double DEVlimvds(double a, double b) { (void)a; (void)b; abort(); }
double DEVpnjlim(double a, double b, double c, double d, int *check) {
    (void)a; (void)b; (void)c; (void)d; (void)check; abort();
}
int NIintegrate(CKTcircuit *ckt, double *geq, double *ceq, double cap, int state) {
    if (ckt->CKTmode != MODEINITSMSIG || state < 0 || state >= BSIM3_ORACLE_STATES ||
        (cap != 0. && cap != 1.)) abort();
    *geq = *ceq = 0.;
    return 0;
}

typedef int (*OracleNoise)(int, int, GENmodel *, CKTcircuit *, Ndata *, double *);
static int observe_noise(GENmodel *model, CKTcircuit *ckt, double frequency,
                         double *density, int count, double *total, OracleNoise noise) {
    NOISEAN job = {0};
    Ndata data = {0};
    job.NstartFreq = frequency;
    ckt->CKTcurJob = (JOB *)&job;
    data.freq = frequency;
    data.prtSummary = 1;
    data.outpVector = density;
    if (noise(N_DENS, N_CALC, model, ckt, &data, total)) return 1;
    return data.outNumber != count;
}
#endif
