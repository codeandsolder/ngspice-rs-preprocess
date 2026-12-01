# HiSIM2 2.8.0 occurrence preparation reference

The fixtures were produced by the original ngspice HSM2setup and HSM2temp
functions at source revision fa6c2a236507fd440c671de237cad4f49a4e6b68.
They contain independent model/instance inputs, circuit temperature in kelvin,
and 113 numerical outputs per case. The dense binning case exercises every
length, width and cross-term coefficient. The harness stubs matrix/node
allocation only; it does not solve a circuit.

Compile with the configured reference's ngspice/config.h include directory,
the source include directory, and the original HiSIM2 device directory:

```sh
cc -std=gnu11 -O2 -ffp-contract=off -ffunction-sections -fdata-sections \
  -Wl,--gc-sections -I /path/to/configured/src/include \
  -I /path/to/ngspice/src/include -I /path/to/hisim2 \
  tools/hisim2_prepare_oracle.c \
  /path/to/hisim2/{hsm2.c,hsm2mpar.c,hsm2par.c,hsm2set.c,hsm2temp.c,hsm2eval.c} \
  -lm -o /path/to/build/hisim2_prepare_oracle
```

Pass the temperature as the command argument and the input rows between the
first line and the separator on stdin. The VALUE output lines are the
reference results. No simulator implementation is redistributed by the
harness.

The junction fixtures instead contain rows of GMIN, normalized VBD and VBS,
followed by IBD, IBS, GBD, GBS, QBD, QBS, CAPBD, CAPBS. They come from
the same executable's optional evaluation mode, with additional arguments
GMIN VDS VGS VBS VBD_JCT VBS_JCT. VDS alternates +0.6/-0.6 V by row
(beginning positive), VGS is 1.7 V, and VBS is -0.15 V. Evaluation
invokes the unmodified original HSM2evaluate routine directly, rather than
reimplementing its diode equations in the harness. Junction voltages are
independent to exercise body-network branches; all biases are polarity
normalized. No circuit is solved.

The channel fixtures record 44 layout/material coefficients per case. The
transport fixtures record 16 size-dependent transport coefficients per case,
including the post-temperature SC3 value. Both use the same setup harness;
select the VALUE rows with the channel: or transport: prefix, respectively.

The bias fixtures use an observation-only copy of hsm2eval.c from the same
source revision. Immediately before the unique `Vdsc = Vdse ;` statement,
print Vbsc, Vbsc_dVbse, Vbsc_dVbse_dVbs and flg_vbsc using full precision.
Immediately before both `Vgsz = Vgs + Vzadd ;` statements, print Vzadd,
Vzadd_dVds and Vzadd_dVbs. Compile that copy instead of hsm2eval.c with the
same harness and options. No physical expressions or control flow change.
The rows are normalized VBS, VDS, followed by those seven observed values.
Use GMIN=1e-12, VGS=1.7 V, VBD_JCT=VBS-VDS and VBS_JCT=VBS; internal series
correction is disabled by the model cards. Reverse body confinement is a
linear extrapolation evaluation point: the native slope is one although
the derivative of the actual confined voltage is zero. Enhancement-mode
symmetry intentionally uses a zero body derivative, unlike depletion mode.

### Gate electrostatics and channel-end Poisson witnesses

The gate fixtures preserve the original source observations and an independent
80-decimal-digit evaluation of the same equations. In an observation-only
copy of hsm2eval.c, after both occurrences of
`FMDVDS_dVgs = T3 * ( - Vds * VdsatS_dVgs ) ;`, print the saturation
voltage and its three derivatives, followed by FMDVDS and its derivatives.
After both occurrences of `Ps0_min_dVbs = -2.0 * beta_inv * fac1_dVbs / fac1 ;`,
print flg_qme, Vthq, and Tox, Cox, Cox_inv, fac1, cnstCoxi, Ps0_min,
each with its three derivatives in VBS, VDS, VGS order. Also record the
native prepared inputs Vbs, Vds, Vgs, Tox0, c_eox, cnst0, qnsub_esi,
Pb2, Pb20, Vfb, beta_inv, Vgs_min, qme1, qme2, qme3. Re-evaluate the exact
source expressions in decimal arithmetic at 80-digit precision from
these observed inputs, including the derivative expressions and QME cutoff.
The rows are three input biases, 34 native values, then the 34 independently
re-evaluated values. This separates rounding errors of cancellation-prone
native smoothing expressions from discrepancies in the constitutive law;
it is not a relaxation of the high-precision comparison.

The Poisson witnesses observe the original evaluator immediately after
the unique statements computing Ps0_dPS0Z in accumulation, Ps0_dVgs in the
source Newton solution, and Psl_dVgs in the drain Newton solution. Their
rows have external normalized VBS, VDS, VGS; observation kind; internal
Vbs, Vdseff (0 at the source), Vgp, fac1, Ps0_min; four sets of three
internal-bias derivatives for Vdseff, Vgp, fac1, Ps0_min; solved potential
and its three derivatives; zone (0/1/2/3 for accumulation/D1/D2/D3);
and native convergence flag. The reciprocal case includes intermediate
SCE iterations. The same setup harness and unmodified physical expressions
are used; only observation statements are inserted. The test composes the
independent partial derivatives of the Poisson law with those observed
input derivatives. All retained native roots converged.

In accumulation, the original C derivative of the bounding factor holds
Ps0_min fixed, even when the quantum correction changes it with bias. The
native derivative comparison holds this field fixed; the returned independent
partial and its full chain contribution are separately finite-difference tested.

### Polysilicon depletion and effective drain witnesses

In an observation-only copy of the same native evaluator, immediately before
both occurrences of `Vgp = Vgs - Vfb + dVth - dPpg ;`, record Vgsz and dPpg,
each followed by its three internal-bias derivatives. Immediately after the
unique `Vdseff_dVgs =      - Vds * T6_dVg   * T0 ;` statement, record Vds,
then Vgpz, Vbsz, Cox_inv, T10 and Vdseff, each followed by its three derivatives.
The rows begin with external normalized VBS, VDS, VGS and observation kind
(post:poly or post:drain), followed by those fields. Five model cards cover
disabled/enabled poly depletion, both polarities, depletion mode, quantum
correction, reciprocal SCE iterations and alternate drain exponents. The
native poly/drain smoothing subtracts voltage-scale quantities even when the
result tends to zero; its comparison includes an explicit floating-point
roundoff allowance scaled to those input voltages, in addition to relative
error. Independent finite-difference tests check the returned Jacobians.

### Threshold corrections

Immediately after both `Vth = Pb2 + Vfb + T2 * Cox0_inv - dVth ;`
statements in an observation-only native evaluator copy, record flg_qme,
corecip, Vbsz, Vdsz, Cox_inv, Ps0_min, PS0Z_SCE, dVthSC, dVthLP, dVthW,
dVth, Vth, dVth_dVb, dVth_dVd, dVth_dVg and dVth_dPS0Z. The rows prefix
these with external normalized VBS, VDS, VGS. The test compares the five
component/total/threshold values and the reciprocal partial, and independently
finite-differences every coordinate of the constitutive value laws. The
native bias derivatives are retained as observations, not imposed where
the handwritten evaluator omits a chain-rule term.

### Coupled enhancement electrostatics

At the unique end-of-PART-1 label (`/* end_of_part_1: */` immediately before
`end_of_part_1 = 0;`) in the native evaluator, record CORECIP, flg_zone, NNN,
Vbs, Vds, Vgs, Vzadd, Vzadd_dVds, dVth, Vth, Vgp, Vdseff, Ps0, Psl, Pds
and PS0Z_SCE. Each fixture row prefixes these with external normalized
VBS, VDS, VGS. The unmodified source runs its five-iteration reciprocal
feedback limit, while the port solves the full implicit residual to
1e-12 relative voltage precision. The original native outer update criterion is 4e-7 V, but all retained
direct and reciprocal observations agree at sub-picovolt precision,
so both use the same tight value comparison.
Independent finite differences check the full coupled Jacobians, including
effective-drain feedback. The direct evaluator does not define PS0Z_SCE;
accumulation does not define Vdseff. Neither unused observation is compared.

### Enhancement channel charge and drift-diffusion

At the end-of-PART-1 label record flg_zone, Vbs, Vgp, Cox, Ps0, Pds, Qb0,
Qn0, Qbu, Qiu, Qdrat, Fdd, Idd and FD2. For independent high-precision
reproduction also observe Xi0, Xi0p12, Xi0p32, Xilp32, cnst0, beta, fac1,
Qn0, F10, F30, Achi, Alpha, FD2, fs01, fs02. Each row prefixes the original
14 native observations with external normalized VBS, VDS, VGS, then appends
eight high-precision outputs (Qb0, Qn0, Qbu, Qiu, Qdrat, Fdd, Idd, FD2).
Re-evaluate the original moment polynomials and charge laws with 100-digit
decimal arithmetic using the observed prepared coefficients. At exactly
zero surface-potential drop, the exact polynomial difference F10-Xi0p12
is zero. Native double subtraction at tiny inversion charge can produce
a spurious saturated partition (difference up to 0.1 in the fraction);
the mathematical zero-drain limit is 0.5. The Rust law retains this limit
and the native transition and charge values, with full independent
derivatives. Unused native accumulation and transition intermediates
are not treated as physical outputs.

### STI edge current

Observe the native enhancement evaluator immediately before adding Idssti
to Ids. Each fixture row begins with external normalized VBS, VDS, VGS,
then Vbs, Vds, Vgs, Vzadd, Vzadd_dVds, Cox_inv, Mu, Lch, dVthSCSTI,
Vgssti, Psasti, Psbsti, Psti, Qn0sti, TY, Idssti, costi0, costi1, costi3,
Psab and Pb20b. Record the smoothed Vdsatsti immediately before TX=Vds/T1.
Append independent arbitrary-precision Qn0sti and current, using the
original difference of smoothed square roots evaluated with at least
180 digits and additional precision based on the carrier exponent.
Use native thermal voltage and STI width times NF from occurrence setup.
The seven model cards exercise 252 native conducting points, including
quantum oxide correction, nonreciprocal and reciprocal thresholds, PMOS,
length/width binning, multiple fingers, varied doping and temperature.
Native zeroed inversion charges remain in the dataset alongside the
nonzero precision-reference values. Accumulation bypasses STI.

### Enhancement-channel series resistance

Observe the native evaluator at the end-of-PART-1 label. Each row contains
flg_rsrd, physical orientation mode, flg_zone, lp_bs, lp_bs_max, Vbse, Vdse,
Vgse, Vbsc, Vdsc, Vgsc, Vbs, Vds, Vgs, Ids, Ids_dVbs, Ids_dVds,
Ids_dVgs, Rs, Rd, physical RD, physical RS, Vbsc_dVbse. The eight cards
exercise all four CORSRD treatments, asymmetric source/drain resistances,
both physical orientations, STI, quantum oxide and PMOS. Mode 2 evaluates
the attenuated channel current at the confined external biases, then
performs one final Newton bias update without re-evaluation. Its observed
post-update coordinates are retained, but the coherent constitutive state
is compared at the actual evaluation coordinates, rather than a stale
state. Native current and voltage convergence constants are 1e-10 relative,
1e-15 A absolute current and 5e-13 V. The observed native implicit voltage
residual is also included in the comparison budget.

Series fixtures additionally retain the five integrated intrinsic charges:
Qb, Qi, Qd, Qi-Qd, and -Qb-Qi, observed immediately after native
metallurgical-area integration (before any overlap or NQS adjustment).
The signed values precede multiplicity and polarity conversion.

Impact fixtures observe the native state directly after the IBPC block.
Each row begins with the first 11 series-state fields, followed by
no-inversion flag, surface zone, internal VBS/VDS/VGS, symmetry voltage
and drain derivative, effective gate, source/symmetric source potentials,
channel-end difference, threshold reduction, total channel current,
mobility, conductive length, saturation potential, ionization voltage,
substrate current, induced body shift, additional channel current,
source/drain square moments, source/drain root moments, source/drain
cube moments, bulk coefficient, inverse thermal voltage and effective width.
The IBPC moment precision fixture separately contains dimensionless source
chi, drop, direct high-precision moment-ratio difference and its two
coordinate derivatives. Direct subtraction at 180 decimal digits provides
independent reference values, including drops below binary64 resolution.


### Gate tunneling and induced junction leakage

Observe the original evaluator immediately before the end-of-PART-2
label. The row contains normalized internal VBS/VDS/VGS, Vzadd and its
drain derivative, no-inversion flag, surface zone, source inversion
overdrive, channel-average inversion density, longitudinal field, symmetric
source potential, threshold reduction, poly depletion, sum of short-channel
and pocket threshold corrections, corrected inverse oxide capacitance,
six leakage currents (Igate, Igs, Igd, Igb, Igidl, Igisl), their 18 internal
body/drain/gate derivatives, and the original normalized external
VBS/VDS/VGS and orientation (+1 normal, -1 reverse).

Eight independent cards cover disabled, separately enabled and jointly
enabled laws, non-unit GIDL7, binning, multiple fingers, different
temperatures, PMOS quantum/reciprocal electrostatics, implicit asymmetric
series resistance, and depletion-mode local state. Direct overlap
derivatives are compared to native values; the other coupled derivatives
are independently finite-differenced. Native GIDL7 != 1 Jacobian is not
used as the mathematical derivative oracle: the original C expression
omits the exponent factor. The local depletion witness does not imply
a complete depletion-channel solution.

### NQS relaxation witnesses

The six `nqs_*.txt` fixtures contain six physical terminal voltages, the
backward-Euler step (zero for DC), two previous aggregate physical charges,
thirteen independently reconstructed reference values, and thirteen original
native observations. The latter are preserved unchanged. The thirteen values
are inversion and bulk relaxation delays, physical drain partition, two
equilibrium charges, two relaxed charges, and six terminal charges. The
reference observes channel coefficients immediately after the final intrinsic
bias loop, before overlap calculations can reuse the Poisson coefficients.
A separate 120-digit absolute-root calculation reconstructs weak-inversion
partition using the original charge-moment equations. The state and terminal
charges are reconstructed from native equilibrium, independently observed
nonrelaxing charge and the corrected partition. For deep reverse body bias
(DC witnesses only), the independently extrapolated partition and delay
are used rather than taking the ratio of separately extrapolated QS charges.
This deliberately qualifies the integration-independent state law, not the
native timestep-dependent implementation or its numerical cancellation.
The original native zero-delay guard of 1e-50 s is retained in observations.
