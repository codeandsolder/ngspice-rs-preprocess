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
