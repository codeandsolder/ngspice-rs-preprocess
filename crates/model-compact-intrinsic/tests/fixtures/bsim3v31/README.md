# BSIM3 v3.1 independent preparation witnesses

Native reference: ngspice 47, source
`fa6c2a236507fd440c671de237cad4f49a4e6b68`, `bsim3v1` device.
The four model files record 364 full-precision native scalar asks each
after a successful native OP. HDIF has a setter but no model ask.
The four model-card inputs are in the generator. No Rust output is used
to generate the expected data.

`sizes.txt` contains six independent size/temperature cases. The native C
harness calls the original setters, setup, model checks and temperature
routines, with inert topology callbacks. It records drawn geometry
before checks, effective dimensions and the size-dependent coefficients
unchanged by the subsequent threshold derivation. The two
`checked_pd`/`checked_ps` observations per case record a *later* check
stage, not pre-check geometry. They are retained for subsequent qualification.

Generate a temporary observation-only copy of the native load, then
compile the harness against a configured checkout of the reference (include
the build's generated headers before the source headers):

```sh
uv run --no-project python .github/scripts/instrument_bsim3v31_reference.py \
  /path/to/ngspice/src/spicelib/devices/bsim3v1/b3v1ld.c /path/to/b3v1ld-observed.c
gcc -O2 -ffunction-sections -fdata-sections \
  -I/path/to/obj/src/include -I/path/to/ngspice/src/include \
  -I/path/to/ngspice/src/spicelib/devices/bsim3v1 \
  crates/model-compact-intrinsic/tools/bsim3v31_prepare_oracle.c \
  /path/to/ngspice/src/spicelib/devices/bsim3v1/b3v1{,mpar,par,set,temp,check,acld,noi}.c \
  /path/to/b3v1ld-observed.c \
  -Wl,--gc-sections -lm -o /path/to/bsim3v31-oracle
# Separate stable cutoff diagnostic, not the native baseline.
uv run --no-project python .github/scripts/instrument_bsim3v31_reference.py \
  /path/to/ngspice/src/spicelib/devices/bsim3v1/b3v1ld.c /path/to/b3v1ld-stable.c --stable-cv
gcc -O2 -ffunction-sections -fdata-sections \
  -I/path/to/obj/src/include -I/path/to/ngspice/src/include \
  -I/path/to/ngspice/src/spicelib/devices/bsim3v1 \
  crates/model-compact-intrinsic/tools/bsim3v31_prepare_oracle.c \
  /path/to/ngspice/src/spicelib/devices/bsim3v1/b3v1{,mpar,par,set,temp,check,acld,noi}.c \
  /path/to/b3v1ld-stable.c \
  -Wl,--gc-sections -lm -o /path/to/bsim3v31-stable-oracle
uv run --no-project python .github/scripts/generate_bsim3v31_oracle.py \
  /path/to/ngspice /path/to/bsim3v31-oracle /path/to/bsim3v31-stable-oracle
```

`checked-sizes.txt` contains the six size cases plus four additional
cases covering PARAMCHK correction, explicit K1/K2, doping-derived
body effect, model-level junction temperature and unchecked selectors.
The same native C harness emits pre-check geometry, post-check
coefficients, thermal model fields and native diagnostics.
`fatal-sizes.txt` records ten inputs rejected by the native C setup
process. The generator verifies each rejection independently.

`junctions.txt` records 96 paired drain/source bias cases on eight
independent model cards. In load mode the harness invokes native
BSIM3v1load in small-signal initialization, with zero GMIN and no
integration. Each row has independent native current, conductance,
charge and capacitance observations for both junctions. The generator
provides the exact card and bias inputs.


`channel.txt` contains 450 intrinsic bias points from six independent cards.
Each sample row contains normalized VDS, VGS, VBS; Ids, gm, gds, gmbs,
Isub, gbgs, gbds, gbbs, threshold, saturation voltage, mobility and the
DC inversion charge. The observation-only instrumentation captures Ids
and Isub before stamping to avoid cancellation through junction current
or the linearized substrate intercept. No constitutive source is altered.


`charge.txt` contains 960 points on 24 cards (both polarities, CAPMOD 0–2,
all three XPART partitions and negative XPART). Each row contains normalized
VDS/VGS/VBS, three native intrinsic charges, three native terminal state
charges, two overlap capacitances, nine native intrinsic Newton capacitance
entries, nine physical terminal partials in voltage-column order (each
column qg/qd/qb), native VdsatCV and drain-junction capacitance.

The nine physical partials are obtained by perturbing the native terminal
state charges, with central differences away from mode selection and a
second-order right-sided difference at VDS=0. For CAPMOD=1 at VDS=0,
the perturbation is bounded by one eighth of the observed VdsatCV;
when that would be below 1e-8 V, the local charge difference cannot
reliably resolve the small linear region. Only those drain columns use
the separate stable C-V reference's analytic drain capacitance.
That reference changes the algebraically equivalent C-V
`log(1+ExpVgst)` to `log1p(ExpVgst)`, preserving the nonzero
cutoff overdrive that the original C logarithm can round to zero.
All raw native charge and Newton matrix observations remain unmodified.


`nqs.txt` contains 576 native points (24 cards). Columns after the
normalized VDS/VGS/VBS are native equilibrium mobile charge, relaxation
rate, terminal state qg/qd/qb, real and imaginary diagonal of the native
AC deficit node at angular frequency 1, the D/G/S/B real deficit-column
stamps, and central-difference partials of qeq and rate in VDS/VGS/VBS
order. The harness uses the actual C small-signal matrix, with a no-op
integrator restricted to MODEINITSMSIG (no transient history). CAPMOD=0
and negative XPART cases have an electrically unobservable deficit
node, and retain their native quasi-static terminal storage. The
physical equation layout omits the unobservable node.


`noise.txt` contains 1,728 samples from 24 cards, four NOI selectors,
two polarities, three field/multiplicity combinations and three
frequencies. The native harness calls the original b3v1noi.c with
unity transfer gain and observes the thermal-source conductance
arguments before conversion to PSD. Row columns: normalized VDS,
VGS, VBS, frequency, drain-prime conductance, source-prime conductance,
channel thermal conductance and flicker current PSD. All 6,912
observations are checked independently.
