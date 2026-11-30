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
  /path/to/ngspice/src/spicelib/devices/bsim3v1/b3v1{,mpar,par,set,temp,check}.c \
  /path/to/b3v1ld-observed.c \
  -Wl,--gc-sections -lm -o /path/to/bsim3v31-oracle
uv run --no-project python .github/scripts/generate_bsim3v31_oracle.py \
  /path/to/ngspice /path/to/bsim3v31-oracle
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
