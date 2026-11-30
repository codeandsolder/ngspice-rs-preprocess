# BSIM3 v3.0 model setup reference

Both tables are obtained from independently authored ngspice-47 decks.
Use the following circuit with the indicated model card and voltage sign:

```spice
* v0 fixture
Vd d 0 1
Vg g 0 1
M1 d g 0 0 xmod l=10u w=20u
.model xmod nmos level=8 version=3.0
.control
set numdgt=17
op
print @xmod[cgso]
* Repeat print for every numeric model catalog name, including aliases.
quit
.endc
.end
```

For pmos-explicit, set Vd and Vg to -1 and replace the model card with:

```spice
.model xmod pmos level=8 version=3.0 mobmod=3 tnom=55 tox=20n
+ nch=1.8e23 ngate=1.5e25 u0=250 lu0=2 wu0=3 pu0=4
+ drout=.7 dlc=30n lint=10n wint=20n cgsl=1e-8 cgdl=1e-11
+ vtho=-.8 lvtho=.002
```

Each table contains all 352 numeric names, including four aliases,
with 17-digit precision from individual print commands. The two
input-only polarity flags are not included. Native ngspice warns that
VERSION is not an input parameter of BSIM3v0 after dispatch has selected
the correct implementation; this is expected.

The temperature stage clamps PB and PBSW to 0.1 V. Neither fixture
exercises that clamp, so all listed model values are also valid setup
references before the temperature stage.

## Internal size and temperature witnesses

The four `*-size.txt` fixtures are output from the original C model
setters, setup and temperature routines of ngspice revision
`fa6c2a236507fd440c671de237cad4f49a4e6b68`. The inputs before `--` are
ordered scalar and vector assignments; `t` supplies nominal and circuit
temperature in kelvin, `m` supplies a model setter and `i` an instance setter.
The harness supplies only inert node/matrix storage, not constitutive equations.

Compile the checked-in harness against the configured native source tree:

```sh
cc -std=gnu11 -O2 -ffp-contract=off \
  -I /path/to/obj/src/include -I /path/to/ngspice/src/include \
  -I /path/to/ngspice/src/spicelib/devices/bsim3v0 \
  /path/to/bsim3v0_prepare_oracle.c \
  /path/to/ngspice/src/spicelib/devices/bsim3v0/{b3v0.c,b3v0mpar.c,b3v0par.c,b3v0set.c,b3v0temp.c,b3v0ld.c,b3v0noi.c} \
  -lm -o bsim3v0_prepare_oracle
sed '/^--$/,$d' default-size.txt | ./bsim3v0_prepare_oracle
```

Each output contains 125 native internal values. The default NMOS,
SI-bin gamma-derived case, positive K2 case and nonzero L/W/P PMOS case
exercise all 76 binning relations, separate effective DC/CV geometry,
both temperature coefficient paths, body-effect and overlap preparation,
junction potential limits, and occurrence fields. The positive K2 case
also emits the native warning about omitted K1 (not a scalar output row).

The three `setters-*.tsv` tables are separate ngspice-47 executable
model asks for six LDVT fields, using the same circuit as the defaults
fixture with the following ordered extra parameters:

- A: ldvt0w=0.1 ldvt1=0.2 ldvt1w=0.3 ldvt2w=0.4 ldvt2=0.5
- B: ldvt0=0.6 ldvt0w=0.1 ldvt1w=0.3 ldvt1=0.2 ldvt2=0.5 ldvt2w=0.4
- C: ldvt1w=0.3 ldvt2w=0.4

These pin the historical mismatched assignment/given destinations in
`b3v0mpar.c`; model-card input order is not replaceable by a map of final
keyword values.


## Independent intrinsic DC witnesses

Regenerate the four DC and internal DC fixtures using the compiled C
harness above and an independently installed ngspice-47 executable:

```sh
uv run --no-project python .github/scripts/generate_bsim3v0_dc_oracle.py \
  --ngspice /path/to/ngspice --internal-oracle /path/to/bsim3v0_prepare_oracle
```

The executable OP sweep uses fixed independent terminal supplies. Each
of the 108 bias points has six additional OPs at +/- 10 µV in each
normalized terminal coordinate. Intrinsic signed current is the native
ID plus IBD, with no extrinsic resistance or multiplier. Native GM/GDS/GMBS
are reported in mode-selected coordinates; the Rust test transforms
them to the original normalized terminal coordinates. The finite
differences are calculated from the native current values, not from
the native reported derivatives. The only extra error budget at
exactly zero VDS accounts for the native subtractive drain smoothing
residual and its amplification in finite differences; the physical
Rust value and gate/body derivatives must be exactly zero there.

The internal fixtures call the pinned native C load directly in
MODEINITSMSIG, using the supplied normalized state and no solver
limiting or integration. The harness aborts if these unrelated
numerical callbacks execute. It exposes native Ueff, Qinv and Isub
(the latter by undoing the stored linearization intercept), and repeats
the six independent perturbations for substrate-current derivatives.
The same native load exposes terminal charges for future CV witnesses.

## Charge and junction witnesses

Regenerate the nine `*-cv.txt` matrices using the pinned direct load
oracle (same source and build flags as above):

```sh
uv run --no-project python .github/scripts/generate_bsim3v0_cv_oracle.py \
  --oracle /path/to/bsim3v0_prepare_oracle
```

The 297 base biases and six additional perturbations per bias exercise
both polarities, all three XPART partitions, CAPMOD=1 and CAPMOD=0/2/3,
disabled intrinsic charge, all junction voltage regions, zero geometric
area and zero saturation density. The exact VDS=0 points also use a
second forward perturbation for the forward-oriented charge derivative.
The C harness sets Gmin=0 and returns actual physical storage/current,
not circuit shunt current or a native Newton slope. At a diode knee the
central difference is not a derivative; the test separately checks the
exact scalar capped branch and the neighboring open branches.

## Terminal currents and noise

Regenerate the terminal and noise witnesses with the same compiled harness:

```sh
uv run --no-project python .github/scripts/generate_bsim3v0_terminal_oracle.py \
  --oracle /path/to/bsim3v0_prepare_oracle --ngspice /path/to/ngspice
uv run --no-project python .github/scripts/generate_bsim3v0_noise_oracle.py \
  --oracle /path/to/bsim3v0_prepare_oracle
```

The 72 terminal OPs use four independent voltage supplies and nonzero
common-mode voltage. The fixture records the unmodified executable
terminal currents, the substrate-current intercept discrepancy from the
C load, and the extra source-row current m*gbd*Vd independently measured
from its bulk-drain conductance. The tests verify the native KCL defect
before removing it and compare the conservative physical terminal law.
The 180 noise points invoke the original C noise routine with unity
transfer and thermal conversion 4*k*T*G. The harness does not implement
the flicker or channel-noise laws.

## Charge-deficit witnesses

```sh
uv run --no-project python .github/scripts/generate_bsim3v0_nqs_oracle.py \
  --oracle /path/to/bsim3v0_prepare_oracle
```

The six matrices exercise both polarities, CAPMOD 0/1/2, three XPART
partitions, temperature, multiplicity, forward/reverse bias and ELM=0.
The direct native load in MODEINITSMSIG records Qcheq and Gtau, without
integrating history: its two NQS companion calls receive zero geq/ceq
only in this mode. Six independent perturbations per point supply
derivatives of the physical native equilibrium and rate.
