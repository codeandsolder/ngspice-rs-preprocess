# BSIM3 v3.1 preparation

The native level 8/49 source dispatch selects `bsim3v1` when the first
VERSION token has the 3.1 prefix. The selected family is independent of
the numeric VERSION setter retained by the model. The same native
constitutive revision serves the prefix family; it does not select one
of the v3.2 release modes or v3.3. The prepared v3.1 model is separately
typed and cannot be passed to the v3.3 physical setup.

Model-only preparation shares typed model fields and common defaults
with the later Berkeley core, including alias identity, the native
doping conversions, Celsius TNOM setter and overlap-default equations.
The v3.1 catalog gates every observable field. CAPMOD defaults to 2,
VERSION defaults to numeric 3.1, and the original NQSMOD integer is
retained (no v3.3 selector reset). The model-only rules were independently
checked against 1,456 full-precision ngspice 47 model asks.

The pre-check size preparation resolves drawn dimensions, multiplier,
independent area/perimeter values and squares. HDIF is significant by
its given bit: explicit zero still supplies the perimeter default
2W + 4HDIF, and explicit AD/AS/PD/PS override their individual defaults.
DC and C–V geometry share the same L/W correction terms; the C–V
intercepts DLC and DWC can differ from LINT and WINT. Inverse dimensions
and reciprocal area follow BINUNIT. Binned UA1/UB1/UC1 adjust mobility
temperature coefficients, unlike the unbinned coefficients used by
v3.3. The bulk-charge factor uses DC effective length, not C–V length.
The shared binning polynomial and thermal coefficient equations retain
these revision choices. See the independent native C size fixture and
reproduction instructions in
`crates/model-compact-intrinsic/tests/fixtures/bsim3v31/README.md`.

SizePreparation explicitly represents the stage *before* native model
checks and subsequent threshold derivation. It is not a prepared
constitutive kernel. The checked preparation stage below completes model temperature,
native checks and threshold derivation. The subsequent constitutive
and artifact stages use this checked state.

## Checked physical preparation

The model-wide thermal pass shares the band-gap, intrinsic-carrier
density and saturation-current temperature equations with later bulk
BSIM3. The v3.1 junction potentials clamp to 0.1 V before preparation;
junction capacitance densities remain nominal (no TCJ/TPB setters).
ModelSetup retains transactional model-level overlap corrections:
PARAMCHK=1 applies the A2, A1, RDSW/RDS0 and overlap bounds in native
check order. The original model card remains immutable.

The common electrostatic derivation computes the effective doping,
surface potential, body-effect coefficients, flat-band voltage,
threshold, depletion and short-channel coefficients from the checked
size. The v3.1-specific VBM diagnostic is retained when explicit K1/K2
select their paired defaults. There is no v3.3-only oxide thickness or
centroid correction in the v3.1 result.

Diffusion perimeters are corrected independently for each occurrence
when sidewall capacitance is positive. Native b3v1temp.c invokes the
check only for the first occurrence of a new cached L/W size; applying
the same physical perimeter correction independently avoids that
cache-order dependence. Series resistance and diffusion dimensions
also remain occurrence-local.

Ten synthetic native C setup cards qualify 770 numerical observations,
27 ordered warning strings and ten independent fatal parameter
rejections. The checked state is still separate from executable
bias-dependent current and charge evaluation.

## Prepared junction law

Each occurrence owns two prepared Berkeley junctions. The native v3.1
forward knee is fixed at 0.5 V (in polarity-normalized voltage), followed
by its exponential tangent; unlike v3.3 it is not determined by IJTH.
The saturation current uses the temperature-scaled JS/JSW densities,
with the native 1e-14 A fallback only for zero area and perimeter.
Depletion uses the nominal densities and the checked junction potentials,
splitting perimeter at effective DC width into gate-edge and sidewall
contributions. Current, conductance, charge and capacitance share the
same scalar/Taylor law. No separate per-occurrence series-conductance
copy is retained.

The C harness evaluates the original native load with zero GMIN and
small-signal initialization. Eight cards and 96 paired junction bias
cases qualify 768 values, including the fixed knee, cold/hot operation,
both polarities, zero geometry, zero density and asymmetric junctions.
The native comparisons are polarity-normalized and exclude solver
limiting and integration.

## Intrinsic channel transport

The common BSIM3 DC evaluator consumes the checked physical coefficients
of each revision, rather than a later model's complete instance object.
The v3.1 view supplies the unscaled K1/K2, its own effective geometry,
binned mobility temperature state, flat-band voltage and threshold.
The substrate current is the physical impact-ionization current, not
the native linearized C-substrate stamp intercept. The inversion charge
for noise is obtained directly from the DC transport pass.

The native diagnostic evaluation retains the historical Newton slope of
the clamped body potential and bulk-factor continuation, and native
subthreshold logarithm rounding. The physical series evaluation instead
uses the actual derivative of the selected body clamp and bulk factor,
stable log1p and rationalized saturation/effective drain roots. Branch
guards describe the selected piecewise law. Exactly zero drain voltage
does not acquire a spurious physical channel current from subtraction
roundoff.

Six native C cards cover three mobility modes, both polarities, 450
forward/reverse/zero-drain bias points, 5,400 scalar observations
including current, Newton conductances, substrate current, and inversion
charge. Native rounding residuals at VDS=0 are bounded by local
conductance times voltage and machine epsilon; the remaining reference
comparison uses a relative 5e-8 tolerance (maximum observed nonzero
relative discrepancy 3.04e-8, on the cold mobility-mode-2 saturation
root and impact-ionization derivative).

The independent oracle captures Ids and Isub directly from the original
C load immediately before native stamping. This avoids subtraction
cancellation when recovering small channel currents from junction-
contaminated drain asks. The observation callback does not change any
constitutive equation.

## Quasi-static intrinsic and terminal storage

CAPMOD 0, 1 and 2 use the shared earlier BSIM3 charge partition and
overlap primitives. Unlike the later revisions, CAPMOD 1/2 derives
flatband from the instantaneous threshold, surface potential and
unscaled K1. The C-V overdrive follows the native strict exponential
interior, including reuse of the DC deep-subthreshold exponent if
selected; outside it, the DC effective overdrive is retained.
Stable softplus arithmetic preserves small cutoff charge. The
variable-flatband sign and charge-region transitions have explicit
physical guards. XPART below zero disables intrinsic storage, not
the physical overlap and junction branches.

The physical terminal evaluator shares the normal/reverse D/G/S/B
orientation, current and storage assembly with the later BSIM3 core.
Polarity and multiplicity are applied once, series resistances remain
separate. Physical local capacitance is obtained from the conserved
charge law, not historical Newton approximations. The occurrence's
typed NQSMOD setter overrides the model selector; quasi-static
terminal evaluation uses the active-state layout described below.


## Non-quasi-static relaxation

The early fixed-partition NQS block is shared with v3.0. In v3.1 the
native NQS block runs only for CAPMOD 1/2 and nonnegative XPART;
CAPMOD=0 retains its intrinsic quasi-static charge even when the
instance requests NQS. The unused native charge node is electrically
unobservable and is eliminated. The active state uses signed physical
deficit z with the common 1e-9 C/unit coordinate scale and
`Fz = rate*z`, `Qz = z - qeq`. Drift is proportional to the magnitude
of mobile charge; the diffusion rate is 16*u0temp*Vtm/LeffCV².
The relaxation current has a fixed drain/source 40/60 partition in
normal orientation (60/40 reversed), independent of equilibrium XPART.
The gate receives the opposite current. Body current is unchanged.
The instantaneous terminal Q contains overlap and junction charge only.
Multiplicity and polarity are applied in the shared physical assembly,
and the exact small-signal Schur complement eliminates the deficit
coordinate without a frequency-dependent state approximation.

The native NQS fixture observes the actual C relaxation rate, equilibrium
charge, small-signal deficit-node diagonal and D/G/S/B deficit-column
stamps, retained terminal storage and independently perturbed rate and
equilibrium derivatives on 576 points. All 10,656 comparisons pass
(288 active and 288 electrically inactive points).


## Noise source law

The shared BSIM3 spectral evaluator selects the exact v3.1 release.
NOIMOD 1/3 uses the native transconductance sum including body
transconductance, while 2/4 uses the native DC inversion charge,
effective mobility and squared channel length, without an additional
channel-resistance correction. NOI 1/4 SPICE flicker raises the total
native drain current (including the drain junction and multiplicity)
to AF; it does not multiply the single-device power law by M.
NOI 2/3 uses the early Berkeley strong/weak inversion law and
mode-selected uncorrected gate voltage. Its thermal factor uses
actual Kelvin temperature, unlike v3.0's historical additional
Celsius offset. The CLM term is active above saturation even when
EM is negative. The v3.1 model exposes only the four native selectors;
invalid selectors are not silently replaced during evaluation.
The independent C source fixture passes all 6,912 observations.

## Executable artifact

The typed v3.1 adapter in `model_kernel_bsim::bsim3v31` shares the
early-release kernel binder with v3.0. The first lexical VERSION token
selects the exact source family independently of ordered numeric
VERSION setters. Candidates prepare their own immutable checked
physical state, with topology-changing series resistance edits rejected.
The shared temperature context supplies the effective absolute ambient for
material preparation; equivalent reference-plus-rise and uniform contexts
produce identical electrical residuals and derivatives.
The descriptor exposes physical electrical rows, optional sheet nodes
and an optional independent NQS deficit state. Startup metadata retains
ordered IC vector writes and the final OFF setter. GMIN is a separate
solver shunt; it does not enter the intrinsic or noise equations.

The shared Taylor scatter accepts borrowed four- or five-row physical
series directly, rather than copying and padding a four-row physical
result. Electrical charge conservation and reference invariance are
completed in the common binder. The v3.1 tests cover 240 artifact bias
points with all three CAPMOD choices, four XPART choices, both
polarities, all sheet-node arrangements, both directions, QS/NQS and
full-order Taylor coefficients.

The original ngspice-47 circuit AC fixture contains 720 four-terminal
excitations (60 operating points, four excitations, three frequencies).
The old CAPMOD=0 native Newton capacitance does not consistently
differentiate the physical charge: it overwrites the effective-body
derivative before subsequent body-dependent charge slopes, and the
XPART<0.5 linear branch uses T11 (the body derivative) instead of
T10 (the drain derivative) in cbdb. The independently sampled native
nonlinear currents and charges are differentiated with two five-point
stencils (100 and 50 microvolt steps) to qualify physical AC admittance
at every excitation, including the CAPMOD=0 discrepancy.
The NQS response uses the independently measured equilibrium charge
gradient and relaxation rate. Both raw circuit and derivative-based
fixtures are retained. The physical AC comparison passes all 5,760
entries; 300 discrepancies against the native circuit matrix are
confined to CAPMOD=0 imaginary entries.

The native transient fixtures contain 840 default-drift and 336
diffusion-only points. Positive diffusion areas, JS=0, ALPHA0=0 and
GMIN=0 isolate channel and storage dynamics; both polarities,
orientations, partition selections and 0/85 C temperatures are covered.
All 4,704 terminal-current comparisons pass.

Reproduce using the pinned ngspice-47 executable and the standalone C
oracle described in the intrinsic fixture README:

```sh
for mode in ac transient transient-diffusion; do
  uv run --no-project python -B .github/scripts/generate_bsim3_early_dynamic_oracle.py /path/to/ngspice /path/to/scratch 3.1 "$mode" > "$mode.txt"
done
uv run --no-project python -B .github/scripts/generate_bsim3_early_dynamic_oracle.py /path/to/bsim3v31-oracle /path/to/scratch 3.1 physical-ac > ac-physical.txt
```
