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
native checks and threshold derivation. Channel, intrinsic charge,
noise, NQS, and common artifact qualification remain required before
executable v3.1 admission.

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
