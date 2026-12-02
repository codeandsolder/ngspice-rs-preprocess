# BSIM4 exact-release physical preparation

This work uses the ngspice 47 reference checkout at
`059066b532f7073fccf4173ef269309eafdc7f0c`. The reference directories are
`bsim4v5` (4.5.0), `bsim4v6` (the registered 4.6.4 implementation, with
subsequent upstream corrections), and `bsim4v7` (4.7.0).
These are separate physical revisions, not aliases of 4.8.3.

## Size stage

`Bsim4SizeModel::prepare` evaluates the shared Lnew/Wnew, independent DC
and CV corrections, and junction width laws from all three temperature
routines. Omitted CV coefficients inherit the corresponding DC coefficient;
an omitted DWJ inherits the DWC offset before the common width correction.
Widths are per finger at this stage, and source lithography scaling precedes
it. Nonpositive effective dimensions are errors, never silently clamped.
The exact revision supplies its set of L/W/P-binned field identities
(133, 143, and 155 respectively), and `Bsim4BinCoordinates::evaluate`
uses a shared coefficient law. Model defaults and dependent thermal
coefficients are separate preparation stages.

The fixture generator compiles the original pinned C arithmetic for these
stages into a temporary standalone witness. Regenerate with:

```sh
uv run --no-project python -B .github/scripts/generate_bsim4_size.py /path/to/ngspice /path/to/sccache-client gcc
```

All 1,724 coefficient values and 96 geometry/coordinate values are compared.
Near a cancelled bin coefficient, the roundoff bound uses the absolute sum
of its four contributions. No simulator C source is retained in the fixtures.
This stage alone is not an executable compact-model artifact.

## Model-only setup

`Bsim4ModelDefaults::prepare` binds source-ordered typed assignments to the
exact release's model catalog, preserving alias identity, given bits and
native doping/temperature conversions. A shared generated instruction table
executes source-order setup assignments, conditional defaults, selector
resets and forced copies. The three release programs retain distinct
semantics. No C runtime is required. `bin` binds the resulting coefficients
to the independently verified geometry stage.

The generator uses a restricted parser for the upstream setup grammar,
rejecting unsupported statements rather than approximating their effects:

```sh
uv run --no-project python -B .github/scripts/generate_bsim4_model.py /path/to/ngspice /path/to/sccache-client gcc
```

The catalog contains 887 canonical fields and 892 source keywords in the
union. Release-specific keyword counts are 758, 836 and 892. Independent
C setup witnesses cover 21 model states and 17,276 numeric fields with
their corresponding given bits, including polarity, explicit assignments,
invalid selectors, aliases and combined/separate gate leakage parameters.

## Native instance setup

`Bsim4InstanceDefaults::prepare` binds ordered typed native instance
inputs and model-inherited defaults without allocating electrical nodes.
It retains the original model reference, preserves individual initial
condition given bits (including partial IC vectors), and resolves the
DELVTO/DELVT0 alias. The diffusion overrides retain omission separately
from a native numerical default such as NRS = 1 or explicit zero.

The upstream SCALE law differs: 4.5.0 scales SA/SB/SD/SC; 4.6.4 and 4.7.0
do not. WNFLAG is accepted only by the native 4.7.0 input catalog. Its
source-bin semantics and operating-temperature policy belong to the
source occurrence preparation, not the native instance setup stage.
The API accepts SCALE = 1 for already resolved SI parameters.

Regenerate the 21 independent C instance witnesses (805 numeric fields
and given bits) with:

```sh
uv run --no-project python -B .github/scripts/generate_bsim4_instance.py /path/to/ngspice /path/to/sccache-client gcc
```

## Thermal transport

`Bsim4ModelDefaults::prepare_transport` binds size and temperature from
the same exact model. It implements the supported TEMPMOD ratio, linear
and power laws, mobility normalization, short-channel mobility factor,
saturation velocity, width-normalized internal/external resistance,
external negative-resistance clamping, temperature-adjusted leakage
coefficients and explicit VTL source-end limiting.

The pinned 4.7.0 reference exposes TVOFFCV but never assigns its
zero-initialized size-dependent slot. Preserve the observed reference
behavior rather than importing a different version's law. The native
temperature input is the circuit temperature; occurrence-level source
temperature selection happens outside this stage.

Regenerate the 72 independent C witnesses (1,636 field comparisons) with:

```sh
uv run --no-project python -B .github/scripts/generate_bsim4_transport.py /path/to/ngspice /path/to/sccache-client gcc
```

## Material and oxide preparation

`Bsim4ModelDefaults::prepare_material` resolves the electrical oxide,
mobility-reference oxide and, where available at this stage, physical oxide.
It preserves the exact TOXE/TOXP/DTOX precedence, 4.7.0 TOXM inheritance,
EOT compatibility mode, non-silicon bandgap/thermal constants, intrinsic
carrier concentration, and overlap coefficients. The physical oxide is
explicitly absent for noncompatibility material mode until the later
bias-dependent EOT extraction is implemented.

The independent C material-stage witness covers 108 model/temperature
combinations and 1,704 outputs:

```sh
uv run --no-project python -B .github/scripts/generate_bsim4_material.py /path/to/ngspice /path/to/sccache-client gcc
```

## Size-dependent electrostatics

`Bsim4ModelDefaults::prepare_electrostatics` composes material and thermal
stages with native depletion, derived NDEP, given-bit dependent K1/K2 and
VFB/VTH0, short-channel and zero-bias flatband factors, overlap capacitance,
and polarity/release-specific gate-tunneling constants. Native size-level
electrostatics are kept separate from occurrence-local layout stress and
source modifiers. The 4.5.0 lateral depletion length follows its original
silicon expression; 4.6.4 and 4.7.0 account for oxide permittivity and
custom material.

Regenerate the 86 independent C witnesses (3,196 outputs) with:

```sh
uv run --no-project python -B .github/scripts/generate_bsim4_electrostatics.py /path/to/ngspice /path/to/sccache-client gcc
```

### Native occurrence-local corrections

The shared native stage resolves layout stress (including the C integer loop
against real NF), WPE coefficient derivation and the version-specific negative
well-distance clamps. It then applies instance DELVTO and MULU0, resolves VBSC,
K2OX and the dependent flatband factors. All three pinned C revisions overwrite
the earlier stress/WPE mobility with the size-level operating mobility times
MULU0; the intermediate factors remain available for diagnostics. The HSPICE
source occurrence law is separate and must not apply these native modifiers a
second time. The independent original-C witness covers 90 occurrences and 1710
outputs, with fractional NF, inactive stress, WPE derivation, mobility and
velocity clamps, both polarities and temperatures.

## Bias-dependent electrostatics

`Bsim4InstanceDefaults::prepare_bias` binds immutable occurrence-local
coefficients before scalar or normalized Taylor evaluation. Inputs are
polarity-normalized and source-referenced; the evaluator selects the exact
one-sided forward/reverse mode and retains both original poly-depleted
gate voltages. The shared stage resolves body smoothing, depletion,
short-channel and narrow-width threshold shifts, DIBL, subthreshold slope
and noise carrier density, pocket DITS and effective gate overdrive.
Only 4.7.0 applies its additional DVTP2–5 term with the native extended
exponential; custom material gate permittivity is used only in the
releases that support it. Executed branch surfaces use the producer's
common guard recorder. The native lower-overdrive exponential branch
intentionally rounds the sum before taking its logarithm.

The numeric fixture `tests/fixtures/bsim4/bias.tsv` was evaluated from
the original pinned b4v5/v6/v7 load arithmetic and the corresponding
original setup/temperature routines, without executing the solver's
Rust equations. It contains 44 native model/geometry/temperature cases
and 484 bias points, with 9,680 comparisons of intermediates and
threshold/overdrive first derivatives. Reverse-mode derivatives are
mapped back into the original source-referenced coordinates. The tests
also compare scalar and Taylor coefficient zero and qualify both
one-sided germs at zero drain bias. This is a channel preparation and
electrostatic stage, not a complete executable current/charge artifact.

## Bias-dependent channel transport

The occurrence's prepared channel transport composes the immutable bias
stage with the bias-corrected effective width, internal RDS and GRDSW,
ABULK0 and ABULK (including the pre-KETA noise value), mobility denominator
and effective mobility. It exports the width/velocity/oxide product and
the pre-overshoot saturation field-length product. Native 4.5.0 GRDSW
does not multiply by NF; subsequent releases do. The older mobility
Coulomb term, the regularized 4.6.4/4.7.0 terms and high-K mode 3 retain
their exact release identity. The mode-3 reference overdrive uses the
unsmoothed size-level zero-body/zero-drain slope, not an occurrence
body-smoothing calculation. Only 4.7.0 gates the custom-material mobility
shift on MTRLCOMPATMOD.

The independent C witness contains 72 cases and 792 bias points with
10 transport values per point and independently differentiated values
using a four-point central stencil (100 uV increment). It compares all
30,960 values and derivatives, excluding the central drain derivative
at exactly zero drain voltage because it crosses the mode boundary.
Scalar and Taylor values are compared independently. The older reference
analytical Newton partials are not presumed to be derivatives of the
actual equations. The width, bulk, resistance and mobility continuation
branches are covered with model parameters selected to activate them.

## Saturation and velocity overshoot

The immutable saturation stage computes the A1/A2 lambda law, saturation
voltage, effective and excess drain voltage, velocity overshoot, and
saturation Early voltage. It preserves A2 checks under PARAMCHK and
activates velocity overshoot only when the model explicitly supplies a
positive LAMBDA, using the binned coefficient. The field-length product
and electric field remain distinct in 4.5.0; 4.6.4 and 4.7.0 update both
after overshoot. The quadratic root is rationalized to retain accuracy
in its linear limit, and the equivalent effective drain expression
preserves the zero-drain germ without cancellation. DELTA=0 uses the
exact minimum with its physical guard surface.

Independent C witnesses cover 76 model/geometry/temperature cases and
836 bias points, 26,144 comparisons of eight outputs and their four-point
numerical slopes. Central drain differentiation across the mode boundary
is excluded; the separate zero-drain Taylor test verifies the one-sided
slope. A near-degenerate quadratic witness also checks the residual
without relying on the unstable subtractive form of the native code.

## Physical oxide extraction

The ordered native model preparation resolves shared physical TOXP and
COXP before constructing occurrence current laws. Custom-material EOT
extraction in 4.6.4 and noncompatibility 4.7.0 uses the original reference
temperature, geometry and supply voltage, size-level depletion quantities,
occurrence threshold and flatband, poly depletion, and centroid law.
The extraction performs at most five iterations with the native 1 pm
stopping criterion. The last occurrence in native traversal order
determines the shared oxide; the individual occurrence channels retain
their own size and local coefficients. Ordinary silicon and material
compatibility mode retain their directly resolved physical oxide.
Independent C witnesses cover 42 cases and 336 comparisons, including
reference geometry/temperature, pocket shifts, centroid coefficients,
both polarities and compatibility. Separate AB/BA tests qualify model
traversal order.

## Intrinsic current law

The prepared model group shares its native physical oxide. Each immutable
occurrence composes the saturation stage with the original centroid,
effective oxide capacitance, beta, linear channel conductance, pocket
factor, PVAG, CLM, DIBL, DITS and SCBE laws. Impact ionization uses the
current before SCBE and source velocity limiting; the final drain current
includes both. The 4.5.0 centroid constants and SCBE selector differ from
the later material-dependent centroid and nonnegative PSCBE1 condition.
The normalized, mode-selected currents include finger multiplicity, but
not instance multiplicity or terminal polarity remapping. The noise
conductance is the per-finger native IDS intermediate floored at 1 nS.

Forty independently compiled C cases cover 440 bias points and 27,520
value and derivative comparisons across sixteen outputs. All scalar
reference rows retain the original native double arithmetic. To avoid
cancellation in the derivative witness, perturbed samples use log1p
with a constant correction anchored at the original rounded inversion
logarithm at each center. Five centered four-point stencils use
increments from 100 uV to 10 mV. Selection uses convergence of adjacent
estimates and Richardson correction when fourth-order truncation
dominates; it never consults the Rust results. The derivative of the
native noise floor selects the unclamped conductance slope or zero at
the center rather than differencing across the floor. The same
mode-boundary exclusion as in prior stages applies to central drain
derivatives at zero drain bias. No numerical comparison tolerances were
relaxed.

## Gate-induced drain and source leakage

The original-terminal GIDL/GISL evaluator preserves the common 4.5.0
edge coefficients, independent 4.6.4 and 4.7.0 edge coefficients,
custom-material electrical field scale and flatband correction, and the
4.7.0 exponential body-bias option. The edge currents include finger
multiplicity but not parallel instance multiplicity. The exact native
exponential pole uses the upper bound for a constant point; a
directional Taylor germ selects its one-sided limit, including the
flat zero limit of a negative essential singularity. Guard sites record
field activation, exponential floor and the body continuation.

Independent native C witnesses cover 64 cases, 704 bias points and
5,632 current and first-derivative comparisons. The 4.7 exponential
branch reports field-only drain/source partials; converting those
partials to original source-referenced voltages requires including the
body derivative in the drain current and excluding it from the GISL
drain derivative. An independent four-point stencil with 10 uV
increments confirms all 264 exponential-mode drain derivatives with
maximum scaled error 8.13e-11. The actual scalar outputs are unchanged
from the original native double arithmetic. The prior cubic body law
reports its partials with the body contribution already included.

## Gate tunneling currents

The prepared gate-current law composes native saturation with effective
flatband and accumulation/depletion-inversion oxide voltages. It
preserves the local-threshold and bias-threshold IGC modes, nominal
versus operating thermal-voltage selection, IGB accumulation/inversion
laws and bounded exponential barriers. The 4.5.0 overlap edges share
coefficients; 4.6.4 and 4.7.0 retain separate original-terminal edge
coefficients. The given PIGCD is a binned constant; automatic PIGCD
uses Bechvb times electrical oxide thickness in 4.5.0/4.6.4 and
negative Bechvb in 4.7.0. Channel partitions are remapped on reversal;
overlap edges never swap. All currents include finger multiplicity,
not parallel instance multiplicity.

Independent C witnesses cover 68 cases, 748 operating points and 29,240
value and derivative comparisons across ten outputs. Scalar outputs
retain the original double arithmetic. Perturbed activation logs use
the same anchored log1p correction as the intrinsic current witness.
Differentiation of each native partition factor uses its native center
and independently differenced argument, then combines it with the
native total-current derivative via the product rule. This avoids
subtraction of nearly equal terminal currents and exponential terms.
A four-scale stencil convergence check independently identifies two
PIGCD slopes requiring larger increments, which are refined separately.
No comparison tolerance is relaxed.

## Intrinsic terminal charge

The prepared CV law shares native channel electrostatics and zero-overdrive
bulk factors. CAPMOD=0 retains its original accumulation, depletion,
linear and saturated charge laws. CAPMOD=1 uses separate smoothed CV
overdrive and electrical oxide; CAPMOD=2 uses ordered model-wide
physical oxide, accumulation centroid and the shared native inversion
centroid, quantum surface-potential correction and charge partition.
Releases 4.6.4 and 4.7.0 additionally select the ratio-form CV overdrive.
All three XPART partitions retain their native equations and source/drain
reversal; negative XPART suppresses intrinsic charge. Overlap and
junction charge remain distinct laws. Charges include finger count,
not parallel instance multiplicity. Source charge is the conservation
residual in native mode-selected coordinates.

Independent C witnesses cover 112 cases, 1,232 bias points and 19,264
value and derivative comparisons. Native double scalar rows are retained.
Derivative witnesses select converged four-point stencils; CAPMOD=0
uses the local body-voltage continuation rather than differencing
across a nearby branch. Both monotone body-limit maps fix zero exactly,
so their mathematical sign equals the original mode-selected body
voltage; the directional guard uses this equivalent surface rather
than the sign of a rounded zero. A separate 24-case witness checks
both one-sided derivatives (192 comparisons). Every scalar and
Taylor evaluation is checked for terminal charge conservation.
The smooth CV drain formula uses the conjugate near zero to preserve
small-signal slopes without cancellation. No comparison tolerances
were relaxed.

## Combined intrinsic evaluation and terminal qualification

The intrinsic evaluator shares bias, transport and saturation once per germ.
It assembles current from the incident physical branches, preserving reverse
impact-ionization direction and original gate/edge terminal orientation.
The overlap evaluator remains separate for midgate topology. Junctions
share their original scalar and Taylor law. The common path retains
bit-identical coefficients for the 386 previously qualified model variants
at four representative biases.

The independent terminal witness is based on ngspice 47: 108 operating
points, three releases, both polarities, CAPMOD 0–2, two geometries and
temperatures, forward and reverse conduction, NF and M=2. Junction
physical densities and extrinsic resistances are zero; the explicit
reference gmin is included. All 432 terminal DC values pass. For 4.6.4 and
4.7.0 the complete terminal conductance and charge derivative columns
are compared directly to AC. For 4.5.0 the physical derivative reference
instead uses four-point differences of native DC currents and intrinsic
charge queries (already multiplied by M, in mode-selected coordinates).
The raw native AC values are retained in the fixture. The legacy native
AC conductance is demonstrably not always the derivative of its DC law;
for example at witness 7 the body-to-drain transconductance is
0.0002918552317191 S in AC, versus 0.0002918696997284 S from native
DC differences and 0.0002918696997345 S from the exact Taylor law.
Legacy CAPMOD=0 also omits chain factors corrected in subsequent
releases. The producer preserves the constitutive derivatives rather
than introducing an inconsistent Jacobian. Native 4.5.0 overlap charge
is qualified by the separate native overlap fixture. All 3,024 terminal
value and derivative comparisons use unchanged numerical gates.

## Intrinsic noise

The prepared noise law consumes the common intrinsic operating point and
mode-selected channel partials (per finger group, excluding M). It
retains immutable frequency-independent powers, flicker normalization,
and correlated-source time constant. TNOIMOD 0 uses the separate native
inversion-charge law; mode 1 uses the empirical channel partials and
the release-specific series-noise correction (division in 4.5.0,
multiplication and theta limits in 4.6.4/4.7.0). Mode 2 in 4.7.0 has
independent drain thermal noise and one coherent source with a real
drain component and quadrature gate component, both referenced to the
mode-selected source. Gate shot noise follows the original-terminal
tunneling branches. Both FNOIMOD laws retain their native geometry,
frequency and temperature scaling, including the pre-KETA bulk factor
and corrected carrier-density integral. Parallel multiplicity and
extrinsic resistor topology belong to the consumer.

Independent ngspice 47 witnesses cover 168 cases, four frequencies,
both polarities, reversed conduction, all supported thermal and
flicker selectors, two geometries and temperatures, and M=2. The
complete spectral projection uses independently measured complex
transfer functions. TNOIMOD=1 forces internal drain/source nodes in
native noise analysis; the corresponding witness specifies positive
sheet resistance and explicit squares, retaining exactly the same
internal topology in OP, AC and noise. Intrinsic voltages and complex
internal-node transfer functions are recovered from that known linear
series network; the two series noise contributions are checked too.
There are 4,224 spectral comparisons. Legacy 4.5.0 mode 1 consumes
its stored AC partials, including its demonstrably inconsistent body
derivative. The noise formula is qualified against those inputs, and
72 independent clamped native DC derivatives verify the physical
Taylor partials separately. No tolerance was relaxed. The production
consumer uses the consistent physical derivatives rather than
reproducing the legacy inconsistent Jacobian.

### Native physical occurrence assembly

The exact-release source catalog now binds drain/source bottom, sidewall and
gate-edge diode parameters to the existing native junction and folded-layout
laws. V450 shares the trap-emission parameters; later releases retain the
separate drain parameters and tunneling width. The native temperature-stage
diode threshold resets follow the release, rather than a common modern reset.
The full occurrence preparation resolves model-wide oxide in traversal order
and reuses the resulting effective junction width. Independent intrinsic,
overlap and junction voltage coordinates allow later topology assembly without
duplicating constitutive equations. The collapsed quasi-static terminal
assembly includes physical junction current and charge, overlap charge and
explicit junction gmin, before polarity and M. Gate/body resistance and NQS
cannot be silently collapsed.

The zero-junction-density terminal witness originally specified PD=4 um and
PS=5 um with a total width reaching 8 um. V450 rejects the resulting negative
effective sidewall. Independent ngspice 47 regeneration with PD=10 um and
PS=11 um, including the original V450 four-point finite differences, produced
a byte-identical terminal.tsv. The combined-terminal test now uses those
physically valid dimensions without altering a single oracle value.

Native drain/source prime-node selection is distinct from diffusion
resistance preparation. Setup tests the drawn width and NF*M for automatic
resistance, while the actual base conductance uses the effective junction
width and NF. Explicit zero squares suppress automatic selection. RDSMOD=1
requires both primes; a noise analysis forces both primes for nonzero
TNOIMOD in V450/V464 and for TNOIMOD=1 in V470. A forced prime with zero
physical resistance uses the native 1000 S base-conductance reset. The
occurrence metadata retains exact RGATEMOD/RBODYMOD and the series-law
selector; it does not claim that the bias-dependent series or gate/body
network constitutive laws have already been implemented.

The shared older-release RDSMOD physical law evaluates the normalized original
gate-to-edge and bulk-to-edge voltages, using binned PRWG/PRWB and
temperature-adjusted asymmetric RD0/RS0 and minimum resistances. It retains
VF BSD from the size electrostatics (not the gate-tunneling offset), and sums
the additional resistance with the native base sheet resistance. The actual
external-to-prime voltage drop drives each branch current. No mode reversal,
parallel multiplier or physical polarity is applied at this boundary. Aliased
connections yield no series branch. The same scalar law produces Taylor
current and conductance germs with no separate derivative formula.

Native live qualification covers 72 combinations and five independent
operating points each (three releases, both polarities, two temperatures,
positive or zero squares, forward/reverse/near-threshold bias), comparing
288 current and directional derivative values. The ordinary regression
also checks second-order germs, fixed sheet resistance and alias semantics.

### Native gate and bulk networks

The gate preparation retains the physical electrode resistance (RSHG,
XGW, NGCON, NF, mask length minus XGL and effective junction width).
RGATEMOD=2 combines electrode and channel relaxation conductances;
RGATEMOD=3 retains the midgate node and a separate channel relaxation
branch. The relaxation germ uses the shared per-finger beta and Ids/Vds
conductance before velocity limiting, multiplied by XRCRG1 and NF. The
same quantity is available to NQS even without a gate resistor. Native
gate noise uses the full electrode conductance in V450 mode 2, versus the
release-specific series-reduced coefficient in V464/V470.

RBODYMOD=1 resolves all five physical resistor values with native GBMIN and
small-resistance resets. RBODYMOD=2 uses effective length/width/finger
geometry and exact given-bit precedence to select one-, three- or five-
resistor noise participation. Artificial contact ties and GBMIN-only edges
retain their native conductance but no artificial thermal noise. Both local
junction contacts and bulk prime remain separate nodes.

Independent native tests verify 288 body contact and external terminal KCL
values across 96 circuits; 432 gate relaxation and complex branch-current
values across 192 circuits. The legacy midgate OP reference can stall at
excessively tight solver tolerances; the gate witness uses a convergent
solver configuration while retaining the same comparison thresholds. The
reference GCRG ask includes M, unlike the physical prepared conductance.

### Native transient and AC non-quasi-static laws

Transient NQS introduces the independent normalized deficit coordinate
`qdef` with physical charge `z = 1e-9 * qdef`. The state residual uses
`F = rate * z`, `Q = z - Qeq`, where `Qeq = -(Qg + Qb)` and
`rate = gcrg / CoxWL`. The intrinsic terminal storage is replaced by
this relaxation law; overlap and junction storage remain independent
instantaneous branches. Original-side drain/source fractions come from
the native charge partition with the small-charge XPART fallback and
reverse-mode complement.

ACNQS instead delays channel-current and mobile-charge derivatives by
`1/(1+j*omega/rate)`, with instantaneous bulk storage and leakage.
This is not the transient state's AC Schur complement. Instantaneous
current uses the original leakage branches directly, without subtracting
the channel current from a rounded terminal total. Disabled intrinsic
charge with enabled NQS is rejected because there is no qualified
dynamic state equation.

Independent ngspice 47 qualification: 36 transient circuits, 25,704
scalar comparisons including a separate RK4 integration of mobile
charge; 108 AC excitations across five frequencies, 4,320 real/imaginary
comparisons. V464's GTAU observation alone omits M while V450 and V470
include it; the physical state stamp includes M in every release. The
V450 AC oracle isolates the native pole using its native QS stamp,
rather than treating the previously documented historical AC derivative
discrepancy as the physical derivative. V464/V470 directly validate
the physical derivative admittance. Second-order state and charge
conservation and strict lint pass.

### Coordinate derivatives and Taylor storage

The existing first-order coordinate jet now implements the shared scalar
constitutive interface for both ordinary values and differentiated time
germs. Guard selection follows the primal right-hand time germ, never a
coordinate-gradient seed. Coordinate derivatives use the same arithmetic
as physical values, including the regular exponential quotient curvature.
The separate BSIM3 saturation-root arithmetic interface is no longer
needed.

Taylor storage can be specialized by a compile-time coefficient capacity
without duplicating the arithmetic. The canonical full-capacity Series
remains the public guard-record representation. A second-order
three-coordinate jet using three coefficients avoids the demonstrated
debug stack overflow of a full-capacity jet. The native BSIM4 intrinsic
and NQS laws pass 54 operating-point combinations, checking the primal
time series, independent coordinate directions and the second-order chain
identity. Capacity dispatch and local-coordinate assembly at the physical
artifact boundary remain necessary; maximum-order stack usage of the
integrated artifact is not yet qualified. Do not increase test thread
stack sizes as a substitute for reducing intermediate storage.

### Solver-facing physical artifact

The `model_kernel_bsim::bsim4` artifact binds a native model group in
native occurrence order, with a frozen electrical/state layout. It exposes
physical static residual branch contributions before cancellation, total
charge, exact local-coordinate Jacobians, AC and noise evaluations.
The three release families remain distinct.

- Numeric instance slots preserve canonical alias last-wins assignment
  semantics. Structural changes require recompilation.
- Low-order Taylor uses three local derivative coordinates; higher orders
  tile those coordinates individually, with primal values and guard records
  emitted once. The full supported order 64 is exercised at maximum
  topology width on all three releases.
- AC uses the native ACNQS selector independently of TRNQS; the transient
  deficit row is isolated for AC. Channel and mobile-charge delay use
  frequency-dependent complex weights on the same physical branches.
- Correlated channel/gate noise is emitted as one coherent source with
  mode-dependent incidence and quadrature phase.
  Independent full-network output noise qualification clamps all four
  external terminals, solves the hidden-node complex adjoint, and compares
  every named source and total power with ngspice. 3,232 projections passed
  across 56 circuits/observations, both polarities and directions, four
  frequencies and drain/gate current outputs. V450 uses direct-clamped
  TNOIMOD=0 cases, avoiding its historical nonphysical native AC partials;
  V464 and V470 exercise the extrinsic resistance and empirical noise modes,
  including V470 correlated noise.
- Independent live native qualification checks 3,108 DC/AC residual
  components across 144 circuits. For 4.5.0, DC is checked directly;
  its known nonphysical AC derivative is not substituted for the exact
  constitutive derivative. Later releases are checked using the complete
  native internal-node AC vector, external source currents and hidden KCL.
- A live full-topology transient witness checks backward-Euler residuals
  at every accepted native time point of 48 circuits across the three
  releases, both polarities and directions, all four gate/body/series
  configurations and both transient NQS selections. All 1,630,055
  residual components passed. All four terminal currents and hidden
  electrical KCL use the native terminal measurements; the deficit row
  uses independently observed QDEF, QG, QB and GTAU to compare exact
  constitutive F/Q and their integrated residual. This preserves native
  Newton acceptance error rather than declaring it a physical law.
- Cold-start initialization and the native forward/reverse gate, drain,
  series and junction limiter sequence are explicit numerical trial policies.
  They use the actual previous evaluated coordinates, preserve aliased rows,
  and leave exact residual loads and constrained initial conditions to the
  engine. The deficit state is initialized independently.
  The reference witness executes the limiter block and `DEVfetlim`,
  `DEVlimvds`, `DEVpnjlim` directly from each pinned C release. It covers
  1,536 normalized voltage proposals (13,824 output comparisons) across
  both directions, series-law selectors and small/large steps. In reverse
  operation the source-side body junction uses the newly limited drain
  voltage, while the bulk and drain-side junction use the pre-limit
  drain difference. No tolerance changes were needed.
- Candidate occurrence changes preserve the model-wide oxide. An edit of
  the final occurrence that changes extracted physical oxide must rebuild
  the ordered group; a local prepared artifact cannot change its siblings.
- Source binding accepts only exact qualified release identities and their
  explicit native aliases on LEVEL=14 or LEVEL=54. Conflicting ordered
  VERSION assignments and unqualified revisions are rejected.

## Composed physical occurrence preparation

The primary electrostatic stage exposes the resolved size and signed
threshold, operating low-field mobility, K1 and NFACTOR before deriving
dependent electrostatic coefficients. The independently selected occurrence
policy returns those modified primaries together with prepared diffusion
geometry, junction constitutive laws, and contact/series resistance. The
composed path verifies that the modification was bound to this exact
primary state. Native DELVTO/MULU0 must be neutral on this path, since the
source policy already owns those modifiers.

Both preparation paths use the same local channel, group oxide extraction,
intrinsic, gate, body, and NQS equations. Group preparation takes occurrence
temperatures in the same order as the corresponding instances; the final
oxide extraction remains shared. The junction type selects the physical law
rather than the source language. A zero composed physical series resistance
aliases the terminal unless an independent bias-dependent external
resistance is present; the historical native setup reset is not imported
into the composed policy.

The composed kernel entry point consumes an already prepared physical
occurrence, including its resolved topology and model-group oxide. Its
candidate descriptor contains only GMIN: source expression changes and
ambient-temperature changes require rebinding the entire source candidate.
This is the same execution kernel used for native occurrences, with no
separate residual, storage, or derivative implementation. Numerical
qualification of a source dialect's model projection remains separate from
the native-release qualification and documented source physical policies.
