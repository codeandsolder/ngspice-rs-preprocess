# BSIM3 v3.3 physical extraction

The native Berkeley v3.3 constitutive equations and setup stages are being moved from the qualified solver implementation at revision `439ea0903380e7f5e2a651653f595150bad61e9e` to `model-compact-intrinsic::bsim3v33`. The port uses the existing generated model parameter catalog, native typed given bits, and absolute Kelvin operating temperature. Raw native TNOM retains its Celsius input convention. The caller supplies resolved ordered model polarity and SI instance geometry. Ordered IC vectors are expanded before instance preparation.

`ModelSetup` owns the model check state and prepares immutable occurrences that share the defaulted model and temperature tables. The combined physical point evaluates DC and charge at the same normalized intrinsic bias. No numerical history, node numbering, limiting or load matrix is part of this producer module. Native quasi-static CAPMOD 0–3 and native ACM 0 use this physical producer; the separately selected HSPICE junction policy composes the same channel. The prepared producer is the sole BSIM3 constitutive implementation; the consumer owns solver state and integration.

The common model-kernel ABI assembles the physical residual and charge, source/drain exchange and explicit series branches. Native consumer binding of the augmented NQS law and older revision implementations remain distinct work; source families retain their exact qualified identities.

Terminal assembly now gives physical D/G/S/B currents, stored charges and conservative analytic Jacobians, including source/drain exchange and multiplicity. A finite-difference terminal witness exposed a native CTM derivative bug: for negative `T0`, `VdseffCV = VdsatCV * T4`, and the body derivative must contain `dT0_dVb * (T4 - T5)`, not the original `dT0_dVb * (1 - T5)`. The corrected term leaves charge and DC unchanged. Native witnesses compare charge and the six unaffected intrinsic capacitance entries; the affected body/source columns are checked against the constitutive law independently. Other native derivative discrepancies near the body-bias smoothing clamp still require qualification before common ABI admission. The native oracle writes a real deck file, avoiding ngspice's stdin title consumption; verifies the applied intrinsic bias when no series nodes intervene.

The body-potential clamp now selects its exact algebraic branch instead of a cancellation-prone comparison of rounded voltages. For negative applied body bias, the smoothed potential is rationalized near the clamp; positive bias uses the applied potential and its unit derivative. The zero-bias kink takes the positive-side derivative. The reference C code retains the discarded smoothing derivative in the clamped region. Consequently native gmbs comparison is restricted to the unclamped branch, and the complete Jacobian is independently tested on both sides. The expanded terminal sweep covers 96 bias/polarity cases with asymmetric junctions and nonunit multiplicity; the native matrix covers 216 DC/charge operating points over three temperatures, three model cards, both polarities and body offsets.

## Common quasi-static ABI

`model_kernel_bsim::bsim3v33::artifact` uses the common ABI v6 generalized F/Q/J interface. It shares the existing BSIM series-node layout and two-terminal stamping helper. The artifact captures the occurrence's prior model-check state; a successful reference preparation commits the context only after descriptor validation. Candidate preparation reuses immutable defaults, recomputes temperature state, and binds only explicitly supplied numeric instance fields. Omitted values remain omitted. A series-conductance zero crossing requires rebinding the artifact, rather than silently changing its row count. Compilation explicitly selects a required storage capability; unsupported selectors may retain valid DC, while dynamic NQS admission adds the internal coordinate only when required. Noise capability is unavailable for undefined noise selectors. Native solver limiting, initialization and history stay in the consumer.

Four artifact tests verify A/B/A candidate isolation, layout edits, both polarities/directions across all four series shapes, and all six noise-mode generator/parallel/frequency laws. Independent fixtures contain 256 actual native DC/AC terminal excitation witnesses and 64 intrinsic charge derivative matrices from separate native OP perturbations. The latter record both native AC C and independently differentiated stored Q. Native AC residuals at the measured native coordinates are compared with the explicitly derived correction from dQ/dV minus the original AC C; every physical C entry is also compared directly to the independent derivative. This exposes upstream derivative discrepancies instead of tuning the AC tolerance to absorb them. The generator is in `.github/scripts/generate_bsim3v33_oracle.py`; provide the ngspice 47 binary as its first argument, and for the C-V companion supply the first fixture as its second argument. Native solver consumer migration, transient/noise references and other charge modes/revisions are separate remaining qualification work.

### Independent transient and noise validation

The fixture generator is CI-only tooling at `.github/scripts/generate_bsim3v33_oracle.py`, with `--noise` and `--transient` selecting the respective additional fixtures. The noise deck's current-controlled voltage source observes the drain current with unit gain and ideal terminal voltage sources, so channel and flicker generator densities are compared directly (A²/Hz). Across 192 points (two polarities, two temperatures, six noise modes, four signed drain biases and two frequencies), the native reference establishes two details: noise modes 5/6 use the signed polarity-normalized drain voltage, and the strong-inversion flicker law uses the cached **pre-KETA** bulk factor in its denominator but the **post-KETA** `AbovVgst2Vtm` in the channel-density expression. Keep these revision-specific distinctions rather than approximating the native law.

The 56 transient witnesses use independent ideal terminal PWL ramps, two polarities, two temperatures and both orientations, with a 0.2 ps maximum native integration step. All four terminal currents are compared to F + Jq·dV/dt away from ramp endpoints; this exercises dynamic charge rather than merely the small-signal stamp. Solver-owned histories and limiting remain consumer integration work.

### Native observations without a second physical evaluation

The optional typed `ObservedKernel` extension supplies immutable prepared
metadata and observations from the same point as the conservative F/Q/J
output. `Artifact::metadata` and `Artifact::evaluate_observed` check exact
artifact identity; observed evaluation shares the ordinary shape, domain,
and conservation checks. BSIM3 supplies the intrinsic row map, polarity,
multiplicity, threshold and critical voltage plus its native DC and charge
sample (unscaled by multiplicity). Native iteration policy and history remain
engine-owned. The terminal and common-kernel paths both use one constitutive
sample, including the selected junction preparation law; neither performs a
second evaluation to recover observations.

### Static-only capability

The native DC equations are valid independently of unsupported
CAPMOD selectors, disabled XPART and NQS storage requirements. Compilation requires an explicit
`ChargeRequirement`: `QuasiStatic` rejects those selectors transactionally;
`StaticAllowed` publishes the same DC law with `Capability::Unavailable`
for charge and noise in non-quasi-static or unavailable modes. `Dynamic` admits the qualified NQS law with its separate layout and AC policy. The native observation and terminal sample represent
missing storage with `None`; unavailable ABI buffers remain NaN, not fabricated
zero capacitance. Mode selectors are structural and immutable across numeric
candidate preparation. The shared DC/junction evaluation is still performed
once, and the charge law is evaluated only for a qualified storage mode.

### Native binding ownership and diagnostics

`SelectedVersion` witnesses the first source VERSION selector before defaulting; the last setter remains diagnostic data. Artifact compilation returns its already validated reference candidate and typed `CompileError`, preserving missing-law references and model/geometry diagnostics. Numeric edits still prepare against the immutable prior-check snapshot, not the state after the reference occurrence. `ObservedNoiseKernel` exposes bias-dependent frequency-independent generator coefficients with exact artifact and coordinate validation; ordinary spectral evaluation shares the same noise-law calculation. The native engine can retain its original noise frequency integration and names without recalculating the physical bias at each frequency. Prepared junction diagnostic accessors return the actual saturation and optional knee law, not copied equations.

### Earlier quasi-static charge laws (CAPMOD 0–2)

The common kernel now implements CAPMOD 0 (piecewise accumulation,
depletion and inversion), CAPMOD 1 (independent smoothed gate overdrive
and hard channel saturation) and CAPMOD 2 (smoothed flatband and drain
saturation) without substituting CTM. The partitioned inversion-channel
polynomials are shared and evaluated in normalized coordinates. A shared
three-coordinate forward differentiator derives the conservative Jacobian
from the actual charge expressions, including the derivative of the
effective-body coordinate. Earlier BSIM1/2 kernels use the same
differentiator. CAPMOD 0/1/2 select constant, abrupt, and smooth overlap
laws respectively, and all four charge laws share terminal/junction assembly.
Negative XPART disables the storage law (explicit static-only capability);
unsupported CAPMOD selectors remain static-only or rejected when
storage is required. NQS is a distinct dynamic admission, never substituted
for quasi-static storage.

Independent finite differences exercise 2,160 operating points across all
nine CAPMOD/XPART combinations, both polarities and signed drain biases,
two temperatures, poly-gate depletion, overlap and body-bias regions.
The native reference fixture contains 576 DC operating points and stored
terminal charge vectors, 576 independently differentiated charge matrices,
and 2,304 AC excitations (2,016 corrected complex AC comparisons on the
unclamped DC body branch). It spans both geometries and all partition
regimes, from accumulation through saturation. Native charge is compared
directly; the AC comparison uses the independently measured dQ/dV rather
than accepting known derivative mistakes in the native raw AC stamp.
The generator batches ideal-terminal perturbations and AC excitations
in a single ngspice deck, with one OpenMP thread per one-device deck.
The compact fixture records the real supply AC matrix separately from
the measured raw capacitance matrix and omits repeated DC coordinates.
Run the CI-only generator with `--earlier`, `--earlier-transient`, or
`--earlier-noise` and ngspice 47. Optional start/stop indices on
`--earlier` select a contiguous subset. Source-specific HSPICE
CAPMOD 0–2 admission remains a separate qualification; this change
does not silently enable source model mappings.

Native CAPMOD 0–2 transient qualification compares 504 ramp samples against
physical F + Jq·dV/dt. All 1,728 independent noise spectra (six NOIMOD values,
three CAPMOD values, three XPART regimes, two temperatures, both polarities,
four signed drain biases and two frequencies) pass. All four series layouts
are covered for each native quasi-static CAPMOD. The BSIM3 artifact suite retains the independent quasi-static tests alongside
the NQS qualification below.

### NQS qualification witnesses

`bsim3v33-nqs-ac-ngspice47.txt` is generated independently with
`.github/scripts/generate_bsim3v33_nqs_oracle.py`, using the native ngspice-47
executable. The matrix contains all four NQSMOD/ACNQSMOD combinations,
NMOS/PMOS, forward/inverse drain bias, four independent terminal excitations,
and 1 MHz, 1 GHz and 1 THz frequencies. These are supply currents with the
same sign convention as the existing DC/AC fixture, not intrinsic C asks.

The native `b3ld.c` charge-deficit equation uses
`qcheq = -(qbulk + qgate)` from the mode-selected intrinsic charge before
overlap adjustment. Evaluate this quantity and its independent voltage
derivatives directly from the mobile-channel law, before adding the
mutually cancelling depletion and accumulation charges. This preserves
weak-inversion values and derivatives even when the channel charge is
many orders of magnitude smaller than the gate and bulk charges. CTM
uses the same differentiated partition polynomials as CAPMOD=2 with its
own thickness and overdrive; the differentiated denominator includes the
native regularization term. Both mobile-terminal gradients come from the
partition law. No conservation tolerance is weakened. In model-normalized coordinates, with `z = qdef * 1e-9`,
the state residual is `rate*z + d(z-qcheq)/dt`, where
`rate = abs(tconst*qcheq) + 16*u0temp*vtm/leffCV^2`. The terminal relaxation
currents are `rate*z` times drain and source partition fractions and minus
that current at the gate. The source/drain fractions sum to one; use the
intrinsic drain fraction in forward mode and intrinsic source fraction in
inverse mode. Native small-charge fallback is selected at
`abs(qcheq) <= 1e-5*CoxWL` (XPART below/equal/above 0.5 selects 0.4/0.5/0).
When transient NQS is enabled, terminal stored charge retains overlap and
junction storage rather than duplicating the equilibrating channel charge.

`b3acld.c` with ACNQSMOD enabled instead filters channel conductances and
intrinsic drain/source charge response by `1/(1+j*omega/rate)` and reconstructs
the gate response using the unfiltered bulk response. This must not be
substituted by the transient charge-deficit equation alone. The raw native AC fixture is kept distinct from the physically conservative
comparison described below.

The first-order augmented evaluator uses physical signed deficit coordinates
(`1e-9 C` per unit), one state per instance and multiplicity on the entire
residual, including the state row. All 48 CAPMOD/XPART/polarity/orientation
combinations pass independent finite differences and conservation checks.
The 192 AC cases pass after correcting two measured native stamp defects:
the already documented CTM raw charge derivative discrepancy, and the
opposite imaginary body-transconductance signs in `b3acld.c`'s drain/body
and source/body entries. The latter violates voltage-reference invariance;
the correction uses native `@m1[gmbs]` and the relaxation pole measured from
complex `v(m1#charge)`, independently of the Rust model. Raw AC witnesses
are preserved. The correction generator records native pole, drain fraction,
body transconductance and independent dQ/dV minus raw capacitance.
The transient generator additionally captures 672 samples across 96 native
ramps, including the internal charge node and all four terminal currents.

### Prepared NQS admission and solver boundary

`ChargeRequirement::Dynamic` admits CAPMOD 0–3, nonnegative XPART and both
NQS selectors. `ChargeMode::available` denotes the existing quasi-static
contract; `dynamic_available`, `transient_nqs`, and `ac_nqs` describe the
new distinct capabilities. The ordinary `StaticAllowed` compilation still
makes unported analyses explicitly unavailable. An NQSMOD=1 dynamic artifact
appends exactly one hidden `Internal` equation named `charge_deficit` after
all series nodes. `Bsim3V33Metadata::deficit_row` reports its ordinal; it is
not a voltage node, is scaled by 1e-9 C/unit, and starts at zero at DC.
The output includes the state row's residual and storage and cross-derivatives;
electrical KCL and charge conservation exclude that row, but electrical
reference invariance includes it. Typed observations retain the same native
DC/equilibrium charge evaluation, not a second point or the terminal history.

The shared optional `ac::AcKernel` contract accepts frequency in rad/s and
fills the complete complex matrix (including series nodes and hidden state).
For NQSMOD=1/ACNQSMOD=0 this is the augmented G+jωC linearization at zero
deficit; elimination produces the independently qualified relaxation response.
For ACNQSMOD=1, use the frequency-specific channel response and pin the
otherwise present deficit row independently (real diagonal = multiplicity).
For ACNQSMOD-only occurrences the transient F/Q/J remains genuinely QS.
The conductive branch is scaled directly at AC rather than subtracting nearly
identical channel conductances at high frequency. Native series branches
remain instantaneous and separate. The prepared-lane and standalone AC
paths use the same validated interface without candidate re-preparation.

Independent trapezoid integration of the augmented state passes all 672
native transient samples (96 ramps, capmod 0–3, xpart 0/0.5/1, 0/85 °C,
both polarities and conduction modes). Terminal current comparisons use
F + dQ/dV·dV/dt and the independently integrated deficit, not the measured
native state as input. All 32 combinations of series topology, polarity and
NQS selectors also pass full prepared Jacobian checks and complex AC state
elimination checks in both directions. Noise is not declared for NQS; no substitution of frequency-domain
capacitance for history is permitted. Solver binding and associated
lifecycle/integration tests are separately tracked work.

### Exact physical time series

The prepared ABI exposes degrees 0–64 for every supported dynamic
CAPMOD, including NQSMOD and ACNQSMOD. DC electrostatics, geometry, transport, junctions and storage use the
same scalar abstraction as the ordinary point. The physical derivative path uses direct bulk and mobile charge slopes and conservative terminal redistribution, including the shared epsilon-regularized partition. The reference Newton DC conventions are retained in ordinary points. The smoothed
drain-voltage difference and SCBE correction use cancellation-resistant
expressions in the physical germ. The ABI checks conservation and finiteness
at every degree and returns only executed physical guard sites. Static-only modes and negative XPART remain unavailable for Taylor
evaluation.

The augmented NQS residual and local Jacobians share the same generic
relaxation and partition arithmetic for scalar and Taylor evaluation. The
signed deficit is an independent coordinate, including its nonzero initial
value and time derivatives. The drift sign uses executed guard 180; the
mobile-charge sign and magnitude threshold use guards 181 and 182 for
non-symmetric XPART. Symmetric partition has no threshold guard. The
ACNQSMOD-only time germ is quasi-static; its AC evaluation remains separate.
Independent mobile and bulk charge terms determine the dependent gate
charge and intrinsic gate capacitance row, preserving exact conservation
without erasing the small mobile terms in weak inversion.

Qualification covers coefficient chains and independent finite differences
at normal/reversed and zero drain bias, all four CAPMODs and XPART regimes,
both polarities, all split series layouts and multiple candidate temperatures.
The augmented and AC-only order-12 matrix includes 3,456 independent scalar
trajectory comparisons with the coefficientwise chain rule and both XPART
threshold branches. Additionally, 144 mixed-voltage and 48 independent
fixed-bias deficit germs exercise degree 64. Five release runs pinned to one
CPU evaluate 245,760 augmented scalar points each: median user CPU time
463 ms before and 467 ms after (+0.86%), with identical output digests
`2e245290c1f12b25`. This measures scalar work, not the Taylor path.
See [prepared Taylor evaluation](prepared-taylor.md) for the coefficient and
guard contracts.

Before the NQS reconciliation, scalar release throughput was measured against the pre-refactor producer
on 663,552 terminal evaluations (five interleaved pairs pinned to one CPU).
Median instructions were 6.436 billion before and 6.704 billion after
(+4.15%); median task-clock was 1230.32 ms and 1327.65 ms (+7.91%). The
scalar comparison specialization removes unnecessary equality-series work.
Across 5,184 distinct points (207,360 output components), current and
conductance are bit-identical; maximum absolute charge and capacitance
changes are 1.26e-29 C and 4.34e-30 F, respectively. The scalar overhead
remains a performance optimization opportunity, not a change of physical law.

## Typed operating observations

The prepared ABI returns a single `Bsim3Observations` from the exact evaluated
point. Intrinsic D/G/S/B voltages, physical oriented residual current and actual
storage are distinct from the native equilibrium sample and external conductive
current (which includes series branches). NQS adds an explicitly separate
internal deficit observation. The immutable metadata carries occurrence
geometry and operating/nominal temperature. `OperatingAsk` uses normalized
original source-referenced voltage, with multiplicity applied to extensive
quantities only. Source-column intrinsic capacitance asks use the physically
correct derivative, not the upstream body-derivative error. CQG/CQD/CQB and
displacement current depend on consumer integration history.

Independent operating witnesses:
`uv run --no-project python -B .github/scripts/generate_bsim3v33_asks_oracle.py --output crates/model-kernel-bsim/tests/fixtures/bsim3v33-asks-ngspice47.txt`.
The matrix covers 384 native operating points with 27 asks and four terminal
currents each, plus isolated intrinsic-charge differences for the three
source-column derivatives.

## Exact source-parameter sensitivity

The prepared native v3.3 artifact implements `SensitivityKernel`.
`Artifact::evaluate_parameter` takes the exact prepared occurrence, a
`ParameterDirection` (canonical model slot, canonical instance slot, or
operating temperature in kelvin), and the unchanged physical coordinate
vector. Its output buffer contains the parameter derivative of the complete
F/Q/J/C evaluation. The returned `Bsim3Sensitivity` carries value and
first derivative of native asks, physical terminal observations, occurrence
geometry and temperatures; the NQS deficit remains a separate coordinate.

The derivative follows the source parameter's units, not a normalized
internal coefficient. Explicitly given real-valued slots are differentiated
through defaults, unit conversion, binning, temperature and geometry before
the shared physical evaluation. Omitted slots and discrete selectors are
not silently turned into independent real variables. A change of series
node topology is not a derivative of the same prepared artifact.
The source-parameter contract is native v3.3; external occurrence policies
and other revisions require their own qualification.

The compact two-coefficient germ and the time-series germ share the scalar
law; no perturbed preparation or numerical differencing is used in
production. Verification uses independent prepared points and native
ngspice-47 operating-point perturbations. The latter fixture is generated
with `uv run --no-project python -B .github/scripts/generate_bsim3v33_sensitivity_oracle.py`
(see the script for its output argument).
