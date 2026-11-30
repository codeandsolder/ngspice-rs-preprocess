# Legacy bulk BSIM preparation and kernel ownership

## Scope and evidence

This audit is pinned to ngspice source revision
`fa6c2a236507fd440c671de237cad4f49a4e6b68` and the accepted Rust solver revision
`89570506ea17d9b2cde2252749730201bd86dd7d`.
The upstream dispatch is in `src/spicelib/parser/inpdomod.c` and
`inpfindv.c`; device tables, setup, temperature, load, AC, pole-zero
and noise routines are in the individual directories under
`src/spicelib/devices`. The solver's existing
[BSIM port document](https://github.com/codeandsolder/ngspice-rs-fast/blob/89570506ea17d9b2cde2252749730201bd86dd7d/docs/port/BSIM.md)
is the starting point for preserving numerical behavior, not a claim
that every listed mode is implemented.

## Distinct device identities

| Level | Version | Source directory | Model inputs | Instance inputs (ask-only excluded) | Charge model selection |
| --- | --- | --- | ---: | ---: | --- |
| 4 | independent BSIM1 family | bsim1 | 81 | 14 | Own equations, no capMod selector |
| 5 | independent BSIM2 family | bsim2 | 137 | 14 | Own equations, no capMod selector |
| 8/49 | 3.0.x | bsim3v0 | 354 | 12 | capMod=1 branch versus alternate branch; default 1 |
| 8/49 | 3.1.x | bsim3v1 | 367 | 12 | capMod 0/1/2; default 2 |
| 8/49 | 3.2.x | bsim3v32 | 428 | 15 | capMod 0/1/2/3; default 3 |
| 8/49 | 3.3.x/default | bsim3 | 429 | 19 | capMod 0/1/2/3; default 3 |

The exact input catalogs are generated from the six IFparm tables. Every
alias uses the same canonical slot as its upstream setter ID; OP-only rows
are not inputs. BSIM1/2 IC uses a real vector as confirmed by their
instance setters. The BSIM3 revisions differ even in the type and presence
of the version setter: absent in v0, real in v1, and string in v32/v33.
Source dispatch precedes applying the ordered setter stream. The selector
recognizes the upstream 3.x version prefixes and an absent or literal
`default`, rather than accepting arbitrary strings containing `default`.
No unknown revision is silently mapped to the newest kernel.

All four BSIM3 revisions declare NQS selectors; v33 adds separate
`acnqsmod` model and instance control. The corresponding charge node,
state equations and AC behavior cannot be reduced to a capMod change.
The source branches identify work to audit, not a license to accept every
integer selector: effective defaults, admissible values, geometry and
temperature prerequisites must be established before kernel preparation.

## Existing numerical ownership

At the audited solver revision, native BSIM3 v3.3 implements DC, OP,
capMod=3 quasistatic terminal charge, transient integration, AC, PZ, TF,
and noise. Distortion is linearized consistently with the C device.
The native device explicitly rejects the other charge modes, NQS,
nonzero ACM and older BSIM revisions; sensitivity is not implemented.
Existing v3.3 numerical evidence includes `c_bsim3_dc_reference`,
`c_bsim3_charge_reference`, `c_bsim3_small_signal_reference`,
`c_bsim3_device_reference`, `c_bsim3_setup_reference` and the native
BSIM3 unit and integration suites. Native BSIM4 remains a separate,
extensively tested 4.8.x device and is not an alias for BSIM3.

The catalogs are an input schema only. BSIM3 v3.3 now additionally has immutable common-ABI physical preparation and native CAPMOD 0–3 storage laws (see [BSIM3 v3.3 extraction](bsim3-v33-extraction.md)). BSIM1 and BSIM2 additionally have immutable model and size-dependent instance preparation (see below). BSIM1 and BSIM2 have distinct constitutive laws in a shared generalized physical artifact in `model-kernel-bsim`. Neither is registered in the consuming solver yet. In particular the
new v33 input metadata does not transfer ownership of the existing
working solver implementation. The producer should eventually own
immutable physical preparation, while the consuming solver continues
to own topology, Newton limiting, sparse stamping, integration history,
and analysis orchestration.

## Migration sequence and acceptance

1. Coordinate with the active BSIM3 charge, NQS, sensitivity and arithmetic
   campaigns before extracting physical routines. Reuse the validated v33
   preparation and quasistatic constitutive implementation; do not create
   a parallel independent implementation. Retire the old owner atomically
   when the replacement is accepted.
2. Resolve version, aliases, given flags, ordered setters and binning once.
   Separate model preparation from per-instance geometry and temperature.
   The schema does not supply defaults; missing assignments must remain
   distinct from zero until actual family setup rules have run.
3. Bind prepared quantities and the physical terminal/hidden-equation
   layout to the shared model-kernel API. Current residuals, charge and
   their Jacobians must share coordinates and preserve orientation,
   conservation and derivative consistency. Keep solver history and
   limiting out of the producer.
4. Validate v33 capMod=3 against the existing solver/C reference evidence
   before switching the native owner. Then add other capMod modes and NQS
   with their own source equations and charge-state references. Coordinate
   sensitivity with the common derivative contract, rather than inventing
   an alternate device API. Check prepared-artifact identity and batch
   equality for model, revision, mode, temperature and geometry changes.
5. Implement each older BSIM3 revision and BSIM1/2 with its own setup and
   physical semantics. Reuse algebra and storage only when equivalent.
   Require independent C OP/DC, current and charge derivatives, AC,
   transient and noise comparisons wherever the corresponding reference
   supports them, including both polarities, reverse orientation,
   geometry and temperature corners, and mode-dependent topology.
   Keep unsupported analyses explicit until validated.

Until these steps are complete, recognizing a source card is not evidence
of physical simulation support.

## Reproducing the catalog

From this repository's root, using a checkout of the pinned reference:

```sh
uv run --no-project python .github/scripts/generate_legacy_bsim_catalog.py /path/to/ngspice | diff - crates/model-compact-intrinsic/src/catalog/legacy_bsim.rs
```

The generator copies only interface facts (name, type, access and alias
identity), not formulas or source descriptions. The schema tests check
revision selection, counts, sorted unique names, dense canonical slots,
ordered aliases, rejected ask-only inputs and version-specific types.


## BSIM1/2 immutable preparation

`prepare_legacy_bsim_model` resolves every model scalar and polarity, retaining
both the original given value and the effective defaulted/clamped value.
`PreparedLegacyBsimModel::prepare_instance` produces a typed
`PreparedLegacyBsimInstance` with a distinct BSIM1 or BSIM2 coefficient block.
It validates effective dimensions and positive finite oxide thickness,
applies DL/DW in micrometres, calculates all size-dependent mobility,
threshold and weak-inversion coefficients, and derives junction saturation
currents, capacitances and series conductances. Geometry input is in SI
units and multiplicity remains separate. No global scale is applied:
neither legacy C instance setter scales its dimensions. Initial-condition
assignment precedence and OFF remain solver concerns.

The two families differ materially: BSIM1 clamps phi/K1/K2, interpolates
mobility at zero and VDD, and bounds the VDD drain slope; BSIM2 has a
separate saturation-mobility body constraint, unscaled beta2, a distinct
model TEMP thermal voltage and low-field/impact-ionization coefficients.
BSIM1's source-default oxide thickness is zero and must be explicitly
supplied before physical instance preparation. Both source temperature
routines ignore circuit ambient, and BSIM2 computes its thermal voltage
from model TEMP + 273 rather than ambient Kelvin. Noise temperature and
junction thermal voltage are separate from this model preparation.

The prepared overlap values reproduce the C temperature-stage outputs.
There is an upstream inconsistency: the AC/PZ routines use these prepared
values, while the transient load recomputes overlap using drawn width
and corrected length. A single generalized charge law must not switch
geometry based on analysis kind. Resolve that explicitly at kernel
integration and qualify AC and transient against independent physical
derivatives, distinguishing the native reference discrepancy. BSIM2 also declares XPART as a real but reads the integer member of IFvalue. The physical kernel accepts the documented boolean values 0 and 1, which use the same conservative charge law; arbitrary bit-pattern interpretations are rejected.

Verification: 3 nontrivial parameter/geometry cases per family compare
261 size-dependent values against the actual C setters and temperature
routines; 214 scalar default values come from independent ngspice 47
showmod output. Candidate changes, wrong family, nonphysical dimensions
and repeated preparation are exercised by source-free tests. The C
harness and numeric witnesses are in the intrinsic crate's tools and
tests/fixtures/legacy-bsim directories.

## BSIM1 artifact and reference discrepancies

The BSIM1 intrinsic law differentiates the current and conservative channel
charge with a three-coordinate stack-only forward derivative. Both charge
partitions are covered by 216 direct C channel points and 180 independent
five-point derivative probes. The generalized artifact assembles these
physical terms with junction current/charge, overlap capacitance, optional
series branches, and thermal/flicker noise. Its tests cover both polarities,
both intrinsic orientations, hidden-node topology changes, and immutable
candidate reevaluation. Sixteen native ngspice operating points validate
external currents and hidden-node residuals.

The artifact intentionally does not reproduce these upstream inconsistencies:

- The original load adds gmin to the junction law and again in its equivalent
  source stamping. A generalized residual uses it exactly once; its Jacobian
  matches the residual. Native OP comparisons isolate the physical law with
  gmin=0, and a separate test verifies the full nonzero-gmin difference.
- Transient and AC/PZ overlap geometry differs in the C device. The artifact
  uses the temperature-prepared overlap for one analysis-independent
  conservative charge law.
- Both original noise routines read the state-slot *indices* of gm and cd
  rather than the actual state values. For the first BSIM1 instance the
  channel conductance input is 7 times its multiplicity, not its actual gm,
  and the flicker expression uses 4 instead of the drain current. This
  produces a spurious dependence on device ordering. The physical source
  densities instead use the true current and analytic gm. The fixture
  noise-probe.cir reproduces the native discrepancy; noise-dc.cir measures
  the physical current and gate derivative independently, which the
  source-density tests use at three frequencies.

## BSIM2 artifact

BSIM2 retains its separate model-temperature law, voltage-domain bounds,
cubic-Hermite weak-inversion transition, mobility/interpolation function,
impact ionization and channel charge equations. The cubic is evaluated in
dimensionless endpoint coordinates, and derivatives follow the actual
constitutive function, including its voltage clamps. The model's VBB
bound is retained even when the source default is positive. The native
positive drain-current numerical floor is not a physical source and is
not included in the zero-current limit.

The same stack-only differentiation and generalized branch assembly used
for BSIM1 support BSIM2 without substituting its channel equations.
There are 448 additional direct C operating-point/charge witnesses,
another 180 independent derivative probes, and 16 additional native
circuit operating points. The shared artifact tests exercise both model
families, both orientations and polarities and optional series nodes.
Native solver registration remains separate consumer work. The ABI 4 family
policy supplies a cold start using the zero-bias threshold, normalized
VDS=0 and VBS=-1. During Newton/predictor evaluation it selects orientation
and the exact bias-dependent threshold from the evaluated reference,
restricts the gate/drain step with the shared FET limiters, and bounds both
body junction voltages using the actual saturation currents and the fixed
legacy thermal voltage. All intrinsic voltage differences are contracted
along one common step; the exact constitutive equations and derivatives
remain unchanged. Additional convergence compares the nonlinear residual
rows to their previous exact Jacobian predictions. Source OFF and explicit
IC handling, exact-load phase selection, history and acceptance remain
consumer responsibilities.

Series-node selection is resolved by the same resistance law as full
preparation, independently of channel coefficients. Artifacts take this
structural choice rather than a representative numeric instance; numeric
geometry and topology edits are checked at actual instance preparation.
Tests cover all four series shapes, both orientations and polarities,
Newton and predictor references, exact loads and rejected limited trials. Older BSIM3 revisions and
additional v3.3 modes remain separate, coordinated physical-port work.

### BSIM3 v3.0 immutable preparation

The independent model-card and occurrence preparation in
`model_compact_intrinsic::bsim3v0` uses the v3.0 catalog and the native
`b3v0mpar.c`, `b3v0set.c` and `b3v0temp.c` rules.
Ordered model setters retain both the raw source assignments and the
physical given bits, which differ for the three historical LDVT0W,
LDVT1W and LDVT2W setter destinations. Model type flags are applied in
source order. Default CAPMOD is 1, CGBO is zero, and doping and mobility
conversions use the v3.0 thresholds. The overlap defaults distinguish
a positive explicitly supplied DLC from DLC inherited from LINT.

The size stage shares the exact binning arithmetic with v3.3, but uses
the 76 v3.0-specific coefficient identities. Its geometry applies the
same size-dependent corrections to DC and CV, and its thermal law uses
DC effective length for the CV bulk factor and *binned* mobility
temperature coefficients. The v3.0 body-effect derivation and VBSC
limit differ from later revisions. VFB stays zero-initialized when
VTH0 is omitted, as in the actual native temperature routine. Missing
K1/K2 and ignored body input diagnostics are retained in source order.

The occurrence stage accepts already-scaled geometry, preserves partial
IC vector assignment order, and computes each occurrence's own series
conductance. The original C size cache computes conductance only on
a new size record, so a second device at the same L/W can incorrectly
skip its own conductance. Native preparation must not reproduce that
incidental topology/cache defect: each occurrence is independent.
The physical model remains immutable.

Verification includes two 352-name ngspice-47 model setup fixtures,
18 native asks for order-sensitive narrow-width setters, and four
125-value internal setup/temperature fixtures from the original C
routines, covering both polarities and every binning relation. See the
fixture README for the pinned native oracle reproduction. This is
preparation, not solver dispatch.

### BSIM3 v3.0 intrinsic DC

The occurrence evaluates its own v3.0 channel with stack-only
forward differentiation over scalar or Taylor-series coordinates.
VBS/VGS/VDS are polarity-normalized; source/drain orientation and
all physical branch choices are selected from the actual bias germ.
The reported current and Jacobian are signed in the original normalized
coordinates, and the intrinsic substrate-current magnitude is returned separately.
The terminal assembly applies the revision-specific branch placement. Native v3.0 threshold, hard floors, poly-depletion cap,
mobility modes, lambda, output modulation and impact-ionization formulas
are retained; no v3.3 continuation is substituted. The stable saturation
root is shared with v3.3, and conjugate drain smoothing preserves exact
zero current and nonzero sub-ulp drain biases. The native Newton
linearization is a reference observable, not a second derivative law.

The independent executable witnesses cover 108 base OPs and 648
perturbations over both polarities, all three mobility selectors,
temperature, forward/reverse operation, and short-channel behavior.
Direct pinned C load witnesses additionally compare internal mobility,
inversion charge, substrate current, and substrate-current derivatives.
The Taylor test exercises exact one-sided mode guards at zero VDS and
higher-order current/derivative consistency. The intrinsic substrate-current magnitude is independently qualified;
native v3.0 terminal redistribution is a separate stage.

### BSIM3 v3.0 storage and junctions

The native CAPMOD=1 selector uses its abrupt accumulation/depletion,
channel saturation and overlap laws. All other CAPMOD values select
the native smoothed path, not the later revisions' CAPMOD numbering.
The v3.0 CV overdrive uses the shared DC electrostatic intermediates
but replaces the DC overdrive strictly inside its exponential range.
Outside that range it retains the native DC overdrive. Both branches
and all three XPART partitions reuse the exact common Berkeley channel
partition and overlap primitives with v3.3; XPART<0 disables intrinsic
channel storage but retains overlap and junction charge. The shared
saturation smoothing retains the small-drain limit even in deep
subthreshold. Original-terminal charge derivatives are obtained from
the conserved value law, including one-sided mode transitions.

The v3.0 junction uses area-only JS (the zero-area fallback is 1e-14 A
even when perimeter is nonzero) and the fixed reference thermal
voltage, not the circuit-temperature voltage. At -0.5 V it switches
to constant reverse current; at +0.5 V the forward current is capped.
The physical derivative is zero on both constant branches, rather
than the nonzero C Newton slope above the forward knee. Independent
bottom and entire-sidewall depletion components use the common guarded
MOS depletion primitive. No artificial Gmin is included in these
intrinsic current or charge responses.

The direct pinned C load comparisons cover 297 base points, 1,782
central perturbations, and 81 second forward perturbations for the
VDS=0 one-sided derivative. Charge, current, capacitance and physical
derivatives match the native value law. Both scalar and Taylor
evaluation preserve conservation and disjoint per-terminal guard sites.
### BSIM3 v3.0 terminal assembly and noise

The original v3.0 DC load places impact-ionization current between the
mode-selected **source** and bulk, not the later revision's drain and
bulk. The physical terminal law preserves that placement, applies
polarity and multiplicity, and uses the exact constitutive derivatives.
It does not reproduce the C load's substrate intercept evaluated with
Vbseff but stamped against Vbs, or the extra +gbd coefficient in SPdp
which violates KCL and gauge invariance. The executable terminal fixture
retains the original currents and independently measures both correction
terms using the pinned native C load. The extra source current is
m*gbd*Vd, where Vd is the absolute physical drain potential.

Noise uses the native v3.0 NOI=2 mobility/inversion-charge conductance
and strong/weak inversion flicker expression. Other selectors use
(2/3)|gm+gds| and the native basic flicker expression with total
occurrence drain current raised to AF. The historical additional
Celsius-to-kelvin offset in the physical flicker expression is retained;
thermal noise uses the actual absolute temperature. Series resistance
sources are occurrence-specific. Native source density comparisons
exercise both polarities, temperatures, geometry, multiplicities,
frequency and forward/reverse bias. Noise is returned as independent
source densities, without transfer-function or artificial Gmin noise.

The NQS and prepared artifact stages below complete the revision-specific
producer binding. Native solver integration remains a consumer responsibility.

### BSIM3 v3.0 charge-deficit dynamics

The NQS state uses the native equilibrium mobile charge, a diffusion rate
16*u0temp*vtm/LeffCV², and an absolute drift contribution derived from the
binned ELM. The current partition is always 40% to the mode-selected drain,
60% to the source, and -100% to the gate, independently of XPART. Instantaneous
terminal storage contains only overlap and depletion. The internal equation
uses a signed deficit coordinate with an explicit 1e-9 C/unit scale.
XPART<0 removes the unobservable charge-deficit state, rather than retaining
the singular zero-rate native stamp. The shared augmented F/Q machinery
preserves the physical derivatives and provides exact small-signal state
elimination. The AC and transient equations use the same physical law.

Native direct-C witnesses cover 108 bias/geometry/temperature/selector
points and 648 perturbations, including diffusion-only ELM=0 and
different multiplicities. Tests independently compare equilibrium charge,
relaxation rate, their derivatives and instantaneous storage, verify the
fixed partition, and compare the augmented Jacobian with finite
differences and the Taylor chain rule. The analytic small-signal
elimination is checked against an independently formed complex Schur
complement.


### BSIM3 v3.0 prepared kernel

`model_kernel_bsim::bsim3v0` binds source levels 8 and 49 with the
native first literal VERSION selector, preserves ordered model and
instance setters, and owns immutable model/occurrence preparation.
The artifact exposes a 4–7 row structure: public D/G/S/B, optional
drain/source sheet nodes, and the optional independent charge-deficit
state. Physical startup metadata includes polarity, threshold,
junction limiting voltage and all explicitly given IC components.
The caller owns acceptance, integration and trial history.

The scalar point, AC, noise and normalized Taylor evaluators use the same
physical law. AC is the augmented equilibrium F+jωQ, with the hidden
charge equation retained for the consumer's solve. Noise comes from
the independently qualified native source-density equations.
Taylor stamping is coefficient-wise, with no dense series assembly
frame. The terminal storage has only nine independent electrical
partials: the remaining row and column follow from charge conservation
and reference invariance. Completion selects a well-scaled dependent
row and column at each coefficient to avoid forming a tiny entry from
large cancelling terms. This changes neither the physical equations
nor the ABI conservation tolerance. The hidden NQS row is not part
of electrical charge conservation. Full-order tests exercise
forward/reverse NMOS/PMOS, all series topologies, QS/NQS and immutable
candidate preparation.


Independent native ngspice-47 dynamic witnesses comprise 864 AC points
(1 MHz, 1 GHz, 1 THz; four independent excitations), 1,008 default-drift
transient points and 504 diffusion-only NQS points. Both polarities,
orientations, CAPMOD 0/1/2, XPART 0/0.5/1 and transient temperatures
0/85 C are covered. The transient source is held at nonzero common-mode
potential. Positive junction areas, JS=0, ALPHA0=0 and GMIN=0 isolate
the dynamic comparison from the independently qualified DC stamp defects.

The original C NQS transient DPsp entry uses 0.5*gts instead of
dxpart*gts, and SPb uses sxpart*gtg instead of sxpart*gtb. The reference
comparison predicts these two discrepancies from the relaxation
derivatives (native gt* omit the physical polarity chain factor and
retain mode-selected D/S order even in reverse mode). The original
supply currents remain in the fixtures; the physical kernel does not
include either defect. Diffusion-only ELM=0 directly validates KCL.
The AC terminal admittance is compared after complex Schur elimination
of the explicit deficit state. Independent trapezoidal integration
of the hidden physical F/Q equation with 0.25 ps maximum step matches
native charge-deficit trajectories to approximately 2.2 ppm. The
native QS terminal current has finite-step error below 4 nA, while
the corrected NQS terminal comparison agrees within 0.23 pA.

Reproduction, using a pinned ngspice-47 executable and an existing
scratch directory:
```sh
for mode in ac transient transient-diffusion; do
  uv run --no-project python -B .github/scripts/generate_bsim3v0_dynamic_oracle.py     /path/to/ngspice /path/to/scratch "$mode" > "$mode.txt"
done
```
