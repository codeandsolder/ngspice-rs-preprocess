# Prepared MOS junction laws and source selection

The physical junction implementation lives in `model-compact-intrinsic::mos_junction` (exported through the crate root). It prepares single-device drain/source current, depletion/diffusion charge, their voltage derivatives and extrinsic series resistance. Neither the source parser nor the physical law owns solver topology, limiting, numerical integration, GMIN, polarity normalization, accepted/trial history or parallel instance multiplicity.

## Exact geometry and constitutive boundaries

HSPICE levels 49/53 select two distinct junction families. The table follows the HSPICE MOSFET Models Manual, X-2005.09, pp. 39–58 and 402–404; the mode number is not a portable native model selector.

| Source ACM | Current/charge law | Area/perimeter rule | Series resistance law |
| --- | --- | --- | --- |
| 0 | Linear reverse + exponential forward, diffusion storage | Explicit, lithographically scaled | Sheet squares, or direct terminal resistance; plus contact |
| 1 | Linear reverse + exponential forward, diffusion storage | Width normalized, bottom density per metre | Light diffusion + supplied/default squares; plus contact |
| 2 | Linear reverse + exponential forward, diffusion storage | Isolated contacts, generated only for omitted values | Light diffusion + supplied/automatic squares; plus contact |
| 3 | Linear reverse + exponential forward, diffusion storage | Folded/shared contacts, additional gate edge | Light diffusion + supplied/automatic squares; plus contact |
| 10 | Berkeley BSIM3 | Explicit physical geometry | As ACM 0 |
| 11 | Berkeley BSIM3 | Explicit physical geometry | As ACM 1 |
| 12 | Berkeley BSIM3 | Explicit unless CALCACM=1; then isolated | As ACM 2 |
| 13 | Berkeley BSIM3 | Explicit physical geometry | As ACM 3 |

ACM 1/11's ASPEC/UPDATE case with zero LDIF uses the direct-resistance law. `Option<f64>` preserves omission versus explicit zero independently for each terminal's area, perimeter and number of squares. `HspiceBsim3Junctions::bind_occurrence_geometry` resolves the element-scale transform, source instance values, explicit-mode global defaults, GEO sharing and DTEMP while preserving omission. Global option dimensions in its typed input are already SI. Automatic diffusion geometry ignores global area/perimeter defaults, and automatic square calculation ignores default squares. The caller supplies the electrical effective channel width after channel preparation.

For linear-reverse modes, `IS` is the direct nominal saturation current when the geometry-weighted current is zero. It is temperature-corrected with the selected total current. `CBD` and `CBS` are independent direct capacitances when the geometry-weighted depletion capacitance vanishes. The sidewall and gate-edge capacitances use the same PHP/MJSW shape. The reverse transitions at zero and VNDS have continuous current and charge, with the more-positive branch supplying the derivative exactly at each transition. The TT diffusion charge is the transit time times the current. No artificial conductance enters that physical charge.

The thermal state supports the documented TLEV bandgap selection and all four TLEVC laws (full semiconductor potential correction, linear coefficients, power-law rescaling, and semiconductor tangent). Resistance temperature correction is shared by both constitutive families and applies to the complete terminal series resistance. The source binder selects the physical law once from ACM; consumers use the prepared physical type, not a second source-mode selector. Model-card SCALM converts explicit coefficients to SI, while documented SI defaults and inherited coefficients retain their physical units. Source parameters N, PHP and CJGATE are not aliases for NJ, PBSW and CJSWG: those belong to different physical families.

Berkeley BSIM3 uses a different, exponential reverse current and optional IJTH continuation, with no TT diffusion charge. Native ngspice 47 reference revision `fa6c2a236507fd440c671de237cad4f49a4e6b68` has a further distinction: `bsim3v32/b3v32temp.c` calculates the forward knee from transformed ACM geometry, whereas `bsim3/b3temp.c` calculates it from raw explicit AD/AS/PD/PS. The latter is not necessarily a tangent of the load-time current. This behavior is represented by an explicit knee-reference choice; the source-selected Berkeley law uses its resolved physical geometry. Native revision-specific gate-edge capacitance correction likewise remains an explicit input rather than an implicit family alias.

## Qualification boundary

The physical laws and model-card binder are independently usable components, **not complete BSIM3/BSIM4 device support**. They do not replace the existing solver-owned channel, intrinsic charge/noise, NQS, or topology. HSPICE source lowering still rejects variants for which a qualified complete device is missing. In particular BSIM4 ACM 10–13 require BSIM4's asymmetric junction/breakdown law, rather than the BSIM3 law. Its native ACM12 route is qualified separately. BSIM4 occurrence modifiers are separately bound by `ModelSelection::bind_hspice_bsim4_occurrence_modifiers`. Model and instance expressions are evaluated in their respective scopes. Physical preparation applies the signed threshold offset, mobility multiplier, body-effect and subthreshold shifts to the resolved primary channel coefficients. The full finger-group series resistance includes the per-finger contact contribution divided by NF, before its terminal temperature correction. Negative contact/mobility and excessive negative body-effect shifts produce explicit reset flags. Dependent channel coefficients and electrical topology must be rebuilt from these occurrence-local outputs; the shared size-bin cache remains immutable. The native level-54 ACM12 route already supports the threshold and mobility modifiers: it canonicalizes DELVT0/DELVTO and expresses the negative MULU0 reset without freezing occurrence expressions. The remaining contact and post-bin body/subthreshold operations are not yet wired into native device admission.


### BSIM3 v3.3 physical composition

The accepted quasi-static v3.3 channel uses the same prepared junction current, conductance, charge and capacitance laws as the source policy. Its native ACM0 path retains the native temperature pass and diagnostics (including temperature-corrected gate-edge capacitance density), but no longer duplicates the junction equations in channel DC and C-V evaluation. The evaluator computes each physical terminal's junction once; solver gmin is applied once to the current and conductance, not to charge. Series conductances are derived from the same prepared terminal resistance.

The source binder exposes `HspiceBsim3Junctions::candidate_policy` for a correctly bound v3.2.4 or v3.3 channel. The policy consumes the candidate's SI drawn and effective channel width, geometry slots, and effective operating temperature; the caller explicitly supplies the source-to-channel width projection, so WMLT is not inadvertently applied twice. Omitted area, perimeter and squares retain the source default rules; explicit zero does not become an omitted value. `ModelSetup::prepare_instance_with_policy` and `model_kernel_bsim::bsim3v33::artifact_with_policy` use that immutable policy for every preparation. A resistance crossing zero requires a new artifact. Source noise is explicitly unavailable until qualified, and a v3.2.4 junction policy cannot be paired with the v3.3 channel.

The composition tests bind all eight source ACM modes, compare raw-source and typed-candidate geometry, junction I–V and charge, and check both polarities and directions through terminal residuals and numerical Jacobians, series topology, candidate-local temperature/width, and A/B/A candidate immutability. Full deck-to-channel projection (including source defaults, binning, occurrence temperature offset and parameter scope), artifact dispatch/transport in the solver, additional charge modes and release-specific channel implementations remain separate work. The native HSPICE lowering must continue to reject unqualified whole-device variants.

### BSIM4 extrinsic resistance selection

`ModelSelection::bind_hspice_bsim4_occurrence` selects the documented nominal diffusion resistance law independently from the junction and intrinsic channel. ACM0/10 use the explicit law, ACM1/11 the width law (or the ASPEC/UPDATE/zero-LDIF direct-resistance law), and ACM2/3/13 the automatic-square law. These reuse the physical resistance preparation used by BSIM3, without its model-level contact resistance or thermal correction. ACM12, including the default selector and either CALCACM value, instead delegates nominal resistance to the native BSIM4 geometry kernel. It must not be reduced to the chapter-2 automatic-square rule.

The consumer supplies SI drawn width before WMLT, independently optional drain/source squares, global square defaults, NF and the occurrence temperature. Model-card SCALM overrides the global model scale; nonpositive WMLT resets to unity for BSIM4. The resulting nominal resistance is augmented by nonnegative instance RDC/RSC divided by NF, then temperature corrected by the respective TRD/TRS using the resolved model nominal temperature. The native callback is invoked only for native geometry; its result must exclude intrinsic bias-dependent channel resistance, contact modifiers, temperature correction and parallel multiplicity. A zero final resistance remains zero. This is a physical preparation boundary, not a native netlist lowering or topology implementation. Source-card admission still requires a consumer that installs topology and junction/channel laws consistently.

Focused checks:

```sh
cargo +nightly test --locked -p model-compact-intrinsic --test mos_junction --test mos_linear_reverse --test bsim4_occurrence
cargo +nightly test --locked -p model-preprocess-simplis --test model_mapping --test bsim3_composition
cargo +nightly test --locked -p model-compact-intrinsic -p model-kernel-bsim --test bsim3v33 -- --include-ignored
# Native level-54 end-to-end comparisons with ngspice on PATH:
cargo +nightly test --locked -p ngspice-rs-preprocess --test hspice
# With the independently built ngspice 47 reference on PATH:
cargo +nightly test --locked -p model-compact-intrinsic --test mos_junction -- --include-ignored
```

The native witness compares 3.2.4 and 3.3.0 ACM12/CALCACM1, both terminals, mixed explicit/omitted geometry, three temperatures, four biases and two IJTH values, including the native forward knee. The linear-reverse checks compare independent documented I–V and charge equations, all thermal laws, geometry and resistance laws and finite-difference Jacobians. These are equation-level witnesses, not measurements from an HSPICE executable. Source binding tests cover parameter precedence, mode selection, unit scaling, source defaults, independent drain/source coefficients and invalid modes.

Reference: [HSPICE MOSFET Models Manual X-2005.09](https://people.engr.tamu.edu/spalermo/ecen474/hspice_mosfet.pdf), especially pp. 39–58, 98–106, 402–404, 406, 423–425 and 442–444. No simulator implementation is copied from that manual.

### HSPICE BSIM3 source-card preparation

The release-selected v3.2.4/v3.3 source binder resolves model-card coefficients in model scope and occurrence inputs in instance scope, independently. It preserves explicit zero versus absent diffusion geometry, exact level 49/53 defaults, revision identity, and typed startup inputs. The source-only junction policy supplies the selected ACM law to the same intrinsic channel implementation used for native devices. Model SCALM converts explicit model coefficients, and occurrence SCALE converts drawn lengths and diffusion geometry; bin coordinates are drawn SI geometry before LMLT/WMLT. Local DTEMP is applied on every ambient candidate without modifying the shared model, and MULUA/MULUB adjust the temperature-adjusted binned mobility coefficients. The artifact owns the resulting physical policy. The v3.2.4 channel uses `ModelSetup::new_with_policy` and receives already transformed SI lengths. Native repeated LMLT setup and native mutable junction-temperature state are never applied to a source-selected occurrence. CAPMOD 0–3 and nonnegative XPART are supported by the exact physical release, including level 49’s default CAPMOD=0 and XPART=1. NQSMOD=1 binds the augmented charge-deficit equation; ACNQSMOD belongs only to the v3.3 schema. Invalid selectors, negative XPART, missing or unknown source versions and unqualified interpolation modes are rejected. Source noise remains explicitly unavailable because the native channel-noise oracle does not qualify the source junction/resistance or NLEV policy.

The source-card API projects `ModelSelection::hspice_mos_model` into `HspiceMosModel::bind_hspice_bsim3_model`, followed by `HspiceBsim3Model::compile_occurrence`. The caller selects the model bin using `matches_bin` before compilation. This API does not itself elaborate a whole deck or provide a solver dispatch path.

The whole-deck producer is enabled only with `ModelTarget::PreparedSolverV1`
(CLI `--model-target prepared-solver-v1`). The prepared manifest includes the model
capability, symbolic source models, occurrence-local parameter expressions,
ordered lexical bin candidates and exact elaboration order. Mixed BSIM3 releases may occur within a candidate bin list: geometry is evaluated once before selection, then instance fields are resolved through the selected exact schema. v3.2 retains IC as an ordered vector, while v3.3 expands it into scalar startup slots. The primary deck
contains an intentionally non-native `prepared_bsim3_v1` model anchor at
each occurrence. Consumers must bind these anchors to the corresponding
artifacts, never pass them to a native MOS parser. `HspiceMosDeck::compile_bsim3_candidate`
resolves options once, shares model contexts across occurrences, selects bins
using the current drawn geometry and applies ordered physical checks before
returning a complete independent candidate. Failure discards the candidate.
The consumer supplies ambient and nominal temperatures, gmin, an identity
seed for its parameter snapshot, and an evaluator of the elaborated aliases.
Mixed model-family bin lists and global BSIM3 scaling options affecting
other model families or geometric passives are rejected. The default native
target still rejects the BSIM3 source path; solver integration is separate.
Source noise remains unavailable. Matching explicit Berkeley ACM10 cards
are checked against independently generated ngspice 47 DC, AC (corrected
with independent charge derivatives) and transient witnesses, not a
proprietary HSPICE executable.

For the new source release, the matched Berkeley ACM10 reference comparison uses the independently generated native v3.2.4 rows: 144 DC operating points and 576 charge/AC derivative witnesses across polarity, temperature, mobility, geometry, CAPMOD and XPART. Native source and HSPICE defaults are kept distinct; the comparison explicitly matches coefficients where necessary. The source-prepared augmented NQS artifact also matches 2,304 independent AC excitation/frequency witnesses (with charge-gradient corrections from finite differences) and 672 transient samples over 96 independently driven ramps. The v3.3 earlier CAPMOD modes match 504 independent transient samples. Source unit/temperature equivalence is checked in all eight ACM modes for both releases.

Source-specific overlap defaults are selected separately from the native
Berkeley default law: omitted CGBO is zero and inferred CGSO/CGDO are
clamped nonnegative, retaining the supplied/omitted bits. The CGS1/CGD1
source spellings (including L/W/P terms) and VTHO aliases resolve to the
same physical coefficient slots before SCALM conversion. The overlap
default equations and source spellings are documented in the HSPICE
MOSFET Models Manual X-2005.09, pp. 419 and 426; the native v3.3 channel
and its explicitly matched Berkeley junction witnesses remain independent.

## Native BSIM4 junction constitutive preparation

The shared physical layer now has a revision-selected BSIM4 junction
kernel (4.5.0, 4.6.4, 4.7.0) that consumes effective bottom area, ordinary
sidewall perimeter, effective junction width per finger and NF. Geometry
resolution remains the caller's responsibility. The physical law owns
separate bottom, sidewall and gate-edge saturation, storage, and
trap-assisted tunneling terms, and each terminal can be prepared at its own
absolute operating temperature. DIOMOD 0 uses exponential breakdown;
DIOMOD 1 has a forward current tangent; DIOMOD 2 has both the forward
and the native product-form reverse continuation. It does not include gmin,
parallel M, polarity, trial limiting, or series resistance. The 4.5.0 release
retains its 10 fA zero-area/perimeter fallback; 4.6.4 and 4.7.0 use zero.
Gate-edge trap current has the newer JTWEFF correction only in 4.6.4/4.7.0.
The model binder must supply shared TAT emission parameters for 4.5.0,
which does not admit newer independent drain emission fields or JTWEFF.

Initial tests: 360 native ngspice 47 OP witnesses (720 individual terminal
I/G/C comparisons), both polarities, all three DIOMOD choices, 0/85 C,
one/four fingers, asymmetric densities and geometry, forward/reverse
continuations and zero diffusion geometry. A separate 1,080-point
finite-difference sweep verifies dI/dV and dQ/dV for all releases/modes,
including independent junction temperatures and both sides of zero bias.
Source-specific HSPICE ACM selection, geometry/defaults and full occurrence
composition remain a separate qualification; this module does not claim
those mappings merely from the native reference results.

Native folded layout now resolves GEOMOD 0–10 from shared end/interior
diffusion counts, including asymmetric even-finger modes 9/10, MIN,
DMCG/DMCI/DMDG/DMCGT, and optional AD/AS/PD/PS/NRD/NRS. The solver receives
nominal sheet resistance before contacts, temperature, parallel M and
topology. Explicit perimeters honor PERMOD; negative effective perimeters
clamp only in 4.6.4 and 4.7.0, and negative area only in 4.7.0. Nonphysical
negative geometry in the earlier release is rejected, not silently mapped
to newer semantics. Absent merged end legs in GEO5/7 are excluded from the
parallel network rather than dividing by zero, which is singular in the
original C routine. All defined layouts are covered by 882 native OP
witnesses (1,764 terminal I/G/C/R comparisons); cases with the native
singularity use RGEOMOD=0 while still comparing the geometry. Native
RGEOMOD=0/1 is represented by explicit or automatic sheet-resistance policy.

The ACM12 source policy now binds the asymmetric current/charge coefficients
and native geometry selectors in the source model and occurrence scopes.
HSPICE defaults automatic resistance on, and CALCACM does not alter native
geometry. The documented source gate-edge C/P/M defaults follow the source
isolation-edge quantities for both terminals (X-2005.09, table 124); explicit
source gate-edge values do not change the omitted drain gate-edge defaults.
Later TAT/material parameters follow the matching native release catalog.
Source SCALM converts explicit densities and contact distances, leaving
inherited SI defaults unchanged. The composed result includes modified
primary channel coefficients, prepared junctions and series resistance at
independent drain/source operating temperatures. The consumer must prepare
the dependent channel coefficients and topology. Source-specific numerical
qualification beyond the documented policy still requires a vendor reference;
The unified `bind_hspice_bsim4_physical_policy` additionally selects the
chapter-2 linear-reverse physical law for ACM0–3. It shares the documented non-Berkeley diode equations and
lithographic area/perimeter rules with BSIM3, without sharing BSIM3-specific
defaults or its extrinsic resistance preparation. Drain and source retain
individual direct capacitances, temperatures, square counts, and shared
contact geometry. The BSIM4 source PB default is 0.8 V and the omitted PHP
follows PB (chapter 2, table 8); BSIM3 retains its separate 1 V default.
For the area-based modes ACM0/2/3, the chapter-2 default is the
one-sided abrupt-junction density sqrt(eps_si * q * NSUB / (2 * PB))
with NSUB in m^-3 (nominal level-54 default 6e16 cm^-3) when ASPEC=0,
and 579.11e-6 F/m² when ASPEC=1. These are documented generic source
formulas, not separately measured vendor-release defaults. Explicit CJ,
including zero, supersedes the default; model-unit scaling applies only
to explicit density coefficients. ACM1 uses F/m instead of F/m² and
requires explicit CJ because a width-normalized default has not been
established. Reject this unresolved case rather than silently assign an
area-density number to a length density. No Berkeley BSIM3 law is
substituted for BSIM4. ACM10/11/13 use explicit physical diffusion geometry and the Berkeley
total-perimeter split (X-2005.09, pp. 402–403, 442). Omitted area and
perimeter are zero; CALCACM, WMLT and native PERMOD do not recalculate
them. The consumer supplies total electrical gate width for the split.
The three-component BSIM4 constitutive kernel consumes the resulting
isolation/gate-edge lengths; the native zero-geometry saturation check
uses isolation perimeter, while the legacy check uses total perimeter.
ACM12 keeps the independent native full gate-edge allocation. The
legacy geometry contract is based on the documented cross-reference,
not a live HSPICE executable comparison. The consumer
receives the dialect-neutral `model_compact_intrinsic::PreparedBsim4PhysicalOccurrence`
containing junctions, resolved geometry, extrinsic series resistance and
modified primary channel coefficients. Full device
admission still requires consumer integration.

The non-Berkeley composition witness covers the four modes in all three
qualified channel releases, independent geometry/current/charge/resistance
equations and finite-difference derivatives for both terminals. It is an
equation-level test, not a live vendor-executable comparison.

The legacy source equation witness covers 90 combinations (three exact
releases, ACM10/11/13, both CALCACM values and five geometry cases),
900 terminal operating points, explicit and omitted zero dimensions,
perimeters below/at/above gate width, asymmetric densities and independent
terminal temperatures. It compares current, conductance, charge and
capacitance against independently evaluated equations and verifies the
corresponding nominal resistance, per-finger contacts and temperature
correction. The native geometry and constitutive reference suites pass
unchanged.

## Reusable occurrence preparation

`model-prepare-mos` owns source-selected MOS physical preparation, independent
of the lexical dialect translator. The source compiler projects a selected
model into `HspiceMosModel` (typed family, exact release, polarity and ordered
parameter expressions) and emits `HspiceMosDeck` occurrence recipes. Source
locations, mapping provenance and lexical scopes are not transported; candidate
expressions refer to the scalar declarations of the elaborated deck. Consumers
use `compile_bsim3_candidate` to resolve these expressions and select the physical
artifact for each occurrence. The same shared recipe type also exposes `bind_bsim4_candidate`. It retains the exact channel release, ordered alternatives, resolved model/instance coefficients, half-open per-finger or total-width binning, and source geometry before/after lithography. The candidate binds the previously qualified physical policies and preserves omitted versus explicit-zero dimensions. `BoundBsim4Occurrence::prepare_physical` requires the exact channel's binned primary coefficients and effective junction/gate widths, and applies modifiers once. It does not execute channel physics. The prepared target transports these recipes in manifest v19 (`bsim4`), with mandatory `prepared_bsim4_v1` anchors; native execution is not admitted for these markers until exact-release channel integration is qualified. The existing physical kernels and source
selection policies are shared, not reimplemented.

The `model-prepare-mos` transport integration test constructs and compiles a
recipe without using the lexical translator. To inspect its normal dependency
closure, run `cargo tree --locked -p model-prepare-mos --edges normal`.
