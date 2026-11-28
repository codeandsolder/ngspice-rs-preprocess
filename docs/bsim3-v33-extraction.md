# BSIM3 v3.3 physical extraction

The native Berkeley v3.3 constitutive equations and setup stages are being moved from the qualified solver implementation at revision `439ea0903380e7f5e2a651653f595150bad61e9e` to `model-compact-intrinsic::bsim3v33`. The port uses the existing generated model parameter catalog, native typed given bits, and absolute Kelvin operating temperature. Raw native TNOM retains its Celsius input convention. The caller supplies resolved ordered model polarity and SI instance geometry. Ordered IC vectors are expanded before instance preparation.

`ModelSetup` owns the model check state and prepares immutable occurrences that share the defaulted model and temperature tables. The combined physical point evaluates DC and charge at the same normalized intrinsic bias. No numerical history, node numbering, limiting or load matrix is part of this producer module. Native capMod 3 / quasi-static / ACM 0 is the initial extraction boundary, not a substitute for other source families or versions. The existing in-tree solver remains authoritative until the new producer is independently verified and consumed; do not run both implementations in production.

The next stage must assemble the physical residual and charge through the common model-kernel ABI, including source/drain exchange and explicit series branches, then migrate native consumers and reconcile the separately qualified extrinsic junction laws. Other capMod, NQS, and revision implementations must retain independent identities.

Terminal assembly now gives physical D/G/S/B currents, stored charges and conservative analytic Jacobians, including source/drain exchange and multiplicity. A finite-difference terminal witness exposed a native CTM derivative bug: for negative `T0`, `VdseffCV = VdsatCV * T4`, and the body derivative must contain `dT0_dVb * (T4 - T5)`, not the original `dT0_dVb * (1 - T5)`. The corrected term leaves charge and DC unchanged. Native witnesses compare charge and the six unaffected intrinsic capacitance entries; the affected body/source columns are checked against the constitutive law independently. Other native derivative discrepancies near the body-bias smoothing clamp still require qualification before common ABI admission. The native oracle writes a real deck file, avoiding ngspice's stdin title consumption; verifies the applied intrinsic bias when no series nodes intervene.

The body-potential clamp now selects its exact algebraic branch instead of a cancellation-prone comparison of rounded voltages. For negative applied body bias, the smoothed potential is rationalized near the clamp; positive bias uses the applied potential and its unit derivative. The zero-bias kink takes the positive-side derivative. The reference C code retains the discarded smoothing derivative in the clamped region. Consequently native gmbs comparison is restricted to the unclamped branch, and the complete Jacobian is independently tested on both sides. The expanded terminal sweep covers 96 bias/polarity cases with asymmetric junctions and nonunit multiplicity; the native matrix covers 216 DC/charge operating points over three temperatures, three model cards, both polarities and body offsets.

## Common quasi-static ABI

`model_kernel_bsim::bsim3v33::artifact` uses the common ABI v6 electrical F/Q/J interface. It shares the existing BSIM series-node layout and two-terminal stamping helper. The artifact captures the occurrence's prior model-check state; a successful reference preparation commits the context only after descriptor validation. Candidate preparation reuses immutable defaults, recomputes temperature state, and binds only explicitly supplied numeric instance fields. Omitted values remain omitted. A series-conductance zero crossing requires rebinding the artifact, rather than silently changing its row count. The artifact refuses unsupported charge/NQS modes and mismatched VERSION strings; noise capability is unavailable for undefined noise selectors. Native solver limiting, initialization and history stay in the consumer.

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

The existing native DC equations are valid independently of the unported
CAPMOD 0/1/2 and NQS storage laws. Compilation now requires an explicit
`ChargeRequirement`: `QuasiStatic` rejects these selectors transactionally;
`StaticAllowed` publishes the same DC law with `Capability::Unavailable`
for charge and noise. The native observation and terminal sample represent
missing storage with `None`; unavailable ABI buffers remain NaN, not fabricated
zero capacitance. Mode selectors are structural and immutable across numeric
candidate preparation. The shared DC/junction evaluation is still performed
once, and the charge law is evaluated only for a qualified storage mode.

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
unsupported CAPMOD and NQS selectors remain static-only or rejected when
quasi-static storage is required.

Initial checkpoint: independent finite differences across 2,160 operating
points and the first 32 native DC/AC/charge witnesses pass. Full native
reference qualification is in progress.
