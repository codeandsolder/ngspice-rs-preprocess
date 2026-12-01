# PSpice digital and delayed-switch source declarations

This source binding and prepared execution contract is developed in
[preprocessor #65](https://github.com/codeandsolder/ngspice-rs-preprocess/issues/65).
Digital execution qualification depends on solver #255; source binding
regressions alone do not establish end-to-end equivalence.

## Source and binding boundary

The PSpice A/D Reference Guide, version 9.0, October 1998,
pp. 249–274, defines the qualified primitive and timing-model
syntax. Standard and compound gates, arrays, tristate gates, edge-triggered
and dual-edge flip-flops, gated latches, pull resistors and transport delay
lines have typed primitive layouts. Supply nodes, shared controls, input
groups and output banks are retained in source order. The lexer preserves
PSpice dollar-prefixed nodes while native/HSPICE dollar comments retain
their ordinary meaning.

`model_normalize_ngspice::pspice::digital_source::capture_linked`
captures both digital and threshold switch declarations in the
admitted source graph. The declaration, its include visit, lexical
subcircuit scope, and every base-to-derived model layer have individual
source identities, including complete physical statement spans. Special
logic constants, global nodes, and disconnected terminals remain distinct.
Optional subcircuit ports retain declaration defaults independently of
actual caller-supplied nodes (9.0, pp. 84–86). Names are resolved lexically, case-insensitively;
ambiguous or missing definitions, incompatible model families and
conditional device topology are rejected rather than guessed. No
vendor-library model is copied into the runtime.

`DigitalDeclaration::bind` combines effective instance selectors,
timing paths, I/O settings and requested sequential initialization
with validated circuit-wide options. Digital timing binding evaluates
only effective setters, in their own
declaration scopes. Propagation and timing-check paths remain distinct.
The reference guide pp. 252–253 specifies the separate omitted-corner
rules. Propagation extrapolation uses DIGMNTYSCALE and DIGTYMXSCALE
(default 0.4 and 1.6); timing constraints use the documented zero,
specified-typical/minimum, and midpoint rules. Explicit zero differs
from omission. Partial UDLY corners require independent qualification:
the documented TP rule does not establish their behavior. Worst-case
selection retains the minimum and maximum endpoints, not a nominal
delay. Independently measured PSpice 9.1 UEFF negative timing-check fields
are adjusted individually to zero before corner completion; the binding
retains the original declaration, resolved value and effective value for
source diagnostics. Negative propagation is not covered by this policy.
The occurrence selector MNTYMXDLY delegates to DIGMNTYMX when
absent or zero. DIGERRDEFAULT and DIGERRLIMIT retain the separate
per-constraint and circuit-wide message limits (9.0, pp. 61, 308);
zero means unlimited, not zero permitted messages. Unknown DIG-prefixed
settings are rejected rather than passed to the native option parser. After successful
prepared electrical emission, the manifest marks the timing, initialization,
interface selection and strength options as materialized circuit settings.
Diagnostic limits remain binding-required, retaining their original
expressions for execution-side reporting policy. A source plan without
emitted digital occurrences does not claim that these settings were applied.

I/O binding retains source units: ohms, farads and seconds. IO_LEVEL
selects AtoD/DtoA references (delegating to DIGIOLVL when absent or zero).
The effective UIO fields are resolved in model declaration scopes and
use the defaults from pp. 322–323. Omitted TPWRT remains dependent on
the actual propagation path. Explicit zero is a value, not a default
marker. Selected interface and supply subcircuit references retain
source locations. Explicit DINPUT/DOUTPUT declarations lower to physical
resistance and capacitance branches and transactional event descriptors.
Unselected interface fields need not be evaluated.

The consumer must elaborate occurrences, bind physical interfaces and
supply nodes, apply circuit options, derive drive strengths and charge
storage from the electrical topology, account for output loading,
and compensate interface-node output timing using the applicable
switching time. The prepared receiver carries the original digital clock
frequency and integer sample stride separately; a divided frequency loses
exact tick identity. Driver geometric resistance slews use the same clock
for physical endpoint arithmetic without quantizing continuous durations. None of those operations is replaced by a single
logic threshold or an arbitrary voltage source. Sequential initialization,
unknown-state handling, timing checks, transport versus inertial
scheduling and rollback belong to the transactional event engine.
See [solver #255](https://github.com/codeandsolder/ngspice-rs-fast/issues/255).

## Delayed short-transition switches

The same capture pass preserves short-transition switches with zero,
nonzero or expression-valued TD. Voltage control retains positive and negative
control nodes and requires the source GMIN shunt; current control
retains the signed voltage-source branch reference. RON/ROFF,
VT/VH or IT/IH and TD bind from their effective lexical setters with
the documented defaults. Positive resistance and nonnegative delay
are validated without clamping the signed control values.

The October 2012 PSpice Reference Guide, version 16.6, pp. 309–311
and 325–328, distinguishes a short transition shifted by TD from
continuous log-resistance interpolation. TD is not an analog ramp duration.

Independent PSpice Lite 17.2 measurements establish **transport** delivery:
a 50 ns pulse survives TD=1 us, repeated crossings retain their individual
transitions, and all 24 transitions of a 40 ns-spaced burst survive TD=1.3 us.
The threshold request history is distinct from the delayed conducting state.
The result holds for differential voltage and signed branch-current control.
The documented comparison rules cannot be applied uniformly: with positive
hysteresis, DC sweeps in both directions use VT+VH (including equality), while
transient trajectories reach both VT+VH and VT−VH inclusively. The DC result
was observed at four sweep increments from 125 mV to 3.90625 mV. With zero
hysteresis, a descending input that dwells exactly at VT before continuing
downward produces an additional turn-on event; this repeats at three maximum
steps. These are measured results, not a proposed general event algorithm.
Negative VH selects the continuous cubic log-resistance law over
VT ± |VH|, not a delayed switch. With VH=-0.125 or -0.25,
all 36,024 transient print rows from 12 runs agree with that law to
within 7.3e-7 V at a 100 ohm load, including the mid-band value.
TD=0 and TD=1 us give identical printed responses for each matched
trajectory. Negative TD is rejected even when VH is negative. Negative IH
is rejected for current-controlled switches, rather than selecting the
voltage-only continuous law. `BoundThreshold::law` selects the physical
variant after occurrence-local expression binding, not by inspecting the
sign of a source literal.

The zero-hysteresis plateau anomaly persists with exact dyadic time
coordinates and positive TD, but TD=0 uses the ordinary inclusive
upper comparison at the same plateau. The accepted native crossing
policy distinguishes threshold contact and departure, so a threshold
plateau is not treated as an ordinary strict Schmitt crossing.
Nonzero TD also produced near-miss events at plateaus within 2^-20 V
of VT on either side. Further reference experiments found that these
near misses depend on simulation stop time and RELTOL. They remain
recorded in the source witness corpus as observed vendor behavior,
not as a qualified physical threshold offset. Do not introduce a
fixed voltage epsilon to reproduce them.

The prepared projection emits `instantaneous=1 delay_policy=2
threshold_policy=1`, the explicit native transport/crossing descriptor
introduced in [solver #376](https://github.com/codeandsolder/ngspice-rs-fast/issues/376)
and accepted at
[`e206227a`](https://github.com/codeandsolder/ngspice-rs-fast/commit/e206227adfed7e21fd3774590c4f64797a60bfa4).
The native qualification covers 68 independent transient traces
(197 edge brackets and analytic deadlines), 28 nonnegative-hysteresis
DC sweeps, and eight continuous-law sweeps. This establishes the
native crossing and transport contract, not yet the complete
source-to-native bundle path. The source projection preserves VT/VH
and TD as expressions. The producer does not choose
continuous versus transport from source literals: native candidate-local
material dispatch must handle negative voltage hysteresis and reject
negative current hysteresis or delay, as required by
[solver #377](https://github.com/codeandsolder/ngspice-rs-fast/issues/377).
Voltage control receives the source GMIN shunt; current control uses the
existing signed branch without adding a sensing source. The non-prepared
reference target rejects these devices rather than substituting a similar
primitive. Continuous switch lowering is independent of this extension.

## Evidence

Unit tests exercise primitive layouts and malformed pin counts, timing
and I/O field recognition, inheritance and shadowing, repeated include
identities, lexical expression binding, corner defaults, explicit zero,
worst-case intervals, differential and branch control orientation, and
dialect-sensitive source lexing. These are independently authored
grammar/binding tests, not independent vendor execution traces. Native
execution acceptance requires the consumer issues above and numerical
or event-trace qualification against an independent simulator. Independent
short-transition witnesses are in `crates/model-normalize-ngspice/tests/fixtures/pspice-digital/threshold-switch-witness.jsonl`.
The 9.1 student edition predates short-transition hysteresis support
(EMA Power IC Model Manual 4.4, section on converting MicroSim
Schematics designs), so it is not a suitable TD oracle.

## Numerical sweep increment direction

The 17.2 reference accepts positive and negative nonzero increments for
both DC continuation and independent STEP ranges. Direction comes from
start and stop; zero is invalid. The independent 12-case fixture
`crates/ngspice-rs-preprocess/tests/fixtures/pspice-sweep-sign.tsv` records
actual DC print coordinates and transient STEP candidate coordinates for
both signs, both directions, and zero. Source expressions bind before
magnitude conversion. This preserves the original reference decks in
end-to-end switch qualification without a source rewrite.

The executable bundle witness runner is
`cargo run -p ngspice-rs-preprocess --example pspice_threshold_reference -- /path/to/spice-rs`.
It prepares every independently authored deck, validates and materializes its
artifact manifest, removes the original source file, and runs the consumer's
`simulate-bundle` command. It checks all DC rows, continuous-law samples,
initial and final states, ordered transition brackets, and diagnostic reasons
for invalid models. A case-name prefix can restrict a diagnostic run, but
qualification requires the complete set. It does not substitute a rewritten
native deck for the prepared bundle or treat a failed simulation as a pass.
