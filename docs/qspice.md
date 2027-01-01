# QSPICE plaintext source adapter

Select `qspice-deck` or `qspice-library` explicitly. The input is a
plaintext SPICE deck or library, not a QSPICE schematic, symbol, raw result,
or executable device. A successful projection is not a claim of complete
QSPICE simulator compatibility.

## Source and binding contract

| Source area | Current projection |
| --- | --- |
| Source text | Windows-1252; explicit UTF-8 BOM; reject binary/project/compiled resources and undefined encoding bytes. |
| Includes | Static whole-file or named-section references, original-deck-relative paths, root `.libpath`, caller search directories, physical origins. Included end markers are made include-safe. |
| Scalar values | Engineering suffix spelling, embedded decimal notation, and micro-unit spelling; preserve opaque node and model names. |
| Declarations | Case-insensitive lexical parameter and model identities; forward declarations and shadowing; static model/formal/actual expressions; validate explicit BJT polarity against the visible model. |
| Native independent sources | Literal, increasing, cumulative PWL coordinates and explicit positive-duration PULSE. Preserve source identity and physical line mapping. |
| Symbolic independent sources | Mandatory occurrence-bound PWL/PULSE declaration in the prepared bundle. Resolve relative coordinates in order, without expanding expressions; validate candidate-specific timing. |
| Transient analyses | One to four time fields, explicit UIC, positive maxstep, symbolic time fields and explicit absolute-time output. Default maximum step is projected as stop/1024 (contemporary documented behavior); conflicting option/card values and relative nonzero output starts require a separate analysis binding. |
| Ordinary native SPICE cards | Forward native-compatible source syntax to the shared normalizer; unqualified source-specific defaults are not proven equivalent. |

If the bundle contains waveform declarations, the circuit text alone is not
the complete simulation artifact. A consumer must bind each declaration to
its named source in the recorded artifact and lexical definition scope, for
every elaborated occurrence and parameter candidate. The native source card
may contain a placeholder DC bias. The resolved declaration separates
operating-point DC from transient startup; the AC card remains independent.
Do not run the placeholder deck as a stand-alone reference.

## Explicit qualification boundaries

- Conditional netlist directives require graph selection **before** resource
  admission. Selected conditional blocks are diagnosed; unselected named
  library sections are not expanded. This includes conditional search paths.
- Known unsupported specialized/digital/compiled device classes are
  diagnosed. External code is never implicitly executed by this adapter.
- Explicit linear capacitor/inductor parasitics are lowered to physical
  network contracts: capacitor Rpar shunts primary storage inside Rser;
  inductor Rpar and Cpar span external terminals. Occurrence parameters,
  multiplicity, ordered TC/TC1/TC2 and TNOM/TREF remain scalar-bound.
  Ordinary reported current includes the terminal shunts. Electrical
  winding controls use the intrinsic branch, not the terminal current;
  capacitor electrical controls are not qualified.
- Direct measurements against QSPICE64 build Nov 29 2026 12:14:05 establish
  the omitted inductor damping law per copy for positive nominal inductance:
  configured GMIN divided by 2πL in AC, and ten times this conductance in
  OP/DC/transient/noise. The shunt generates thermal noise. Positive LFT
  instead gives 1/(2π LFT L) in every phase. LFT=0 and nonpositive nominal
  inductance disable implicit damping. Explicit Rpar (including zero)
  overrides LFT. Temperature does not change the nominal denominator.
  A nonpositive capacitor multiplicity removes the occurrence; winding
  multiplicity must be nonnegative and zero removes the occurrence. Signed
  nominal storage is a separate physical coefficient. NOISELESS suppresses
  thermal generators without changing loading; a numeric setter enables
  suppression only above 0.5. VERBOSE on windings is informational. NOISY
  is an ignored, unknown vendor setter, not the inverse of NOISELESS.
  Q and Qser adjust the parallel or series loss respectively using nominal
  reactance at positive Frequency. The last of those setters selects the
  adjustable loss; an unattainable request leaves the original losses
  unchanged. The generated equations retain occurrence parameter binding,
  and positive-Q/Frequency constraints are enforced at evaluation. Symbolic
  or conflicting LFT and deck-wide LFT in standalone libraries remain
  diagnostic. The electrical sign of a parasitic resistor is preserved;
  the thermal generator uses its conductance magnitude. An exactly-zero
  resolved winding series loss selects an aggregate bias-only resistance
  numerically equal to configured GMIN, independent of multiplicity, unless
  explicit IC selects its own constraint. Nonzero signed series loss is
  unchanged. Neither policy adds a physical resistor to the AC/transient
  equation; the bias-only term does not generate thermal noise. Do not equate LFT=0 with a zero-ohm shunt. In
  particular, R=, C=, Q= and Flux= are not interchangeable with static
  positional values.
- Explicit capacitor IC selects an aggregate 1000 S bias at the storage
  terminals, excluding storage leakage during bias; winding IC selects an
  aggregate target current with 1e-7 S at winding terminals. These affect
  operating-point, DC, AC/noise bias and non-UIC transient initialization,
  without changing spectral perturbation or subsequent transient loading.
  The initial capacitor current observation with no series loss reports
  storage leakage; with series loss the transient initial row reports port
  current. Steady IC capacitor reporting is leakage only. Non-UIC history
  is the solved finite-bias state; UIC history is the exact prescribed IC.
  The synthetic QSPICE UIC zero-time reporting row remains unqualified,
  as do two-point AC sweep endpoint semantics. A zero configured GMIN
  leaves inconsistent ideal voltage/winding loops singular.
- Idealized diode and smooth switch laws require their own model binding.
  QSPICE's nonzero default soft-recovery parameter VP changes the diffusion
  charge law when TT is nonzero. Explicit literal `VP=0` opts into the
  ordinary snap-recovery law; the redundant parameter is removed in that
  projection. Other VP/TT cases requiring the soft-recovery state are
  diagnosed, not silently converted to native default VP=0. Explicit zero TT
  has no diffusion charge; a valid literal VP is then redundant.
- Repeated/file-backed/triggered PWL, default or signed/extended PULSE timing,
  and source parasitics are not projected as ordinary native source cards.
- Boolean XOR (`^^`) is distinct from single-caret exponentiation and is
  diagnosed until source-specific truth/precedence binding is available.
  Other source-specific operators, built-ins, model families, defaults,
  analysis stepping and output/measurement semantics require continued
  qualification. No global simulator compatibility setting is used.

## Reference evidence and ongoing integration

The independently authored regression fixtures exercise OP, DC, AC,
transient circuit laws, scoped parameter overrides, library selection and
original-line diagnostics. C ngspice provides an independent native-reference
engine for projected circuit laws. Prepared waveform tests also check
serialization, exact knot ordinates and occurrence binding. These are not
direct QSPICE binary reference traces.

Public source behavior references:

- [Source encoding](https://forum.qorvo.com/t/can-text-comment-support-chinese-utf8/16722/3),
  [library search paths](https://forum.qorvo.com/t/tutorial-libpath-directive/16303),
  [numeric spelling](https://forum.qorvo.com/t/bug-unit-prefixes/14163)
- [Parameter and subcircuit syntax](https://forum.qorvo.com/t/params-keyword-on-x-call-and-in-subckt-definition-make-this-optional/14301),
  [model scope](https://forum.qorvo.com/t/cascode-model-works-in-ltspice-but-not-in-qspice/14421),
  [BJT polarity](https://forum.qorvo.com/t/manually-and-shematic-generated-netlist/15861),
  [boolean XOR versus exponentiation](https://forum.qorvo.com/t/ti-tps63805-unencrypted-model-doesnt-run-in-qspice/23185)
- [Cumulative PWL timing](https://forum.qorvo.com/t/interesting-feature-increment-operator/25677),
  [transient output timing](https://forum.qorvo.com/t/post-processing-issue-in-qspice-simulations/22858),
  [maximum-step default](https://forum.qorvo.com/t/oscillator-problems/25473/10)
- [Conditional source topology](https://forum.qorvo.com/t/are-there-examples-of-using-the-new-sim-directives-display-if-else-and-endif/23763),
  [behavioral impedances](https://forum.qorvo.com/t/behavioral-impedances-r-l-and-c/15098),
  [soft reverse recovery](https://forum.qorvo.com/t/there-is-a-strong-difference-in-the-results-in-the-qspice-and-ltspice-programs-when-calculating-the-simplest-circuit/16472/2)

Shared integration work:
[conditional source graphs](https://github.com/codeandsolder/ngspice-rs-preprocess/issues/66),
[waveform execution](https://github.com/codeandsolder/ngspice-rs-fast/issues/223),
[expression binding](https://github.com/codeandsolder/ngspice-rs-fast/issues/227),
[passive networks](https://github.com/codeandsolder/ngspice-rs-fast/issues/228),
[idealized diode laws](https://github.com/codeandsolder/ngspice-rs-fast/issues/226),
[switch laws](https://github.com/codeandsolder/ngspice-rs-fast/issues/229),
[soft-recovery charge state](https://github.com/codeandsolder/ngspice-rs-fast/issues/238).

### External module declarations

The `Ø` device is a source-level dependency, not a native behavioral source.
The source linker retains its selected declarations, including original
physical origin, lexical scope and source visit. `qspice::external_module::external_modules`
inspects those declarations without loading module files. It retains each of
three ordered terminal groups, explicit pin conversion suffixes, the module
reference (including quoting), and the ordered typed and ordinary instance
parameter assignments, including repeated names. Parameter expressions are not
evaluated during inspection. The reference is unresolved: the existence of a
file with the corresponding name neither qualifies the implementation nor
establishes executable semantics. Unselected sections remain uninspected.

Native preparation rejects these devices with a physical-source external-module
diagnostic. There is no executable prepared artifact for this device class.
Any future qualified runtime must specify terminal conversion, source-dependent
parameter conversion and ordering, output electrical behavior, engine-owned
instance state, trial/accept/reject semantics and event scheduling before an
explicit implementation may be bound. No implicit module loading occurs.

Grammar and interface references: [device declaration](https://spicelib.readthedocs.io/en/stable/readme.html),
[typed parameter ordering](https://forum.qorvo.com/t/how-to-use-netlist-passed-parameter-in-c-code/14892),
[output electrical behavior](https://forum.qorvo.com/t/dll-block-not-working-when-co-simulated-with-spice-element/19033),
[instance state and edge scheduling](https://forum.qorvo.com/t/beginner-tutorial-for-qspice-community-sharing/25421/3).

## Specialized built-in declaration inspection

The source-only `qspice::builtin_device::builtin_devices` inspector retains
specialized built-in declarations in the selected linked graph, independently of
whether an executable family is supported. It preserves physical origin,
lexical scope, repeated resource visits, model/function selector spelling,
and the uninterpreted instance parameter tail.

| Designator | Source slots | Selector class |
| --- | ---: | --- |
| `Ã` | 16 | MultGmAmp, RRopAmp or source model identity |
| `¥` | 16 | Logic and other built-in functions |
| `€` | 32 | DAC |
| `£` | 64 | Dual gate driver |
| `×` | Ordered pairs | Transformer, without a model selector |

A standalone `¥` slot is unassigned; it must not be joined to another
unassigned slot, ground, or a named node such as `¥7`. Fixed-width
inspection does not determine electrical pin roles, model defaults,
parameter expressions, timing, supply currents or saturation behavior.
Preparation continues to reject these declarations until the selected
physical or event kernel is independently qualified. The `×` transformer
retains its ordered winding terminal pairs and composite parameter tail,
without assuming a turns ratio, inductance, or magnetic law. Its source layout
is documented in the [transformer syntax discussion](https://forum.qorvo.com/t/transformer3-device-attributes/25075).
The external module
designator `Ø` is a distinct source and execution contract.

Source grammar references:
[device layout inventory](https://spicelib.readthedocs.io/en/latest/readme.html),
[unused slots and EN behavior](https://forum.qorvo.com/t/some-notes-about-10-06-2023-added-and-an-en-input-for-the-d-flop-to-alway-the-outputs-to-go-tristate/15649),
[AND pin-order example](https://forum.qorvo.com/t/how-to-see-the-implementation-of-a-symbol-if-we-do-not-have-any-schematic-description-on-how-that-symbol-was-implemented/17095),
and [RRopAmp instance parameters](https://forum.qorvo.com/t/rail-to-rail-output-opamp-a-device-rropamp-instance-param/17030).
The grammar-shaped regression cases are not vendor simulation traces.
### Explicit passive-network reference checks

Run the cross-solver example with the accepted prepared-solver executable
and a native ngspice executable:

```sh
cargo run -p ngspice-rs-preprocess --example qspice_passive_reference -- /path/to/spice-rs /path/to/ngspice
```

The example prepares the actual source decks, compares DC and AC terminal
solutions with independently written discrete circuits, verifies original
capacitor reporting and winding controlling-current identities, includes coupled
windings and exact zero-copy removal, and checks both transient solutions
against an analytic RC law. Temporary decks and rawfiles are scoped to
temporary directories. This is native electrical qualification only, not
QSPICE binary parity. Source `.noise` admission and source-specific startup conventions remain
unqualified. The separate vendor replay checks the prepared physical
networks at measured frequencies; it does not claim output-grid parity.
