# LTspice independent-source data resources

PWL data can be declared with inline coordinate groups or `FILE=path` (quote
paths containing spaces). A sequence may combine both, without resetting
the previous time when reading a subsequent group. For example:

```spice
Vdrive out 0 PWL TIME_SCALE_FACTOR=2 VALUE_SCALE_FACTOR=3 FILE="wave data.txt" (+1u 0)
```

Data paths are resolved relative to the simulation root, not to the location
of an included source card. This distinction was verified with conflicting
same-named sample files at the root and include directory in LTspice 24.0.12.
The source session captures each canonical resource once. Circuit text and
raw data share that original snapshot, but the optional circuit transformation
does not run on the data view. Both original and transformed retained bytes
are charged to the request's admitted-byte budget, and each resource reference
consumes a source visit.

The file grammar accepts numeric coordinate pairs delimited by whitespace,
commas or parentheses, including multiple pairs per line and engineering
suffixes (including percent). A leading plus on a time field denotes a
relative coordinate. Semicolon and asterisk terminate the coordinate stream;
they do not start a comment whose following lines resume the sequence.
Incomplete pairs and nonnumeric data are diagnostic. LTspice 24.0.12 rejects
a UTF-8 BOM, headers, NaN and out-of-order time coordinates. A duplicate
time uses the same averaging law as inline PWL.

The normalizer retains the original device, explicit DC bias and occurrence
scope. It lowers closed data to a self-contained native waveform when exactly
representable; otherwise it emits mandatory prepared waveform metadata.
Relative time accumulation, parameter-dependent scales and inline expressions
are bound together with the existing PWL contract. The file is not reopened
during simulation. Native provenance contains a `source_graph.data_sources`
entry for each reference, with canonical data path and circuit source origin.

Structured repeat and trigger declarations require typed execution;
the native placeholder is not an executable equivalent.

## Analysis-dependent EXP timing

LTspice 24.0.12 synthetic voltage and current source tests distinguish omitted
rise delay from explicit zero and establish an integration cap dependent
time scale, delta = maximum transient step / 1000:

| Maximum step | Default time constant |
|---:|---:|
| 1 ns | 1 ps |
| 10 ns | 10 ps |
| 20 ns | 20 ps |
| 100 ns | 100 ps |

With no explicit integration cap, the bound LTspice transient policy sets
the maximum step to Tstop/1024; the plotting interval is irrelevant.
Omitted rise delay is delta, explicit zero is zero, omitted or zero rise
and fall time constants use delta, and omitted or zero fall delay uses
rise delay + delta. Explicit signed delays remain independent transitions.
Negative time constants remain diagnostic pending qualification.

Occurrence binding produces a numeric deferred exponential law, with no
source-expression evaluation during simulation. The consumer calls
`ResolvedWaveform::bind_transient` with the actual analysis maximum step;
the resulting concrete exponential has an independently computed startup.
DC-only evaluation instead uses zero default timing, including the exact
zero-time-constant limit (a transition strictly after its delay). Explicit
DC bias remains independent of transient startup. For example, with a 20 ns
cap, EXP(1 3 -10p 0 1u 20n) has 1.786938680574733 V at time zero,
whereas its DC-only value is 3 V. With explicit DC 7, transient startup
is unchanged. Manifest v17 requires a consumer that understands deferred
timing; the placeholder source is not a valid transient substitute.


## Structured repeat programs

`REPEAT FOR count ... ENDREPEAT` and `REPEAT FOREVER ... ENDREPEAT`
are parsed as nested coordinate sections. Repeat counts and coordinate
expressions bind in the actual occurrence, and file-backed groups use the
same admitted snapshot and relative-time rules as inline groups. Finite
counts truncate toward zero and must be positive. The compiler shares each
repeated body; it never allocates a point list proportional to the repeat
count. The `PwlProgram` provides logical knot indexing, time lower-bound
queries, neighboring sided intervals and evaluation. Event queries are
fallible: invalid references or indistinguishable floating-point event times
are diagnosed rather than silently skipping a transition.

Repeat collisions differ from ordinary flat PWL averaging. Independent
LTspice 24.0.12 synthetic traces show that an open repeat frame retains its
logical start index before coalescing; nested closure translates that
frame's current suffix using its current predecessor, then coalesces
adjacent equal coordinates across the accumulated stream. A child sharing
its enclosing frame's logical start has a zero placement origin, including
when earlier duplicate coalescing has made the two indices equal. Cumulative
logical indices and a coalesced-prefix boundary limit normalization to the
changed suffix. The untranslated
copy preserves the first ordinate of each duplicate group, whereas the
original preserves the last; a coincident boundary at nonzero repeat
origin can materialize a second pass. This affects earlier coordinates
when nested closure changes outer logical indices. Unbounded sections
terminate following syntax, including the vendor's nested unbounded
boundary case where only the first two passes remain. Zero-duration
repeats and finite suffixes have separately measured behavior. See
`tests/fixtures/ltspice/repeat-witnesses.tsv`,
`repeat-random-witnesses.tsv` and `repeat-holdout-witnesses.tsv` in the
preprocessor crate: 56 targeted, 35 randomized and 57 holdout/minimized
independent reference decks, evaluated with both event sides at the
recorded sampling times. A separate nested count of 1e9 times 1000 represents
2,001,000,000,001 logical knots in fewer than 32 stored nodes.

The LTspice numeric decoder accumulates decimal digits with separate binary64
multiplication and addition, combines fractional and engineering exponents,
and reproduces the measured large-exponent multiplication order. In
particular, `0.3` and `0.1+0.2` both yield the binary64 value immediately
above correctly rounded decimal `0.3`. Inline and admitted FILE coordinates
use this same field conversion before exact chronology checking. Parameter
groups first evaluate in static scope, then undergo 15-significant-digit
decimal substitution and runtime conversion when binding the waveform.
The original-pass repeat collision retains its last ordinate, while flat
PWL averages the coincident ordinates. No approximate time tolerance is used.

Independent LTspice 24.0.12 probes also distinguish unsigned D exponents in
physical fields from D unit suffixes in expressions. The decoder rejects
nonfinite coefficients, preserves finite underflow, and retains exact
native binary64 spellings at the boundary. Prepared behavioral expressions retain both alternatives of a brace group
when its phase depends on occurrence-bound macro expansion or runtime
variable binding. The prepared scalar syntax is
`ltspice_phase_select(static_alternative,runtime_alternative)`. Its first
alternative contains the exact substitution operation. Its second
alternative retains lowered runtime constants and nested phase selections.
A scalar-only evaluator selects the first alternative lazily; a solver
must classify the expanded runtime alternative in the calling occurrence
(including discarded macro arguments and shadowed runtime symbols), select
one alternative, and reject a selected `ltspice_invalid_phase` marker.
These operations are special forms, not eager numeric functions.
Prepared runtime source leaves and runtime macro definitions use
`ltspice_runtime_value(number_or_name)` ([#151](https://github.com/codeandsolder/ngspice-rs-preprocess/issues/151)).
The scalar interpretation is identity. A behavioral consumer must retain
the exact lowered literal, resolve a formal's actual in its originating
lexical context, or apply the shared occurrence substitution to a
parameter name. Electrical probe operands are not marked. The marker is
per leaf rather than per deck or expanded expression, so native macro
definitions and arguments retain their own numeric policy. Ordinary
physical scalar fields keep their field grammar. None of these markers
is emitted for the portable ngspice target. Full occurrence-dependent
behavioral execution qualification remains tracked by
[#137](https://github.com/codeandsolder/ngspice-rs-preprocess/issues/137) and
[solver #349](https://github.com/codeandsolder/ngspice-rs-fast/issues/349).

## Runtime trigger control

`TRIGGER expression` and `TRIGGER=expression` wrap the prepared LTspice **voltage-source** PWL, repeated PWL, PULSE,
SINE and EXP forcing laws. Independent current sources instead ignore the
entire suffix beginning at TRIGGER, including malformed control expressions
and later DC/AC options; options preceding TRIGGER remain effective. This
source-kind distinction was independently measured across all five families
in LTspice 24.0.12 and is handled before consumer binding. Repeated voltage
TRIGGER clauses are accepted in lexical order before, after, or on both sides of the waveform declaration. The last valid clause
controls the clock: native PWL probes with TRIGGER 0 TRIGGER 1 run,
whereas TRIGGER 1 TRIGGER 0 remain at startup. Malformed or unresolved
earlier clauses are still errors, just as malformed final clauses are.

Each clause is emitted as a separate scoped function, participating in
ordinary expression, intrinsic and current-read normalization. Explicit
static substitutions (including static source functions) bind in the
occurrence parameter scope. Native LTspice does not expand source-defined
functions in the trigger runtime grammar, including calls with electrical
arguments inside braces. Runtime intrinsics and direct electrical references
remain available.
The prepared `TriggerControl` owns the ordered nonempty sequence rather
than an independently accessible active expression. Its `bind` method
requires the consumer to bind and validate every clause in the actual
occurrence, including electrical references, then returns only the final
bound expression. Superseded controls are neither evaluated nor used for
event localization. No artificial electrical devices are introduced.
Occurrence parameter binding resolves waveform coefficients independently.
The ordered-control and validation-only schema requires prepared manifest
version 21; no legacy singleton decoder is retained. The independent native reference
fixture `trigger-precedence.tsv` covers direct and occurrence-overridden
PWL, repeated PWL, SINE, PULSE and EXP, and braced static functions in
both local and global lexical scope. Measurements are at 0.5 s with
0.1 ms integration cap. Native errors were independently checked for
malformed expressions, unknown symbols and unknown functions in both
the first and last clause.

On a constant voltage source the ordered clauses require the same occurrence
validation, but never affect DC, AC or transient forcing. The
`WaveformSpec::LtspiceValidationOnly` declaration preserves the native source
and exposes `TriggerControl::validate` to validate all clauses without
selecting an active expression. It cannot resolve to a prepared forcing law
and creates no clock or event surfaces. Independent LTspice 24.0.12 probes
confirmed the constant 2 V result for both leading and interleaved DC fields
and unchanged AC options, as well as the static versus runtime macro
distinction.

A numerical control is enabled strictly when greater than 0.5. Initially
enabled sources start their local clock at zero; a disabled source holds
its right-sided time-zero forcing (including nonzero sine phase and
negative timing offsets). A falling transition resets the clock and a
later rising transition restarts it. This is neither pause/resume nor a
one-shot latch. A standalone DC analysis honors explicit source DC
independently of trigger state, whereas transient startup uses the bound
waveform's local time-zero value.

`Forcing::Triggered` carries a numeric inner waveform and its
`TriggerControl`. `TriggerClock::transition` is a pure, copyable state
transition: the solver supplies the localized transition time and the
control value on the selected side. A disabled clock returns no elapsed
time, so the solver holds the startup value with zero derivative and no
scheduled waveform events. A running clock supplies elapsed time; local
events translate by its origin. Rejected trials retain the previous
accepted clock. Threshold localization, nonlinear electrical control
binding, accepted-step history and rescheduling belong to the consumer.
In the vendor's sampled-clock implementation, decreasing the integration
cap from 0.1 s to 0.0001 s moves the inferred first restart origin from
1.007 s to 1.00505 s for a linear threshold crossing at 1.005 s.
This independently establishes the limiting physical event, rather than
requiring reproduction of the vendor's finite-step timing error.
