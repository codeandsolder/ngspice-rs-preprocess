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

Structured repeat and trigger semantics require separate typed preparation;
these forms are not silently reduced to an ordinary flat PWL.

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
