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
