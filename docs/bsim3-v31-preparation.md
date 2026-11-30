# BSIM3 v3.1 preparation

The native level 8/49 source dispatch selects `bsim3v1` when the first
VERSION token has the 3.1 prefix. The selected family is independent of
the numeric VERSION setter retained by the model. The same native
constitutive revision serves the prefix family; it does not select one
of the v3.2 release modes or v3.3. The prepared v3.1 model is separately
typed and cannot be passed to the v3.3 physical setup.

Model-only preparation shares typed model fields and common defaults
with the later Berkeley core, including alias identity, the native
doping conversions, Celsius TNOM setter and overlap-default equations.
The v3.1 catalog gates every observable field. CAPMOD defaults to 2,
VERSION defaults to numeric 3.1, and the original NQSMOD integer is
retained (no v3.3 selector reset). The model-only rules were independently
checked against 1,456 full-precision ngspice 47 model asks.

The pre-check size preparation resolves drawn dimensions, multiplier,
independent area/perimeter values and squares. HDIF is significant by
its given bit: explicit zero still supplies the perimeter default
2W + 4HDIF, and explicit AD/AS/PD/PS override their individual defaults.
DC and C–V geometry share the same L/W correction terms; the C–V
intercepts DLC and DWC can differ from LINT and WINT. Inverse dimensions
and reciprocal area follow BINUNIT. Binned UA1/UB1/UC1 adjust mobility
temperature coefficients, unlike the unbinned coefficients used by
v3.3. The bulk-charge factor uses DC effective length, not C–V length.
The shared binning polynomial and thermal coefficient equations retain
these revision choices. See the independent native C size fixture and
reproduction instructions in
`crates/model-compact-intrinsic/tests/fixtures/bsim3v31/README.md`.

SizePreparation explicitly represents the stage *before* native model
checks and subsequent threshold derivation. It is not a prepared
constitutive kernel. Complete model temperature state, native checks,
threshold, channel, charge, junction, noise, NQS, and common artifact
qualification remain required before executable v3.1 admission.
