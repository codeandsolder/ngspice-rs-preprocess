# PSpice BSIM3 source selection

The standalone PSpice physical projection and the SIMetrix model mapping
are distinct source contracts.

The Cadence PSpice Reference Guide (product 16.6, October 2012,
pp. 227, 233–234, 270) identifies LEVEL=6 as BSIM3 v2.0 and
LEVEL=7 as BSIM3 v3.2, but the explicit note on p. 234 states
that VERSION=3.2 must be supplied to select v3.2; otherwise v3.1
is used. Reference [8] names the original Berkeley BSIM3v3.2 manual.
The older [reference manual](https://rincon-mora.gatech.edu/spice/pspice.pdf)
identifies level 7 as v3.1. The source default is not v3.2.4.

The ngspice 47 PSpice compatibility pass (inpcompat.c, pspice_compat,
revision fa6c2a236507fd440c671de237cad4f49a4e6b68) rewrites both levels
to native LEVEL=8 with an inserted VERSION=3.2.4. This is a compatibility
approximation, not a Cadence implementation. Level 6 is rejected
instead of silently substituting the newer family. Level 7 with omitted
VERSION or explicit 3.1 is rejected pending producer issue #119.
The documented explicit 3.2 selector maps to the native v3.2 artifact
for candidate qualification; the exact Cadence patch implementation
still needs numerical verification. Existing explicit 3.24 and 3.2.4
project to their corresponding native v3.2.4 artifact. Other selectors
remain unqualified (3.20, 3.21, 3.22, 3.23 and dotted equivalents).
Missing VERSION is distinct from a valueless or ambiguous assignment.

[SIMetrix's own version selector](https://help.simetrix.co.uk/8.0/simetrix/mergedProjects/simulator_reference/topics/simref_analogdevicereference_bsim3mosfets.htm)
documents grouping older v3.2 patch selectors into v3.2.4 and choosing
v3.3 when omitted. That grouping is not a Cadence source contract.
PSpice BSIM3 declarations use the physical projection rather than the
SIMetrix model table, including in mixed-language graphs.

## Native diagnostic

Run the independent diagnostic using the installed ngspice 47 binary:

```sh
cargo run --locked -p model-normalize-ngspice --example pspice_bsim3_witness -- diagnose /usr/bin/ngspice
```

It evaluates 5 native reference selectors and 26 compatibility-mode
cases with a single explicitly parameterized device. Four actual
temperature setup events (27, 77, 77, 27 °C) yield the following drain
depletion capacitance histories (fF):

| Native comparison group | 27 | 77 | 77 again | 27 again |
|---|---:|---:|---:|---:|
| 3.2 / 3.2.2 | 22.8601199 | 24.4066332 | 26.0845788 | 26.0845788 |
| 3.2.3 / 3.2.4 / 3.3 | 22.8601199 | 24.4066332 | 24.4066332 | 22.8601199 |

For both compatibility levels, explicit 3.2, 3.20, 3.21, 3.22, 3.2.0,
3.2.1, 3.2.2 and 3.3 match the first group in this diagnostic; omitted,
3.23, 3.24, 3.2.3 and 3.2.4 match the second. The explicit 3.3 case
illustrates the interaction of injected and original version tokens,
not a valid Cadence revision selection.

The diagnostic cannot distinguish the individual releases within either
group. Exact native artifacts and larger DC, AC, noise, charge and
transient reference fixtures are documented in
[BSIM3 v3.2 release qualification](bsim3-v32-qualification.md).
Independent Cadence execution or a precise source-version specification
is still required before widening admission. A native compatibility
match alone cannot establish that source contract.

## Candidate electrical projection and vendor test acquisition

The preprocessor integration test
`bsim3_projection_preserves_distinct_native_dc_ac_and_transient`
compares independently authored native cards with the emitted electrical
cards: three source selector spellings, both polarities, 27 and 77 °C,
two geometries, and DC, complex AC and transient terminal currents
(36 analysis combinations). This proves the selected native projection,
not equivalence to the proprietary PSpice engine.

Generate small vendor-compatible decks without ngspice control commands:

```sh
cargo run --locked -p model-normalize-ngspice --example pspice_bsim3_witness -- generate /external/research/directory
```

The generated manifest contains 56 minimal selector admission cases
(both source levels, 14 spellings including omission, both polarities),
224 AC cases and 28 transient cases. Preserve diagnostics and printed
terminal currents from the vendor executable before making selector
qualification decisions. AC probes excite each terminal separately at
two drawn geometries. The source temperature sweep is 27 and 77 °C.

## Independent PSpice Lite 17.2 evidence

The checked-in fixture
`crates/model-normalize-ngspice/tests/fixtures/pspice-bsim3/lite-17.2.json`
contains the printed numerical tables and diagnostic outcomes from the
independently authored decks run with Cadence PSpice Lite 17.2.0
(March 2016), NUMDGT=8. It contains 92 cases: 68 successful simulations,
24 license-restricted cases, 1,816 complete sample rows and 6,816
terminal-current scalar measurements before exact table deduplication
(22 unique complete table sets). Current signs are those of the terminal
voltage sources.

The original PSpice printout paginates wide requests. Each AC temperature
has four pages, with three, one, three and one current columns; each
transient temperature has two pages with three and one columns. Capture
assembles these pages by exact printed coordinates, without interpolation,
rounding, or inferred currents. The complete AC columns are real and
imaginary currents at D, G, S and B; transient includes all four terminal
currents. DC contains the three explicitly requested terminal currents
(D, S and B). A prior incomplete capture dropped single-vector pages;
re-capture from the original reports restored 792 scalar values and
preserved every previously captured numerical string.

All 14 tested level-6 version spellings (including omission) give identical
printed DC curves within each polarity. Level 7 with omitted VERSION and
explicit 3.1 gives identical complete DC, complex AC and transient tables
across all 20 matched case pairs. The vendor also prints the 3.1 version
and ORPSIM-15454 older-model selection information. Every remaining
level-7 selector triggers ORPSIM-15669 (the licensed edition is required
for BSIM3.2). This confirms the older model selection but does not
distinguish newer patch implementations. A printed VERSION field or a
common license diagnostic is not evidence of an exact physical release.
The v3.1 tables are useful for #119.

Capture the results after generating the independent deck manifest with
the tool above and running those decks in distinct directories named by
deck stem. Each run retains the executed `probe.cir`, vendor
`probe.out` and `run.log`. For the 92-case Lite subset:

```sh
cargo run --locked -p model-normalize-ngspice --example pspice_bsim3_witness -- capture /external/research/directory/manifest.json /external/runs /external/fixture.json lite-17.2
```

The `complete` capture mode requires all generated witness cases using
the same reference simulator version, rather than silently skipping
missing results. Capture verifies the actual deck against the authored
deck, the report title and echoed circuit, runner version and completion
or failure diagnostics. It preserves SHA-256 hashes of the executed
deck, original report, runner log and complete canonical tables.
Each print page must contain the entire requested coordinate grid (or a
consecutive subset across repeated headers). The eight-digit decimal
or its binary32-printed representation is accepted for the known grid;
pages must agree exactly with each other. Missing, duplicate, nonfinite,
malformed or unexpected data, and partial numerical results accompanied
by a simulation error, fail capture.

The Rust archive test regenerates all 308 authored decks and checks the
92 captured case identities and executed-deck hashes against that inventory.
It also verifies every table hash, complete printed sample grid, numeric
lexeme, finite value and older-selector equivalence group.
The Rust witness-tool parser regression tests exercise paginated data and
negative cases without requiring a vendor executable.

```sh
cargo test --locked -p model-normalize-ngspice --example pspice_bsim3_witness --test pspice_bsim3_evidence
```
