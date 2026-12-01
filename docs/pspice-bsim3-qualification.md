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
uv run --no-project python .github/scripts/pspice_bsim3_selector_probe.py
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
uv run --no-project python .github/scripts/generate_pspice_bsim3_witnesses.py /external/research/directory
```

The generated manifest contains 56 minimal selector admission cases
(both source levels, 14 spellings including omission, both polarities),
224 AC cases and 28 transient cases. Preserve diagnostics and printed
terminal currents from the vendor executable before making selector
qualification decisions. AC probes excite each terminal separately at
two drawn geometries. The source temperature sweep is 27 and 77 °C.

## Independent PSpice Lite 17.2 evidence

The checked-in fixture `crates/model-normalize-ngspice/tests/fixtures/pspice-bsim3/lite-17.2.json`
contains the printed numerical tables and diagnostic outcomes from the
independently authored decks run with Cadence PSpice Lite 17.2.0
(March 2016), NUMDGT=8. It contains 92 cases: 68 successful simulations,
24 license-restricted cases, 1,816 complete numerical sample rows before
exact table deduplication and 22 unique table sets. Current signs are those of the
terminal voltage sources.

All 14 tested level-6 version spellings (including omission) give identical
printed DC curves within each polarity. Level 7 with omitted VERSION and
explicit 3.1 gives identical DC, complex AC and transient tables across
all 18 matched case pairs (plus the two paired DC sweeps).
Every remaining level-7 selector triggers ORPSIM-15669 (the licensed
edition is required for BSIM3.2). This confirms the older model selection
but does not distinguish newer patch implementations. In particular,
a printed VERSION field or a common license diagnostic is not evidence
of an exact physical release. The v3.1 tables are useful for #119.

Capture the results after running the generated decks in distinct
directories named by deck stem. Each directory must retain the exact executed
deck as `probe.cir`, the simulator output as `probe.out`, and the runner
transcript as `run.log`:

```sh
uv run --no-project python .github/scripts/capture_pspice_bsim3_witnesses.py /external/research/directory/manifest.json /external/runs /external/fixture.json --capture lite-17.2
```

The parser reconstructs complete paginated columns on their exact printed
sample grids, preserves numeric strings and temperature, and requires
the executed deck and echoed circuit to match the authored source. It
binds each run to the deck, output and runner SHA-256 and rejects incomplete,
duplicate or reordered samples and partial output with errors.
The checked-in fixture is independently regenerated from raw reports
by both Python and Rust acquisition tooling, with identical data.
The CI regression regenerates the 308 authored decks, verifies every
stored case and table hash, complete finite numerical grids and all
older-selector equality groups. Run it without any vendor executable:

```sh
uv run --no-project python -B .github/scripts/test_pspice_bsim3_capture.py
```
