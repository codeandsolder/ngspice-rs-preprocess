# PSpice BSIM3 source selection

The standalone PSpice physical projection and the SIMetrix model mapping
are distinct source contracts.

The Cadence PSpice Reference Guide (product 10.5, July 2005, pp. 219,
224–228, [reference](https://studylib.net/doc/18584791/pspice-a-d-reference-guide))
identifies LEVEL=6 as BSIM3 v2.0 and LEVEL=7 as BSIM3 v3.2. The older
[reference manual](https://rincon-mora.gatech.edu/spice/pspice.pdf)
identifies level 7 as v3.1, so a product release matters. Neither reference
establishes exact v3.2 patch-version selector semantics for every spelling.

The ngspice 47 PSpice compatibility pass (inpcompat.c, pspice_compat,
revision fa6c2a236507fd440c671de237cad4f49a4e6b68) rewrites both levels
to native LEVEL=8 with an inserted VERSION=3.2.4. This is a compatibility
approximation, not a Cadence implementation. Level 6 is therefore rejected
instead of silently substituting the newer family. The existing level-7
projection retains its established native v3.2.4 target for omitted VERSION
and the exact spellings 3.24 and 3.2.4. Other selectors remain unqualified
and are rejected, including 3.2, 3.20, 3.21, 3.22, 3.23 and their dotted
equivalents. Missing VERSION is distinct from a valueless or ambiguous
explicit assignment. No claim is made that the existing default matches
every Cadence release.

[SIMetrix's own version selector](https://help.simetrix.co.uk/8.0/simetrix/mergedProjects/simulator_reference/topics/simref_analogdevicereference_bsim3mosfets.htm)
documents grouping older v3.2 patch selectors into v3.2.4 and choosing
v3.3 when omitted. That grouping is not a Cadence source contract.
PSpice BSIM3 declarations use the physical projection rather than the
SIMetrix model table, including in mixed-language graphs.

## Native diagnostic

Run the independent diagnostic using the installed ngspice 47 binary:

```sh
uv run --no-project python crates/model-normalize-ngspice/tools/pspice_bsim3_selector_probe.py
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
