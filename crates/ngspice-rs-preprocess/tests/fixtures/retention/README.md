# Source retention terminal references

## Aliased subcircuit ports

`aliased-pins.net` is an independently authored synthetic circuit measured
with SIMetrix 9.40d at 27 °C. Both instances have their first two ports
connected to the same external 2 V node, but the first port supplies 2 mA
and the second supplies 1 mA. The return carries −3 mA per instance.
The explicit `pinnames:` form and the default one-based ordinal form
identify the same physical port positions. `KeepNone` with explicit
`.KEEP` selections retains the requested currents.

`aliased-pins.expected.tsv` contains all five printed transient instants and
all seven selected current vectors in amperes. Every measurement agrees
with the independent resistor-law and Kirchhoff-current calculation.

The input SHA-256 is
`9592831b9807aa4070d19a456a166da55de299163428f819852c058f02c8f98e`.
The original completed listing SHA-256 is
`5dbc2e9c826bb4dcb728765d6678de9a7c5eace8c48b0a1acf13b0ca5cef8770`.
The tab-separated fixture preserves the printed numerical values and names.

Reference: [SIMetrix simulator output names](https://help.simetrix.co.uk/8.3/simetrix/simulator_reference/topics/runningthesimulator_simulatoroutput.htm).
