# LTspice BSIM3 source selectors

Synthetic independent LTspice 24.0.12 Windows batch-mode OP witnesses. Each row
is a four-terminal MOS transistor with source and bulk grounded, drain at 1 V
and gate at 1.2 V (reverse all voltages for PMOS), L=1u, W=10u, TOX=10n,
VTH0=0.5 (-0.5 for PMOS), U0=400 and NCH=1e17. The selector column is the
verbatim model-card field sequence; `drain_current_a` is `Id(M1)` from the
ASCII RAW file. A rejected simulation has no RAW file. The warning outcome
records the simulator's unrecognized-version diagnostic, not numerical failure.
The `other` outcome selects a non-BSIM3 model.
