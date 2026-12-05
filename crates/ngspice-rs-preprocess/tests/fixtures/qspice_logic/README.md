# Independent QSPICE gate terminal data

Observed QSPICE64 build 2026-11-29 output and supply currents with both
outputs driven by independent voltage sources. The first 159 cases
exercise all 32 input words for AND, OR and XOR, unassigned slots,
strict threshold comparisons, output strengths and initial conditions.
Additional cases vary aliases, missing/default values, supply span
and configured off conductance. Unassigned input slots are denoted
by underscores, not zero volts. Source current signs follow the
external forced terminal voltage sources. Only accepted finite cases
are included; unsupported/invalid settings retain explicit diagnostics.

The independent transient table retains every one of the 2,373 raw
accepted samples with both rail conductances positive across seven
nonzero-ramp experiments (separate rise/fall times and delays, unequal
resistances, supply shifts and ZMULT 0.1–10). Fraction is derived from
the ratio of the two forced terminal current observations; the independent
total conductance qualifies the material law without assuming the event
solver's time grid. Source timing and interruption belong to the consumer.

The AC table retains all 64 observations (eight cases, four independently
excited terminal columns, two frequencies). Both outputs and both
supplies are retained, including the disconnected and capacitive networks.
The noise table retains all 84 native output and input-referred PSD
observations; the latter is compared only where excitation transfer is
nonzero. Capacitance leakage is deterministic and noiseless, while both
physical rail branches (including the finite off network) are thermal.
Reference build and terminal-current sign convention are as above.
