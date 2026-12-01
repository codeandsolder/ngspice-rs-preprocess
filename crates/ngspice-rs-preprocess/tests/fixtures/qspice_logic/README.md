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
