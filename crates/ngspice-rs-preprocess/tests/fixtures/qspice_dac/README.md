# DAC terminal-current qualification

Independently authored decks executed using QSPICE64 build 2026-11-29 12:14:05.
No vendor implementation is included. Each driven reference case independently
forces the analog reference, return and output voltages and records entering
terminal currents. The 288 rows are a fixed seeded sample plus binary endpoint
cases from four full 4096-code sweeps. Their different voltages, unit
resistances, termination and encoding flags intentionally distinguish reference
loading from an ideal controlled voltage source.

The off table includes the measured power-down conductance across ten decades
of configured gmin, both terminations, different input words, encoding and
initialization selections. IC=-1 produces the same disconnected network as
undervoltage. Absolute source terminal current values are retained.
