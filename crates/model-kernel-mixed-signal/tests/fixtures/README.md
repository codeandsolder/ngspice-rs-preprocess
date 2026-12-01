# Independent mixed-signal electrical material fixtures

QSPICE64 build 2026-11-29, independently authored terminal forcing decks.
These are observed numerical values, not vendor implementation code. The
ladder samples are seeded holdouts from four full 4096-code sweeps. The
disconnected cases vary finite off conductance and termination. Driver DC
samples include supply and reference voltages on either side of the rails,
loads represented by forced output voltage, and the smooth crossover region.
Driver AC cases are independent basis perturbations across all four external
terminals at two frequencies. The measured alternate tangent is explicit;
it does not replace the exact nonlinear derivative.
