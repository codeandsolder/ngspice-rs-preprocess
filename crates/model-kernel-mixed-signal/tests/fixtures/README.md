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

## Complementary amplifier

The amplifier DC fixture contains 7,426 measured rail-current rows:
all 24 randomized terminal-forcing holdout sweeps (seed 960167), all 35
edge holdouts, and every tenth point including both endpoints of 35
dense current-knee sweeps (1,001 points each). The AC fixture contains
160 forced-terminal bases without dynamic input/output components;
both rail currents were constant across each measured frequency sweep.
The source is QSPICE64 build 2026-11-29, independently authored
MULTGMAMP decks. Numerical reference currents are the binary raw
observations, sign-oriented to source/sink; every retained raw value
was checked against the original measurement summary. The command,
drops, crossover, leakage and branch limits are independently resolved
physical coordinates, not fitted current values. Missing limit fields
are marked with a dash. Dynamic input/output networks are outside this
static material fixture.

The affine fixtures contain 734 DC rows and 72 AC bases with independent
selection and affine command coordinates. Their AC bases perturb the
selector tangent, not the affine-corrected nonlinear response.
The boundary fixture contains 78 AC bases immediately around or exactly
at zero crossover, zero command, and hard-limit equality. Two additional
source probes with subnormal command tokens were omitted because the
source parser did not preserve those binary64 commands. The input fixture
contains 1,604 DC observations spanning upper and lower rail-relative
rational limiting and hard-clamp material. All retained observations were
checked against the numerical reference outputs.
