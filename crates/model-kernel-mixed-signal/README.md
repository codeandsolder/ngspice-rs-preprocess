# Mixed-signal electrical material

Source-neutral numerical laws. The circuit consumer binds terminal identities,
tracks accepted/trial events and storage, and selects analysis-specific policies.
No source grammar, event timing defaults, global solver tolerances, or circuit
unknown indices belong in this crate.

## Resistive ladder

`R2rLadder::reduce` reduces a terminated binary R-2R ladder (1–64 bits) to
three conductances `reference_output`, `return_output`, and `reference_return`.
Every branch current flows from the first named terminal to the second:
`i = g * (v_first - v_second)`. The reduction preserves terminal currents,
reference loading and total branch power, including signed unit resistance.

`R2rLadder::disconnected` accepts the explicit off-shunt and isolation
conductances. It reduces signed finite settings where the internal system
and elimination products are representable. Zero scalar pivots in signed
chains are eliminated in adjacent nonsingular 2-by-2 blocks. No arbitrary
conductance floor or damping is applied.

`thermal_noise` is for equilibrium passive networks in which every reduced
conductance is dissipative at the same temperature. For a disconnected ladder
with noiseless off shunts, instead use `disconnected_with_thermal_noise`:
this reduces the physical terminating, series and isolation resistor noise
in linear time using reciprocal terminal excitations and weighted adjoint
back-substitution. Its covariance is in reference/output entering-current
coordinates; the return current is their negative sum. Multiply the
covariance by `4 * k * T` for the one-sided PSD matrix. Signed active elements
are deterministic material settings, not passive thermal generators.

## Complementary output driver

`ComplementaryDriver::new` takes resistance, positive command crossover width,
positive rail-compliance width, and independent rail leakage conductance.
`evaluate(command, source_drop, sink_drop, powered)` returns each rail branch
current and exact local derivatives. Command is desired minus actual output;
source drop is positive rail minus output, sink drop is output minus negative
rail. The sink branch uses the opposite command. Net delivered current is
source minus sink. In the unpowered state only rail leakage remains.

`small_signal(..., Linearization)` returns tangent coefficients without a
nonlinear current. `Linearization::EXACT` selects the exact derivatives; an
alternate analysis may explicitly clamp the command gain where compliance is
negative and scale the rail-compliance derivative. An alternate tangent never
enters the nonlinear evaluator. Signed resistance and leakage are supported
for deterministic active-material models.

## Qualification

Independent authored terminal-forcing observations (see `tests/fixtures`) cover
288 driven-code cases, 26 disconnected cases, 532 driver DC cases and 40
small-signal cases. The tests also compare reduced currents, total power and
thermal covariance against independently assembled resistor networks, check
analytic derivative and endpoint behavior, and exercise signed pivots and
extreme representable conductance/voltage ratios. Source-specific selection of
parameters and analysis policies remains the consumer's responsibility.
