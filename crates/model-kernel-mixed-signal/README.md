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

The symmetric voltage-command configuration takes resistance, crossover in
volts, a common compliance width and leakage. The current-command
configuration (`from_current_command`) instead takes a nonnegative crossover
half-width in amperes and independent `RailMaterial` values: positive
compliance voltage, deterministic leakage, explicit passive noise
conductance and an optional `CurrentLimit`. The current limit takes a
nonnegative maximum L and knee width w in amperes, with w <= L. Below
L-w the current follows the command. Above it the amplitude is
L-w+w*(x-(L-w))/(w+x-(L-w)), with zero w selecting a hard limit and zero L
disabling the active branch. Within crossover (-c,c) the active amplitude
is (e+c)*limited(e+c)/(4*c); outside it the corresponding positive
branch is evaluated directly. A zero crossover has both branches inactive
at zero command; the hard current limit uses its unsaturated-side tangent
at its boundary. No
artificial smoothing width is introduced.

`evaluate(command, source_drop, sink_drop, powered)` returns each rail
branch current and exact local derivatives. Source drop is positive rail
minus output, sink drop is output minus negative rail; the sink uses the
negated command. Net delivered current is source minus sink. In the
unpowered state only deterministic rail leakage remains.

`evaluate_affine(selector, affine, ...)` separates branch selection from
an affine command correction: I = leak*drop + F*A(selector) +
max(F,0)*A'(selector)*(affine-selector), where F is rail compliance.
Its partial derivatives include the analytic curvature of the selected
amplitude. At constitutive discontinuities the selected interval determines
the one-sided derivative. `from_pole_command` represents an explicitly
asymmetric dead interval and a distinct pole law x/(1-x/P) for 0<x<P;
it does not substitute a saturating limiter for a singular pole.

`small_signal(..., Linearization)` returns tangent coefficients without a
nonlinear current. `Linearization::EXACT` selects the exact ordinary-command
derivatives; an alternate analysis may explicitly clamp the command gain
where compliance is negative and scale the rail-compliance derivative.
For affine commands the alternate tangent is taken at the selector, not
the affine-corrected amplitude. An alternate tangent never enters the
nonlinear evaluator. Signed resistance and leakage are supported for
deterministic active-material models.

The thermal conductance is independently selected for each rail; multiply
`thermal_noise()` coefficients by 4*k*T for one-sided current PSD.
Each noise source returns to its own rail. Active gain, noiseless leakage
and signed deterministic material do not imply equilibrium resistor noise.

## Input shaping

`InputShaper` composes optional upper and lower rail-relative limits in
that order. Each boundary is its rail voltage plus a signed offset, and
the knee width is nonnegative. Beyond the boundary the excursion x is
reduced to w*x/(w+x); zero width is a hard clamp. The response includes
exact partial derivatives with respect to the input and both rails.

## Qualification

Independent authored terminal-forcing observations (see `tests/fixtures`) cover
288 driven-code cases, 26 disconnected cases, 532 driver DC cases and 40
small-signal cases. Amplifier fixtures add 7,426 ordinary DC rows, 734
affine-command DC rows, 310 small-signal bases and 1,604 input-shaping
observations. The tests also compare reduced currents, total power and
thermal covariance against independently assembled resistor networks, check
analytic derivative and endpoint behavior, and exercise signed pivots and
extreme representable conductance/voltage ratios. Source-specific selection of
parameters and analysis policies remains the consumer's responsibility.
