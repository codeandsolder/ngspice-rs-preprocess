# LTspice diode source dispatch

Every LTspice `.model ... D` declaration is emitted with the family marker
`ltspice_diode`. This replaces the previous ideal-only marker. The model
name, instance references, ordered parameter setters, source expressions,
continuation mapping, and lexical scope are retained. Native SPICE input
does not receive this rewrite.

The marker describes the source dialect, not a physical constitutive law.
Independent LTspice 24.0.12 AC witnesses show that the last resolved LEVEL
setter selects a Fowler–Nordheim diode for LEVEL in [1.5, 2.5), regardless
of the presence of the ideal-family selectors Ron, Roff, Vfwd, Vrev, Rrev.
Outside that interval the base family is selected by those selectors.
A single local model with LEVEL={sel} instantiated with sel=1,2,3 selects
ideal/Fowler–Nordheim/ideal respectively when Ron is present. At 2 V and
1 kHz, the measured terminal admittance is 0.500000000000001 S for the
ideal family (Ron=2, Roff=100, Vfwd=1), or
2.0058998418824741e-14 + j21.696674529336967 S for the default FN family.
Duplicate LEVEL setters in opposite order select different families.

Consequently, parsing a literal LEVEL or recognizing ideal selectors during
normalization is insufficient. The consumer must resolve the actual model
occurrence, then dispatch to its physical family and validate its setters.
Limit/epsilon-only cards likewise retain their source setters; normalization
does not assert that their ordinary-diode electrical semantics are supported.

The solver pins the producer revision and changes its family parser and
dispatch together with [solver #258](https://github.com/codeandsolder/ngspice-rs-fast/issues/258).
This marker is not a native ngspice model name, nor a compatibility alias.

## Dynamic semiconductor recovery

After LEVEL and ideal-family selection, the semiconductor source binder
selects active VP recovery only when VP and TT are positive and the
occurrence is enabled. It retains the same explicit source family marker;
the bound artifact descriptor selects the actual immutable equation
topology. Zero transit time, nonpositive VP and disabled occurrences do
not allocate recovery coordinates.

The two independent hidden current coordinates r and z satisfy the
following physical residual/storage pairs:

- Core: F = r - I(v), Q = -Qj(v), where v = Va - Vc - Rr.
- Filter: F = z - r, Q = VP*TT*z.
- Electrical terminals: I = r + (z-r)/area, equal and opposite; the
  core's diffusion transit time is (1+VP)*TT.

An independent sidewall resistance retains its own electrical branch.
Core resistance uses nominal RS times the signed series count divided by
area and multiplicity, with a 1 micro-ohm nominal substitution for
nonpositive RS. Positive smaller values remain distinct. The active
sidewall GMIN floor is in terminal volts and does not contribute diffusion
storage. Its independent resistance retains the qualified temperature
scaling; a nonpositive resulting resistance is rejected. Signed negative
resistance noise remains unavailable. Source-specific thermal noise
injects coherently into the electrical terminals and core equation;
shot and flicker are injected at the appropriate physical branch.

OP starts at the steady physical state. The independently measured UIC
right limit has zero intrinsic storage and zero filtered current, with
the core current set by the applied terminal step and series resistance.
The circuit solver owns initialization and integration; the producer
returns only constitutive residuals, storage, and exact Jacobians.

Independent LTspice 24.0.12 qualification covers 864 complex admittance
samples in 216 signed-geometry/temperature/sidewall configurations, 1,275
component-noise comparisons and 1,204 nonlinear transient samples in
eight operating-point/UIC ramps. The independent test integrator uses
the public F/Q/J ABI, not production solver internals. Exact final
circuit integration and pin admission are tracked in
[solver #357](https://github.com/codeandsolder/ngspice-rs-fast/issues/357).
