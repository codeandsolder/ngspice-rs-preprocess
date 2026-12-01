# LTspice 24.0.12 BSIM3 independent terminal references

Synthetic model and occurrence cards from LTspice 24.0.12 Windows, batch mode
`-b -ascii`. Each case in cases.tsv specifies label, polarity, temperature
(Celsius), D/G/S/B source voltages, ordered instance fields and model fields.
All terminal voltages are applied by ideal grounded voltage sources. In each
physics.tsv row the case suffix selects OP or unit AC excitation at one of
d/g/s/b. Frequency sweeps are .ac dec 1 1k 1g. The four recorded quantities
are currents **into the voltage sources**, with complex values in real,imag
form. OP has zero frequency. Source and bulk are independently voltage-biased.
The series cases have per-device resistance RSH*NRD and RSH*NRS and M=2.
Geometry cases exercise the accepted but inactive XL and XW source fields.
No reference is derived from the Rust implementation.

## Physical derivative witnesses

`derivatives-h1.tsv` and `derivatives-h2.tsv` contain case, driven terminal
index (D/G/S/B), four conductance entries in siemens, four capacitance entries
in farads. Independent LTspice 24.0.12 simulations use five-point DC sweeps
with steps 100 µV and 50 µV. The conductance columns are central five-point
derivatives of current into the device. At the body-clamp join, a one-sided
five-point derivative selects the forward physical branch; for the source
column the step direction is reversed so it selects the same body branch.

Charge derivatives come from independently simulated positive and negative
linear voltage ramps across the same interval, at 1e8 V/s, using half-ramp
initial dwell, Gear integration, maximum timestep one eight-hundredth of
the ramp duration, reltol=1e-10, abstol=1e-17 and vntol=1e-12. Subtract the
two current vectors at the same voltage and divide by twice the signed
voltage slope. At the clamp, extrapolate the first two interior slopes to
zero offset. The two resolutions establish numerical convergence. For the
series cases the physical derivative measurements disable NRD/NRS after
reconstructing the intrinsic DC voltages from the separately recorded
external OP current and the known series resistances; the test reinserts
those exact resistors. This avoids treating the erroneous raw vendor AC
body-clamp or charge stamp as a physical constitutive derivative.
