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

## Finite transient current witnesses

`transient-t1.tsv` and `transient-t2.tsv` contain case, time, four
voltage-source currents (A), four independently differentiated current slopes
(A/s). All four voltages are PWL ramps: centered on the case DC bias, total
swing [0.2, 0.3, -0.1, 0.1] V for NMOS and the negation for PMOS, starting at
100 ps and ending at 1.1 ns. Samples at 250, 400, 550, 700 and 850 ps.
Current slopes are five-point centered derivatives using 2 ps offsets.
Most cases use Gear integration, maximum timestep 0.25/0.125 ps and
reltol=1e-9, abstol=1e-16, vntol=1e-11. The high-series-resistance cases
instead use trapezoidal integration, 0.5/0.25 ps maximum timestep,
reltol=1e-5, abstol=1e-10, vntol=1e-7; the tight Gear configuration drove
the vendor into millions of tiny steps before the ramp began. Convergence
is checked across both reference resolutions. Series node voltages and
rates are reconstructed by Ohm's law from the independently measured
external currents. The Rust test checks conductive current plus physical
charge derivative times voltage rate against every external terminal and
zero residual at each hidden series node.
