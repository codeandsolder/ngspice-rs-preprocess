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

`nqs-ac.tsv` contains both polarities and all four combinations of NQSMOD
and ACNQSMOD with default CAPMOD and XPART at 27°C. The bias is
D/G/S/B = [1, 1.2, 0, -0.2] V (negated for PMOS), L=1u, W=10u,
TOX=10n, |VTH0|=0.5, U0=400, NCH=1e17. Gate drive AC 1,
.ac dec 1 1Meg 100Gig; four signed voltage-source currents as complex pairs.

`nqs-poles.tsv`: independent pole extraction from the real gate admittance
at 1 GHz and 10 GHz. For a single relaxation pole with real response
A(w) = K w²/(r²+w²), solve r²=(A2-A1)/(A1/w1²-A2/w2²).
Same bias as above, NQSMOD=1 ACNQSMOD=0, 27°C. Both polarities,
L=0.5/1/2 µm, W=2/10 µm, ELM=0/1/5/10. No fit parameters from Rust.

`nqs-transient-t1.tsv` / `nqs-transient-t2.tsv`: 16 independent
LTspice 24.0.12 NQSMOD=1 trajectories, both ACNQSMOD selections,
both polarities, CAPMOD/XPART/temperature tuples (3,0.5,27),
(2,0,-40), (1,1,125), (0,0.5,85). L=1u, W=10u, same model as
the gate AC witnesses. PWL terminal voltages start at [0.85,0.9,0,-0.3] V
and end at [1.15,1.5,0,-0.1] V at 1 ns (PMOS negates all voltages).
Trapezoid, maxstep 0.5/0.25 ps, reltol=1e-7, abstol=1e-13, vntol=1e-9,
uncompressed ASCII raw. Nine interpolated samples from 100 to 900 ps,
all four signed supply currents. Test integrates the artifact's affine
deficit equation from zero equilibrium state, with no simulator integrator.

## Full NQS AC matrix

`nqs-ac-matrix.tsv`: both polarities, all four NQSMOD/ACNQSMOD combinations,
four terminal excitations, and six frequencies from 1 MHz to 100 GHz.
CAPMOD/XPART/temperature tuples match the NQS transient witnesses. Same
synthetic model and reverse-body-bias point as the gate-only AC fixture.
`nqs-derivatives-h1.tsv` and `nqs-derivatives-h2.tsv` are independent
physical static conductance and charge gradients at those exact operating
points, obtained using the earlier paired-ramp and five-point protocol.
Both resolutions are checked for convergence. At CAPMOD 0 and 3, the
vendor raw body/source charge gradient differs from the physical gradient.
The correction is the measured physical gradient minus the raw QS stamp.
The relaxation rate and partition are independently extracted from the
1 GHz and 10 GHz transient-NQS-only gate-drive real response; the
gradient correction is propagated through that measured single-pole
transfer function. The ACNQS imaginary drain/source body-column sign
defect is corrected by voltage-reference invariance using the other
three measured columns; all other gauge sums and current sums are checked
unchanged. This tests the complete physical matrix rather than reproducing
the vendor's inconsistent derivative stamps. The error budget includes
the observed convergence spread of the measured charge gradients times
angular frequency. The original uncorrected gate-response test remains.

## Model parameter admission

`model-fields.tsv` enumerates 426 native numeric model setters plus LMLT
and VTO, with a value chosen from the ordinary seed model or a valid
nominal default. Each is tested in a separate active LTspice 24.0.12
NMOS model (same reverse-body-bias seed, 27°C, OP). 412 setters are
accepted; 16 emit the unrecognized-parameter/ignored diagnostic.
TOXM=10n is used instead of the invalid initial zero probe.
Admission does not establish that each accepted setter affects every
analysis. Known ignored setters retain source diagnostics and do not
enter physical preparation.
