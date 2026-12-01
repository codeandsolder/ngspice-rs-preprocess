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
