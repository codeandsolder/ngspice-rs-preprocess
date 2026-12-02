# DAC occurrence material reference witnesses

Independently authored decks executed using QSPICE64 build 2026-11-29
12:14:05. These fixtures contain terminal currents or spectra only, with
source stimulus metadata. No vendor implementation is included.

The 91 initial-code/UVLO rows use RDAC=1000 unless overridden, configured
GMIN=1e-5, a 4 V analog reference, forced 1 V output, eleven 0 V bits and
a 5 V MSB. Each row has its own rail voltages, optional positive rail and
attributes. The deck hashes retain original identities. The 37 flag-boundary
rows use the same material and forced voltages, with the low-bit voltage
equal to the negative rail. The 34 omitted-supply rows remove the positive
rail source entirely and vary the low-bit voltage or threshold. Eight noise
rows use the 2048 code, 1 kohm ladder and load, 10 ohm buffer and 4 V AC
reference; the first spectrum sample is at 10 Hz. Negative/zero EN and IN
produce exactly the baseline spectrum, whereas positive amplitudes add
independent noise.

Explicit IC rounds to the nearest signed integer, with ties away from
zero. Exactly -1 selects the disconnected ladder, while other values
select the low 12 bits of the converted integer. Out-of-range signed
32-bit conversions yield code zero in the measured reference. IC overrides
both UVLO and TWOS during initialization. TWOS is enabled for values
strictly greater than 0.5; LSB for absolute value at least 0.5.
An absent or zero RDAC is nonrepresentable; a bare RDAC leaves any
previous assignment unchanged.

Three retained reference rows (IC-boundaries case 77, flag-boundaries
cases 21 and 22) expose an unrelated-circuit dependence: with an omitted
positive supply, zero negative supply and a disconnected zero-volt
source, the vendor changes the UVLO equality or the strict bit threshold.
Removing only the unrelated source restores the normal half-scale word;
adding it at either end of the deck or with a resistor restores the
artifact. The native contract gives omitted inputs and supply zero
electrical potential, with strict data comparison and inclusive UVLO.
The affected rows are explicitly identified in the tests rather than
silently discarded or passed with a larger tolerance. All ordinary
terminal-current comparisons use 5e-17 A absolute error.
