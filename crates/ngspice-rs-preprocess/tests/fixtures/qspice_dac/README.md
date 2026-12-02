# DAC occurrence material reference witnesses

Independently authored decks executed using QSPICE64 build 2026-11-29
12:14:05. These fixtures contain terminal currents or spectra only, with
source stimulus metadata. No vendor implementation is included.

The 91 initial-code/UVLO rows use RDAC=1000 unless overridden, configured
GMIN=1e-5, a 4 V analog reference, forced 1 V output, eleven 0 V bits and
a 5 V MSB. Each row has its own rail voltages, optional positive rail and
attributes. The deck hashes retain original identities. The 37 flag-boundary
rows use the same material and forced voltages, with the low-bit voltage
equal to the negative rail. The 35 omitted-supply rows remove the positive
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

The controlled zero-span comparison uses the following measured deck hashes
and currents (voltage-source orientation):

| Deck | SHA-256 | Output current (A) | Reference current (A) |
| --- | --- | ---: | ---: |
| No unrelated source | `6e74308b34aac407c3a9312691761841853f8017bc3de12d4aae13b0bc8da058` | 0.001 | -0.0015 |
| Isolated source first | `ef92f8e9294be4c5cd8d03532f1555c2adc284a707aa8e2d841d2e41d89dd9d5` | -1.099206859828904e-5 | 0 |
| Isolated source last | `928e252fa6546914caeea3e67de66be9c277c846fd12c37d2031b7ba17a89879` | -1.099206859828904e-5 | 0 |
| Isolated source with resistor | `957e7e86162bb37f73948ef7feb966b2ce66ca3ef0c53bcfc19964f851991139` | -1.099206859828904e-5 | 0 |

The unperturbed zero-span row is included in `omitted-supply.jsonl` and
compared at the ordinary current tolerance.
