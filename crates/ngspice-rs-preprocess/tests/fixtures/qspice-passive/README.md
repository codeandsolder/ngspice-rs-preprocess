# Direct physical passive-network witnesses

Independently authored source circuits, executed using QSPICE64 build Nov 29
2026 12:14:05 (executable SHA-256
`dee1b5933286e33ca0276e6206326645e7f71295696dd962969c10b350c6de2d`). Each
JSON entry preserves the original circuit text and the selected observed
real/imaginary samples from QSPICE ASCII raw output. No vendor code or raw
installation files are included. To reproduce a witness, write its `deck`
field to a circuit file, then run `QSPICE64.exe -ASCII deck.cir -r result.qraw
-o result.log` and compare the selected vectors.

The accompanying `qspice_passive_reference` example prepares the actual
source circuits and simulates the resulting native physical networks. It
compares OP/DC/AC voltage and driving-source current. For noise, the
source analysis card is replaced by an explicit native noise request after
preparation, and native amplitude densities are squared for comparison
with measured power densities at common frequencies. This is a physical
network check, not an assertion of QSPICE `.noise` grammar, output name,
analysis-grid endpoint or noise-integration equivalence.

The fixtures span explicit parasitic placement, configured-gmin and LFT
precedence, zero/very large LFT, positive/zero/negative nominal inductance,
zero and fractional multiplicity, temperature, ordered coefficient
setters and noise suppression. Circuits with a nonzero DC ideal voltage
source directly across a zero-series-resistance inductor are outside this
replay: the native DC operating point is inconsistent even though QSPICE
can execute their AC-only analysis. The two-point linear AC grid is also outside the physical replay because
QSPICE returns both endpoints and the native ngspice grid returns only the
start. The same startup circuits were measured again on three-point grids.

The `quality-*` cases additionally exercise ordered Q and Qser, explicit
opposite losses, infeasible requested Q, signed/zero nominal storage,
configured GMIN versus finite/zero LFT, temperature and multiplicity. A
finite source resistance makes AC initialization consistent in these decks.
The attainable-Q transition is compared at mathematical equality;
source-parser floating-point rounding can move that transition by a few ULP.

`startup-static.json` contains 192 OP/DC/AC/noise witnesses of explicit
signed or zero IC, both storage families, M 1/2, Rs 0/17 ohm and Rp 0/113
ohm. `startup-transient.json` contains 96 independently measured refined
transient witnesses at a maximum 1 ns step, RELTOL 1e-8, ABSTOL 1e-12 and
VNTOL 1e-10. Non-UIC compares the initial algebraic point directly (1e-10
absolute), and physical-time samples are interpolated between native
accepted steps (2e-7 absolute V/A). UIC samples start near 100 ns: the
vendor's synthetic time-zero observation differs from native UIC output
and is not part of this physical trajectory qualification. The full vendor
runs also establish exact UIC storage history and finite-bias non-UIC
history via the analytic RC/RL solutions. `multiplicity-noisy.json`
qualifies removal of nonpositive capacitor copies and zero winding copies,
and NOISY being ignored even in combination with NOISELESS. Negative
winding multiplicity is an error, not a signed winding or removed copy.
