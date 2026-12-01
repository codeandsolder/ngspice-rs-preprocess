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
can execute their AC-only analysis. Negative-capacitor-multiplicity noise,
unknown NOISY setters and explicit storage IC are not claimed as qualified
by this fixture.

The `quality-*` cases additionally exercise ordered Q and Qser, explicit
opposite losses, infeasible requested Q, signed/zero nominal storage,
configured GMIN versus finite/zero LFT, temperature and multiplicity. A
finite source resistance makes AC initialization consistent in these decks.
The attainable-Q transition is compared at mathematical equality;
source-parser floating-point rounding can move that transition by a few ULP.
