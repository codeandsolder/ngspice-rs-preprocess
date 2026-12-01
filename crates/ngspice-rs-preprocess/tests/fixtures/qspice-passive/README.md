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
with measured power densities at common frequencies. An optional third
CLI argument selects a nonempty case-name prefix (no matches is an error);
without it, all independent and measured cases run. Failed measured cases
are all reported before a nonzero exit, allowing targeted residual replay. This is a physical
network check, not an assertion of QSPICE `.noise` grammar, output name,
analysis-grid endpoint or noise-integration equivalence.

The fixtures span explicit parasitic placement, configured-gmin and LFT
precedence, zero/very large LFT, positive/zero/negative nominal inductance,
zero and fractional multiplicity, temperature, ordered coefficient
setters and noise suppression. The separate bias-resistance fixture includes
nonzero DC drive directly across a physically ideal winding, with a finite
aggregate bias resistance selected by configured GMIN. Zero-GMIN inconsistent
ideal loops are not accepted as physical reference results. The two-point linear AC grid is also outside the physical replay because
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

`winding-bias-signed-loss.json` contains 234 cases across OP/AC/noise and
coupled transient histories, including nonzero DC drive with an otherwise
ideal winding, configured GMIN from 1e-18 through 1e-3, positive/negative
nonzero series losses, explicit IC, fractional multiplicity and signed
nominal storage. Coupled windings and nonlinear I(L)^2 control distinguish
actual finite bias from skipping initialization or adding physical ESR.
Signed explicit resistance and derived conductance use their electrical
sign and thermal PSD magnitude. The 64 thermal cases vary both loss signs,
storage sign, M=.5/2, and instance temperature -40/77 Celsius, and agree
with independent Johnson-noise equations to 9.2e-16 relative. Coupled
OP/AC/transient/UIC results also match independent two-state RL solutions.
Transient samples retain non-UIC initial points and positive physical times,
not synthetic UIC startup output. Negative configured GMIN is outside the
native solver's admitted option domain; singular vendor output is excluded.
