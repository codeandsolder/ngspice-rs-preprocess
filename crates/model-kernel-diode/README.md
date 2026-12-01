# Prepared SIMetrix level-1 diode kernel

This crate implements independently measured SIMetrix Elements 9.40d level-1
diode physics. It is not a replacement for the ngspice diode dialect.
Source preparation identifies this kernel with the explicit model family
`simetrix_diode_level1`, also used by its artifact descriptor. The
shared `SOURCE_PARAMETERS` vocabulary drives positional source parsing
and numeric model compilation, so a marked declaration cannot silently
select ordinary native diode physics.

`compile_simetrix` accepts normalized numeric source parameters, validates
their domain, and returns an immutable model. `bind` resolves instance
temperature, area, multiplicity and gmin once. `evaluate` returns signed
intrinsic current, charge and their exact bias derivatives. The circuit
solver owns series resistance topology, Newton iteration history and
integration. `noise_density` returns independent local current PSDs for
shot, flicker and positive-series-resistance thermal noise. No per-bias
allocation or source parameter lookup is required.

## Measured physical laws

* Historical constants: k = 1.3806226e-23 J/K, q = 1.6021918e-19 C.
* Temperature-adjusted saturation, transport high-injection knee,
  depletion-dependent recombination, additive reverse avalanche terms.
* Depletion capacitance below FC: C0(1-v/VJ)^(-M), with a continuous
  linear capacitance extension above FC. Charge is its analytic integral,
  including the exact M=1 logarithmic limit.
* Diffusion charge = TT times total physical intrinsic current (including
  avalanche and recombination, excluding gmin).
* Shot PSD = 2q|I|, including gmin. Flicker PSD =
  M KF max(|I|/M, 1e-38)^AF / f, where M is instance multiplicity.
  Series resistor PSD = 4kT/RS_effective; the circuit applies the
  appropriate complex transfer functions to each independent source.
* Effective series resistance includes temperature and area/multiplicity.
  Signed resistance is retained for electrical analysis; noise of a
  negative resistance is explicitly unsupported pending characterization.

Other diode levels, unrecognized source parameters and nonrepresentable
results are rejected rather than silently approximated. This is a
physical kernel; circuit integration remains solver-owned.

The `artifact` module implements `model-kernel-api` ABI version 4.
It binds fixed terminal/series-resistor topology and independent numeric
instance candidates, evaluates conservative current/charge residuals
and both exact Jacobians, and emits each independent noise source at its
actual physical terminals. A change in series-branch presence requires
a new artifact; no hidden coordinate is silently shorted.

## Validation

    cargo test -p model-kernel-diode --all-targets
    cargo clippy -p model-kernel-diode --all-targets -- -D warnings

Checked-in TSVs contain measured values, not generated expectations:

* 504 DC currents, 80 AC magnitudes and 80 AC phases, authored witnesses.
* 12,420 transient current samples (36 configurations at -30, 27, 95 C).
  Only exact ramp slope discontinuities are excluded. Five decks with
  trapezoidal integration ringing were remeasured using Gear, not looser
  acceptance tolerances.
* 20 temperature precedence and alias witnesses.
* 525 branch-resolved noise spectral amplitudes (36 configurations, seven
  frequencies), gate 0.5 ppm relative, including gmin-only and zero bias.
* Independent derivative, continuity, extreme-bias, batch and domain tests.

The optional manufacturer holdout contains 72 load-line currents and
voltages (144 observations), including all 18 previously failing cases:

    cargo run -p model-kernel-diode --example replay -- /path/to/diode-load-holdout.tsv

Maximum manufacturer errors in the external holdout: 48.05 pV and 38.89 pA.
The holdout is optional and not distributed; the checked-in tests use
independently authored numerical witnesses. Fixture hashes are recorded
in tests/fixtures/SHA256SUMS.

The prepared ABI 4 diode also declares cold-start, logarithmic trial limiting and additional static convergence hooks; see [trial policy](../../docs/prepared-trial-policy.md). The caller owns all accepted history and integration.

## LTspice semiconductor dynamic recovery

The `ltspice_semiconductor_diode` artifact selects a separate conservative
current-coordinate DAE when VP > 0 and TT > 0. The source-neutral ABI exposes
two hidden internal equations, their stored quantities and both Jacobians;
it does not emulate recovery by changing an ordinary memoryless diode's
capacitance. Noise sources retain their physical correlation and injection
locations. The independently measured AC, noise and nonlinear transient
reference data are documented in
[the LTspice witness directory](tests/fixtures/ltspice/README.md) and
[the source dispatch contract](../../docs/ltspice-diode-dispatch.md).
