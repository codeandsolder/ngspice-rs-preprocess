# Native prepared compact-model contract

This dependency-free crate owns the shared Rust model/engine interface.
An artifact holds immutable model-specific data and its validated descriptor;
the circuit engine binds coordinates and owns Newton iteration, numerical
integration, limiting, accepted/rejected trial state and matrix assembly.

## ABI version 9

The producer supplies a stable content fingerprint and an ordered descriptor.
Every coordinate declares its physical domain and terminal/hidden binding.
Electrical coordinates use volts, static amperes and stored coulombs;
thermal coordinates use temperature rises in kelvin above a shared circuit reference, watts and joules; internal
coordinates have family-defined physical meanings.

Each kernel implements the generalized residual

```text
F(x) + dQ(x)/dt = 0
G = dF/dx
C = dQ/dx
```

The engine adds the affine Newton right-hand side and integrates stored
quantities with its own accepted history. DC uses F and G; linearized AC
uses G + j*omega*C for memoryless small-signal laws. Dispersive families
implement the optional `ac::AcKernel` frequency-domain contract; it fills
validated real and imaginary admittance matrices at equilibrium, with angular
frequency in rad/s. Neither the AC matrix nor its imaginary part is a
time-domain storage law. `Artifact::evaluate_ac` and
`PreparedTile::evaluate_lane_ac` share identity, shape, finite-output,
conservation and reference-invariance checks. Kernel evaluation is stateless. A failed trial must not
be consumed. A new candidate is prepared independently; a structural slot
cannot change without constructing a new artifact and rebinding topology.
Source-level parameter parsing is not part of this interface.

- `Artifact<K>` validates and owns the descriptor and kernel. Individual
  `Prepared<K>` objects belong to that exact artifact, even when two
  fingerprints happen to agree.
- `PointBuffer` and `batch::BatchOutput` retain caller-owned output storage.
  `batch::PreparedTile` owns contiguous, homogeneous prepared lanes.
  The default traversal can be replaced by a generated or SIMD kernel.
  No allocation is required on a successful numerical path.
- At candidate boundaries, `PreparedTile::stage_replacements` takes
  an exact artifact reference and changed lane recipes. It checks all
  ordinals, prepares only the changed lanes, and returns an exclusive
  transaction. Commit installs the prepared values in the existing
  contiguous storage. Dropping a transaction aborts without changing the
  tile. Stage disjoint tiles before committing any of them when the engine
  changes several tiles together. A failed preparation must not publish a
  partial candidate; structural edits still need a new artifact.
- `PreparedTile::from_prepared` transfers already prepared standalone
  instances into the tile without invoking physical preparation again.
  Scalar and noise evaluation of grouped instances use `evaluate_lane`
  and `evaluate_lane_noise` on that same tile, with the same validation as
  standalone evaluation. The trial equivalents `linearize_lane_trial` and
  `check_lane_trial_convergence` use that lane's current prepared data,
  including after a committed selective replacement. No lane handle can outlive its tile or be
  retained across a replacement; ordinals are local to the owning tile.
- Static residual and Jacobian are mandatory. Charge/flux and noise can be
  computed, explicitly zero, or unavailable; unavailable is never
  interpreted as zero. Outputs are reset to missing sentinels and validated.
  KCL and charge conservation apply only to electrical rows. Electrical
  reference invariance applies to all equations. Conservation checks scale
  before summing to prevent overflowing near the floating-point range limit.
- `noise::Source` is a nonnegative spectral density with a borrowed complex
  injection vector expressed in model-local row ordinals. All terms of one
  source are coherent; distinct sources are independent. The consumer
  owns adjoint transfer, global row binding and frequency integration.
  Discard partial sink results if noise evaluation fails.

Use the existing pinned nightly and managed build cache:

```sh
cargo test --locked -p model-kernel-api -p model-kernel-vdmos
cargo test --locked -p model-kernel-vdmos --test ngspice47 -- --ignored
```

The VDMOS and SIMetrix level-1 diode artifacts implement this contract.
Their circuit-coupled engine integration is a separate task. This is a native Rust source-level
contract, not a stable dynamic-library ABI.

ABI 4 adds explicit family trial capabilities. See [prepared trial policy](../../docs/prepared-trial-policy.md) for engine integration, numerical units, and failure/acceptance semantics.

ABI 5 adds explicit physical Taylor capability, normalized coefficient-major
F/Q/G/C arrays, and direct evaluation of existing prepared tile lanes. See
[prepared Taylor evaluation](../../docs/prepared-taylor.md) for the numerical
contract and supported constitutive kernels.

ABI 6 extends the physical Taylor output with bounded executed constitutive
guards. The producer selects and reports the same physical branch; the
consumer owns event localization. See [prepared Taylor contract](../../docs/prepared-taylor.md).

ABI 8 requires the static physical contributions alongside the assembled
residual. The immutable descriptor enumerates the incidence of every
contribution. A branch contributes equal and opposite quantities to its
endpoint rows; an owned term contributes to a single non-electrical
equation. Consumers bind both endpoints before accumulating a scale so
that aliased endpoints cancel exactly. The point reports every evaluated
contribution and the physical absolute-tolerance mapping for every row.
Neither a net residual nor a Jacobian times a coordinate is a substitute
for the individual terms. Scalar and batch buffers are sized from the
descriptor, and the same finite, completeness, conservation and domain
checks apply to both. The numerical tolerance policy remains with the
consumer. Taylor coefficients retain the separate series contract.

ABI 9 binds independent static, storage and optional explicit AC derivative
patterns to the immutable residual layout. Each pattern declares the union
of physically possible nonzeros across the artifact's admitted candidates.
A fully occupied pattern uses the dense encoding without storing coordinates.
Sparse patterns store unique row-major coordinates, with direct ordinal
access to values. Structural zeros are absent from the arrays; a numerical
zero is not evidence that a coordinate is structurally absent.

A consumer binds each declared derivative coordinate to its global stamp
once, preserving the distinction between G and C, and between their union
and an explicit frequency-dependent admittance. Scalar, lane-major batch,
coefficient-major Taylor, and trial samples use the declared slot order.
The Taylor buffer is constructed from the descriptor. Dense native
producer workspaces explicitly declare their dimensions. No implicit
expansion of sparse buffers is supplied by the prepared interface.

The artifact still validates every stored derivative for completeness and
finiteness, and checks column KCL/storage conservation and row reference
invariance using groups bound at artifact construction. Scaled summation
preserves the dense conservation criterion for extreme magnitudes.
