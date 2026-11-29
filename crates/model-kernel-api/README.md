# Native prepared compact-model contract

This dependency-free crate owns the shared Rust model/engine interface.
An artifact holds immutable model-specific data and its validated descriptor;
the circuit engine binds coordinates and owns Newton iteration, numerical
integration, limiting, accepted/rejected trial state and matrix assembly.

## ABI version 7

The producer supplies a stable content fingerprint and an ordered descriptor.
Every coordinate declares its physical domain and terminal/hidden binding.
Electrical coordinates use volts, static amperes and stored coulombs;
thermal coordinates use absolute kelvin, watts and joules; internal
coordinates have family-defined physical meanings.

Each kernel implements the generalized residual

```text
F(x) + dQ(x)/dt = 0
G = dF/dx
C = dQ/dx
```

The engine adds the affine Newton right-hand side and integrates stored
quantities with its own accepted history. DC uses F and G; linearized AC
uses G + j*omega*C. Kernel evaluation is stateless. A failed trial must not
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

ABI 5 introduced physical Taylor capability, normalized coefficient-major
F/Q/G/C arrays, and direct evaluation of existing prepared tile lanes. See
[prepared Taylor evaluation](../../docs/prepared-taylor.md) for the numerical
contract and supported constitutive kernels.

ABI 6 extends the physical Taylor output with bounded executed constitutive
guards. The producer selects and reports the same physical branch; the
consumer owns event localization. See [prepared Taylor contract](../../docs/prepared-taylor.md).


ABI 7 binds independent static and storage Jacobian structures to every
artifact. A structure is explicitly dense or a strictly increasing list
of unique row/column coordinates. Declare the union of possible nonzero
derivatives over all allowed candidates, modes, and physical germs; a
numerically zero sample is not structural evidence. A packed buffer has
exactly one value per declared coordinate, with no dense shadow. Every
Taylor coefficient and batch lane uses the same structure and slot order.
Consumers can iterate the ordered union through the bound output layout;
each coordinate carries its independent static and storage slot (if
present), without requiring a second map or dense numerical shadow.

Allocate point, batch, and Taylor output from `artifact.layout().shape()`.
The immutable layout exposes `conductance()` and `capacitance()` matrix
layouts. Bind solver stamps by iterating `entries()` once; use `slot()`
for structural lookup outside the numerical hot path. Residual and charge
vectors remain in coordinate order. Trial convergence samples carry the
same packed static Jacobian, not an independent dense representation.

The layout precompiles electrical conservation and reference-invariance
groups, including mixed-domain columns and rows. Validation checks
every declared value of an available physical quantity and rejects nonfinite, incomplete, unbalanced, or
nonzero declared-zero outputs. A kernel that forms derivatives in temporary
physical coordinates must reject unexpected nonzero derivatives outside its
bound structure instead of silently dropping them.

An unavailable storage law is not a zero storage law: an artifact may declare
an empty capacitance pattern, but its charge capability still prohibits
storage-dependent analyses. BSIM3 static-only artifacts use this contract.
Typed observations (`ObservedKernel`) are produced by the same evaluation and
validated using exactly the same identity, input, and packed output checks as
ordinary F/Q/J evaluation.
