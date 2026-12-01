# Prepared physical derivative structure (ABI 9)

A prepared artifact owns one immutable physical equation layout and separate
canonical derivative patterns for static current G, stored charge C, and
optional explicit AC admittance Y. Numerical values are stored in the
pattern's row-major slot order. Fully occupied squares use an implicit dense
encoding; absent sparse coordinates are exact structural zeros at every
admitted bias, temperature, candidate parameter value and analysis mode.

## Producer and consumer binding

- Construct patterns from physical branch and controlled-equation
  dependencies after topology reduction. Do not infer support from a sampled
  numerical matrix. A structural parameter change requires a new artifact.
- Bind branch slots or a compact physical coordinate map at artifact
  construction. Scalar, batch and Taylor producers write directly into
  pattern-sized output arrays. The constitutive law may retain small intrinsic
  derivative arrays; it must not allocate an outer dense numerical matrix.
- The explicit AC pattern can differ from the union of G and C, for example
  when a frequency-specific law eliminates an NQS state and pins its diagonal.
  Ordinary small signal assembly binds the union of G and C; an explicit
  complex response binds Y instead. `Pattern::union` merges G/C in canonical
  row-major order, preserving both independent slot ordinals without
  allocating. Never assume equal G/C/Y strides.
- Solver setup must bind actual physical slots to finalized MNA handles,
  preserving aliases, ground elimination, electrical/thermal/internal row
  roles and deterministic accumulation. Coefficients and tile lanes retain
  their respective independent pattern strides. The consumer must not
  expand sparse buffers into a local dense square.
- Shape, completeness, finite values, electrical current and charge
  conservation, and electrical gauge invariance are checked at the shared
  ABI boundary. Conservation groups are prebound by physical equation kind;
  temperature and internal coordinates are not electrical gauge columns.
  An omitted derivative has no numerical output slot. Producers must
  reject unexpected nonzero contributions to absent coordinates.

The two-terminal Fowler–Nordheim device legitimately has complete 2×2
physical support; a dense representation is appropriate. Series and
controlled-state variants of the other supported prepared families use
their actual physical structural patterns.

## Qualification

The ignored `prepared_kernel_profile` integration test measures reusable
scalar and 32-lane tile evaluation, validation, and paired dense/sparse
reset and validation on identical physical points. Dense expansion is used
only in this independent benchmark and reference tests. The reported byte
counts are numerical G+C buffer footprints, not measured DRAM bandwidth.
Linux scheduler thread CPU time is used where available to exclude
descheduling. These measurements do not establish full-circuit speedups;
the consumer migration must separately qualify MNA nonzeros, fill,
factorization and end-to-end throughput.

See [prepared Taylor evaluation](prepared-taylor.md) and
[prepared trial policy](prepared-trial-policy.md) for coefficient and
nonlinear solver contracts.
