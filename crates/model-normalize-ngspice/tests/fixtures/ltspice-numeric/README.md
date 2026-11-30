# LTspice 24.0.12 numeric conversion witnesses

Synthetic independent operating-point measurements. Expected columns are
binary64 bit patterns in hexadecimal, not decimal values parsed by the
implementation under test. Circuit probes reconstruct an exact binary64
reference with integer arithmetic and powers of two, and measure the residual.

- `exponents.tsv`: every integral decimal power from -323 to 308.
- `scale-holdout.tsv`: a range of mantissas, including subnormal and very large
  results, to distinguish the order of large-exponent multiplication.
- `location.tsv`: long significands with shifted decimal points and compensating
  exponents, distinguishing integer and fractional accumulation.
- `holdout.tsv`: randomized significands, exponents, and engineering suffixes.
- `phase.tsv`: comparisons of bare source, behavioral expression and parameter
  substitution. The direct decoder is qualified against the behavioral column.
- `static.tsv`: residuals in static parameter expressions and substituted values.
  The substitution column is retained separately because it is not the direct
  decoder's contract.

No numerical tolerance is applied to the direct conversion witnesses.

`nested-groups.cir` and `nested-groups.tsv` record LTspice operating-point
results for nested substitutions, dynamic macro calls, unused formal
arguments and intrinsic conditional branches. The voltage column is the
rounded ASCII measurement; the outer phase is inferred from the amplified
residual. The producer regression explicitly selects the measured outer
phase and supplies a zero-valued probe; actual occurrence selection is
qualified in the solver.
