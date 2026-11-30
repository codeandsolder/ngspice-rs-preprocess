# BSIM4 exact-release physical preparation

This work uses the ngspice 47 reference checkout at
`059066b532f7073fccf4173ef269309eafdc7f0c`. The reference directories are
`bsim4v5` (4.5.0), `bsim4v6` (the registered 4.6.4 implementation, with
subsequent upstream corrections), and `bsim4v7` (4.7.0).
These are separate physical revisions, not aliases of 4.8.3.

## Size stage

`Bsim4SizeModel::prepare` evaluates the shared Lnew/Wnew, independent DC
and CV corrections, and junction width laws from all three temperature
routines. Omitted CV coefficients inherit the corresponding DC coefficient;
an omitted DWJ inherits the DWC offset before the common width correction.
Widths are per finger at this stage, and source lithography scaling precedes
it. Nonpositive effective dimensions are errors, never silently clamped.
The exact revision supplies its set of L/W/P-binned field identities
(133, 143, and 155 respectively), and `Bsim4BinCoordinates::evaluate`
uses a shared coefficient law. Model defaults and dependent thermal
coefficients are separate preparation stages.

The fixture generator compiles the original pinned C arithmetic for these
stages into a temporary standalone witness. Regenerate with:

```sh
uv run --no-project python crates/model-compact-intrinsic/tools/generate_bsim4_size.py /path/to/ngspice
```

All 1,724 coefficient values and 96 geometry/coordinate values are compared.
Near a cancelled bin coefficient, the roundoff bound uses the absolute sum
of its four contributions. No simulator C source is retained in the fixtures.
This stage alone is not an executable compact-model artifact.
