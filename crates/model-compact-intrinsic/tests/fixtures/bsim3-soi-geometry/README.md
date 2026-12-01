# Native BSIM3SOI occurrence geometry and raw size binning

Reference: ngspice 47 source revision
`fa6c2a236507fd440c671de237cad4f49a4e6b68` (public ngspice fork).
Reproduce from a configured reference with the managed compiler cache:

```sh
uv run --no-project python tools/capture_bsim3_soi_geometry.py \
    /path/to/ngspice /path/to/configured/src/include \
    /path/to/build/bsim3-soi-oracle tests/fixtures/bsim3-soi-geometry
```

The driver invokes original native model/instance setters and setup. The capture
script inserts only print statements and an early return immediately after the
original native `Added for binning - END` marker. The original source is not
modified; instrumented copies and compiled binaries reside in the specified
build directory. Native geometry and every length/width/cross-term bin are
observed before temperature-dependent mutations, model-checking clamps and body
coefficient derivation. No equations are copied into the oracle. The harness
stubs matrix and node allocation; it does not solve a circuit. Each run contains
exactly one occurrence, avoiding reuse of native size-cache entries with
incomplete layout keys.

Each fixture contains typed source model (`m`) and instance (`i`) scalar input
rows, a `---` separator, and full-precision tab-separated native results.
The default, layout and dense metre/micrometre cases cover both bin units,
noninteger geometry exponents, asymmetric dimensional reductions, explicit and
inherited thermal inputs, instance layout, FD/DD shared versus PD-specific CV
corrections, and distinct L/W/P perturbations to **every** binning coefficient.
The dense perturbation magnitudes are calculated from the native baseline so
that large doping coefficients also change detectably. The two native FD/DD
implementations were executed independently and produced byte-identical
fixtures, stored once. The PD fixture has 124 outputs per case, FD/DD 101 each;
all 1,304 comparisons are tested with a 2e-15 relative and zero absolute
numerical tolerance. Raw bins for absent K1/K2/VSDFB/VSDTH begin with the
native zero-initialized base, not an assertion that the final physical
coefficients are zero. Five-component IC presence is tested separately.
