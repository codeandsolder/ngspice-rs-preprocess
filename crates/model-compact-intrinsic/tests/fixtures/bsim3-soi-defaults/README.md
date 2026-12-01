# Independent BSIM3SOI model preparation

The reference is ngspice 47 source revision
`fa6c2a236507fd440c671de237cad4f49a4e6b68`. Compile the standalone
`tools/bsim3_soi_setup_oracle.c` against the original family headers, parameter
table, model setter, setup, and model readback routines. The harness creates
one zero-initialized native model with no device instances and calls the
unmodified setup. Unexpected node or matrix allocation aborts. It reports
binary64 values with 17 significant digits, before size binning/temperature
preparation. No upstream implementation is included in the harness.

For each pair `(55, fd)`, `(56, dd)`, `(57, pd)`, build with a configured
ngspice include directory and the source directory `d` for that family:

```sh
sccache cc -std=gnu11 -O2 -ffp-contract=off -ffunction-sections \
  -fdata-sections -Wl,--gc-sections -DSOI_LEVEL="$level" \
  -I "$configured_include" -I "$source/src/include" -I "$d" \
  tools/bsim3_soi_setup_oracle.c \
  "$d/b3soi$family.c" "$d/b3soi${family}mpar.c" \
  "$d/b3soi${family}set.c" "$d/b3soi${family}mask.c" \
  -lm -o "$build/setup-$level"
```

Input consists of `name value` lines on stdin (SI model-card values; TNOM
in Celsius), with circuit nominal temperature 300.15 K. The four input
sets are the empty card, `pmos 1` + `mobmod 3`, explicit overlap and
implicit overlap/doping, specified exactly in the Rust integration test.
Each family was independently executed for all four input sets; FD and DD
outputs were byte-identical and are stored once. This does not imply the
physical FD and DD constitutive equations are identical.

The native FD/DD model readback returns the base `dvbd0/1` for the six
length/width/cross-term variants, although setup sets those six distinct
fields to 1. The oracle reads their actual stored values, which are used by
the upstream binning equations. It also reads registered fields missing
from `mAsk` (`xj` for all families and `agidl/bgidl/ngidl` for FD/DD), and
separately outputs the internal diffusion temperature exponent. FD/DD
`xdif` is an alias of `xbjt` on the model card; internal `xdif` remains 2.
PD exposes a separate `xdif`, defaulting to `xbjt`. The advertised PD
`ddmod` selector has no native setter and is rejected. Eight readback-only
zero-initialized fields without setup defaults remain unprepared, not zero
coefficients. The Rust test checks exact coverage of all prepared numeric
slots, all deferred fields and the separately stored exponent.
