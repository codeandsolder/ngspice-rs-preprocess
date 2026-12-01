# BSIM3SOI ambient-temperature preparation

Reference: ngspice 47 source revision
`fa6c2a236507fd440c671de237cad4f49a4e6b68`.

The shared occurrence driver links the native model and instance setters,
setup, temperature and model-check routines without modifying any equations.
It observes original model/size/instance fields after the complete ambient
temperature pass. Only one occurrence is used per run, so native size-cache
keys cannot alias unlike layouts. The fixture header records ambient kelvin,
then the original scalar card assignments in source units. After the separator
are full-precision field values.

Reproduce from a configured reference tree using the managed compiler cache:

```sh
uv run --no-project python tools/capture_bsim3_soi_temperature.py \
    /path/to/ngspice /path/to/configured/src/include \
    /path/to/build/bsim3-soi-temperature tests/fixtures/bsim3-soi-temperature
```

The independent FD and DD executions must produce identical observations.
The shared fixtures contain 86 observations per case; PD has 89. The unused
zero-initialized PD coxt field is deliberately excluded. Cases cover nominal,
hot, cold PMOS, native model-check clamping, gamma-derived doping, binned
coefficients and explicit body effect, opposite substrate polarity, PD
capacitance-mode-three and bipolar preparation, and PD exponential tails.
Tests use a relative tolerance of 1e-13 with no absolute floor.

Temperature preparation retains the original model and instance cards'
presence bits and separates model-wide parameters from occurrence-specific
size data. It evaluates no bias-dependent terminal equations. Native warnings
are not exposed as messages here; numerical clamps and fatal model-check
conditions are implemented. The per-occurrence results do not depend on
mutable native model data shared with earlier occurrences.
