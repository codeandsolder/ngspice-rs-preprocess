# BSIM3SOI gate depletion and GIDL witnesses

Reference: ngspice 47 revision `fa6c2a236507fd440c671de237cad4f49a4e6b68`.
The oracle calls native setup and temperature preparation, then executes
unchanged load blocks for polysilicon depletion and gate-induced junction
leakage. Five model cards per family, 12 gate biases and both mode orientations
give 360 bias cases. FD disables GIDL; DD uses the native 34-exponent tail and
PD the 100-exponent tail and asymmetric diode widths.

Columns: physical VGS, VDS, mode-selected effective gate voltage, gate slope,
physical drain and source leakage currents, physical gate slopes of those
currents, and the mode-local drain-current drain slope. The test transforms
the last slope back into source-order physical derivatives in reverse mode.
Sixth-order Taylor checks use independent coefficientwise chain rules.

Reproduce from the crate directory:

```sh
uv run --no-project python tools/capture_bsim3_soi_gate.py \
    /path/to/ngspice /path/to/configured/src/include \
    /path/to/build/bsim3-soi-gate tests/fixtures/bsim3-soi-gate
```
