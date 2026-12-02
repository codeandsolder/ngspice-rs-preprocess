# BSIM3SOI gate depletion and GIDL witnesses

Reference: ngspice 47 revision `fa6c2a236507fd440c671de237cad4f49a4e6b68`.
The oracle calls native setup and temperature preparation, then executes
unchanged load blocks for polysilicon depletion and gate-induced junction
leakage. Eight model cards per family, 17 gate biases and forward, inverse and
zero-drain-bias modes give 1,224 bias cases. Three additional cards per family
exercise heated predictor state (both polarities) and ignored temperature rise
with inactive heating. The additional points straddle field onset and the
exponential-tail transition. FD disables GIDL; DD uses the native 34-exponent tail and
PD the 100-exponent tail and asymmetric diode widths.

Columns: physical VGS, VDS, mode-selected effective gate voltage, gate slope,
physical drain and source leakage currents, physical gate slopes of those
currents, and the mode-local drain-current drain slope. The test transforms
the mode-local slope back into source-order physical derivatives in reverse mode.
The final column is the frozen surface potential; heated cases obtain it from
the unchanged native self-heated carrier-density and predictor update blocks.
The optional temperature-rise header refers to the previous accepted device
temperature, not a current trial temperature.
Sixth-order Taylor checks use independent coefficientwise chain rules, with
both one-sided drain-voltage directions at zero bias. The shared rationalized
poly voltage is compared tightly; its measured difference from the native
subtractive voltage is propagated using the leakage sensitivity, not a
global absolute leakage floor.

Reproduce from the crate directory:

```sh
uv run --no-project python tools/capture_bsim3_soi_gate.py \
    /path/to/ngspice /path/to/configured/src/include \
    /path/to/build/bsim3-soi-gate tests/fixtures/bsim3-soi-gate
```
