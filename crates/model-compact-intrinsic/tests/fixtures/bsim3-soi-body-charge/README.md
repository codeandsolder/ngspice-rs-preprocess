# BSIM3SOI intrinsic body junction storage

Native ngspice 47 reference revision
`fa6c2a236507fd440c671de237cad4f49a4e6b68`.

The occurrence driver calls the original native setup and temperature routines,
then executes unchanged extracted load arithmetic for diffusion, high-level
injection, local self-heating and intrinsic junction storage. There are ten
cards per family (levels 55, 56, 57), each with eleven asymmetric body-bias
pairs. Columns: Vbd Vbs Qbd Cbd Qbs Cbs dQbd/dT dQbs/dT, in physical polarity
and SI units. The last two columns are fourth-order Richardson derivatives of
native charge with fixed terminal voltage, evaluated at temperature rise
increments of ±0.02 and ±0.01 K. This checks the actual charge law rather than
assuming the hand-coded native temperature Jacobian is correct. The native
PD Jacobian omits the temperature derivative of the linear continuation above
the moving depletion knee. Thermal derivatives are zero for inactive heating.

FD has no intrinsic body storage. DD uses its power-law reverse depletion and
zero-bias quadratic continuation, plus transit-time diffusion charge and its
rounded exp(30) tail. PD uses the moving 0.9*phi knee and linear continuation,
asymmetric effective diode CV widths, and the neutral-body effective diffusion
current with high-level injection. PD local temperature affects both the
junction potential and zero-bias capacitance. The original DD local
self-heating density formula uses Eg300=1.115, not the ambient nominal bandgap.

Reproduce from the crate directory using the configured native reference tree:

```sh
uv run --no-project python tools/capture_bsim3_soi_body_charge.py \
    /path/to/ngspice /path/to/configured/src/include \
    /path/to/build/bsim3-soi-body-charge tests/fixtures/bsim3-soi-body-charge
```

All compilation uses the managed cache. Rust validates physical Q/C values,
sixth-order voltage Taylor chain rules, unique executed branch sites, and the
first thermal Taylor derivative against the native finite-difference witness.
