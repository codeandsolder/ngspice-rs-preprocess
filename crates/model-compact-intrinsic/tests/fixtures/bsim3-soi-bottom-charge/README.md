# BSIM3SOI bottom-charge witnesses

Reference: ngspice 47 revision `fa6c2a236507fd440c671de237cad4f49a4e6b68`.

Native extrinsic S/D-to-substrate load block, including its original charge polarity conversion; 18 family/card combinations, 28 bias pairs each. Equal and unequal voltages, both polarities, same/opposite substrate sign, zero area, zero minimum capacitance and both sides of interpolation boundaries.

The driver links native setters, setup, temperature and model checking, then
executes the unchanged extracted native equation block. Values are in physical
voltage, charge (C) and capacitance (F), not MOS-normalized polarity. Columns:
`Vde Vse Qd Cd Qs Cs`. Independently executed FD and DD must agree exactly.

Reproduce from a configured reference tree, using the managed compiler cache:

```sh
uv run --no-project python tools/capture_bsim3_soi_bottom_charge.py \
    /path/to/ngspice /path/to/configured/src/include \
    /path/to/build/bsim3-soi-bottom-charge tests/fixtures/bsim3-soi-bottom-charge
```

Rust compares against the native values with a 2e-13 relative tolerance scaled
by physical capacitance/voltage for cancellation, and checks sixth-order Taylor
chain rules independently.
