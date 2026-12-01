# BSIM3SOI overlap witnesses

Reference: ngspice 47 revision `fa6c2a236507fd440c671de237cad4f49a4e6b68`.

Native gate overlap load block and linear gate-backgate statement; 9 family/card combinations, 11 bias triples each. Default, binned asymmetric CV widths and cold PMOS cases.

The driver links native setters, setup, temperature and model checking, then
executes the unchanged extracted native equation block. Values are in physical
voltage, charge (C) and capacitance (F), not MOS-normalized polarity. Columns:
`Vgd Vgs Vge Qgd Cgd Qgs Cgs Qge Cge`. Independently executed FD and DD must agree exactly.

Reproduce from a configured reference tree, using the managed compiler cache:

```sh
uv run --no-project python tools/capture_bsim3_soi_overlap.py \
    /path/to/ngspice /path/to/configured/src/include \
    /path/to/build/bsim3-soi-overlap tests/fixtures/bsim3-soi-overlap
```

Rust compares against the native values with a 2e-13 relative tolerance scaled
by physical capacitance/voltage for cancellation, and checks sixth-order Taylor
chain rules independently.
