# Native BSIM3SOI topology witnesses

Captured from untouched ngspice 47 setup (revision
`fa6c2a236507fd440c671de237cad4f49a4e6b68`), 147 FD, 147 DD and 435 PD cases.
The C driver assigns native `GENnode()` positions exactly as the netlist parser
and records actual `CKTmkVolt` allocations. Source node identifiers 1–7 denote
D/G/S/E/Bext/Text/Pext, not the alternative ordering suggested by historical
PD comments. Internal allocation starts at 8. `contact` is the raw native
pNode, which is deliberately not exposed as an active coordinate in ideal-tie,
floating or absent-body mode. The table retains its raw value for audit.

The Cartesian cases vary source terminal count, body/sheet resistance, thermal
activation and drain/source series allocation; PD includes absent and explicit
false/true TNODEOUT. Diagnostic allocation is captured separately for the three
nonzero debug values. Case inputs are defined by the capture script. Thermal
index 0 disables SHMOD, 1 enables SHMOD with zero RTH0 and 2 enables both.
Body index 0 sets both resistances zero, 1 sets RBODY, 2 sets RBSH. Series bits
0 and 1 select drain and source series coordinates.

Reproduce with `uv run --no-project python tools/capture_bsim3_soi_topology.py
SOURCE CONFIG_INCLUDE BUILD FIXTURES` from the crate directory. Build output
belongs outside the source worktree; the script uses managed sccache.
