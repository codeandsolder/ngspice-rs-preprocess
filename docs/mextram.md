# MEXTRAM 504.12.1

The shared `model-kernel-mextram` artifact implements the June 30, 2017
504.12.1 physical definition for NPN and PNP transistors. It exposes conservative
nodal static currents, stored charge and their analytic Jacobians, thermal and
electrical noise generators (including complex correlated transfer), and trial
limiting. Circuit integration and accepted state remain engine-owned.
The thermal coordinate is temperature rise in kelvin above the shared circuit reference. The substrate and thermal topology
are explicit; zero buried-layer resistances collapse exactly.

## Source binding

The PSpice normalizer emits `pspice_mextram50412p1_npn` or
`pspice_mextram50412p1_pnp` for BJT LEVEL=2. Native BJT LEVEL=2 is
not rewritten. The PSpice binder resolves lexical expressions, model aliases,
multiplicity (model MULT × occurrence AREA × occurrence M), and temperature
policy before artifact creation. PSpice defaults EXMOD and EXPHI to zero.
The PSpice substrate terminal is always present in the physical artifact:
a source occurrence without an explicit substrate connects it to ground.
The generic artifact supports isothermal, internal self-heating and external
thermal topologies; the PSpice binding is isothermal.

## Independent qualification

Reference: [MEXTRAM 504.12.1 distribution and documentation](https://www.eng.auburn.edu/~niuguof/mextram/).
The official archive SHA-256 is
`17056001d10896dbc8c6f4816d501f8d10210186b3ae245837403253382d298c`.
The external archive is not bundled. Regenerate the tab-separated reference
fixtures using the scripts in `crates/model-kernel-mextram/tests/fixtures`,
passing the archive and OpenVAF-reloaded 23.5.0 executable, with ngspice 47
on PATH. The archive's VERSION marker is older than its contents; the
2016 emitter-charge corrections distinguish this revision.

The physical definition governs when the published Verilog-A exhibits
cancellation at vanishing reverse injection or near-zero emitter tunneling;
independent quadrature checks these limits. EXMOD=2 extrinsic charge follows
the formal unattenuated definition, and avalanche noise follows the documented
KAVL switch. These are not claims of proprietary PSpice numerical identity
or Compact Model Council certification.
