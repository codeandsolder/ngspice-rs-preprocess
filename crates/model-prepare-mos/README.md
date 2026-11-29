# model-prepare-mos

Shared physical preparation of source-selected MOS devices. The lexical
translator resolves model identities and rewrites scalar expressions. This
crate compiles the resulting typed recipes against a candidate's parameter
snapshot, selects the bin, and prepares the common physical kernel.

The consumer does not link a whole-deck translator. It supplies scalar
evaluation, temperatures, gmin and a candidate fingerprint; it owns numerical
integration, state and solver dispatch. Model equations remain in the
compact-model and kernel crates. Unsupported physical variants fail explicitly.
