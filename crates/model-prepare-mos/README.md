# model-prepare-mos

Reusable source-selected MOS occurrence preparation. Consumers bind typed model
kind, release, polarity and ordered parameter expressions without depending on
the lexical dialect translator. The caller evaluates scoped expressions; the
crate owns HSPICE defaults, bin geometry, physical junction selection and
occurrence preparation using the shared compact-model kernels.
