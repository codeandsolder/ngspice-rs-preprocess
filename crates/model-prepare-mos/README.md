# model-prepare-mos

Reusable source-selected MOS occurrence preparation. Consumers bind typed model
kind, release, polarity and ordered parameter expressions without depending on
the lexical dialect translator. The caller evaluates scoped expressions; the
crate owns HSPICE defaults, bin geometry, physical junction selection and
occurrence preparation using the shared compact-model kernels.

BSIM3 source projection selects the exact v3.2.4 or v3.3 physical schema
after drawn-geometry bin selection, supports CAPMOD 0–3 and the qualified
augmented NQS law, and preserves source junction and lithography semantics.
Source noise is unavailable until independently qualified.
