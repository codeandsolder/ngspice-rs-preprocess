# MEXTRAM 504.12.1 physical bipolar kernel

Native Rust constitutive equations and a shared model-kernel-api artifact,
derived from the published June 30, 2017 MEXTRAM definition document.
The kernel owns physical preparation, DC current, storage, electrothermal
residuals, exact first derivatives, topology reduction, noise, and the
numerical trial policy. It does not own circuit integration or history.

The official 504.12.1 Verilog-A distribution is an external reference
only; no reference implementation is bundled. Fixture generators accept the
exact archive and an OpenVAF executable. See the reference notes in the
workspace documentation for the revision identity and numerical differences.
