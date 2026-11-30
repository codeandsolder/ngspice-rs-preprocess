# BSIM3 v3.2 release qualification

The four v3.2 revisions select distinct physics; no v3.3 channel is admitted as a substitute. The DC, junction, quasi-static storage and noise laws below are independent physical stages, not claims of a complete device kernel.

## Qualified physical stages

- `bsim3v32::Revision`: exact release selection (3.2, 3.2.2, 3.2.3, 3.2.4 and supported source spellings).
- `JunctionState`: model-owned accepted temperature history; 3.2/3.2.2 update stored junction capacitance densities, while 3.2.3/3.2.4 prepare separate operating densities. Reuses the shared Berkeley junction laws.
- `bsim3_noise`: shared physical noise implementation for v3.2 and v3.3. The caller must supply intermediates from the actual selected channel/charge law. Modes 1–4 are defined in v3.2; modes 5–6 are specific to v3.3. Releases through 3.2.3 use the original strong-inversion threshold law and omit channel-resistance correction in charge-based thermal noise. 3.2.3 suppresses the nonpositive-EM channel-extension term. 3.2.4 introduces the smoothed inversion blend and resistance correction. Only 3.3 includes the noise length offset and clamps the extension to nonnegative values.

## Independent native oracle

`crates/model-compact-intrinsic/tools/bsim3v32_noise_oracle.c` calls the actual ngspice `BSIM3v32noise` routine with prescribed device intermediates, unit transfer gain, and thermal conductance readout. It does not duplicate the reference equations or claim to validate the upstream channel intermediates. `tests/fixtures/bsim3v32-noise.tsv` records 864 cases: four revisions, four modes, three gate biases, three drain biases, three EM values, and two directions. All individual source outputs are checked, including the native threshold boundary and negative channel extension cases. The last column is the raw sum under the harness's stubbed transfer, not a physical total current PSD.

Reference source revision: ngspice `fa6c2a236507fd440c671de237cad4f49a4e6b68`.

To regenerate, with a configured ngspice source checkout and an external build directory, compile `src/spicelib/devices/bsim3v32/b3v32noi.c` and the harness above against the checkout's generated and source include directories, link both objects with `-lm`, and run the executable. Use the managed compiler wrapper. Preserve the two comment lines in the checked-in fixture. No full simulator build is required for this source-law oracle.

## Native DC and setup history

The shared model defaults, binning, temperature and transport machinery retains a typed physical revision. Model-card lookup uses the exact v3.2 schema, including LMLT, not a v3.3 reinterpretation. The native scalar Newton convention in 3.2 omits the Abulk gate-slope correction; physical differential-series evaluation retains the actual chain rule. The 3.2 zero-VDS convention is explicit.

Native `OccurrenceState` stages each accepted LMLT setup pass, separately from temperature and numeric evaluation. `PreparedInstance::reported_length` reproduces the extra multiplication performed by the native L ask; actual channel geometry uses the stored length, not that readback. A source reset discards occurrence history.

`.github/scripts/generate_bsim3v32_dc_oracle.py` generates `tests/fixtures/bsim3v32-dc.tsv` from the independent ngspice 47 binary. The 576 operating points cover all four revisions, NMOS/PMOS, 27 and 85 °C, all three mobility selectors, geometry binning, threshold shift, mobility multiplier, native LMLT, internal series resistance and reverse/zero/linear/saturated channel biases. The regression checks native terminal currents, scalar derivatives, threshold/saturation voltage, junction currents/conductances and L readback. `bsim3v32-lmlt.cir` exercises repeated OP, temperature change, AC and reset. The source schema tests verify all numeric v3.2 model fields and distinguish v3.3-only parameters.

## Quasi-static storage and physical device noise

CAPMOD 0–3 and nonnegative XPART are supported for all four releases when NQSMOD is disabled. The common charge evaluator uses the v3.2 surface-potential-adjusted overdrive directly in CTM; v3.3 retains its VgDP smoothing. Physical voltage Jacobians and directional Taylor coefficients differentiate the charge/current laws, rather than copying the native historical Newton derivative omissions. Noise eligibility uses NOIMOD 1–4 for v3.2 and 1–6 for v3.3.

`.github/scripts/generate_bsim3v32_cv_oracle.py` produces 2,304 operating points in `tests/fixtures/bsim3v32-cv.tsv`, spanning release, polarity, temperature, CAPMOD, XPART and bias. Each row retains all four native terminal charges, the native AC matrix and an independent numerical derivative of the native terminal charges. The physical comparison uses the latter where the native analytic stamp is not the derivative of the charge law. Centered differences use 100 µV (CAPMOD 0/1) or 10 µV (CAPMOD 2/3). At VDS=0, one-sided drain/source derivatives stay on the forward-mode branch and use 1 µV. CAPMOD 1 can have a nanovolt-wide unsmoothed linear region in weak inversion; its zero-VDS drain/source columns use the independently available exact native AC stamp, with the 0.1 nV one-sided numerical result retained for diagnosis. The 46,080 charge/Jacobian comparisons use 2e-8 relative tolerance for charge and these native analytic columns, and 3e-6 for numerical derivatives, with 1e-22 F/C absolute floor. The raw AC matrices are preserved, not silently rewritten. An additional 128 directional Taylor cases compare the physical F/Q first coefficients against independently perturbed terminal values.

`.github/scripts/generate_bsim3v32_noise_oracle.py` produces 2,048 full-device noise cases in `tests/fixtures/bsim3v32-device-noise.tsv`, using the native simulator noise analysis and a unit current-sense output. Channel and flicker spectra are compared through the actual prepared device's intermediates, for every release, CAPMOD and allowed NOIMOD, both polarities, two temperatures, four biases and two frequencies. This supplements rather than replaces the standalone 864-case source-law oracle.

## Remaining qualification

NQS remains explicitly unqualified in v3.2. Native transient trajectories, nonnative ACM geometry, complete prepared artifact and circuit source dispatch remain. The artifact boundary must keep accepted model thermal history and accepted occurrence setup history separate from speculative numeric preparation; repeating a candidate must neither accumulate junction densities nor apply LMLT again. The native NQS drift/diffusion relaxation and partition equations should share the existing physical NQS machinery after independent revision-specific qualification, with no v3.3-only ACNQSMOD interpretation.
