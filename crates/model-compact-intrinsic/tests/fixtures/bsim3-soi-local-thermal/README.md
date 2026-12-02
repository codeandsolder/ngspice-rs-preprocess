# BSIM3SOI local electrothermal witnesses

Reference: ngspice 47 revision `fa6c2a236507fd440c671de237cad4f49a4e6b68`.
The oracle runs native model setup and temperature preparation, then extracts
unchanged native load material and predictor update statements. Twelve cards
per family exercise inactive and active self-heating, both polarities and
both substrate signs. Negative-substrate cards explicitly supply K1 and K2
to avoid native derivation of gamma2 from the square root of negative doping. Three accepted temperatures and six trial temperatures
per card give 648 independent material-state cases. The added cards exercise size-binned mobility and velocity, all temperature coefficients, negative RDSW with checking enabled, and the difference between ambient clamping and active thermal recomputation.

Columns are accepted temperature rise, trial temperature rise, frozen surface
potential, followed by eighteen values and their eighteen trial-temperature partials:
local temperature (K), thermal voltage (V), local/nominal temperature ratio,
intrinsic carrier density (cm^-3), built-in voltage (V), signed backgate
flat-band voltage (V), depletion depth (m), mobility, saturation velocity, intrinsic resistance, UA/UB/UC, bipolar, diffusion, recombination and tunnelling densities, and PD high-level injection (zero for FD/DD). The density cards include explicit nonzero and zero densities, binned bipolar and tunnelling density, and both PD exponential tails. DD self-heated tunnelling uses unbinned ISTUN, unlike FD and the ambient DD law. Derivatives use the five-point central stencil of the native value equations
with a 0.01 K step and fixed
predictor surface potential. FD/DD's hand-coded negative-substrate flat-band
thermal derivative has the wrong carrier-density sign; the independent
value differences instead qualify the physical derivative. The inactive
thermal coordinate is ignored. The frozen depletion depth has no trial
thermal derivatives through sixth Taylor order.

Reproduce from the crate directory:

```sh
uv run --no-project python tools/capture_bsim3_soi_local_thermal.py \
    /path/to/ngspice /path/to/configured/src/include \
    /path/to/build/bsim3-soi-local-thermal tests/fixtures/bsim3-soi-local-thermal
```
