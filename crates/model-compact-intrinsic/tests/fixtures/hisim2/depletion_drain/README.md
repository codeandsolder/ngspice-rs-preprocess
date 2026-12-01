# Native depletion drain map observations

ngspice HiSIM2 2.8.0, revision fa6c2a236507fd440c671de237cad4f49a4e6b68.
Use native setup, temperature and HSM2evaluate; print Vdsorg, Vgp, Vbsz,
Cox, Vdseff and the effective Vds immediately before Assign Pds in
hsm2eval_dep.h. Print Vdseff0 immediately after the second effective-drain
map, before the resistor-region mobility calculation. No native equations
changed. The source-card parameters and temperature precede the separator.
Rows contain Vdsorg, Vgp, Vbsz, Cox, Vdseff, effective Vds, Vdseff0,
original external normalized VBS, VDS, VGS. Ten cards, 1,799 circuits,
5,397 observations. One thick_low circuit at VBS=-8, VDS=.001, VGS=-5
fails natively (also unmodified ngspice-47 operating point); not fabricated.
Two custom cards test both CODDLT branches, DEPVDSEF/DEPLEAK controls and
length scaling, plus below/at/above the native 1 mV branch.
