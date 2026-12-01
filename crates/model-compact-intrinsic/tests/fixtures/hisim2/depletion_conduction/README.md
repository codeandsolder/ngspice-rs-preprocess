# Independent local HiSIM2 CODEP conduction witnesses

Native ngspice HiSIM2 2.8.0, revision fa6c2a236507fd440c671de237cad4f49a4e6b68.
Use native model setup, temperature and HSM2evaluate. Observe the two
projected potentials and material/transport coefficients in hsm2eval_dep.h,
then independently evaluate the dimensional sheet and conduction equations
with 70-digit decimal arithmetic. Native projected coordinates are converted
from the round-tripping decimal representation to exact binary64 values
before evaluation. Raw native observations are not replaced: the high precision
reference removes cancellation in the signed surface radical, front mobile
sheet, smoothed potential and minority-carrier difference. One native failed
circuit from the thick_low card is not fabricated. Fifteen model cards cover
2,399 valid local states. Five additional cards include PTL/GDL, CORSRD=2,
negative parasitic sum, custom mobility and native CORSRD=1 normalization.

Each row contains thirteen independent coordinates in API order, two full
projection flags, thirty outputs (source seven sheets, drain seven sheets,
residual and back sheets, surface drop, smoothed drop, drift/diffusion balance,
three mobilities, three conduction currents, parasitic current, total and
series-corrected current, bulk and inversion sheets), and three external
normalized bias values followed by full ionized film sheet charge (q N t).
The latter supplies a dimensioned eight-epsilon roundoff bound solely for
the remaining-width subtraction and its propagated residual current; all
other value/derivative tolerances are unchanged. For cards with no parasitic term, the unused VDSZ
coordinate is zero. The .jac witnesses select every sixteenth bias row and
append 390 high-precision central or right-germ derivatives (axis major,
then field order), keeping the native branch and all other coordinates fixed.
The rational intrinsic series correction and the fractional-power velocity
saturation germ at exactly zero resistive drain use exact analytic reference
derivatives, since the finite-difference step cannot resolve the native
1e-50 guards.
