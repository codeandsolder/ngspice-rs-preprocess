# BSIM3 v3.0 model setup reference

Both tables are obtained from independently authored ngspice-47 decks.
Use the following circuit with the indicated model card and voltage sign:

```spice
* v0 fixture
Vd d 0 1
Vg g 0 1
M1 d g 0 0 xmod l=10u w=20u
.model xmod nmos level=8 version=3.0
.control
set numdgt=17
op
print @xmod[cgso]
* Repeat print for every numeric model catalog name, including aliases.
quit
.endc
.end
```

For pmos-explicit, set Vd and Vg to -1 and replace the model card with:

```spice
.model xmod pmos level=8 version=3.0 mobmod=3 tnom=55 tox=20n
+ nch=1.8e23 ngate=1.5e25 u0=250 lu0=2 wu0=3 pu0=4
+ drout=.7 dlc=30n lint=10n wint=20n cgsl=1e-8 cgdl=1e-11
+ vtho=-.8 lvtho=.002
```

Each table contains all 352 numeric names, including four aliases,
with 17-digit precision from individual print commands. The two
input-only polarity flags are not included. Native ngspice warns that
VERSION is not an input parameter of BSIM3v0 after dispatch has selected
the correct implementation; this is expected.

The temperature stage clamps PB and PBSW to 0.1 V. Neither fixture
exercises that clamp, so all listed model values are also valid setup
references before the temperature stage.
