# Intrinsic HiSIM/SOI and legacy BSIM compact-model preparation

This standalone crate provides source-backed compact-model preparation and physical subkernels.
The package includes HiSIM-HV source-derived physical preparation and therefore
carries the upstream Hiroshima University/STARC terms as well as the original
Rust MIT license. See the package [`LICENSE`](LICENSE) and the repository's
[`THIRD_PARTY_NOTICES.md`](../../THIRD_PARTY_NOTICES.md).

## Exact scope

The crate binds **source-defined model and instance parameters** and implements family-specific physical subkernels. BSIM1 and BSIM2 provide nonlinear intrinsic currents, conservative terminal charges, and analytic Jacobians; their complete generalized residual/charge/noise assembly is in [model-kernel-bsim](../model-kernel-bsim/). Other families have their own explicitly documented implementation boundaries. Source-derived
**BSIMSOI 4.x, HiSIM2 2.8.0 and HiSIM-HV1/HV2 model setup defaults** and **SOI3 model preparation and electrothermal physical artifacts** are implemented.
BSIMSOI 4.4 also has ordered instance setup, native terminal topology, and
raw electrical/C–V effective geometry and 179 size-binning equations.
HiSIM-HV1/HV2 additionally have source-derived **instance defaults, binning,
metallurgical channel geometry and leading temperature-dependent bandgap,
thermal-voltage and carrier-density inputs**. Legacy BSIM1/2 have complete model defaults, size-dependent preparation and intrinsic constitutive laws. BSIM3 v3.2.x and v3.3 have shared, release-selected physical preparation and constitutive laws; the v3.2 qualification covers all four physical revisions, including their distinct setup and temperature histories. A recognized source schema is not itself a capability declaration; downstream must use the actual prepared kernel's advertised capabilities rather than substitute generic MOS laws.

The HiSIM/SOI parameter names, types, alias identities and terminal positions come
from the ngspice reference checkout, commit
`972dbf45db1e47d18bc4fda5d8bb829aff2d0e05`
(`codeandsolder/ngspice`, tracking `imr/ngspice`). This is a reference source
snapshot, not an independent claim that the model implementation is complete or
numerically validated.

| ngspice model table | Level | C source under `src/spicelib/devices/` | Model names | Instance names |
| --- | --- | --- | ---: | ---: |
| HiSIM2 | 68 | `hisim2/hsm2.c` | 546 | 32 |
| HiSIM-HV v1 | 73, version 1.1/1.2 | `hisimhv1/hsmhv.c` | 610 | 38 |
| HiSIM-HV v2 | 73, version 2.0/2.1/2.2 or default | `hisimhv2/hsmhv2.c` | 730 | 38 |
| BSIMSOI | 10/58 | `bsimsoi/b4soi.c` | 915 | 38 |
| BSIM3SOI FD | 55 | `bsim3soi_fd/b3soifd.c` | 393 | 16 |
| BSIM3SOI DD | 56 | `bsim3soi_dd/b3soidd.c` | 393 | 16 |
| BSIM3SOI PD | 57 | `bsim3soi_pd/b3soipd.c` | 470 | 25 |
| SOI3 | 60 | `soi3/soi3.c` | 87 | 25 |
| BSIM1 | 4 | `bsim1/b1.c` | 81 | 14 |
| BSIM2 | 5 | `bsim2/b2.c` | 137 | 14 |
| BSIM3 v0 | 8/49, 3.0.x | `bsim3v0/b3v0.c` | 354 | 12 |
| BSIM3 v1 | 8/49, 3.1.x | `bsim3v1/b3v1.c` | 367 | 12 |
| BSIM3 v32 | 8/49, 3.2.x | `bsim3v32/b3v32.c` | 428 | 15 |
| BSIM3 v33 | 8/49, 3.3.x/default | `bsim3/b3.c` | 429 | 19 |

Legacy BSIM input-only catalog facts use ngspice reference revision
`fa6c2a236507fd440c671de237cad4f49a4e6b68`. The schemas are distinct from the numerical implementation. BSIM1/2 and BSIM3 v3.2.x/v3.3 additionally provide independently qualified physical preparation, with generalized artifacts in [model-kernel-bsim](../model-kernel-bsim/). See [v3.2 qualification](../../docs/bsim3-v32-qualification.md) for the precise revision and mode boundary.
See [legacy BSIM preparation and ownership](../../docs/legacy-bsim.md)
for the audit, supported-mode boundary and reproducible generator.

`src/spicelib/parser/inpdomod.c` defines the level and HiSIM-HV/BSIM3 version dispatch.
The C `IFparm` parameter IDs define canonical slots, so two names with one ID are
aliases. Slots are valid only within a given `(variant, model-or-instance)` pair,
not as cross-family stable identifiers. The tables are sorted lexicographically to
support preparation-time binary search. A `BoundParameters` value is a dense slot
block containing only explicitly supplied parameters; the absence of an assignment
must **not** be mistaken for a physical default of zero. Model and instance scopes
are independent; version/level selection occurs before binding.

The terminal arrays preserve the upstream positions rather than collapsing to four
MOS terminals. HiSIM-HV adds substrate and temperature; BSIMSOI/BSIM3SOI have
additional backgate, body, thermal and charge terminals with a reserved blank
fifth position; SOI3 has separate front/back gates and a thermal terminal.

## HiSIM2 2.8.0 model setup

`prepare_hisim2_model` resolves all 544 numeric level-68 model-card fields in
native units and preserves original given bits separately. It applies the
polarity-dependent defaults, CODDLT selection, depletion restrictions,
reciprocity coefficient resets, and the source pocket/depletion clamps.
The typed API rejects unsupported versions and invalid selectors instead
of silently selecting a different model. Source-derived rules come from
`hisim2/hsm2set.c` at reference revision
`fa6c2a236507fd440c671de237cad4f49a4e6b68`; the upstream license is retained.

`hisim2_defaults` compares each numeric field individually against ngspice
47 model queries at full output precision (four cards, 2,176 comparisons).
`prepare_hisim2_instance` also resolves occurrence defaults and given bits,
initial conditions, circuit/instance temperature, all 72 source binning rules
and their native unit conversions, metallurgical geometry, external/internal
series-resistance modes, gate resistance and the five-branch body network.
Initial conditions are returned in drain-source, gate-source, body-source
order with explicit component presence: an omitted entry remains absent
for circuit initialization, whereas an explicitly supplied zero is retained.
Four independent C-source fixtures compare 452 values, including all 216
length/width/cross-term coefficient inputs in a dense size-binning case.
See `tests/fixtures/hisim2/README.md` for reference reproduction.

Material preparation also resolves source temperature-dependent bandgap,
intrinsic carrier density, saturation velocity and primary/secondary
junction saturation currents. Frozen drain/source junction laws evaluate
the original forward-linearized current, reverse leakage, gmin, and area,
sidewall and gate-sidewall charge with analytic voltage derivatives.
Another 384 independent current, charge
and derivative values come from direct calls to the native HSM2evaluate
routine across NMOS, PMOS, depletion and zero-area cases. The native
TEMP override applies to saturation setup, while capacitance uses circuit
temperature plus DTEMP.

Layout-dependent channel preparation includes DFM doping overrides,
well-proximity corrections, STI stress, pocket overlap, Coulomb/phonon/
surface-roughness scattering, bulk and overlap electrostatics and additional
depletion-mode coefficients. Four source setup fixtures cover another 176
prepared coefficients.

The remaining source transport preparation covers size-dependent channel
modulation, narrow-width corrections, STI geometry, both CODDLT branches,
substrate-current coefficients, fringing capacitance, lateral-field charge,
parasitic-channel coefficients and the optional SC3 body-bias limiter. Five
independent setup fixtures contribute another 80 numerical comparisons.

Nonlinear channel transport and complete terminal artifact assembly remain
separate work.

## SOI3 (STAG v2.7) nominal-model preparation

`prepare_soi3_model` implements level-60 model setup and nominal electrostatic
preprocessing from ngspice 47 `soi3set.c` and `soi3temp.c` (reference revision
`fa6c2a236507fd440c671de237cad4f49a4e6b68`). The upstream DERA copyright and
distribution terms are reproduced in the package LICENSE.

The immutable model retains original given bits separately from the numerical
defaults. Front and back oxide, film and interface capacitance densities,
nominal mobility/transconductance, substrate-derived potential and body
coefficients, gate work functions, and conventional/extracted-threshold
precedence follow the STAG equations. The channel-length modulation selection
distinguishes an explicitly supplied zero LAMBDA from an omitted LAMBDA.
Model TNOM is represented in Kelvin. Missing CHID/CHID1 remain unbound until
occurrence temperature is known; neither is an invented nominal default.

Bind occurrence assignments with `bind_soi3_instance` to expand IC vectors
in source order (VDS/VGFS/VGBS/VBS). `prepare_soi3_instance` resolves the
source's distinct setup and temperature phases, including electrical prime
node allocation versus resistance precedence, raw setup-area-dependent RT/CT,
the active thermal ladder prefix, geometry/default dimensions, LD correction,
ambient temperature, mobility, saturation current, limiting voltage and
temperature-dependent depletion coefficients. Thermal and electrical
coefficients are per device, before M scaling. Singular thermal geometry and
nonfinite physical coefficients are rejected rather than entering the solver.

`prepare_soi3_junction_batch` prepares occurrences in native model traversal
order and resolves the shared CHID/CHID1 defaults from the last occurrence,
while preserving explicit activation values. The physical junction law includes
both diode components, width-density precedence, DVT-dependent thermal voltage,
parasitic bipolar transfer and transit-time storage, and continuous depletion
charge with its forward continuation. Currents, charges and their voltage and
temperature derivatives are polarity-normalized and per device; the assembly
layer owns terminal signs and multiplicity. The physical exponential derivative
is zero beyond the source's overflow ceiling, unlike the native Newton stamp.
The diode includes the supplied gmin once; the native external DC stamp
contains another gmin term, which is not part of the constitutive law.

`prepare_soi3_channel` implements polarity-normalized intrinsic front-channel
transport, source/drain orientation, DIBL, mobility degradation, velocity
saturation, both channel-length modulation laws, impact ionization and
channel-associated heat (including series loss). Its four-coordinate physical
Jacobian is evaluated with the shared forward-differentiation primitive.
Cancellation-resistant surface-potential differences retain small
subthreshold currents and derivatives. Occurrence setup also resolves both
gate overlap capacitances, respecting explicit-zero overrides and the
source's area-given conditions for the back gate. Intrinsic charges use
the same physical surface solution and derivatives: gradual-channel
partition, saturated-region charge sharing, and accumulation are conserved
across front gate, drain, source and body. STAG's partially depleted
intrinsic back-gate charge is zero; the back-gate overlap is separate.

`soi3_artifacts` binds a model's complete ordered occurrence batch into
native F/Q kernels, with independent electrical current and thermal-power
contributions for physical residual scaling, conserved charge and Jacobians,
series-resistance prime nodes and the source's zero-to-five-stage thermal
ladder. Thermal coordinates are rises in kelvin above the shared circuit
reference, matching the native thermal potential. The disabled ladder
uses a hidden heat-flow constraint, not a conductance approximation. Noise
includes independent drain/source resistance, channel and all three source
flicker selectors. Scalar and homogeneous batch evaluation share the physical
contract. Independent ngspice 47 comparisons cover DC currents, intrinsic
charges, thermal topology, complete six-terminal AC admittance, transient
terminal charge/energy integrals and noise; finite differences verify full
F/Q Jacobians. Generic solver registration and additional source qualification
remain separate; the obsolete upstream status is unchanged.

On Linux with ngspice 47 installed, the independent model preparation oracle is:

```sh
cargo test -p model-compact-intrinsic --offline --locked --test soi3_preparation --test soi3_instance --test soi3_junction --test soi3_channel --test soi3_device -- --include-ignored --nocapture
```

## BSIMSOI 4.x source-derived model preparation

`prepare_bsim_soi_model(&BoundParameters, nominal_temperature_kelvin)` evaluates
**891 ordered defaults** from ngspice 47 `B4SOIsetup` in `b4soiset.c`, using the
`b4soimpar.c` setter mapping to identify the same canonical parameter slots.
These comprise 770 real constants, 18 integer constants, 80 copy dependencies,
11 polarity-dependent expressions, 2 `mobmod=3` dependencies, 8 legacy alias
precedence rules, the nominal temperature and the fringe capacitance formula.
The result is immutable `PreparedBsimSoiModel` data with O(1) slot reads; its
values are not a ready-to-evaluate physical kernel.

- `TNOM` card values are converted from degrees Celsius to Kelvin during
  preparation, while absent `TNOM` uses the caller's nominal Kelvin temperature.
- The C model's NMOS/PMOS flags choose polarity-dependent defaults. Conflicting
  true flags are rejected rather than silently selecting the last flag.
- Explicit model values override defaults. Historical `NLX` and `NGIDL` aliases
  influence renamed parameters only when the corresponding newer parameter was
  not given; likewise for the L/W/P-binned forms.
- Out-of-range `SOIMOD`, `RGATEMOD`, `FNOIMOD`, `TNOIMOD`, `RDSMOD` and `RBODYMOD`
  selectors produce explicit errors. Upstream C emits warnings and silently
  substitutes its defaults; we intentionally reject implicit changes of physics.
- Parameters without a registered, source-derived default remain absent in the
  prepared buffer rather than being assigned an invented zero.
- This represents **model-card setup-stage defaults**. The next preparation
  stage resolves instance topology and raw size-dependent parameters; the
  subsequent preparation stages and artifact assembly are documented below.

### BSIMSOI ordered instance and size preparation

`prepare_bsim_soi_setup(&model, &[BsimSoiInstanceInput { ... }])` consumes
instances in **native setup traversal order**, keeping the corrected shared
model with its resolved instances and size records. This preserves the C
source's shared `rbody=1` correction on an explicit nonideal body-contact
device with otherwise zero contact resistance, including its ordering effect
on later body aliases. The model-wide ideal-FD doping limit is applied only
when the global SOIMOD is 2. Explicit instance mode 3 resolves with the native
film/material-specific Vbs0t thresholds; ideal FD disables body and body
resistance nodes. The 4–7 source terminals are mapped using the original
`tnodeoutGiven` bit, including the ideal-FD exception, and gate, drain/source,
body resistance and thermal internal nodes are independently resolved.
Debug-only observation nodes are not numerical unknowns here.

Model and instance original presence bits remain accessible. BSIMSOI's
4.4 IC setter intentionally writes only the last element of each vector,
selected by its length (1–5 for DS, GS, BS, ES, PS respectively); repeated
ordered IC assignments to different lengths preserve each scalar. Frontend
geometry scale affects only explicitly supplied L/W/PD/PS and AD/AS, not
defaults or body-contact dimensions.

`PreparedBsimSoiSize` evaluates the exact leading B4SOItemp effective
electrical, C–V, body/backgate and diode-width geometry, the gate tunneling
length correction and the 179 raw L/W/P size-binning equations. Both
`BINUNIT` branches are supported. The four bases K1, K2, VSDFB and VSDTH
without setup defaults use the source zero-initialized raw value for this
intermediate stage; their Given flags remain intact for the subsequent
temperature-dependent physical derivation. The native size cache omits NBC,
NSEG, PDBCP and PSBCP despite using them in these equations. We compute
independent size records, avoiding cross-instance reuse of incorrect
dimensions. These are raw binned inputs, not final effective coefficients
after temperature, stress, electrostatic and parameter-checking corrections.

### BSIMSOI material and passive thermal preparation

`PreparedBsimSoiSetup::prepare_temperature(index, ambient_kelvin)` resolves
the selected instance and its final shared model, including size-binned
channel/substrate doping and the native gamma1-derived channel doping
rule. The immutable `PreparedBsimSoiTemperature` evaluates absolute-kelvin
trial points without parameter-name lookup or state mutation. Silicon
and generalized-material bandgap and intrinsic-density expressions
preserve the different native ambient and live-heating normalizations.
It returns analytic temperature partials of thermal voltage, bandgap,
intrinsic density, surface and built-in potentials, sign-dependent
backgate flatband, depletion width and depletion capacitance. Isothermal
instances use the bound ambient and have zero local thermal partials.

The passive heat residual and stored energy use the native
Rth0/(Weff+Wth0)*NSEG/NF and Cth0*(Weff+Wth0)*NF/NSEG expressions,
including parallel multiplicity M. Self-heating is active only on a
resolved thermal node. In ABI 8 the heat-port coordinate is a kelvin rise
above the shared circuit reference. Conducted heat and stored energy use
the local rise above the effective ambient, computed directly by subtracting
the bound ambient offset from the relative coordinate. Absolute kelvin is
formed only for material-law evaluation.
Generated device heat is a separate physical contribution assembled by
the parasitic and complete artifact layers.

The focused derivative test covers 96 temperature points across
silicon/generalized material, both polarities, both substrate signs,
three ambients and four rises. The opt-in native ngspice-47 passive
thermal oracle independently compares 12 DC/AC circuits at zero
electrical bias, including multiplicity, finger count, segmentation,
thermal width and effective geometry. Run
`cargo +nightly test -p model-compact-intrinsic --test bsim_soi_temperature -- --include-ignored`.

### BSIMSOI transport and electrostatic preparation

`PreparedBsimSoiSetup::prepare_transport` binds temperature-scaled mobility,
saturation velocity, UA/UB/UC, layout stress and both series resistance modes.
The external access conductance includes parallel multiplicity; the internal
series resistance uses the complete parallel channel width. Local temperature
and bias partials are analytic. Layout sums preserve the native fractional NF
loop convention, using a bounded-cost reciprocal progression for large NF.

`prepare_electrostatics` binds ambient-dependent body coefficients, threshold
and flatband presence rules, layout/DELVTO adjustments, oxide capacitance,
effective inversion factors and Debye length. Its live evaluation supplies
the temperature-dependent DIBL/output resistance factors.

The focused tests compare 32 native access conductances and 128 native
operating points with explicitly resolved transport or electrostatic cards,
in addition to finite-difference and stress-sum checks.

### BSIMSOI bias-dependent channel electrostatics

`prepare_channel` binds the native poly depletion, PD/FD body potentials
(both FD formulations), body limiting, threshold, subthreshold slope, noise
carrier density and effective gate overdrive. The five-component forward-mode
gradient follows physical Vgs, Vds, Vbs, Ves and absolute kelvin even when
native source/drain orientation reverses. Outputs are normalized to the
native conduction orientation; this electrostatic state feeds the terminal
current/charge assembly. Finite differences cover 192 operating points;
96 native threshold comparisons cover both polarities, both thermal modes
and all three depletion modes.

### BSIMSOI intrinsic channel conduction

`prepare_drain_channel` binds all four native mobility formulations, bulk
charge and width corrections, temperature/stress-dependent mobility,
intrinsic series resistance, velocity saturation, CLM, DIBL and DITS.
The evaluated current is signed into the physical drain, including NF, M
and NSEG; the other scalars use native source/drain orientation. Five
physical bias/temperature derivatives accompany each output. The
constitutive saturation root is rationalized to avoid a singular limit
when Rds=0 and Lambda=1. This does not include bipolar, impact-ionization
or gate leakage currents, intrinsic channel charges, or solver stamps.

Finite differences cover 864 cases (including generalized materials and
external-series mode); 432 native silicon model-card comparisons validate
intrinsic current and saturation voltage across both polarities, all
three depletion modes, four mobility modes, and heating/reversal.

### BSIMSOI gate-induced junction leakage

`prepare_gate_induced_leakage` binds both GIDLMOD formulations with
asymmetric size-dependent GIDL/GISL coefficients, oxide/material scaling,
native poly depletion and body-field corrections. Signed currents into
physical drain and source are scaled by NF and M; all five physical
partials follow the same constitutive function. Ideal FD disables both
branches. Both 192-case finite-difference and 192-case native DC
matrices pass, including silicon/generalized materials and reversed
source/drain.

### BSIMSOI extrinsic terminal storage

`prepare_extrinsic_charges` binds nonlinear gate-to-drain/source overlap,
linear gate-to-backgate overlap, and the source/drain bottom-film and fringe
charges. The five pairwise charges have opposite signs at their second
terminal, so their contributions conserve charge exactly. The overlap node
is resolved from the gate-resistance topology (including gate-mid for
RGATEMOD=3); bottom-film storage remains active in ideal FD. Bottom-film
transition endpoints and capacitance densities are derived at preparation
from the ambient substrate state or explicit model overrides.

### BSIMSOI impact ionization

`prepare_impact_ionization` binds both IIIMOD formulations, including the
MOS avalanche ratio and the shared-ratio or independent bipolar avalanche
contribution. The high-field branch follows physical source/drain reversal.
It is disabled in ideal FD. The five channel-coordinate derivatives hold the
physical body-source and body-drain junction voltages fixed; two additional
partials support independently resolved body-resistance nodes. Currents include
physical polarity and instance multiplicity.

### BSIMSOI gate tunneling

`prepare_gate_tunneling` binds the six physical gate-current branches:
channel partition to source/drain, the two asymmetric edge currents,
body tunneling (accumulation/inversion), and body-contact tunneling. The
ordinary five physical partials are accompanied by an independent contact
partial. Native NF/M scaling, ideal-FD suppression of body tunneling, and
the separate contact area are preserved. The test matrix covers 768
derivative cases and 768 native DC cases, both materials, both polarities,
all depletion modes, both thermal modes, all gate-current selector pairs,
asymmetric contacts and reversed conduction. The native reverse IGC
stamp omits the backgate column while folding that derivative into its
effective source column; the test explicitly removes the resulting
`-Vds * dIgc/dVes` offset from the native terminal-current reference.
The Rust law uses the physical derivative instead. Native individual
IGS/IGD/IGCS/IGCD accessors are compared without a correction.

### BSIMSOI intrinsic charge (CAPMOD=2 and 3)

`prepare_intrinsic_charges` resolves the three native CV overdrive selectors and
three charge partitions, including body, backgate, opposite-type contact
area and inversion charge. It shares the zero-overdrive bulk factor with
the intrinsic drain law. Physical terminal charges and five-coordinate
Jacobians conserve charge and preserve physical drain/source orientation.
The native intrinsic QB/QD/QS values and finite differences cover 1,728
cases per CAPMOD across material, polarity, thermal, depletion, CV overdrive,
partition and contact-area selectors. CAPMOD=3 adds charge-centroid oxide
capacitance and surface-potential correction. Its physical oxide is derived
from TOX minus DTOXCV or the generalized-material EOT reference iteration,
including the native ordered size cache. Batch preparation shares the final
model-wide oxide and each size-specific zero-bias flatband reference.

### BSIMSOI RF, body resistance and active self-heating

Prepared gate electrode/relaxation conductances cover all four `RGATEMOD`
selectors, with gate relaxation using the channel's bias-dependent beta and
output conductance ratio. Body contact and distributed source/drain body
resistances preserve the native size-cache order and multiplicity. The
thermal residual is passive heat flow minus intrinsic channel dissipation
`Ids * Vds`; stored heat follows the passive thermal law. The native model
intentionally excludes bipolar and leakage power from this thermal row.
Analytic derivatives accompany gate relaxation and active heat.

The native DC distributed-body loading path clears `GGjsb` and `GGjdb`
while retaining the linearized junction equivalent sources. The resistor
reference therefore compares the actual native stamped equivalent sources
and separately checks the physical junction currents. A solver must use the
physical junction residual and its full Jacobian, not the native DC omission.

### BSIMSOI noise spectra

The source-referred noise preparation supplies the three `TNOIMOD`
channel models, both `FNOIMOD` flicker laws (including width normalization),
source/drain access and gate-electrode thermal noise, distributed body and
contact thermal noise, and gate and floating-body excess shot noise. Each
result is a one-sided current PSD in A²/Hz, before circuit transfer. It
preserves native multiplicity, the ambient-only source-body resistor noise,
and the native unswapped channel partition used by reversed gate shot noise.
Invalid negative/nonfinite densities are rejected; a zero raw body-contact
resistance uses the actual finite physical resistor rather than infinite
noise. The native clamped-terminal differential fixtures cover thermal and
flicker selectors, frequency, polarity, temperature and reversal. The
complete artifact carries these spectra through explicit injection pairs.

### BSIMSOI body junction transport and storage

`PreparedBsimSoiSetup::prepare_junctions(index, ambient_kelvin)` binds
independent source/drain temperature-dependent saturation densities,
diffusion, recombination, tunneling, neutral-body bipolar transport and
junction storage. The inputs are absolute kelvin and physical B-S/B-D
voltages; output current and charge signs follow physical polarity, with
source/drain identity retained in reverse operation. Effective junction
geometry, NF, NSEG and parallel multiplicity follow the native equations.
The neutral-body collector transfer is a separate physical D-to-S branch
with both bias derivatives. BJTOFF disables that transfer but does not
remove neutral-body recombination or its effective diffusion charge.
Ideal-FD mode disables the body junction contributions.

The storage law uses side-specific gate-sidewall depletion capacitance,
temperature corrections, grading, the native 0.9-potential linear
extension, and the TT-scaled neutral-body diffusion current. All subkernels
return analytic derivatives of their constitutive values. In particular
the reverse denominator floor and forward depletion extension are
differentiated as actual piecewise functions, rather than reproducing
the native suppressed or incomplete Newton tangents. The grading=1
logarithmic limit is evaluated without a removable singularity.

These conservative branch laws feed the complete prepared device assembly. The focused tests cover independent junction
current, asymmetric neutral-body collector and storage derivatives,
and independent native current and AC comparisons. Run
`cargo +nightly test -p model-compact-intrinsic --test bsim_soi_junction --test bsim_soi_neutral -- --include-ignored`.

Independent reference test: on Linux with ngspice 47 installed, run:

```sh
cargo test -p model-compact-intrinsic --offline --locked --test ngspice_oracle -- --ignored --nocapture
```

The three live native-oracle cases (default NMOS, default PMOS, and a parameter
batch overriding mobility, oxide thickness and legacy values) each compare
**883 numerical model values** against native ngspice 47 `showmod` output with
six-significant-digit reference tolerance. They all pass (2,649 comparisons).
An isolated temporary working directory is used for every oracle invocation,
so ngspice's parameter-check logs are removed automatically. These explicit
native tests are ignored in ordinary Cargo runs because ngspice is an optional
external executable; source-free unit tests cover the same default dependencies.

## HiSIM-HV1 / HiSIM-HV2 source-derived model preparation

`prepare_hisim_hv_model(&BoundParameters)` selects the actual HV1 or HV2
source-backed default program. The model versions are **not** merged, even where
model names overlap. The Rust tables encode **613 source-order rules for HV1**
and **738 for HV2**, backed by a **shared interned pool of 772 unique rules**
(579 identical definitions shared across the two source programs). The rules
live as a source-derived, version-independent `hv/rules.tsv` data catalog,
parsed **once per process** into typed rule values through `OnceLock`.
A second, separate one-time compilation resolves each family execution step to
its own canonical numeric destination/source slots; subsequent model/candidate
preparations use no rule-name lookup. The runtime Rust file contains only the
independent source-order execution programs. This eliminates duplicated
per-family Rust rule-constructor sequences instead
of suppressing the clone-regression quality gate. Each version retains its
own 613/738 rule index order, source `*Given` branching, copies, and 11
voltage-limit defaults. The data comes from
ngspice 47 `hsmhvset.c` and `hsmhv2set.c` with setter ID-to-slot mapping from
`hsmhvmpar.c` and `hsmhv2mpar.c` (same upstream commit as above).

- Canonical `version=1.24` for HV1 and `version=2.20` for HV2; explicit
  unsupported physical versions are rejected instead of silently resetting
  to a different model. The source dispatcher still recognizes the wider
  version-prefix family selection, independently of physical-version validity.
- Source **`*Given` bits** are preserved through setup: `COSYM=1` copies drain
  parameters to the source side even if earlier defaults populated those
  slots; explicitly given source-side values take precedence. The HV1 legacy
  `LDRIFT` and `RD26` overrides keep their original behavior.
- HV2 `CODEP=1` overrides the applicable earlier defaults; `CORDRIFT=1`
  disables `CORSRD` regardless of its explicit value. Forced model switches
  (including `NOISE`, `COLDRIFT`, obsolete `DLYOV` and `RTH0R`) are handled
  separately from conditional defaults.
- Model-level `LEVEL=73` comes from the parser dispatch, not a fabricated
  physics default. Invalid `CODEP`, `CODDLT`, `CORBNET`, oxide thickness and
  physically nonsensical HV1 `XQY` values are rejected. Missing values with no
  explicit upstream setup rule stay absent, not a made-up zero.
- Outputs are immutable, independent per candidate, and directly indexed by
  canonical numeric slot; the real device equations, temperature-dependent
  operating-point calculation and Jacobians remain separate tasks.

The six independent native reference tests run full `op` and `showmod` on
10 µm × 50 µm HiSIM-HV devices (avoiding invalid effective geometry). They
cover HV1/HV2 NMOS/PMOS, symmetry, depletion, and non-default source/overlap
parameters. They check the prepared values against hundreds of native ngspice
47 C-model outputs, not against generated Rust expectations:

```sh
cargo test -p model-compact-intrinsic --offline --locked --test hisim_hv_oracle -- --ignored --nocapture
```

The tests run ngspice in isolated temporary directories to avoid stray
`*check.log` outputs; the five source-free HV preparation unit tests run in
normal Cargo test CI.

## HiSIM-HV1 / HiSIM-HV2 instance setup and size binning

`prepare_hisim_hv_instance(&PreparedHiSimHvModel, &BoundParameters)` implements
the per-device defaulting in `hsmhvset.c` / `hsmhv2set.c`. Its immutable
`PreparedHiSimHvInstance` holds exact C-source instance values, SPICE IC
voltages `[VDS, VGS, VBS]` (0 to 3 components provided), a binning geometry,
and a model-slot-indexed buffer of the size-dependent parameter values.

- Explicit instance values override model-derived values; the latter include
  the independent body/gate resistance, electrothermal/substrate selectors,
  source/drain drift lengths and overlap lengths. The original `*Given` bits
  are retained on the prepared model to distinguish an explicit model value
  from a filled source default when applying per-instance symmetry.
- HV1 and HV2 **do not share symmetry semantics**. HV1 conditionally
  overwrites `LOVERS` from `LOVERLD` then unconditionally copies `LOVERS`
  to `LOVER`; HV2 conditionally fills `LOVER` from `LOVERLD` and `LOVERS`
  from `LOVER`. Explicit model or instance source-side overrides suppress
  the appropriate symmetric drift copies. The HV1 instance `LOVER` alias
  override remains source-ordered; HV2 instance `SUBLD1/SUBLD2` values are
  rejected because upstream silently inactivates them.
- All remaining unassigned **scalar** instance fields use the zero values
  of the C device allocation, including `OFF`, `NSUBCDFM`, and the unused
  HV2 substrate-length fields. The `IC` parameter stays a genuine optional
  vector and is separately normalized to three initialized voltages.
- Invalid L/W/NF/M, nonpositive corrected binning dimensions, overflowing
  binning divisors/results, invalid per-instance `CORG/CORBNET` selectors and
  ill-formed IC vectors produce explicit errors rather than silent changes.
- Binning follows ngspice's `BINNING(name)` macro exactly for **92 HV1 and
  95 HV2** model parameters enumerated in `hv/binning.tsv`. These are the
  *only* parameters stored in the size-dependent buffer. Other model params
  retain their ordinary prepared-model values:

  `Lgate = L + XL`, `Wgate = W/NF + XW`,
  `Lbin = (Lgate * 10^6)^LBINN`, `Wbin = (Wgate * 10^6)^WBINN`,
  `Pbin = P + LP/Lbin + WP/Wbin + PP/(Lbin*Wbin)`.

  The symbols `LP`, `WP` and `PP` here denote the parameter-specific
  coefficients prefixed with `L`, `W` and `P`, not the particular named
  model parameter `LP`. All coefficients are evaluated in native C `f64`
  precision and looked up by a compiled numeric slot table created once
  per family. The gate dimensions are **not** the later model's effective
  electrostatic channel dimensions.

Six optional independent ngspice 47 `op`/`show` instance tests validate **all
37 numeric scalar fields** exposed by the C instance model for each case:
HV1/HV2 defaults, each version's symmetry and overridden geometry, and
explicit model-`*Given` precedence. That is **222 native instance parameter
comparisons**. These extend the six native model tests (3,979 checked model
values) and three BSIMSOI model tests (2,649 values) to **6,850 comparisons**
across 15 live C reference cases. Seven non-native instance tests validate every
source `BINNING` entry, all four coefficient terms, variant differences,
IC-vector lengths, invalid geometry and candidate independence. The C
`BINNING` arithmetic itself is checked against source-macro algebra and
nontrivial numerical fixtures, **not yet by directly reading ngspice's private
`pParam` structures**.

```sh
cargo test -p model-compact-intrinsic --offline --locked --test hisim_hv_oracle -- --ignored --nocapture
```

These native tests use separate temporary directories; `ngspice` is optional
and the default Cargo suite covers the source-independent requirements.

### Prepared model, instance and temperature provenance

The prepared HV1/HV2 model is the *source* for an instance's size-binning,
effective geometry, transport geometry and inherited instance defaults;
the prepared instance is likewise the source for its current temperature
candidate. **Pairing arbitrary same-family objects was insufficient**: it
could silently combine different valid device equations even though their
`ModelVariant` matched.

Preparation now embeds **private, clone-stable `Arc<()>` identities** at
model and instance creation. Every model+instance entrypoint checks exact
model provenance, and junction diode/charge thermal preparation additionally
checks that the `PreparedHiSimHvTransport` was constructed from that *same
instance*. A mismatched pair returns `ModelError::MismatchedPreparedContext`,
while an actual wrong family still returns `WrongModelScope`. Derived value
`PartialEq` remains unchanged for separate equal-valued cards, and cloning
a prepared model/instance/transport retains provenance correctly. These
private identities require one token allocation per model and instance,
plus a cheap reference-counted handle on each thermal candidate, and no
per-Newton lookups or allocations. Transport is `Clone`, not `Copy`, so its
reference-counted provenance is preserved safely.

Four new source-free tests in `tests/hisim_hv_prepared_context.rs` cover
HV1/HV2 cross-model rejection in all six preparation entrypoints, cross-
instance temperature-state rejection, full valid cloned-context roundtrips,
and rejection of equal-valued **independently prepared** model cards.

## HiSIM-HV effective channel geometry and leading temperature laws

`PreparedHiSimHvInstance::effective_geometry()` exposes source-faithful
metallurgical **channel length, width, lateral-diffusion and capacitance widths**,
as well as total per-finger widths, small-device gate correction, STI width and
channel-length-modulation factor. These values come from the beginning of
`hsmhvtemp.c` / `hsmhv2temp.c`; the earlier binning geometry is a **different**
input expressed in microns. Source `modelMKS` conversion matters:

- `ll_mks = LL / 100^LLN`, `wl_mks = WL / 100^WLN`;
  `length_delta = ll_mks / (Lgate+LLD)^LLN` and
  `width_delta = wl_mks / (Wgate+WLD)^WLN`, with meters as dimensional input.
- `dL = XLD + length_delta`, `dLLD = XLDLD + length_delta`;
  `Leff = Lgate-(dL+dLLD)`. Similarly `dW = XWD+width_delta`,
  `dWLD = XWDLD+width_delta`, `dWCV = XWDC+width_delta`;
  `Weff = Wgate-2*dW`, with separate lateral-diffusion and capacitance widths.
  C rejects nonpositive **Leff/Weff** as fatal; Rust returns an error and
  rejects nonfinite dependent geometry instead of emitting NaN.
- The short-device `WL1/WL1P`, `WL2/WL2P`, `WSTI/WSTIL/WSTIW` and `CLM5/CLM6`
  expressions are calculated using the source **micrometre-scale LG/WG** values.
  This geometry stage is temperature-independent despite living in `*temp.c`.

`prepare_hisim_hv_temperature(model, instance, circuit_temperature_kelvin,
local_self_heating_kelvin)` then supplies a separate immutable
`PreparedHiSimHvTemperature` for the **shared leading subset** of HV1/HV2
`hsmhvtemp_eval.h` / `hsmhv2temp_eval.h`. It preserves the source C constants
(`QE=1.6021918e-19`, `KB=1.3806226e-23`, intrinsic `Nin0=1.04e16 m^-3`) and
keeps *three* temperatures distinct: nominal `TNOM[°C]+273.15`, ambient device
`CKTtemp + DTEMP`, and the latter plus local self-heating. The former two
are never silently replaced by the self-heating value.

- Model/instance-size-binned `EG0`, `BGTMP1`, `BGTMP2` determine the nominal
  bandgap and its temperature-dependent value and derivative, with an explicit
  invalid-domain check before the square root.
- The `EGIG`, `IGTEMP2`, `IGTEMP3` source expressions determine gate-current
  bandgap roots; `QE/(KB*T)` supplies inverse thermal voltage and its derivative.
- `Nin0 * (T/Tnom)^(3/2) * exp(-Eg*beta/2 + Egtnom*betatnom/2)` and its
  source analytic derivative supply the intrinsic carrier concentration.
  Parameter-name resolution is compiled once per model family into an
  eight-slot numeric lookup table with `OnceLock`; subsequent temperature
  evaluations (including per-iteration local thermal rise and trial states)
  perform only direct numeric slot accesses, without string lookup or setup
  allocation. Inputs that produce nonphysical temperatures, negative bandgaps,
  or nonfinite concentrations fail explicitly.
- These are **not** the full physical compact models: mobility temperature
  terms, velocity/current laws, charges, capacitance Jacobians, depletion,
  self-heating state integration, and noise are still outstanding.

Two additional native ngspice-47 integration tests run **six physical-geometry
subcases** across HV1/HV2: fatal negative effective length, fatal negative
effective width, and accepted corrected dimensions, using the actual C error
messages (note that ngspice sometimes returns process exit status 0 even when
OP analysis aborts). They extend the **15 native numeric-comparison cases** to
**17 native tests**, retaining **6,850 direct numerical comparisons**. The
source-math geometry equations are checked with nontrivial model-MKS/binned
parameter fixtures, while **five temperature tests** check nominal bandgap,
separate `DTEMP`/self-heating, source coefficients, physical-domain rejection,
analytic derivatives against independent central differences, and repeated
candidate isolation over 256 temperature evaluations. There are now **29
source-free tests**, plus the 17 optional native oracles.

```sh
cargo test -p model-compact-intrinsic --offline --locked --test hisim_hv_instance
cargo test -p model-compact-intrinsic --offline --locked --test hisim_hv_temperature
cargo test -p model-compact-intrinsic --offline --locked --test hisim_hv_oracle -- --ignored --nocapture
```

## HiSIM-HV mobility, velocity and electrothermal precomputation

`PreparedHiSimHvInstance::transport_geometry()` evaluates the
**temperature-independent** sections of ngspice 47 `hsmhvtemp.c` and
`hsmhv2temp.c`: source/drain STI layout half lengths, DFM (only `CODFM=1`
with an instance `NSUBCDFM` explicitly supplied), phonon mobility with
width/length/area and layout multipliers, surface roughness, `VMAX0`,
`NINVD0`, and thermal-resistance geometry `RTHtemp0`.

- C loops over an **integer** `i < NF` even though NF is real: fractional NF
  uses `ceil(NF)` harmonic-sum terms divided by the original real NF. The
  Rust implementation preserves that behavior up to native C integer bounds.
- `MUESTI1` and binned `VMAX` are converted from the source's centimeter
  values (`/100`), and DFM `NSUBCDFM`/`NSUBC` use cm^-3 to m^-3 conversion
  before logarithms. Source C Given flags control DFM activation.

`prepare_hisim_hv_transport(model, instance, circuit_temperature_kelvin,
local_self_heating_kelvin)` returns a fresh immutable
`PreparedHiSimHvTransport` containing the leading `PreparedHiSimHvTemperature`
and the shared HV1/HV2 transport expressions. One call computes both stages,
preventing stale thermal inputs from being reused with a different instance.

- `MPHN0`, `MPHN1` and their analytic derivatives use binned `MUETMP`
  and the already prepared phonon-scattering coefficient.
- Saturation velocity and its derivative preserve `COTEMP`: all modes use
  heated temperature in the denominator; mode **2** also uses it in the
  numerator, while other modes use ambient `CKTtemp+DTEMP` there.
- `NINVD` has the same numerator branch; its local self-heating derivative
  is zero when `COTEMP != 2`.
- `RTH` and `POWRATIO` use ambient device temperature regardless of local
  heating. `POWRATIO` uses `Fn_SL` then `Fn_SU` smoothing rather than a hard
  clamp. Binned `RTH0` is converted to MKS (`/100`).
- HV2 `CODEP=1` adds depletion phonon/velocity coefficients and derivatives.
  HV1 has no depletion branch.
- Canonical slots are compiled per family with `OnceLock`. Layout powers,
  DFM logs and finger sums run during instance preparation, not each Newton
  temperature evaluation.
- A genuine **passive thermal branch**, `HiSimHvThermalBranch`, is present
  when the prepared instance's `COSELFHEAT` is enabled. Native source
  `hsmhv[2]ld.c` defines `Gth = 1/max(Rth,1e-4)` W/K, `Ith=Gth*deltemp`,
  `Qth=Cth*deltemp`; `hsmhv[2]set.c` and `*temp.c` give
  `Cth=CTH0*100*(M*Weff*NF)` J/K. The branch returns conductance,
  heat capacity, dissipated heat and stored heat; these are the passive
  thermal residual/Jacobian and energy-storage coefficients. The separate
  `evaluate_hisim_hv_generated_heat` function now couples **actual supplied
  drain-current and analytic current-derivative results** to this branch,
  but generating the physical drain current remains the outstanding kernel. A nonzero trial local-temperature rise
  requires an enabled instance `COSELFHEAT`; when disabled, ngspice never
  has a thermal node or a corresponding rise, so the transport API rejects
  that inconsistent input rather than silently evaluating fictitious heating.

### Source-faithful HiSIM-HV generated heat and thermal-row Jacobian

`evaluate_hisim_hv_generated_heat(&PreparedHiSimHvTransport,
HiSimHvDrainBias, HiSimHvDrainCurrent)` consumes a **physical drain current**
`Ids`, its six explicit intrinsic/external voltage derivatives (`gds`, `gm`,
`gmbs`, `gds_ext`, `gm_ext`, `gmbs_ext`) and its self-heating derivative
`gmT`. The model kernel must supply those values in native HiSIM-HV C
coordinates; there is deliberately **no fake or simplified MOS current
model**. The returned `HiSimHvGeneratedHeat` contains the limited power,
seven corresponding chain-rule derivatives, passive-minus-generated DC
thermal residual, and source-exact seven-column thermal Jacobian row.

Both upstream `hsmhvld.c` and `hsmhv2ld.c` use the following rules:

1. If `vds * (vdse-vds) < 0`, use internal `vds` for heat generation.
   Otherwise, if the **binned** `POWRAT == 1` exactly, use external `vdse`
   regardless of temperature-smoothed `POWRATIO`. Otherwise,
   `Veffpower = vds + POWRATIO * (vdse-vds)`.
2. Raw power is `Praw = Ids * Veffpower`. Smooth ceiling is the native
   `Fn_SU(Praw, xmax=SHEMAX*Gth, delta=0.1*Gth)`, with
   `arg=xmax-Praw-delta`, `root=sqrt(arg²+abs(4*xmax*delta))`,
   `P=xmax-(arg+root)/2`, and `dP/dPraw=(1+arg/root)/2`.
   All seven derivative terms use that exact same limiter derivative.
3. The temperature equation is `Ith-P` with dynamic `Qth=Cth*deltemp`.
   The electrical thermal-row columns are source `ydc_t` entries
   `(-dP_dVdse, -dP_dVds, -dP_dVgs-dP_dVgse,
   dP_dVdse+dP_dVgse+dP_dVbse,
   dP_dVds+dP_dVgs+dP_dVbs, -dP_dVbs-dP_dVbse)` for external drain,
   internal drain, internal gate, external source, internal source and
   internal body respectively. Native PMOS multiplies **only the electrical
   columns** by `model->type=-1`; the thermal diagonal is `Gth-dP_dT`
   without that polarity multiplier. Electrical row entries sum to zero
   by voltage-reference invariance. The thermal dynamic diagonal is `Cth`
   and is **not** part of the DC Jacobian.

All geometry, temperature, source parameters and original polarity mode are
resolved before evaluation; per-current power calculation performs no
parameter-name lookups and allocates no buffers. Disabled `COSELFHEAT`
returns no generated-heat branch. Finite input/output domains are checked
explicitly. Six additional source-free tests independently check the
voltage-partition cases, exact `POWRAT=1` with a non-unity smoothed ratio,
`SHEMAX` smooth limit and derivative, complete NMOS/PMOS nodal stamps,
all seven analytic derivatives against finite differences, active ceiling
threshold and invalid-input behavior. These are **source-algebra/chain-rule
regressions**; the complete-device DC/AC/transient comparisons are described
in the assembled HiSIM-HV section below.

A separate **opt-in native ngspice C oracle**
`tests/hisim_hv_heat_oracle.rs` locates the pinned ngspice 47 source checkout
(commit `972dbf45`), extracts the *verbatim* `Fn_SU` macro and entire native
self-heating power calculation from both `hsmhvld.c` and `hsmhv2ld.c`, then
compiles them independently through the **existing managed `sccache cc`**
into an auto-cleaned temporary executable. It now additionally extracts the *verbatim native C thermal Jacobian-row
assignments* `ydc_t` and preserves source polarity multiplication on the six
electrical columns (not the temperature diagonal). It compares **1,440
source-code cases × 23 native C scalar outputs = 33,120 values** against
Rust: effective power voltage, limited power, six electrical/one thermal
power sensitivities, limiter slope, thermal conductance, heat flow/capacity
and stored heat, **plus all seven native C Jacobian-row entries**. Cases
span four POWRAT/SHEMAX/RTH configurations, three local temperatures, five
internal/external drain-voltage pairs (including reverse and zero crossing),
six current values including zero, negative and power-limited, and both
NMOS and PMOS polarity (720 cases per HV family). It passed
in both C source families independently; source extraction also fails if
the source structure/revision unexpectedly changes. The checkout is located
in `projects/ngspice` or `ngspice` beneath an ancestor of the crate and does
not need an environment variable. Run explicitly:

```sh
cargo test -p model-compact-intrinsic --offline --locked \
  --test hisim_hv_heat_oracle -- --ignored --nocapture
```

This oracle tests **actual upstream C power and derivative statements**,
not a second hand-coded approximation, but does not claim that the full
SPICE device currents or solver thermal integration are implemented.

### Physical HiSIM-HV gate-to-source/drain edge tunneling currents

`prepare_hisim_hv_edge_tunneling(model,instance)` now compiles the **original
independent gate-edge leakage `Igs`/`Igd` subbranches** from ngspice 47 HV1
`hsmhveval.c` and HV2 `hsmhv2eval.c`, gated by the original `COIIGS != 0`
model selector. These are *direct* gate-to-source/drain terms, not the
additional inversion-induced `Igate`, Fowler-Nordheim `Ifn`, gate/body
`Igb`, or complete external terminal gate current (whose native stamping
combines and signs them according to channel mode and `GLPART1`).

The original preparation sources `hsmhvset.c` and `hsmhv2set.c` convert
size-binned `pParam.GLKSD1 = bin(GLKSD1)/100`, `pParam.GLKSD2 =
100*bin(GLKSD2)` and `modelMKS.GLKSD3 = 100*model.GLKSD3`. Native
source bias equations are `A = (GLKSD1_MKS/1e6)*Weff*NF`,
`Igs_raw = A*exp(TOX*(GLKSD3_MKS-GLKSD2_MKS*Vgs))*Vgs²/TOX²`
and `Igd_raw` with `Vgs-Vds` substituted for `Vgs`. Original C
**reverses the sign for nonnegative respective voltage**. Both have
analytic `dI/dVgs`, and the drain-side `dIgd/dVds = -dIgd/dVgs`;
body/temperature slopes are exactly zero. The returned
`HiSimHvEdgeTunnelingCurrents` contains source and drain direct terms with
instance `M` scaling. Their original sign is retained as `Igs`/`Igd`;
solver coupling will add the native terminal partition signs later.

The original binned-current densities and exponent coefficients are
compiled once per fixed device geometry/model, leaving a trial fast path
with no parameter lookup, binning, geometry processing or allocation. Three
Rust tests cover HV1/HV2, derivative verification by central differences,
selector gating, native `M` scaling, positive/negative/zero biases, and
nonfinite-domain rejection. The optional original-source C oracle
`tests/hisim_hv_edge_tunneling_oracle.rs` extracts the **literal complete
`Igs` and `Igd` branches** and the corresponding 3 source unit-conversion
statements and `COIIGS` guard from pinned ngspice 47. Its managed `sccache
cc` C harness streams inputs concurrently with stdout draining to prevent
pipe backpressure, cleans temporary compilation files and validates **4,320
independent native-C cases × 10 current/conductance/body/thermal fields =
43,200 numeric comparisons**. Cases span both source families, three
GLKSD model sets, two oxides, three widths, two M multipliers, both COIIGS
modes, six signed internal gate biases and five internal drain biases.

```sh
cargo test -p model-compact-intrinsic --offline --locked \
  --test hisim_hv_edge_tunneling_oracle -- --ignored --nocapture
```

Overall reference coverage is now **65 source-free Rust tests**, **23 native
reference tests**, and **95,806 original-source/executable numeric
comparisons**, covering multiple *physical subcomponents* rather than full
self-consistent nonlinear MOSFET I/Q or solver-level DC/AC/tran parity.

### Additive HiSIM-HV body/lateral-field terminal charge

`prepare_hisim_hv_lateral_field_charge(model, instance)` now prepares the
**complete independent `XQY1/XQY2` body-bias-induced lateral-field charge
increment** from the pinned original ngspice HV1/HV2 source files. This is
one additive part of the larger `Qy` physical charge equation, *not* a
replacement for the remaining nonlinear channel/drift charge laws.

Original HV1 `hsmhvtemp.c` and HV2 `hsmhv2temp.c` prepare
`cqyb0 = 1e6 * Weff*NF * XQY1 / pow((L+XL)*1e6, XQY2)` using the
original micrometer gate-length conversion; this correction uses
**internal `Vbs`** rather than junction `vbs_jct` or external body bias.
Native `hsmhveval.c`/`hsmhv2eval.c` add `Qy += cqyb0*Vbs` and
`dQy/dVbs += cqyb0` only if `XQY1!=0`. Native `COADOV==1` then adds
`M*Qy` to the gate and `-M*Qy` to the drain, with equal-and-opposite
body-voltage derivatives. The prepared result exposes the raw coefficient
and correctly `COADOV`-gated, `M`-scaled coefficient; its `evaluate(&self,
internal_vbs)` performs one multiply and returns both conservative charge
increments plus the analytical gate-body derivative. The preparation has
no per-Newton model lookup or dynamic power law.

Three new source-free Rust tests cover both original versions,
positive/negative XQY1, exact charge conservation, body-capacitance
finite differences, disabled `COADOV`/zero XQY1, and nonfinite voltage
rejection. The **independent original-C oracle**
`tests/hisim_hv_lateral_field_oracle.rs` extracts actual `cqyb0` geometry,
`Qy`-increment and **gate/drain charge/Jacobian stamp statements** from
both original ngspice 47 model files. Compiled using managed `sccache cc`
into autocleaning temporary files, it passes **864 original C cases × 7
coefficient, charge and Jacobian values = 6,048 numerical comparisons**:
two model versions, three XQY1 values (zero/positive/negative), three
XQY2 exponents, three geometries, two M multipliers, both COADOV modes,
and four internal body biases. Run explicitly:

```sh
cargo test -p model-compact-intrinsic --offline --locked \
  --test hisim_hv_lateral_field_oracle -- --ignored --nocapture
```

The crate now has **65 source-free Rust tests**, **23 opt-in native reference
tests**, and **95,806 independent source/executable numerical comparisons**.
These are physical additive component checks rather than complete intrinsic
MOS channel I/Q or operating-point/transient solver conformance.

### Coupled nonlinear HiSIM-HV lateral-field charge

The complete native lateral-field law combines the existing body-dependent
`XQY1/XQY2` term with the gate/drain field contribution
`-1.3*epsilon_si*Wcv*M*wdpl*(1-clm1)/XQY * (Vds-Idd/(beta*Qn0))`.
The transport drop is zero in native `flg_noqi` regions or when `Idd < 1e-15`;
HV1 applies its native positive-XQY minimum of 1 nm. The expression uses the
same solved charge/transport state, including all four local derivatives,
and is exposed by `evaluate_with_parasitics` as `lateral_gate_charge_c`.
Subtract that charge from the intrinsic drain; source and bulk are unchanged.
The coupled native oracle measures 3,360 paired operating points with the
lateral mechanism toggled. In nearly depleted cases the native subtraction
of endpoint potentials magnifies floating-point error when divided by Qn0;
the comparison propagates a 16-epsilon endpoint rounding budget through
that sensitivity, without changing the physical law or its derivatives.
Independent finite differences check the intrinsic and thermal derivatives.

### Physical and constant HiSIM-HV overlap charge network

The prepared overlap evaluator implements the original constant, simplified
and doped surface-potential branches, including original-given capacitance
semantics, separate physical source/drain geometry, and HV2 QOVADD. The
analytic modes use the native two-step depletion construction and cubic near
flatband; mode 2 also limits the potential using the smoothed inversion bound.
Mode 1 reuses the monotone native Poisson solver, and both families use the
native bandgap confinement in overlap accumulation. Doped charge is split
between intrinsic and external voltages by CVDSOVER. Reversal exchanges the
physical source/drain parameters before evaluating normalized coordinates.
The overlap-specific charge vectors conserve charge independently. All 6,720
forward and 3,840 reverse paired native OPs and independent seven-coordinate
finite differences passed. The mode-1 minority charge is evaluated as a
rationalized difference to retain very small inversion density.

The coupled evaluator's quasistatic_charge_network() assembles intrinsic channel
plus lateral, physical overlap and gate/body overlap, independent external
overlap, and gate-to-prime pairs (constant overlap plus fringing). The prime
pair's other node receives the negative of its reported gate-oriented charge.
The returned rows and derivatives are in normalized source-referenced
coordinates; physical reversal must also swap the source/drain rows. Junction
charges and NQS state remain separate mechanisms. The 1,536 paired native AC
constant/overlap/fringing cases validate the assembled network.

### HiSIM-HV non-quasistatic channel charge

CONQS enables independent, signed inversion and bulk charge state coordinates.
The constitutive kernel exposes equilibrium targets, native bias-dependent
relaxation times (DLY1, DLY2 and DLY3), and residual/storage rows in the form
(Qstate - Qequilibrium)/tau + dQstate/dt = 0. Terminal charge partition is
conservative. Each row supplies six analytical derivatives with respect to
Vgs, Vds, Vbs, temperature and both state coordinates. No timestep or previous
charge is stored in the model; the solver owns its integration method and
history. Use parasitic_charges with the trial channel charges, rather than
adding trial charges to the assembled quasistatic network.

The native AC reference compares paired QS/NQS circuits at 100 MHz, 1 GHz
and 10 GHz across both model variants, polarities, orientations, temperatures,
geometries and delay cards: 11,520 cases. Independent off-equilibrium trial
rows are tested by fourth-order finite differences and conservation checks.

### HiSIM-HV enhancement-mode channel noise

The prepared channel noise evaluator uses the native one-sided, source-referred
thermal, flicker and induced-gate drain/source current spectra. The physical
noise input is the same solved channel, access, overlap and local temperature
state used by the current and charge evaluations. The native unblended Alpha,
channel-length modulation, source inversion density and drift/diffusion integral
feed the thermal and induced-gate shape factors. Flicker uses a stable log1p
divided difference at equal endpoint carrier densities. Multiplicity and the
native trap-density, interface-capacitance and mobility-correlation units are
applied exactly once. CONQS excludes equilibrium channel gate charge from the
induced noise capacitance, as in the original evaluator.

The native source-resolved noise oracle measures 6,144 combinations with a
unit drain transresistance, including 1 kHz, 1 MHz and 1 GHz, both families,
polarities, directions, temperatures and geometries, and mechanism-selective
cards. Near depletion the original endpoint subtraction loses significant
relative accuracy in Pds; the comparison propagates the endpoint ULP bound
through the squared-current law while retaining the ordinary relative and
absolute criteria. The Rust difference solve does not lose that precision.

HV2 CODEP=1 uses the same flicker constitutive law with the actual accumulation
charge, native accumulation cutoff, and the surface longitudinal field shared
with the depletion transport mobility. The charge area uses the capacitance
width, distinct from the conducting channel width. Channel thermal and
induced-gate noise are explicitly disabled by the native depletion selector.
All 4,608 additional native source-resolved depletion noise points pass the
ordinary relative and absolute criteria, including a separate capacitance-width
card, both polarities, reversed bias, cutoff, frequency and mechanism selectors.

### Physical HiSIM-HV2 nonlinear drift resistance

The CORDRIFT preparation binds the drift geometry, local-temperature mobility,
velocity saturation and carrier density, overlap-controlled depletion, junction
depth, substrate depletion multiplier and physical drain/source sheet resistance.
The evaluator shares the physical drain-side overlap solution with the charge
network, including when COADOV disables the charge stamp. The two physical
branch currents retain independent intrinsic and external voltages, temperature,
drain/source prime drops and optional substrate voltage (ten coordinates).
The drain resistance uses the native smooth upper limit and the branch
resistances include multiplicity and the native minimum resistance; thermal
spectra use the physical, unclamped resistance.

All 5,120 native isolated-device operating points compare physical branch
currents using measured internal drain and source voltages, with five drift
cards, both polarities and directions, temperatures, multifinger geometries,
and optional substrate nodes. Independent fourth-order finite differences
verify all ten coordinates for both currents and drain resistance.

### Physical HiSIM-HV1/HV2 external fringing capacitance

`prepare_hisim_hv_fringing(model, instance)` now prepares a real, original
HiSIM-HV source/drain fringing capacitor pair once per stable device. The
result `PreparedHiSimHvFringing` contains C's unscaled `cfrng`, the
instance-multiplied and model-`COADOV`-gated capacitance, and the original
output-gate status. Its `evaluate(Vgse,Vdse)` computes native
`Qfd=Cfrng*(Vgse-Vdse)` and `Qfs=Cfrng*Vgse`, including `M`. Both use
**external** gate/source and drain/source voltage coordinates. In C, these
positive gate-oriented charges are added to the drain/source-prime rows with
*negative sign*, and the Jacobian contributions are `+C` on the drain row's
external drain voltage and `-C` on both drain/source-prime rows' external gate
voltage. Both local thermal derivatives vanish. Model `COADOV!=1` disables
the native output *stamping* without deleting the geometrically prepared
coefficient, preserving the original output path.

The static coefficient is taken exactly from ngspice 47 HV1 `hsmhvtemp.c`
and HV2 `hsmhv2temp.c`: `cfrng = C_EOX / (C_Pi/2) * Weff*NF *
ln(1 + TPOLY/TOX)`, with **original `C_EOX=3.453133e-11 F/m`** and
original π precision. This is distinct from nonlinear `CGSO`/`CGDO` overlap
charge, which remains part of the pending intrinsic physical kernel. Model
`TOX/TPOLY`, computed `Weff*NF`, instance `M`, and `COADOV` are resolved at
preparation, with only two scalar multiplies on the trial-voltage path.

Three source-free Rust tests cover both variants, finite-difference analytic
bias derivatives, zero stamped charge with `COADOV=0`, multiplicity, and
nonfinite terminal voltage rejection. The **verbatim source-C oracle**
`tests/hisim_hv_fringing_oracle.rs` extracts both original capacitance and
charge statements (plus source output-gate condition), compiles with managed
`sccache cc` into auto-cleaned temporary files and verifies **432 C cases ×
six raw/stamped coefficients and charges/derivatives = 2,592 numeric matches**
for two families, three oxide/poly configurations (including zero poly),
three widths, three multipliers, both output modes and four bias pairs.
Run `cargo test -p model-compact-intrinsic --offline --locked --test
hisim_hv_fringing_oracle -- --ignored --nocapture` against the pinned ngspice
47 source checkout.

The component oracles cover model preparation, electrothermal power/Jacobian,
substrate junction Q/C, physical diode I/G and external fringing components.
Complete-device qualification is documented below.

### Physical HiSIM-HV source/drain junction diode currents

`prepare_hisim_hv_junction_diodes(model, instance, transport)` now compiles
all temperature-dependent saturation/leakage, forward-transition and bias-
independent coefficients once for the current candidate temperature. The
returned `PreparedHiSimHvJunctionDiodes::evaluate(bias)` then computes the
**original physical substrate-drain and substrate-source diode
I/V laws** for both HiSIM-HV families, returning `Ibs`/`Ibd`, analytic
`dI/dV` (`Gbs`/`Gbd`) and local `dI/dT` in
`HiSimHvJunctionCurrents`. Source files are the full upstream ngspice 47
HV1 `hsmhvtemp_eval.h` and `hsmhveval.c` PART-4 diode branches, and HV2
`hsmhv2temp_eval_dio.h` and `hsmhv2eval_dio.c`. These diode currents are
physically real source components, distinct from the still-pending complete
intrinsic MOSFET Ids and terminal charges.

- Separate original source/drain area × junction current density plus full
  perimeter × sidewall density, and **second** saturation set with `XTI2`.
  Current densities use the source's exact nominal/device bandgap, inverse
  thermal voltages and historical electron-charge/Boltzmann constants:
  `J(T)=JS0*exp((Egtnom*betatnom-Eg(T)*beta(T)+XTI*ln(T/Tnom))/NJ)`.
  HV1 uses shared JS0/NJ/VDIFFJ and reverse coefficients with independent
  junction areas/perimeters; HV2 preserves independent drain/source binned
  `JS0D/JS0S`, `NJD/NJS`, `VDIFFJD/VDIFFJS`, `CISBKD/CISBKS`, and original
  per-side `XTI`, `CTEMP`, `CVB`, `CISB`, `DIVX` parameters.
- The forward-voltage continuation is the native
  `Vt=(NJ/beta)*ln(1+VDIFFJ*(T/Tnom)^2/(Is+1e-50))`. Below Vt, the diode
  exponential has exactly the original extreme reverse exponent cutoff:
  `-34` for HV1 and `-102` for HV2. Above Vt the source linear tangent
  continues the exponential with a temperature-dependent tangent and
  transition voltage; the mathematical derivatives account for movement of
  the boundary with local temperature.
- Reverse leakage is the original temperature-corrected secondary
  saturation term `Is2*CISB*exp(CTEMP*(T/Tnom-1))`, exponential voltage
  tails involving `CVB` and (HV1) `CVBK`, the direct `CISBK` term, and
  additional `DIVX*Is2*V` continuation. HV1 and HV2 have different source
  reverse-exponential limiting rules, retained individually.
- The analytic `dI/dT` is nonzero only for an enabled thermal node **and**
  nonzero binned `RTH0`, exactly as the source's setup/evaluation split.
  When inactive, ambient `CKTtemp+DTEMP` is used and local dI/dT is zero.
  Native `M` multiplication is applied to both current and conductance and
  temperature sensitivity. Extra **solver `gmin` is not a diode property**,
  so it is deliberately excluded.
- A numeric slot table is compiled once per family; **all temperature and
  instance-dependent coefficients, including `exp`/`log` terms**, are prepared
  once for a fixed temperature candidate. The per-Newton voltage-only
  `evaluate` call touches no parameter slots, model/instance input objects or
  temperature-exponential prelude. Reprepare when self-heating changes
  temperature; reuse indefinitely for repeated ambient-temperature DC bias
  evaluations. Real physical input-domain
  violations and nonfinite results propagate as explicit model errors.

Four additional source-free diode tests exercise both original source/drain
families, zero-area default behavior, analytic voltage and local temperature
derivatives checked independently via central differences across forward and
reverse biases, the no-selfheat and binned RTH0=0 branches, HV2 source/drain
asymmetry, and multiplier scaling. The **opt-in verbatim upstream C oracle**
`tests/hisim_hv_diode_oracle.rs` extracts both full temperature-dependent
junction-saturation prelude blocks and the entire original C diode I/V
sections, then compiles them with **managed `sccache cc`** in a self-cleaning
`tempfile` directory. It directly matches **378 actual C cases × six native
outputs = 2,268 numerical comparisons**: source/drain current, conductance,
and local temperature sensitivity. Coverage includes three parameter sets,
three heated temperatures, three source/drain geometries including zero,
seven signed voltage combinations, and both versions. Run:

```sh
cargo test -p model-compact-intrinsic --offline --locked \
  --test hisim_hv_diode_oracle -- --ignored --nocapture
```

The diode comparisons are component numerical conformance; the complete
device witnesses independently exercise their assembled circuit equations.

### Physical HiSIM-HV source/drain junction depletion charge

`prepare_hisim_hv_junction_charges(model, instance, transport)` now
compiles area, sidewall/gate-edge geometry, C0, MJ, PB, TCJ and temperature
corrections once for a fixed thermal state. The returned immutable
`PreparedHiSimHvJunctionCharges::evaluate(bias)` computes both **real** bulk-source/bulk-drain junction *depletion* charge
branches from the full original HV1 `hsmhveval.c` PART-4 source and HV2
`hsmhv2eval_dio.c` charge section. `HiSimHvJunctionCharges` returns source
and drain `Q`, the analytic local `dQ/dV` (`Capbs`/`Capbd`) and `dQ/dT`
(`Qbs_dT`/`Qbd_dT`). These are genuine physical charge components; the
independent diode I/V currents and intrinsic MOS channel charges remain to
be implemented, not substituted by a generic approximate MOS equation.

The source and drain have separate area (`AS/AD`), perimeter (`PS/PD`),
multiplier (`M`), and temperature coefficients. The original geometry
branch is exact: if junction perimeter exceeds `Weff*NF`, ordinary sidewall
uses `perimeter-Weff*NF` and gate-sidewall uses `Weff*NF`; otherwise ordinary
sidewall disappears and gate-sidewall uses the entire perimeter. The
model-catalog parameters differ between HV1 (shared `CJ/MJ/PB` families)
and HV2 (separate source/drain `CJS/CJD`, `MJS/MJD`, `PBS/PBD` families).
The temperature-dependent zero-bias capacitances are
`C0*(1+TCJ*(TTEMP-KTNOM))` with `dC0/dT=C0*TCJ`. Negative junction voltage
uses source `Pb*C0*(1-(1-V/Pb)^(1-Mj))/(1-Mj)`, with the source's special
`Mj==0.5` square-root branch and its original *nonpositive capacitance*
behavior. Nonnegative junction voltage uses the exact quadratic continuation
`Q=V*(C0+V*C0*Mj/(2*Pb))`. Both branches return analytic `dQ/dV` and
`dQ/dT`; all outputs are multiplied by the native instance `M`.

For active self-heating, the junction charge evaluator uses heated device
temperature only if the original size-binned `RTH0 != 0`; otherwise it uses
`CKTtemp+DTEMP`, matching the upstream `hsmhv[2]temp_eval_dio` selection.
Family-specific numeric parameter slots are compiled once and reused for
repeated candidate evaluations, with no string lookup in the physical math.

Three source-free `hisim_hv_junction.rs` tests verify zero-capacitance
geometry and nontrivial asymmetric junctions with source/drain voltage
and thermal derivatives against independent finite differences, for both
versions, including immutable-state reuse across 256 bias evaluations.
The **opt-in verbatim-native-C reference**
`tests/hisim_hv_junction_oracle.rs` extracts the original, complete
~9.5-kB junction charge branches from both C source files, builds them with
managed `sccache cc` into auto-cleaning `tempfile` locations, and compares
**288 C cases × 6 charge/capacitance/thermal fields = 1,728 direct values**.
It varies the source families, zero versus nonzero `RTH0`, three local
thermal rises, four geometries/multiplicities and six reverse/forward
voltage pairs. This independent C reference passes. Run explicitly:

```sh
cargo test -p model-compact-intrinsic --offline --locked \
  --test hisim_hv_junction_oracle -- --ignored --nocapture
```

The crate now has **65 source-free integration tests**, and 23 opt-in
native-reference tests: 17 full ngspice executable tests, one native-C
power/Jacobian oracle and one native-C junction Q oracle. The comparisons
establish fidelity for *these components*, not full nonlinear MOS I/Q or
DC/AC/transient solver parity. Both source-based oracles read the pinned
ngspice 47 C revision, reuse managed sccache and leave no source-tree
build artifacts.

Nine source-free transport tests verify DFM and layout formulas, fractional NF,
all COTEMP branches, finite-difference derivatives, HV2 depletion, RTH and
power smoothing, the native `1e-4` RTH conductance floor, exact `CTH0` geometric
MKS scaling, enabled/disabled passive thermal branches, positive/negative
thermal rises, physical-domain rejection and trial-candidate isolation.
The crate now has **65 source-free integration tests** and retains **17
independent native ngspice 47 tests** with **6,850 direct numerical
model/instance comparisons** and physical-geometry acceptance/rejection.
Native oracles do **not** inspect private mobility/velocity/RTH fields;
full current/charge/thermal fidelity awaits physical nonlinear kernels.

### HiSIM-HV gate-induced drain/source leakage

`prepare_hisim_hv_gidl` binds the native HV1/HV2 GIDL/GISL coefficients,
including length/width/cross binning, source-unit conversions, multiplicity,
and the physical oxide thickness. `evaluate` uses normalized intrinsic
`Vgs`, `Vds`, `Vbs` and the actual channel short-/long-channel threshold
shifts and their four-coordinate derivatives. The gate-current bandgap and
its temperature derivative come from the trial temperature preparation.
The original drain-field smoothing, junction reverse-bias suppression and
exponential cutoff are retained. The API does not independently estimate
channel electrostatics.

The 720-case checked-in reference fixture is regenerated from the original
pinned ngspice C branches using `.github/scripts/hisim-hv/hisim_hv_gidl_reference.py`; it covers
both versions, selector states, binning, multiplicity, field and body-bias
regions, and temperatures. Tests check both currents and four partials,
plus independent finite differences of the Rust values.

### HiSIM-HV non-edge gate currents and intrinsic surface electrostatics

The prepared non-edge gate tunneling law evaluates inversion-layer tunneling,
direct body tunneling and Fowler–Nordheim tunneling from the actual intrinsic
channel state and its four-coordinate derivatives. Partitioning into drain and
source currents belongs to the channel assembly. The independent 80-case native
oracle checks branch values and finite-difference gradients.

The normal-mode Poisson solver evaluates the source/drain surface equations in
the native D1/D2/D3 regions. It uses a safeguarded Newton solve with a finite
exponential upper bound and implicit differentiation, including the flatband
limit. The 960-case native reference uses an independent extended-precision
bisection and finite differences. The accumulation law retains the version-
specific surface confinement and source cubic equation, using a rationalized
Cardano expression and a Newton refinement; 320 native cases cover its charge
and gradient. These intrinsic electrostatic primitives feed the coupled
HiSIM-HV channel evaluation.

### HiSIM-HV material preparation and intrinsic bias conditioning

The material preparation law retains original instance parameter presence,
including optional DFM doping overrides, and prepares width/STI-corrected
pocket and bulk doping, pocket overlap, native reference potentials, and
version-specific drain smoothing. Its local-temperature evaluation supplies
the physical Poisson coefficients and HV2 depletion-mode potentials. Native
static material references cover 192 cases, with independent thermal
finite differences for each case.

The body conditioning law retains native forward-body confinement, its
first and mixed derivatives, and the zero-drain symmetry polynomial. The
1280-case effective drain smoothing oracle covers both native versions,
including the positive square-root smoothing and drain saturation. The
2688-case body bias oracle checks all seven returned scalars and their
intrinsic gradients. Zero-drain limits and depletion-mode material selection
are tested separately. The laws accept actual intrinsic model states rather
than inventing replacement terminal potentials.

### HiSIM-HV quantum oxide, threshold shifts and poly depletion

The quantum correction evaluates both native oxide-capacitance laws, including
HV2's bias-dependent limit and its complete derivative. The prepared threshold
law computes pocket, short-channel, narrow-channel and small-device shifts,
including HV1 punchthrough and HV2 depletion-mode contributions. Poly depletion
uses the native variant-specific voltage and limiting laws. The shared smooth
clipping primitives preserve the original values and differentiate moving
limits, using cancellation-resistant expressions.

The native-reference fixtures cover 5,120 quantum oxide, 3,456 threshold and
4,320 poly-depletion cases, with independent finite-difference gradients.
Effective geometry uses micrometres and square micrometres for the native
size-dependent STI and short-device expressions, not centimetres.

### HiSIM-HV coupled enhancement-mode channel

The normal-channel evaluator composes the prepared electrostatic laws,
source/drain surface solutions, native D1/D2/D3 charge integrals and
no-inversion cutoff. It solves the drain potential relative to the source
potential to avoid subtractive cancellation, preserves independent zero-drain
Jacobian entries, and computes charge partition and conservative normalized
terminal charges with capacitance width and device multiplicity.

The channel transport law evaluates channel-length modulation, universal
mobility, velocity saturation and the core drain current Ids0, including
temperature derivatives. The prepared channel checks instance provenance
against the transport state. Both native BB polarity defaults and the HV2
symmetry factor are retained. The independent source-extracted reference
fixtures cover 1,536 endpoint/integral cases (binary128 bisection and finite
differences) and 864 channel-length/mobility cases. Composed-device tests
check both variants and polarities, charge conservation, zero drain current
and context ownership. Full ngspice 47 isolated-channel operating-point fixtures
cover 1,344 default-card points and 4,032 HV2 PTL/GDL/GDSLEAK points,
including separate and combined corrections, two polarities, three
temperatures and multiple geometries including multifinger instances.
The core current, optional parasitic channel term and ohmic leakage remain
separate so native access correction can be applied in its original order.
The composed CORSRD=2/3 nonlinear access law preserves the independent
external and intrinsic voltage derivatives, applies multiplicity once, and
uses the native low-drain smoothing. The 1,536 native CORSRD=2 circuit
points include finite-difference gradients; separate seven-coordinate tests
exercise the access law and its near-zero drain limit. The separate conventional CORSRD=1/3 physical series evaluator binds external
node orientation independently of channel orientation, determines prime-node
allocation from the unbinned geometry, and evaluates resistance, branch
current, thermal noise and seven-coordinate derivatives. Both HV families,
forward/reverse external biases, symmetric/asymmetric drift geometry,
substrate coupling and temperature-dependent resistance are covered by
6,912 native prime-drop/current points and 4,032 independent Jacobian
comparisons including all four COTEMP modes.
The STI edge channel is composed after nonlinear access resistance, with
size-dependent width, doping, short-channel shift and the native surface
potential smoothing. Rationalized inversion charge avoids cancellation of
two nearly equal smoothed square roots. The 1,920 native STI circuit points
include three cards, both polarities and families, multifinger geometry and
finite-difference gradients; independent local temperature and bias
derivatives are also tested.
Channel and drift impact-ionization components retain independent intrinsic,
external and HV2 drain-to-prime voltage derivatives (eight coordinates
including temperature). The channel law is qualified against 1,920 native
substrate-current points with same-branch finite differences at the HV1 D1
cutoff. The drift impact branch and impact-induced bulk-potential feedback are
qualified at 1,536 native operating points, including explicit drain-prime
voltage drops. Independent finite differences verify all eight coordinates
of channel impact, drift impact, bulk potential and feedback current. HV2 CODEP=1 uses the same impact laws with its solved depletion endpoint, native zero inversion voltage, and the layer charge-density coefficient selected above 1 mV; bulk-potential feedback remains disabled. Its 1,024 additional independent-node operating points (including zero drift barrier) and eight-coordinate Jacobians pass without relaxing tolerances. The native coefficient assignment is represented as a local physical selection, not persistent mutable instance state. The coupled
`evaluate_with_parasitics` path also evaluates the five terminal gate and
junction leakage branches from the same solved channel state, including
shared symmetric source potential and classical oxide capacitance. All 2,880
native operating points and independent four-coordinate derivatives pass. HV2
CODEP=1 now shares these five leakage branches with its actual solved depletion
state; 1,920 additional native operating points and independent four-coordinate
Jacobian comparisons pass without changing the existing tolerances. The
overlap, fringing, NQS, channel noise and HV2 CORDRIFT evaluators are
qualified separately above. The HV2 CODEP=1 evaluator now composes the same conservative overlap, lateral
and fringing charge network using its actual finite-layer endpoint solution.
The non-quasistatic targets use the native equal drain/source partition and
zero inversion voltage, with solver-owned relaxation coordinates. Native
paired measurements cover 1,680 lateral-charge points, 3,360 forward and
1,920 reversed overlap points, and 5,760 NQS AC responses; all pass the
ordinary existing criteria. Independent electrical, thermal and charge-state
derivatives also pass. The setup-stage topology now resolves conventional
and drift drain/source primes, gate/body networks, optional substrate and
thermal contacts (including the HV1/HV2 grounded-fifth distinction), and
independent NQS unknowns. Ordered `prepare_hisim_hv_instances` preserves
HV1's shared RD correction and each occurrence's binned value at native
setup traversal time; the prepared model card remains immutable. All 3,000
native node inventories pass, including pre-binning versus binned resistance
choices. A grounded substrate is retained as a supplied ground terminal, but
native load uses zero substrate bias and no independent substrate derivative
unless its node number is positive. Native constant gate and body-network
conductances share the topology allocation flags, retaining the distinct
model-level load gating and the positive-resistance threshold, geometry,
multiplicity, and GBMIN laws. They are qualified by 512 native circuit
operating points (2,048 branch-current comparisons), including low-resistance
conductance floors. The native noise routines omit separate gate/body
resistor noise. The prepared physical device now assembles F/Q rows and
analytic Jacobians in an allocation-free, topology-resolved node order,
including channel/impact/leakage, drain/source resistance, junctions,
gate/body resistance, separate intrinsic/external charge, NQS, and heat
balance. All 928 native DC operating points and 11,872 independent
full-coordinate finite differences pass, including reversed PMOS, drift,
ground-referenced thermal and NQS charge states, and CORDRIFT disabled
after NOVER binning. The largest equilibrium state-charge discrepancy is
3.36e-26 C (within the existing channel-charge tolerance). All 5,760
multiport AC excitations (1 MHz, 1 GHz, 10 GHz) pass. Native ngspice 47
omits the physical reverse-drain chain rule in the substrate-dependent
drift-resistance derivative: the transformed substrate bias depends on
physical Vdse. The original fixture remains intact; only the 432 reverse
substrate-drift excitations use the independently corrected fixture. The
correction changes the native derivative, not the physical residual.

The 2,304 depletion-channel circuit points also pass the original current
and charge tolerances with a precision-stabilized native reference. The raw
native fixture is retained: all charge checks still pass and all 210 current
discrepancies (maximum 3.115 fA) are explained by cancellation in the native
transport-density subtraction, as witnessed by the paired MPFR reference.
No Rust tolerance is relaxed.

The diagnostic reference scripts in `tools/` apply to ngspice revision
`972dbf45db1e47d18bc4fda5d8bb829aff2d0e05`. Use a separate source tree;
`hisim_hv_depletion_stabilize_reference.py` takes the source root and
requires MPFR/GMP linkage (256-bit intermediate arithmetic).
`hisim_hv_reverse_derivative_reference.py` takes the source root and
corrects the derivative only. Generate native AC data using
`hisim_hv_device_ac_reference.py --ngspice <binary>`; the unmodified
and corrected fixtures are separately checked. For an isolated reference
build, configure with `--without-x --without-readline --disable-xspice
--disable-osdi --disable-cider --disable-klu --disable-openmp`, managed
sccache C/C++ compilers, `CFLAGS=-O2` and `LIBS=-lmpfr -lgmp`. The
XSPICE-disabled configuration at this revision requires removing the
unreachable unguarded `OPT_ENH_RSHUNT` option case in `cktsopt.c`; this is
a build-only change unrelated to the compact model.

The complete device now evaluates source-referred noise from the same
nonlinear channel solution as F/Q. All 10,752 native channel-noise
reference cases (6,144 enhancement and 4,608 depletion) pass through the
assembled evaluator. A separate 928-point invariant check proves noise
requests leave residuals, charges, and Jacobians unchanged. The complete-device
noise-transfer oracle independently compares 864 native drain/source
output spectral points, resolving all five resistor and channel noise
contributions through the assembled complex small-signal equations.
Every comparison passes, including reversed nonlinear drift.

`HiSimHvGroup` binds ordered source occurrences to the generalized
equation ABI. Candidate preparation preserves original parameter
presence and shared HV1 setup order; a topology change anywhere in the
group requires rebinding. Artifact coordinates are physical volts,
kelvin rise above the shared circuit reference and NQS charge in coulombs;
ambient-only thermal and
junction preparation is cached, with heated devices recomputing the
temperature-dependent state. The artifact supplies conservative paired
native resistor and channel noise injections and native family-specific
junction gmin (HV1 with multiplicity; HV2 no explicit addition).
All 928 native-qualified device points pass artifact equivalence,
including noise injections, and homogeneous lane preparation,
failed/discarded transaction rollback, committed replacement, earlier
occurrence topology rejection and gmin tests pass. Integration and
accepted history are solver-owned. The independent native transient
fixture covers 72 full-device trajectories (both families, polarities,
temperatures, directions and six cards), with 128 adjacent accepted
backward-Euler timestep pairs per trajectory. The 9,216 comparisons
include simultaneous electrical and thermal excursions, nonlinear
storage, and both NQS charge states. Native bypass is disabled; the
reference uses RELTOL=1e-7, ABSTOL=1e-16, VNTOL=1e-12 and CHGTOL=1e-16.
No resampling or integration across nonadjacent points is used. The
NQS residual is converted into the exact equivalent charge-state defect
using its own BE diagonal, and tested at 2e-7 relative + 1e-25 C.
The current ABI 8 artifact reports individual oriented physical residual
terms, not reconstructed net currents. Channel conduction and body
feedback remain distinct, as do junction, leakage and series currents;
NQS relaxation reports state/delay and negative equilibrium/delay
separately, and the thermal row reports conducted and negative generated
heat. The descriptor preserves incidence across reversed conduction
without changing topology. Group rollback compares physical contributions
and row tolerance buffers as well as F/Q and Jacobians.

BSIMSOI ordered candidates also check resolved topology for every
occurrence in the group. The complete BSIMSOI assembly, reference
corrections and homogeneous transactional qualification are documented in
[model-kernel-bsim](../model-kernel-bsim/README.md#bsimsoi-44-prepared-assembly).

## Reference test coverage

`tests/fixtures/*.names` contains **only parameter names** extracted from eight
public ngspice reference cards or QA parameter sets:

- `examples/soi/bsim4soi/{nmos4p0,pmos4p0}.mod`
- `tests/bsim3soifd/nmosfd.mod`, `tests/bsim3soidd/nmosdd.mod`,
  `tests/bsim3soipd/nmospd.mod`
- `tests/hisim/nmos/parameters/nmosParameters`
- `tests/hisimhv{1,2}/nmos/parameters/nmosParameters`

The parser's `LEVEL` selection attribute is not a `B4SOI` model-parameter slot.
The upstream HiSIM-HV v1 QA parameter list also contains **17 names absent** from
its own C parameter table but registered by v2: `coerrrep`, `gdl`, `gdld`, `gdlp`,
`ibpc1l`, `ibpc1lp`, `pt2`, `pt4`, `pt4p`, `ptl`, `ptlp`, `ptp`, `subld1l`,
`subld1lp`, `xpdv`, `xpvdth`, and `xpvdthg`. The test asserts this exact mismatch
rather than expanding HV1 with unregistered names.

Run the focused gates from the workspace root with the managed sccache toolchain:

```sh
cargo test -p model-compact-intrinsic --offline --locked
cargo clippy -p model-compact-intrinsic --offline --all-targets -- -D warnings
cargo fmt --all -- --check
```

## Implementation sequence

HiSIM-HV1/HV2 and BSIMSOI 4.4 now have source-backed prepared physical
artifacts with independent DC, AC, transient and noise witnesses.
Continue expanding actual PDK selector/model-card coverage and integrate
the typed artifacts through the generic solver adapter in
[ngspice-rs-fast #189](https://github.com/codeandsolder/ngspice-rs-fast/issues/189).
The remaining adjacent HiSIM2 and BSIM3SOI families have their own distinct
source selectors and physical preparation; do not map them onto a weaker
MOS family or introduce analysis-dependent charge approximations. The
circuit consumer owns topology binding, accepted history and integration;
no parameter lookup or topology reconstruction belongs in Newton loops.

The upstream `DEVICES` manifest marks HiSIM2 and HiSIM-HV as *to be tested*,
BSIM3SOI DD/PD and SOI3 as obsolete, BSIM3SOI FD as *to be tested*, and
BSIMSOI 4.x as active. These are upstream statuses, not our integration status.

### Metadata deduplication

The ngspice snapshot's `B3SOIFD` and `B3SOIDD` registered parameter tables are
byte-identical after stripping their source-file comments, including canonical
slot/alias identity; they therefore share static model and instance schemas.
Likewise the v1/v2 HiSIM-HV **instance** tables are identical and shared, while
their **model** tables remain version-specific. Physical equations, defaults and
state structures are **not** assumed interchangeable just because the registration
metadata matches; future kernels must preserve their exact source-family behavior.
