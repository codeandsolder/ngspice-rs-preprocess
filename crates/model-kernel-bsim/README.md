# Prepared Berkeley BSIM kernels

The BSIM1/2 artifact composes the independently validated model and intrinsic
channel in `model-compact-intrinsic` with body junction current and charge,
overlap storage, drain/source sheet resistance, and the four independent
noise contributions defined by ngspice 47. See [legacy BSIM ownership and
validation](../../docs/legacy-bsim.md).

The consumer supplies the content fingerprint of the model and topology,
physical numeric instance slots (L/W, multiplicity, diffusion geometry,
sheet-resistance squares, gmin), and ambient Kelvin. All model and instance
preparation occurs outside evaluation. SeriesNodes::resolve determines structure without channel preparation; the
artifact descriptor and default slots are independent of the first actual
instance. The artifact binds a fixed 4–6 row
layout: public drain, gate, source, bulk and optional local drain/source
series nodes. A candidate crossing a series-resistance zero requires a new
artifact and row binding; all other candidate preparation is immutable.
Current/charge values and Jacobians are in SI units, independent of circuit
row numbers and accepted/trial history. The family owns numerical startup, FET/junction limiting and the additional
current-prediction convergence check via ABI 4. The caller owns integration,
trial history, explicit source initialization, and acceptance.

BSIM1's original constant thermal voltage is preserved for channel and
junction physics; ambient Kelvin is used for thermal noise. Both source
charge partition modes are supported. Jacobians differentiate the actual
constitutive equations, not the original clipped Newton derivatives.
A single conservative charge law serves DC/AC/transient: overlap values
use the source temperature-stage AC/PZ geometry. Historical ngspice
transient overlap stamping uses a different drawn/corrected geometry;
it is deliberately not reproduced as an analysis-dependent storage law.

BSIM2 uses a distinct intrinsic law with the same generalized branch assembly. Its channel temperature follows the historical model TEMP convention while junction current uses the fixed legacy reference thermal voltage.
No BSIM3 revision is substituted, and no existing native solver physics
is moved by this package.
The junction regularization is included exactly once. Noise uses the physical
current and gate derivative rather than the native state-slot indices.
Independent DC references and finite differences validate these decisions.


## BSIM3 v3.0

The independent `bsim3v0` artifact accepts the native 3.0.x source
revision at levels 8/49. It implements the v3.0 channel, its distinct
CAPMOD and XPART rules, junctions, overlap, noise and native fixed
40/60 NQS charge relaxation. Its descriptor exposes optional series
nodes and an explicit signed charge-deficit coordinate (scale
1e-9 C/unit). Scalar, AC and order-64 Taylor evaluation use the same
conservative physical equations. The consumer must bind the hidden
state and perform integration, rather than substitute a terminal
capacitance approximation. See the [revision audit](../../docs/legacy-bsim.md)
for independent native witnesses and historical C stamp defects.

## Native BSIM3

The shared prepared BSIM3 kernel supports the distinct 3.2, 3.2.2, 3.2.3,
3.2.4 and 3.3 physical releases. The exact selected release is part of the
artifact descriptor and metadata. Native v3.2 preparation requires a staged
`OccurrenceState`; accepted model-temperature and occurrence-setup history
are not advanced by repeated numerical candidate preparation. All four CAPMOD
selectors and native QS/NQS modes use conservative current and charge
Jacobians and the shared physical Taylor contract. The v3.2 noise modes 1–4
are qualified at equilibrium; source-specific v3.3 noise modes 5–6 and
ACNQSMOD are not interpreted as v3.2 selectors.

See [v3.2 qualification](../../docs/bsim3-v32-qualification.md) and
[v3.3 extraction](../../docs/bsim3-v33-extraction.md) for precise support
boundaries and independent native reference evidence. The circuit consumer
owns source selection, topology, accepted setup events and integration.

## BSIMSOI 4.4 prepared assembly

The `soi::BsimSoiGroup` API binds ordered source instances to an immutable
prepared model. Each selected artifact binds the supplied terminals in source
order and allocates only the active hidden roles. Every candidate replays the
entire ordered model group, including the shared model mutations and CV oxide
cache; instance parameter names use `i{index}_{source_name}`. Numeric
geometry slots are expressed in physical SI units. Source flags, initial
condition vectors and original parameter presence remain intact. Structural
changes require a new artifact. A consumer changing a group candidate must
prepare all affected instances from the same parameter vector.

The residual and storage assembly uses physical electrical coordinate
differences and relative thermal coordinates (kelvin above the shared
circuit reference). The local thermal rise is computed without subtracting
absolute temperatures; only material evaluation needs absolute kelvin.
Channel, neutral-body,
junction, leakage, gate tunneling, contact, access and RF paths have explicit
conservative incidence. Intrinsic and overlap charge derivatives use their
respective gate coordinates; distributed junctions use their own local body
nodes. Heat balance and stored thermal energy occupy the thermal row. Noise
sources are independent PSDs with explicit terminal-pair injections. No
integration history or heap allocation belongs to the Newton evaluation.

Executable tests qualify candidate replay and rollback, conservative Jacobians
across 576 topology/gradient cases, and a 336-record ngspice 47 clamped DC/AC
reference. The raw reference is retained. For AC entries affected by the
native omitted intrinsic gate/backgate capacitance or CAPMOD2 bulk thermal
derivative, the independent stored-charge finite differences qualify the
physical Jacobian at the original tolerance. The separate 120-record
intrinsic gradient fixture and generator document that correction. Native
DC distributed-body and reverse gate-current Jacobian omissions are likewise
not copied into the physical conservative assembly.


The ABI 8 physical residual layout retains the channel, neutral-body
collector, individual junction mechanisms, impact/leakage, edge/channel
gate currents and each resistor separately. Thermal conduction and
negative generated power are independent owned contributions; the
thermal tolerance uses the physical residual domain. Homogeneous batch
rollback and commit include the contribution and tolerance buffers,
not just residual, charge and Jacobians.

The independent native transient fixture qualifies 48 clamped electrical
and thermal trajectories across both polarities, SOIMOD 0–2, CAPMOD 2–3,
self-heating and both conduction directions. All 6,144 adjacent accepted
backward-Euler timestep comparisons pass at 5e-5 relative plus 1e-11
absolute and a floating-point charge-subtraction bound. The raw reference
is preserved. Heated PMOS in native B4SOIload omits polarity in several
thermal capacitance matrix terms and incorrectly uses physical rather
than normalized temperature partials in the companion RHS before the
final polarity conversion. The independent correction script
`.github/scripts/bsim-soi/bsim_soi_transient_reference_correction.py` repairs only those signs
in pinned ngspice revision 972dbf45db1e47d18bc4fda5d8bb829aff2d0e05.
The corrected fixture is used only for the heated PMOS cases; no Rust
charge law or acceptance tolerance is altered. Reproduce the native
fixtures with `.github/scripts/bsim-soi/bsim_soi_transient_reference.py OUTPUT --ngspice EXECUTABLE`
using the raw or independently corrected native executable. The reference
build configuration is documented in model-compact-intrinsic's README.
