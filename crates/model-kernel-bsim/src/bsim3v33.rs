//! Shared native BSIM3 physical artifact with exact release identity.
//!
//! The physical model owns neither circuit node IDs nor Newton/history
//! policy. Candidate slots preserve the explicitly given occurrence
//! coefficients, while omitted coefficients retain the physical defaults.

use std::sync::Arc;

use model_compact_intrinsic::{
    BoundParameters, Bsim3Revision, ParameterScope, ParameterValue,
    bsim3v32::OccurrenceState,
    bsim3v33::{
        Bias, ChargeMode, ModelSetup, NoiseDensities, OccurrencePreparation, PreparedInstance,
    },
};
use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Error, Kernel,
    ObservedKernel, ObservedNoiseKernel, Parameter, Point, Prepared, Result, SensitivityKernel,
    ac::{AcKernel, AcPoint},
    noise::Sink,
    residual::{AbsoluteTolerance, Incidence, Layout as ResidualLayout},
    taylor::{
        GuardRecorder, MAX_ORDER, TaylorCapability, TaylorInput, TaylorPoint,
        arithmetic::{Scalar, Series, Tangent},
    },
    trial::TrialCapabilities,
};

use super::{Layout, SeriesNodes, branch, noise::emit, taylor::stamp_taylor_output};
mod observations;
mod sensitivity;
pub use model_compact_intrinsic::bsim3v33::ParameterDirection;
pub use observations::{
    Bsim3Observations, DeficitObservation, IntrinsicTerminals, OccurrenceGeometry, OperatingAsk,
};
pub use sensitivity::Bsim3Sensitivity;

/// Physical occurrence inputs and native setup history. Direct inputs
/// have already resolved geometry; native v3.2 has an explicit setup pass.
#[derive(Clone, Debug)]
enum OccurrenceTemplate {
    Direct(BoundParameters),
    V32(OccurrenceState),
}

impl OccurrenceTemplate {
    fn source(&self) -> &BoundParameters {
        match self {
            Self::Direct(source) => source,
            Self::V32(state) => state.source(),
        }
    }

    fn with_candidate(&self, source: BoundParameters) -> Result<Self> {
        match self {
            Self::Direct(_) => Ok(Self::Direct(source)),
            Self::V32(state) => state
                .with_candidate_source(source)
                .map(Self::V32)
                .map_err(|error| Error::Domain(error.to_string())),
        }
    }

    fn prepare(
        &self,
        context: &mut ModelSetup,
        junctions: Option<&dyn OccurrencePreparation>,
    ) -> model_compact_intrinsic::bsim3v33::Result<PreparedInstance> {
        match self {
            Self::Direct(source) => {
                if let Some(policy) = junctions {
                    context.prepare_instance_with_policy(source, policy)
                } else {
                    context.prepare_instance(source)
                }
            }
            Self::V32(state) => context.prepare_v32_instance(state),
        }
    }
}

/// An immutable occurrence artifact with a frozen series-node layout.
#[derive(Debug)]
pub struct Bsim3V33Kernel {
    context: ModelSetup,
    junctions: Option<Arc<dyn OccurrencePreparation>>,
    template: OccurrenceTemplate,
    real_names: Vec<&'static str>,
    layout: Layout,
    charge_mode: ChargeMode,
    dynamic: bool,
}

/// Temperature- and candidate-specific physical data.
#[derive(Debug)]
pub struct Bsim3V33Prepared {
    source: BoundParameters,
    physical: PreparedInstance,
    ambient: f64,
    gmin: f64,
}

/// Prepared physical values needed by native engine trial and history policy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bsim3V33Metadata {
    /// Exact physical release; never inferred from the source family schema.
    pub revision: Bsim3Revision,
    /// Intrinsic D/G/S/B coordinates in the artifact equation layout.
    pub intrinsic_rows: [usize; 4],
    /// Device polarity, +1 NMOS or -1 PMOS.
    pub polarity: i8,
    /// Instance multiplicity; native observations exclude this factor.
    pub multiplier: f64,
    /// Instance zero-bias threshold including DELVTO.
    pub vth0: f64,
    /// Critical junction voltage for trial limiting.
    pub vcrit: f64,
    /// Whether the resolved device has a qualified storage law.
    pub charge_mode: ChargeMode,
    /// Hidden, signed charge-deficit coordinate, if transient NQS is admitted.
    pub deficit_row: Option<usize>,
    /// Absolute prepared operating and nominal temperatures, in kelvin.
    pub temperature_k: f64,
    pub nominal_temperature_k: f64,
    /// Actual occurrence dimensions and extrinsic series branches.
    pub geometry: OccurrenceGeometry,
}

fn physical_error(error: &model_compact_intrinsic::bsim3v33::Error) -> Error {
    Error::Domain(error.to_string())
}

fn layout_for(physical: &PreparedInstance) -> Layout {
    let setup = physical.setup();
    Layout::new(SeriesNodes {
        drain: setup.drain_conductance > 0.,
        source: setup.source_conductance > 0.,
    })
}

/// A compilation failure retains physical diagnostics separately from the ABI.
#[derive(Debug)]
pub enum CompileError {
    Physical(model_compact_intrinsic::bsim3v33::Error),
    Interface(Error),
}
impl std::fmt::Display for CompileError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Physical(error) => error.fmt(formatter),
            Self::Interface(error) => error.fmt(formatter),
        }
    }
}
impl std::error::Error for CompileError {}
impl From<model_compact_intrinsic::bsim3v33::Error> for CompileError {
    fn from(error: model_compact_intrinsic::bsim3v33::Error) -> Self {
        Self::Physical(error)
    }
}
impl From<Error> for CompileError {
    fn from(error: Error) -> Self {
        Self::Interface(error)
    }
}

/// The exact compiled artifact and its already prepared reference occurrence.
pub type Compiled = (Arc<Artifact<Bsim3V33Kernel>>, Prepared<Bsim3V33Kernel>);

/// Required physical capabilities at artifact compilation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChargeRequirement {
    /// Reject unported storage laws before binding.
    QuasiStatic,
    /// Accept a qualified DC-only artifact with unavailable storage/noise.
    StaticAllowed,
    /// Admit any qualified physical dynamic law, including NQS.
    Dynamic,
}

/// Compile a native v3.3 occurrence for the requested capability.
///
/// The model-check context is updated in source occurrence order only after
/// the reference instance and descriptor are valid. Numeric edits prepare
/// independent candidates against the same immutable prior-check snapshot.
/// Structural selectors and omitted fields remain part of the artifact,
/// not floating-point slots. The engine retains native trial/history policy.
///
/// # Errors
/// Invalid inputs, unavailable physical mode or invalid artifact descriptor.
pub fn artifact(
    context: &mut ModelSetup,
    template: &BoundParameters,
    gmin: f64,
    fingerprint: [u8; 16],
    requirement: ChargeRequirement,
) -> std::result::Result<Compiled, CompileError> {
    compile(
        context,
        OccurrenceTemplate::Direct(template.clone()),
        gmin,
        fingerprint,
        None,
        requirement,
    )
}

/// Compile an exact native v3.2 occurrence after the caller has staged
/// its accepted device-setup event.
///
/// Candidate re-preparation reuses that
/// snapshot and does not apply LMLT or accumulate temperature corrections
/// again at the accepted temperature.
///
/// # Errors
/// Unstaged occurrence, wrong release, invalid physical parameters or ABI.
pub fn artifact_v32(
    context: &mut ModelSetup,
    occurrence: &OccurrenceState,
    gmin: f64,
    fingerprint: [u8; 16],
    requirement: ChargeRequirement,
) -> std::result::Result<Compiled, CompileError> {
    compile(
        context,
        OccurrenceTemplate::V32(occurrence.clone()),
        gmin,
        fingerprint,
        None,
        requirement,
    )
}

/// Compile an exact physical channel with an independently selected junction policy.
///
/// The context must be constructed for that policy, and instance geometry
/// must already include the source-specific dimensional transforms.
/// Both reference and edited candidates run the same preparation law.
///
/// # Errors
/// Invalid inputs, unavailable physical mode or invalid artifact descriptor.
pub fn artifact_with_policy(
    context: &mut ModelSetup,
    template: &BoundParameters,
    gmin: f64,
    fingerprint: [u8; 16],
    junctions: Arc<dyn OccurrencePreparation>,
    requirement: ChargeRequirement,
) -> std::result::Result<Compiled, CompileError> {
    compile(
        context,
        OccurrenceTemplate::Direct(template.clone()),
        gmin,
        fingerprint,
        Some(junctions),
        requirement,
    )
}

fn residual_layout(layout: Layout, equations: &[Equation], nqs: bool) -> Result<ResidualLayout> {
    let mut terms = vec![
        Incidence::branch(layout.drain, layout.source),
        Incidence::branch(layout.drain, 3),
        Incidence::branch(layout.source, 3),
        Incidence::branch(3, layout.drain),
        Incidence::branch(3, layout.source),
    ];
    if nqs {
        terms.extend([
            Incidence::Owned { row: layout.width },
            Incidence::branch(layout.drain, 1),
            Incidence::branch(layout.source, 1),
        ]);
    }
    layout.append_series(&mut terms);
    ResidualLayout::new(equations, terms)
}

fn compile(
    context: &mut ModelSetup,
    template: OccurrenceTemplate,
    gmin: f64,
    fingerprint: [u8; 16],
    junctions: Option<Arc<dyn OccurrencePreparation>>,
    requirement: ChargeRequirement,
) -> std::result::Result<Compiled, CompileError> {
    if !gmin.is_finite() || gmin < 0. {
        return Err(Error::Domain("BSIM3 gmin".into()).into());
    }
    let mut next = context.clone();
    let reference = template.prepare(&mut next, junctions.as_deref())?;
    let charge_mode = reference.charge_mode();
    match requirement {
        ChargeRequirement::QuasiStatic => charge_mode.require()?,
        ChargeRequirement::Dynamic => charge_mode.require_dynamic()?,
        ChargeRequirement::StaticAllowed => (),
    }
    let dynamic = requirement == ChargeRequirement::Dynamic;
    let layout = layout_for(&reference);
    let mut parameters = Vec::new();
    let mut real_names = Vec::new();
    for spec in template
        .source()
        .variant()
        .parameters(ParameterScope::Instance)
    {
        if let Some(ParameterValue::Real(value)) = template.source().get_slot(spec.slot) {
            real_names.push(spec.name);
            parameters.push(Parameter {
                name: spec.name.into(),
                default: *value,
                changes_topology: false,
            });
        }
    }
    parameters.push(Parameter {
        name: "gmin".into(),
        default: gmin,
        changes_topology: false,
    });
    let mut equations = layout.equations();
    if dynamic && charge_mode.transient_nqs() {
        equations.push(Equation {
            name: "charge_deficit".into(),
            kind: EquationKind::Internal,
            binding: Binding::Hidden,
        });
    }
    let residual = residual_layout(layout, &equations, dynamic && charge_mode.transient_nqs())?;
    let descriptor = Descriptor {
        family: reference.revision().artifact_family().into(),
        fingerprint,
        abi: ABI_VERSION,
        taylor: if charge_mode.available() || dynamic {
            TaylorCapability::Computed {
                max_order: MAX_ORDER,
            }
        } else {
            TaylorCapability::Unavailable
        },
        equations,
        residual,
        parameters,
        charge: if charge_mode.available() || dynamic {
            Capability::Computed
        } else {
            Capability::Unavailable
        },
        noise: if reference.noise_available() && (charge_mode.available() || dynamic) {
            Capability::Computed
        } else {
            Capability::Unavailable
        },
        trial: TrialCapabilities::ENGINE,
    };
    let ambient = reference.temperature_k();
    let source = template.source().clone();
    let compiled = Artifact::new_seeded(
        descriptor,
        Bsim3V33Kernel {
            context: context.clone(),
            junctions,
            template,
            real_names,
            layout,
            charge_mode,
            dynamic,
        },
        Bsim3V33Prepared {
            source,
            physical: reference,
            ambient,
            gmin,
        },
        model_kernel_api::TemperatureContext::uniform(ambient),
    )?;
    *context = next;
    Ok(compiled)
}

impl Bsim3V33Kernel {
    fn candidate(&self, values: &[f64]) -> Result<BoundParameters> {
        let replacements = self
            .real_names
            .iter()
            .copied()
            .zip(values.iter().copied())
            .map(|(name, value)| (name, ParameterValue::Real(value)));
        let source = self.template.source();
        let original = source
            .variant()
            .parameters(ParameterScope::Instance)
            .iter()
            .filter_map(|spec| {
                source
                    .get_slot(spec.slot)
                    .cloned()
                    .map(|value| (spec.name, value))
            });
        BoundParameters::bind(
            source.variant(),
            ParameterScope::Instance,
            original.chain(replacements),
        )
        .map_err(|error| Error::Domain(error.to_string()))
    }

    const fn deficit_row(&self) -> Option<usize> {
        if self.dynamic && self.charge_mode.transient_nqs() {
            Some(self.layout.width)
        } else {
            None
        }
    }

    const fn rows(&self) -> [usize; 4] {
        [self.layout.drain, 1, self.layout.source, 3]
    }
}

impl Kernel for Bsim3V33Kernel {
    type Prepared = Bsim3V33Prepared;

    fn prepare(
        &self,
        values: &[f64],
        context: model_kernel_api::TemperatureContext,
    ) -> Result<Self::Prepared> {
        let ambient_kelvin = context.ambient_kelvin();
        let Some((&gmin, values)) = values.split_last() else {
            return Err(Error::Shape("BSIM3 parameter count"));
        };
        if values.len() != self.real_names.len() {
            return Err(Error::Shape("BSIM3 parameter count"));
        }
        if !gmin.is_finite() || gmin < 0. {
            return Err(Error::Domain("BSIM3 gmin".into()));
        }
        let mut context = self
            .context
            .candidate_at_temperature(ambient_kelvin)
            .map_err(|error| physical_error(&error))?;
        let source = self.candidate(values)?;
        let physical = self
            .template
            .with_candidate(source.clone())?
            .prepare(&mut context, self.junctions.as_deref())
            .map_err(|error| physical_error(&error))?;
        if physical.charge_mode() != self.charge_mode {
            return Err(Error::Unsupported(
                "BSIM3 charge-mode edit requires a new artifact",
            ));
        }
        if layout_for(&physical) != self.layout {
            return Err(Error::Unsupported(
                "BSIM3 series-node edit requires a new artifact",
            ));
        }
        let temperature = physical.temperature_k();
        Ok(Bsim3V33Prepared {
            source,
            physical,
            ambient: temperature,
            gmin,
        })
    }

    fn evaluate(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<()> {
        self.evaluate_observed(prepared, coordinates, out)
            .map(|_| ())
    }

    fn evaluate_taylor(
        &self,
        prepared: &Self::Prepared,
        input: TaylorInput<'_>,
        out: &mut TaylorPoint<'_>,
    ) -> Result<()> {
        if !(self.charge_mode.available() || self.dynamic) {
            return Err(Error::Unsupported("BSIM3 physical Taylor storage"));
        }
        let deficit = self.deficit_row();
        let width = self.layout.width + usize::from(deficit.is_some());
        let [drain, gate, source, bulk] = self.rows();
        let rows = [drain, gate, source, bulk, deficit.unwrap_or(0)];
        let rows = &rows[..4 + usize::from(deficit.is_some())];
        let voltage = [
            input.coordinate(width, drain)?,
            input.coordinate(width, gate)?,
            input.coordinate(width, source)?,
            input.coordinate(width, bulk)?,
        ];
        let mut guards = GuardRecorder::new(out.guards);
        let physical = if let Some(deficit) = deficit {
            prepared
                .physical
                .nqs_taylor(
                    &voltage,
                    &input.coordinate(width, deficit)?,
                    prepared.gmin,
                    &mut guards,
                )
                .map_err(|error| physical_error(&error))?
        } else {
            let terminal = prepared
                .physical
                .terminal_taylor(&voltage, prepared.gmin, &mut guards)
                .map_err(|error| physical_error(&error))?;
            let storage = terminal
                .storage
                .ok_or(Error::Unsupported("BSIM3 physical Taylor storage"))?;
            let pad =
                |v: [Series; 4]| std::array::from_fn(|i| v.get(i).copied().unwrap_or_default());
            let pad_matrix = |v: [[Series; 4]; 4]| {
                std::array::from_fn(|i| v.get(i).copied().map_or_else(Default::default, pad))
            };
            model_compact_intrinsic::bsim3v33::NqsPoint {
                current: pad(terminal.current),
                charge: pad(storage.charge),
                conductance: pad_matrix(terminal.conductance),
                capacitance: pad_matrix(storage.capacitance),
            }
        };
        let vectors = width * (input.order + 1);
        let matrices = vectors * width;
        if out.current.len() != vectors
            || out.charge.len() != vectors
            || out.conductance.len() != matrices
            || out.capacitance.len() != matrices
        {
            return Err(Error::Shape("BSIM3 Taylor point"));
        }
        let setup = prepared.physical.setup();
        let series_branch = |external, inner, conductance| -> Result<(usize, usize, Series, f64)> {
            let g = setup.multiplier * conductance;
            Ok((
                external,
                inner,
                (input.coordinate(width, external)? - input.coordinate(width, inner)?).scale(g),
                g,
            ))
        };
        let series = [
            series_branch(0, self.layout.drain, setup.drain_conductance)?,
            series_branch(2, self.layout.source, setup.source_conductance)?,
        ];
        stamp_taylor_output(out, rows, width, input.order, &physical, &series);
        Ok(())
    }

    fn evaluate_noise(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        frequency: f64,
        sink: &mut dyn Sink,
    ) -> Result<()> {
        let noise = self.noise_observations(prepared, coordinates)?;
        let thermal = 4. * 1.380_648_52e-23 * prepared.ambient;
        for (name, density, a, b) in [
            (
                "rd",
                thermal * noise.drain_conductance,
                0,
                self.layout.drain,
            ),
            (
                "rs",
                thermal * noise.source_conductance,
                2,
                self.layout.source,
            ),
            (
                "id",
                thermal * noise.channel,
                self.layout.drain,
                self.layout.source,
            ),
        ] {
            emit(sink, name, density, a, b)?;
        }
        let [a, b, c] = noise.flicker_factors;
        let flicker =
            noise.flicker_numerator / (frequency.powf(noise.flicker_exponent) * a * b * c);
        emit(
            sink,
            "1overf",
            flicker,
            self.layout.drain,
            self.layout.source,
        )
    }
}

impl ObservedNoiseKernel for Bsim3V33Kernel {
    type NoiseObservations = NoiseDensities;

    fn noise_observations(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
    ) -> Result<NoiseDensities> {
        let [drain, gate, source, bulk] = self.rows().map(|row| coordinates[row]);
        let sign = f64::from(prepared.physical.setup().polarity);
        let bias = Bias {
            vds: sign * (drain - source),
            vgs: sign * (gate - source),
            vbs: sign * (bulk - source),
        };
        prepared
            .physical
            .noise(bias, prepared.gmin)
            .map_err(|error| physical_error(&error))
    }
}

impl ObservedKernel for Bsim3V33Kernel {
    type Metadata = Bsim3V33Metadata;
    type Observations = Bsim3Observations;

    fn metadata(&self, prepared: &Self::Prepared) -> Self::Metadata {
        let setup = prepared.physical.setup();
        Bsim3V33Metadata {
            revision: prepared.physical.revision(),
            intrinsic_rows: self.rows(),
            polarity: setup.polarity,
            multiplier: setup.multiplier,
            vth0: setup.vth0,
            vcrit: prepared.physical.critical_voltage(),
            charge_mode: self.charge_mode,
            deficit_row: self.deficit_row(),
            temperature_k: prepared.physical.temperature_k(),
            nominal_temperature_k: prepared.physical.nominal_temperature_k(),
            geometry: OccurrenceGeometry {
                drawn_length: setup.length,
                drawn_width: setup.width,
                effective_length: setup.leff,
                effective_width: setup.weff,
                cv_length: setup.leff_cv,
                cv_width: setup.weff_cv,
                drain_area: setup.drain_area,
                source_area: setup.source_area,
                drain_perimeter: setup.drain_perimeter,
                source_perimeter: setup.source_perimeter,
                drain_conductance: setup.drain_conductance * setup.multiplier,
                source_conductance: setup.source_conductance * setup.multiplier,
                reported_length: prepared.physical.reported_length(),
            },
        }
    }

    fn evaluate_observed(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<Self::Observations> {
        let rows = self.rows();
        let voltage = rows.map(|row| coordinates[row]);
        let width = coordinates.len();
        out.current.fill(0.);
        out.conductance.fill(0.);
        out.residual.electrical();
        let observation = if let Some(deficit) = self.deficit_row() {
            let (point, observation, components) = prepared
                .physical
                .nqs_point_observed(voltage, coordinates[deficit], prepared.gmin)
                .map_err(|error| physical_error(&error))?;
            out.residual
                .values
                .get_mut(..8)
                .ok_or(Error::Shape("BSIM3 NQS components"))?
                .copy_from_slice(&components);
            out.residual.tolerances[deficit] = AbsoluteTolerance::KCL;
            out.charge.fill(0.);
            out.capacitance.fill(0.);
            let [d, g, s, b] = rows;
            let augmented = [d, g, s, b, deficit];
            scatter(
                out.current,
                out.conductance,
                width,
                augmented,
                point.current,
                point.conductance,
            );
            scatter(
                out.charge,
                out.capacitance,
                width,
                augmented,
                point.charge,
                point.capacitance,
            );
            observation
        } else {
            let (point, observation) = if self.dynamic {
                prepared
                    .physical
                    .dynamic_terminal_point_observed(voltage, prepared.gmin)
            } else {
                prepared
                    .physical
                    .terminal_point_observed(voltage, prepared.gmin)
            }
            .map_err(|error| physical_error(&error))?;
            out.residual
                .values
                .get_mut(..5)
                .ok_or(Error::Shape("BSIM3 components"))?
                .copy_from_slice(
                    &prepared
                        .physical
                        .static_terminal_components(&observation.dc),
                );
            scatter(
                out.current,
                out.conductance,
                width,
                rows,
                point.current,
                point.conductance,
            );
            if let Some(storage) = point.storage {
                out.charge.fill(0.);
                out.capacitance.fill(0.);
                scatter(
                    out.charge,
                    out.capacitance,
                    width,
                    rows,
                    storage.charge,
                    storage.capacitance,
                );
            }
            observation
        };
        let intrinsic = IntrinsicTerminals {
            voltage,
            current: rows.map(|row| out.current[row]),
            charge: observation
                .charge
                .as_ref()
                .map(|_| rows.map(|row| out.charge[row])),
        };
        let deficit = self.deficit_row().map(|row| DeficitObservation {
            coordinate: coordinates[row],
            residual: out.current[row],
            storage: out.charge[row],
        });
        let setup = prepared.physical.setup();
        let mut term = if self.deficit_row().is_some() { 8 } else { 5 };
        for (external, inner, conductance) in [
            (0, self.layout.drain, setup.drain_conductance),
            (2, self.layout.source, setup.source_conductance),
        ] {
            let g = setup.multiplier * conductance;
            let current = g * (coordinates[external] - coordinates[inner]);
            if external != inner {
                out.residual.set(term, current)?;
                term += 1;
            }
            branch(out.current, out.conductance, external, inner, current, g);
        }
        Ok(Bsim3Observations {
            native: observation,
            intrinsic,
            external_current: std::array::from_fn(|row| out.current[row]),
            deficit,
            multiplier: setup.multiplier,
            polarity: setup.polarity,
        })
    }
}

fn scatter<const N: usize>(
    residual: &mut [f64],
    matrix: &mut [f64],
    width: usize,
    rows: [usize; N],
    values: [f64; N],
    derivatives: [[f64; N]; N],
) {
    for (i, row) in rows.into_iter().enumerate() {
        residual[row] = values[i];
        for (j, column) in rows.into_iter().enumerate() {
            matrix[row * width + column] = derivatives[i][j];
        }
    }
}

impl AcKernel for Bsim3V33Kernel {
    fn ac_capability(&self) -> Capability {
        if self.dynamic || self.charge_mode.available() {
            Capability::Computed
        } else {
            Capability::Unavailable
        }
    }

    fn evaluate_ac(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        omega: f64,
        out: &mut AcPoint<'_>,
    ) -> Result<()> {
        let rows = self.rows();
        let voltage = rows.map(|r| coordinates[r]);
        let width = coordinates.len();
        out.real.fill(0.);
        out.imaginary.fill(0.);
        if let Some(deficit) = self.deficit_row() {
            // The AC constitutive point is the DC equilibrium (zero deficit),
            // not the solver's finite-tolerance numerical approximation.
            if self.charge_mode.ac_nqs() {
                // The native ACNQS law eliminates the transient state; the
                // reserved coordinate is pinned at its equilibrium value.
                out.real[deficit * width + deficit] = prepared.physical.setup().multiplier;
                self.scatter_ac(prepared, voltage, omega, width, out)?;
            } else {
                let point = prepared
                    .physical
                    .nqs_point(voltage, 0., prepared.gmin)
                    .map_err(|error| physical_error(&error))?;
                let [d, g, s, b] = rows;
                let augmented = [d, g, s, b, deficit];
                for (i, row) in augmented.into_iter().enumerate() {
                    for (j, col) in augmented.into_iter().enumerate() {
                        out.real[row * width + col] = point.conductance[i][j];
                        out.imaginary[row * width + col] = omega * point.capacitance[i][j];
                    }
                }
            }
        } else {
            self.scatter_ac(prepared, voltage, omega, width, out)?;
        }
        let setup = prepared.physical.setup();
        for (a, b, g) in [
            (0, self.layout.drain, setup.drain_conductance),
            (2, self.layout.source, setup.source_conductance),
        ] {
            if a != b {
                let g = g * setup.multiplier;
                for (row, col, value) in [(a, a, g), (b, b, g), (a, b, -g), (b, a, -g)] {
                    out.real[row * width + col] += value;
                }
            }
        }
        Ok(())
    }
}

impl Bsim3V33Kernel {
    fn scatter_ac(
        &self,
        prepared: &Bsim3V33Prepared,
        voltage: [f64; 4],
        omega: f64,
        width: usize,
        out: &mut AcPoint<'_>,
    ) -> Result<()> {
        let response = prepared
            .physical
            .ac_admittance(voltage, omega, prepared.gmin)
            .map_err(|error| physical_error(&error))?;
        let rows = self.rows();
        for (i, row) in rows.into_iter().enumerate() {
            for (j, col) in rows.into_iter().enumerate() {
                out.real[row * width + col] = response.real[i][j];
                out.imaginary[row * width + col] = response.imaginary[i][j];
            }
        }
        Ok(())
    }
}
