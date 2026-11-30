//! Native quasi-static BSIM3 v3.3 physical artifact.
//!
//! The physical model owns neither circuit node IDs nor Newton/history
//! policy. Candidate slots preserve the explicitly given occurrence
//! coefficients, while omitted coefficients retain the physical defaults.

use std::sync::Arc;

use model_compact_intrinsic::{
    BoundParameters, ModelVariant, ParameterScope, ParameterValue,
    bsim3v33::{
        Bias, ChargeMode, ModelSetup, NoiseDensities, OccurrencePreparation, Point as NativePoint,
        PreparedInstance,
    },
};
use model_kernel_api::{
    ABI_VERSION, Artifact, Capability, Descriptor, Error, Kernel, ObservedKernel,
    ObservedNoiseKernel, Parameter, Point, Prepared, Result,
    noise::Sink,
    taylor::{
        GuardRecorder, MAX_ORDER, TaylorCapability, TaylorInput, TaylorPoint,
        arithmetic::{Scalar, Series},
    },
    trial::TrialCapabilities,
};

use super::{Layout, SeriesNodes, branch, noise::emit};

/// An immutable occurrence artifact with a frozen series-node layout.
#[derive(Debug)]
pub struct Bsim3V33Kernel {
    context: ModelSetup,
    junctions: Option<Arc<dyn OccurrencePreparation>>,
    template: BoundParameters,
    real_names: Vec<&'static str>,
    layout: Layout,
    charge_mode: ChargeMode,
}

/// Temperature- and candidate-specific physical data.
#[derive(Debug)]
pub struct Bsim3V33Prepared {
    physical: PreparedInstance,
    ambient: f64,
    gmin: f64,
}

/// Prepared physical values needed by native engine trial and history policy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bsim3V33Metadata {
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
    compile(context, template, gmin, fingerprint, None, requirement)
}

/// Compile a v3.3 channel with an independently selected junction policy.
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
        template,
        gmin,
        fingerprint,
        Some(junctions),
        requirement,
    )
}

fn prepare_physical(
    context: &mut ModelSetup,
    instance: &BoundParameters,
    junctions: Option<&dyn OccurrencePreparation>,
) -> model_compact_intrinsic::bsim3v33::Result<PreparedInstance> {
    if let Some(policy) = junctions {
        context.prepare_instance_with_policy(instance, policy)
    } else {
        context.prepare_instance(instance)
    }
}

fn compile(
    context: &mut ModelSetup,
    template: &BoundParameters,
    gmin: f64,
    fingerprint: [u8; 16],
    junctions: Option<Arc<dyn OccurrencePreparation>>,
    requirement: ChargeRequirement,
) -> std::result::Result<Compiled, CompileError> {
    if !gmin.is_finite() || gmin < 0. {
        return Err(Error::Domain("BSIM3 gmin".into()).into());
    }
    let mut next = context.clone();
    let reference = prepare_physical(&mut next, template, junctions.as_deref())?;
    let charge_mode = reference.charge_mode();
    if requirement == ChargeRequirement::QuasiStatic {
        charge_mode.require()?;
    }
    let layout = layout_for(&reference);
    let mut parameters = Vec::new();
    let mut real_names = Vec::new();
    for spec in ModelVariant::Bsim3V33.parameters(ParameterScope::Instance) {
        if let Some(ParameterValue::Real(value)) = template.get_slot(spec.slot) {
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
    let descriptor = Descriptor {
        family: "bsim3v33".into(),
        fingerprint,
        abi: ABI_VERSION,
        taylor: if charge_mode.available() {
            TaylorCapability::Computed {
                max_order: MAX_ORDER,
            }
        } else {
            TaylorCapability::Unavailable
        },
        equations: layout.equations(),
        parameters,
        charge: if charge_mode.available() {
            Capability::Computed
        } else {
            Capability::Unavailable
        },
        noise: if reference.noise_available() {
            Capability::Computed
        } else {
            Capability::Unavailable
        },
        trial: TrialCapabilities::ENGINE,
    };
    let ambient = reference.temperature_k();
    let compiled = Artifact::new_seeded(
        descriptor,
        Bsim3V33Kernel {
            context: context.clone(),
            junctions,
            template: template.clone(),
            real_names,
            layout,
            charge_mode,
        },
        Bsim3V33Prepared {
            physical: reference,
            ambient,
            gmin,
        },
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
        let original = ModelVariant::Bsim3V33
            .parameters(ParameterScope::Instance)
            .iter()
            .filter_map(|spec| {
                self.template
                    .get_slot(spec.slot)
                    .cloned()
                    .map(|value| (spec.name, value))
            });
        BoundParameters::bind(
            ModelVariant::Bsim3V33,
            ParameterScope::Instance,
            original.chain(replacements),
        )
        .map_err(|error| Error::Domain(error.to_string()))
    }

    const fn rows(&self) -> [usize; 4] {
        [self.layout.drain, 1, self.layout.source, 3]
    }
}

impl Kernel for Bsim3V33Kernel {
    type Prepared = Bsim3V33Prepared;

    fn prepare(&self, values: &[f64], ambient_kelvin: f64) -> Result<Self::Prepared> {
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
            .at_temperature(ambient_kelvin)
            .map_err(|error| physical_error(&error))?;
        let physical = prepare_physical(
            &mut context,
            &self.candidate(values)?,
            self.junctions.as_deref(),
        )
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
        if !self.charge_mode.available() {
            return Err(Error::Unsupported("BSIM3 physical Taylor storage"));
        }
        let width = self.layout.width;
        let rows = self.rows();
        let voltage = [
            input.coordinate(width, rows[0])?,
            input.coordinate(width, rows[1])?,
            input.coordinate(width, rows[2])?,
            input.coordinate(width, rows[3])?,
        ];
        let physical = prepared
            .physical
            .terminal_taylor(&voltage, prepared.gmin, &mut GuardRecorder::new(out.guards))
            .map_err(|error| physical_error(&error))?;
        let storage = physical
            .storage
            .ok_or(Error::Unsupported("BSIM3 physical Taylor storage"))?;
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
        out.current.fill(0.);
        out.conductance.fill(0.);
        out.charge.fill(0.);
        out.capacitance.fill(0.);
        for degree in 0..=input.order {
            let row_offset = degree * width;
            let matrix_offset = row_offset * width;
            let current = &mut out.current[row_offset..row_offset + width];
            let charge = &mut out.charge[row_offset..row_offset + width];
            let conductance = &mut out.conductance[matrix_offset..matrix_offset + width * width];
            let capacitance = &mut out.capacitance[matrix_offset..matrix_offset + width * width];
            for (i, row) in rows.into_iter().enumerate() {
                current[row] = physical.current[i].coefficient(degree);
                charge[row] = storage.charge[i].coefficient(degree);
                for (j, column) in rows.into_iter().enumerate() {
                    conductance[row * width + column] =
                        physical.conductance[i][j].coefficient(degree);
                    capacitance[row * width + column] =
                        storage.capacitance[i][j].coefficient(degree);
                }
            }
            for (external, inner, value, g) in series {
                branch(
                    current,
                    conductance,
                    external,
                    inner,
                    value.coefficient(degree),
                    if degree == 0 { g } else { 0. },
                );
            }
        }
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
    type Observations = NativePoint;

    fn metadata(&self, prepared: &Self::Prepared) -> Self::Metadata {
        let setup = prepared.physical.setup();
        Bsim3V33Metadata {
            intrinsic_rows: self.rows(),
            polarity: setup.polarity,
            multiplier: setup.multiplier,
            vth0: setup.vth0,
            vcrit: prepared.physical.critical_voltage(),
            charge_mode: self.charge_mode,
        }
    }

    fn evaluate_observed(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<Self::Observations> {
        let rows = self.rows();
        let (physical, observation) = prepared
            .physical
            .terminal_point_observed(rows.map(|row| coordinates[row]), prepared.gmin)
            .map_err(|error| physical_error(&error))?;
        out.current.fill(0.);
        out.conductance.fill(0.);
        let width = self.layout.width;
        for (i, row) in rows.into_iter().enumerate() {
            out.current[row] = physical.current[i];
            for (j, column) in rows.into_iter().enumerate() {
                out.conductance[row * width + column] = physical.conductance[i][j];
            }
        }
        if let Some(storage) = physical.storage {
            out.charge.fill(0.);
            out.capacitance.fill(0.);
            for (i, row) in rows.into_iter().enumerate() {
                out.charge[row] = storage.charge[i];
                for (j, column) in rows.into_iter().enumerate() {
                    out.capacitance[row * width + column] = storage.capacitance[i][j];
                }
            }
        }
        let setup = prepared.physical.setup();
        for (external, inner, conductance) in [
            (0, self.layout.drain, setup.drain_conductance),
            (2, self.layout.source, setup.source_conductance),
        ] {
            let g = setup.multiplier * conductance;
            branch(
                out.current,
                out.conductance,
                external,
                inner,
                g * (coordinates[external] - coordinates[inner]),
                g,
            );
        }
        Ok(observation)
    }
}
