//! Native quasi-static BSIM3 v3.3 physical artifact.
//!
//! The physical model owns neither circuit node IDs nor Newton/history
//! policy. Candidate slots preserve the explicitly given occurrence
//! coefficients, while omitted coefficients retain the physical defaults.

use std::sync::Arc;

use model_compact_intrinsic::{
    BoundParameters, ModelVariant, ParameterScope, ParameterValue,
    bsim3v33::{
        Bias, ChargeMode, ModelSetup, OccurrencePreparation, Point as NativePoint, PreparedInstance,
    },
};
use model_kernel_api::{
    ABI_VERSION, Artifact, Capability, Descriptor, Error, Kernel, ObservedKernel, Parameter, Point,
    Result, noise::Sink, taylor::TaylorCapability, trial::TrialCapabilities,
};

use super::{Layout, SeriesNodes, assembly::QuasiStaticAssembly, noise::emit};

/// An immutable occurrence artifact with a frozen series-node layout.
#[derive(Debug)]
pub struct Bsim3V33Kernel {
    context: ModelSetup,
    junctions: Option<Arc<dyn OccurrencePreparation>>,
    template: BoundParameters,
    real_names: Vec<&'static str>,
    layout: Layout,
    assembly: QuasiStaticAssembly,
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
) -> Result<Arc<Artifact<Bsim3V33Kernel>>> {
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
) -> Result<Arc<Artifact<Bsim3V33Kernel>>> {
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
) -> Result<PreparedInstance> {
    let result = if let Some(policy) = junctions {
        context.prepare_instance_with_policy(instance, policy)
    } else {
        context.prepare_instance(instance)
    };
    result.map_err(|error| physical_error(&error))
}

fn compile(
    context: &mut ModelSetup,
    template: &BoundParameters,
    gmin: f64,
    fingerprint: [u8; 16],
    junctions: Option<Arc<dyn OccurrencePreparation>>,
    requirement: ChargeRequirement,
) -> Result<Arc<Artifact<Bsim3V33Kernel>>> {
    if !gmin.is_finite() || gmin < 0. {
        return Err(Error::Domain("BSIM3 gmin".into()));
    }
    let mut next = context.clone();
    let reference = prepare_physical(&mut next, template, junctions.as_deref())?;
    let charge_mode = reference.charge_mode();
    if requirement == ChargeRequirement::QuasiStatic {
        charge_mode
            .require()
            .map_err(|error| physical_error(&error))?;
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
    let (jacobians, assembly) = QuasiStaticAssembly::bind(layout, charge_mode.available())?;
    let descriptor = Descriptor {
        family: "bsim3v33".into(),
        fingerprint,
        abi: ABI_VERSION,
        jacobians,
        taylor: TaylorCapability::Unavailable,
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
    let compiled = Artifact::new(
        descriptor,
        Bsim3V33Kernel {
            context: context.clone(),
            junctions,
            template: template.clone(),
            real_names,
            layout,
            assembly,
            charge_mode,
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
        )?;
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

    fn evaluate_noise(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        frequency: f64,
        sink: &mut dyn Sink,
    ) -> Result<()> {
        let [drain, gate, source, bulk] = self.rows().map(|row| coordinates[row]);
        let sign = f64::from(prepared.physical.setup().polarity);
        let bias = Bias {
            vds: sign * (drain - source),
            vgs: sign * (gate - source),
            vbs: sign * (bulk - source),
        };
        let noise = prepared
            .physical
            .noise(bias, prepared.gmin)
            .map_err(|error| physical_error(&error))?;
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
        out.check_shape(self.assembly.shape)?;
        let rows = self.rows();
        let (physical, observation) = prepared
            .physical
            .terminal_point_observed(rows.map(|row| coordinates[row]), prepared.gmin)
            .map_err(|error| physical_error(&error))?;
        out.current.fill(0.);
        out.conductance.fill(0.);
        for (i, row) in rows.into_iter().enumerate() {
            out.current[row] = physical.current[i];
        }
        for (i, slots) in [0, 2, 3].into_iter().zip(&self.assembly.current) {
            for (&slot, &value) in slots.iter().zip(&physical.conductance[i]) {
                out.conductance[slot] = value;
            }
        }
        if let Some(storage) = physical.storage {
            let charge = self
                .assembly
                .charge
                .ok_or(Error::Schema("unexpected BSIM3 storage"))?;
            out.charge.fill(0.);
            out.capacitance.fill(0.);
            for (i, row) in rows.into_iter().enumerate() {
                out.charge[row] = storage.charge[i];
                for j in 0..4 {
                    out.capacitance[charge[i][j]] = storage.capacitance[i][j];
                }
            }
        }
        let setup = prepared.physical.setup();
        for (index, (external, inner, conductance)) in [
            (0, self.layout.drain, setup.drain_conductance),
            (2, self.layout.source, setup.source_conductance),
        ]
        .into_iter()
        .enumerate()
        {
            let Some(branch) = self.assembly.series[index] else {
                continue;
            };
            let g = setup.multiplier * conductance;
            branch.stamp(
                out.current,
                out.conductance,
                g * (coordinates[external] - coordinates[inner]),
                g,
            );
        }
        Ok(observation)
    }
}
