//! Exact native BSIM4 4.5.0, 4.6.4 and 4.7.0 physical artifact.
//!
//! Model-wide preparation owns shared EOT resolution. The immutable artifact
//! binds one occurrence of that model group, retaining source given bits and
//! the native traversal order for numeric candidates.

mod layout;
mod noise;
mod physical;
mod stamp;
mod structure;
mod trial;

pub use layout::Bsim4Layout;
pub use noise::Bsim4NoiseObservations;

use super::domain;
use model_compact_intrinsic::{
    Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4NativeOccurrenceMetadata, Bsim4Revision,
    ParameterValue, PreparedBsim4NativeOccurrence,
};
use model_kernel_api::ac::{AcKernel, AcPoint};
use model_kernel_api::{
    ABI_VERSION, Artifact, Capability, Descriptor, Error, Kernel, Parameter, Point, Prepared,
    Result, TemperatureContext,
    residual::Layout as ResidualLayout,
    taylor::{
        GuardRecorder, TaylorCapability, TaylorInput, TaylorPoint,
        arithmetic::{BoundedSeries, Scalar},
    },
    trial::{TrialCapabilities, TrialPolicy, TrialReference},
};
use std::sync::Arc;

type Assignments = Vec<(String, ParameterValue)>;

/// Bind source assignments to an exact native BSIM4 revision.
///
/// The first VERSION determines the release. All ordered VERSION setters
/// must identify that same qualified release; arbitrary prefixes and default
/// versions are not admitted.
///
/// # Errors
/// Unsupported level or version, missing literal VERSION, or invalid model.
pub fn source_model(
    level: i32,
    nominal_kelvin: f64,
    assignments: &[(&str, ParameterValue)],
) -> Result<Bsim4ModelDefaults> {
    if !matches!(level, 14 | 54) {
        return Err(Error::Unsupported("source is not native BSIM4"));
    }
    let version = assignments
        .iter()
        .find(|(name, _)| name.eq_ignore_ascii_case("version"))
        .and_then(|(_, value)| match value {
            ParameterValue::Text(version) => Some(version.as_str()),
            _ => None,
        })
        .ok_or(Error::Unsupported(
            "BSIM4 requires an exact literal VERSION",
        ))?;
    let revision = Bsim4Revision::select(version).map_err(|error| domain(&error))?;
    Bsim4ModelDefaults::prepare(revision, assignments.iter().cloned(), nominal_kelvin)
        .map_err(|error| domain(&error))
}

/// Native immutable source group; instance cards are in native traversal order.
#[derive(Clone, Debug)]
pub struct Bsim4Group {
    model: Bsim4ModelDefaults,
    occurrences: Vec<Assignments>,
    noise_analysis: bool,
}

impl Bsim4Group {
    /// Retain the exact source assignments; dimensions must already be SI.
    ///
    /// # Errors
    /// Empty occurrence group or invalid typed instance assignments.
    pub fn new(
        model: Bsim4ModelDefaults,
        occurrences: Vec<Assignments>,
        noise_analysis: bool,
    ) -> Result<Self> {
        if occurrences.is_empty() {
            return Err(Error::Shape("empty BSIM4 model group"));
        }
        for inputs in &occurrences {
            Bsim4InstanceDefaults::prepare(
                &model,
                inputs
                    .iter()
                    .map(|(name, value)| (name.as_str(), value.clone())),
                1.,
            )
            .map_err(|e| domain(&e))?;
        }
        Ok(Self {
            model,
            occurrences,
            noise_analysis,
        })
    }

    fn prepare(
        &self,
        temperature: f64,
        candidate: Option<(usize, &[(String, ParameterValue)])>,
    ) -> Result<Vec<PreparedBsim4NativeOccurrence>> {
        let occurrences = self
            .occurrences
            .iter()
            .enumerate()
            .map(|(index, inputs)| {
                let replacement = candidate
                    .filter(|(row, _)| *row == index)
                    .map_or(&[][..], |(_, values)| values);
                Bsim4InstanceDefaults::prepare(
                    &self.model,
                    inputs
                        .iter()
                        .chain(replacement)
                        .map(|(name, value)| (name.as_str(), value.clone())),
                    1.,
                )
                .map_err(|e| domain(&e))
            })
            .collect::<Result<Vec<_>>>()?;
        self.model
            .prepare_native_occurrences(&occurrences, temperature, self.noise_analysis)
            .map_err(|e| domain(&e))
    }

    /// Compile every occurrence using one group-wide native physical preparation.
    ///
    /// # Errors
    /// Invalid physical model, temperature, regularization or descriptor.
    ///
    /// Rebuild the entire group from revised assignments for any edit that
    /// changes its shared physical oxide. A local candidate cannot mutate
    /// the oxide of sibling artifacts.
    pub fn compile(
        self: &Arc<Self>,
        temperature: f64,
        gmin: f64,
        fingerprints: &[[u8; 16]],
    ) -> Result<Vec<Compiled>> {
        check_gmin(gmin)?;
        if fingerprints.len() != self.occurrences.len() {
            return Err(Error::Shape("BSIM4 group fingerprints"));
        }
        self.prepare(temperature, None)?
            .into_iter()
            .zip(fingerprints)
            .enumerate()
            .map(|(index, (physical, &fingerprint))| {
                self.compile_occurrence(index, physical, temperature, gmin, fingerprint)
            })
            .collect()
    }

    fn compile_occurrence(
        self: &Arc<Self>,
        index: usize,
        physical: PreparedBsim4NativeOccurrence,
        temperature: f64,
        gmin: f64,
        fingerprint: [u8; 16],
    ) -> Result<Compiled> {
        // Retain the last occurrence of a real keyword. Canonical aliases
        // are resolved by the same typed instance preparation as the source.
        let mut real_names = Vec::new();
        let mut parameters = Vec::new();
        for (name, value) in &self.occurrences[index] {
            if let ParameterValue::Real(value) = value {
                let name = self
                    .model
                    .revision()
                    .canonical_instance_parameter(name)
                    .ok_or(Error::Schema("BSIM4 real candidate parameter"))?
                    .to_owned();
                if let Some(slot) = real_names.iter().position(|old| *old == name) {
                    let parameter: &mut Parameter = &mut parameters[slot];
                    parameter.default = *value;
                } else {
                    real_names.push(name.clone());
                    parameters.push(Parameter {
                        name,
                        default: *value,
                        changes_topology: false,
                    });
                }
            }
        }
        compile_physical(
            Bsim4Binding::Native {
                group: Arc::clone(self),
                index,
                real_names,
            },
            Arc::new(physical),
            temperature,
            gmin,
            fingerprint,
            parameters,
        )
    }
}

/// Compile an occurrence already prepared with its source-selected physical
/// policy and shared model-group oxide.
///
/// Source parameter/temperature edits
/// must rebind the source candidate and the group, not mutate this snapshot.
///
/// # Errors
/// Invalid physical descriptor, ambient temperature or regularization.
pub fn compile_composed(
    physical: PreparedBsim4NativeOccurrence,
    ambient: f64,
    gmin: f64,
    fingerprint: [u8; 16],
) -> Result<Compiled> {
    let physical = Arc::new(physical);
    compile_physical(
        Bsim4Binding::Composed {
            physical: Arc::clone(&physical),
            ambient,
        },
        physical,
        ambient,
        gmin,
        fingerprint,
        Vec::new(),
    )
}

fn compile_physical(
    binding: Bsim4Binding,
    physical: Arc<PreparedBsim4NativeOccurrence>,
    temperature: f64,
    gmin: f64,
    fingerprint: [u8; 16],
    mut parameters: Vec<Parameter>,
) -> Result<Compiled> {
    check_gmin(gmin)?;
    let (layout, equations) = Bsim4Layout::new(physical.metadata());
    parameters.push(Parameter {
        name: "gmin".into(),
        default: gmin,
        changes_topology: false,
    });
    let residual = ResidualLayout::new(
        &equations,
        layout.terms(),
        structure::patterns(layout, physical.metadata())?,
    )?;
    let derivatives = structure::DerivativeSlots::bind(&residual)?;
    let descriptor = Descriptor {
        family: format!(
            "bsim4_v{}",
            physical.metadata().revision.version().replace('.', "")
        ),
        fingerprint,
        abi: ABI_VERSION,
        residual,
        equations,
        parameters,
        taylor: TaylorCapability::Computed {
            max_order: model_kernel_api::taylor::MAX_ORDER,
        },
        charge: Capability::Computed,
        noise: Capability::Computed,
        trial: TrialCapabilities {
            initialization: TrialPolicy::Kernel,
            limiting: TrialPolicy::Kernel,
            convergence: TrialPolicy::Engine,
        },
    };
    Artifact::new_seeded(
        descriptor,
        Bsim4Kernel {
            binding,
            layout,
            derivatives,
        },
        Bsim4Prepared { physical, gmin },
        TemperatureContext::uniform(temperature),
    )
}

/// Exact native artifact and reference occurrence.
pub type Compiled = (Arc<Artifact<Bsim4Kernel>>, Prepared<Bsim4Kernel>);

#[derive(Debug)]
enum Bsim4Binding {
    Native {
        group: Arc<Bsim4Group>,
        index: usize,
        real_names: Vec<String>,
    },
    Composed {
        physical: Arc<PreparedBsim4NativeOccurrence>,
        ambient: f64,
    },
}

#[derive(Debug)]
pub struct Bsim4Kernel {
    binding: Bsim4Binding,
    layout: Bsim4Layout,
    derivatives: structure::DerivativeSlots,
}

#[derive(Debug)]
pub struct Bsim4Prepared {
    physical: Arc<PreparedBsim4NativeOccurrence>,
    gmin: f64,
}

/// Physical native metadata and immutable equation layout.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4Metadata {
    pub physical: Bsim4NativeOccurrenceMetadata,
    pub layout: Bsim4Layout,
}

fn check_gmin(gmin: f64) -> Result<()> {
    if gmin.is_finite() && gmin >= 0. {
        Ok(())
    } else {
        Err(Error::Domain("BSIM4 gmin".into()))
    }
}

impl Bsim4Binding {
    fn prepare(&self, values: &[f64], ambient: f64) -> Result<Arc<PreparedBsim4NativeOccurrence>> {
        let (group, index, real_names) = match self {
            Self::Native {
                group,
                index,
                real_names,
            } => (group, index, real_names),
            Self::Composed {
                physical,
                ambient: bound,
            } => {
                if !values.is_empty() || ambient.to_bits() != bound.to_bits() {
                    return Err(Error::Unsupported(
                        "BSIM4 source candidate requires group rebinding",
                    ));
                }
                return Ok(Arc::clone(physical));
            }
        };
        let index = *index;
        if values.len() != real_names.len() {
            return Err(Error::Shape("BSIM4 parameters"));
        }
        let candidate: Assignments = real_names
            .iter()
            .cloned()
            .zip(values.iter().copied().map(ParameterValue::Real))
            .collect();
        let physical = group
            .prepare(ambient, Some((index, &candidate)))?
            .into_iter()
            .nth(index)
            .ok_or(Error::Shape("BSIM4 group occurrence"))?;
        // Only the final occurrence can change the model-wide extracted oxide.
        // Conventional oxide and material compatibility mode do not extract it.
        if group.occurrences.len() > 1
            && index == group.occurrences.len() - 1
            && group
                .model
                .prepare_material(ambient)
                .map_err(|error| domain(&error))?
                .oxide
                .physical
                .is_none()
        {
            let baseline = group.prepare(ambient, None)?;
            if physical.physical_oxide() != baseline[index].physical_oxide() {
                return Err(Error::Unsupported(
                    "BSIM4 shared oxide edit requires group compilation",
                ));
            }
        }
        Ok(Arc::new(physical))
    }
}

impl Kernel for Bsim4Kernel {
    type Prepared = Bsim4Prepared;
    fn prepare(&self, values: &[f64], temperature: TemperatureContext) -> Result<Self::Prepared> {
        let Some((&gmin, values)) = values.split_last() else {
            return Err(Error::Shape("BSIM4 parameters"));
        };
        check_gmin(gmin)?;
        let ambient = temperature.ambient_kelvin();
        let physical = self.binding.prepare(values, ambient)?;
        if Bsim4Layout::new(physical.metadata()).0 != self.layout {
            return Err(Error::Unsupported(
                "BSIM4 structural edit requires new artifact",
            ));
        }
        Ok(Bsim4Prepared { physical, gmin })
    }

    fn evaluate(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<()> {
        let sign = physical::polarity(prepared);
        let stamp = stamp::Stamp::scalar(
            out,
            self.layout.width,
            &self.derivatives,
            sign,
            prepared.physical.metadata().multiplier,
        );
        physical::assemble(
            prepared,
            self.layout,
            coordinates,
            stamp,
            &mut GuardRecorder::disabled(),
        )
    }

    fn initialize_trial(&self, prepared: &Self::Prepared, coordinates: &mut [f64]) -> Result<()> {
        trial::initialize(self.layout, prepared, coordinates)
    }

    fn limit_trial(
        &self,
        prepared: &Self::Prepared,
        reference: TrialReference<'_>,
        coordinates: &mut [f64],
    ) -> Result<()> {
        trial::limit(self.layout, prepared, reference.coordinates(), coordinates)
    }

    fn evaluate_noise(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        frequency: f64,
        sink: &mut dyn model_kernel_api::noise::Sink,
    ) -> Result<()> {
        let observations = noise::observe(prepared, self.layout, coordinates)?;
        noise::emit(prepared, self.layout, &observations, frequency, sink)
    }

    fn evaluate_taylor(
        &self,
        prepared: &Self::Prepared,
        input: TaylorInput<'_>,
        out: &mut TaylorPoint<'_>,
    ) -> Result<()> {
        match input.order {
            0..=2 => self.taylor::<3>(prepared, input, out),
            3..=8 => self.taylor::<9>(prepared, input, out),
            9..=16 => self.taylor::<17>(prepared, input, out),
            17..=32 => self.taylor::<33>(prepared, input, out),
            _ => self.taylor::<65>(prepared, input, out),
        }
    }
}

impl Bsim4Kernel {
    fn taylor<const CAP: usize>(
        &self,
        prepared: &Bsim4Prepared,
        input: TaylorInput<'_>,
        out: &mut TaylorPoint<'_>,
    ) -> Result<()> {
        let width = self.layout.width;
        let mut values = [BoundedSeries::<CAP>::constant(0.); 12];
        for (row, value) in values[..width].iter_mut().enumerate() {
            *value = BoundedSeries::from_coefficients(
                input.coefficients.iter().skip(row).step_by(width).copied(),
            )?;
        }
        // Split the borrowed guard output from the four numeric arrays.
        let mut guards = GuardRecorder::new(out.guards);
        let mut ignored = model_kernel_api::taylor::GuardTrace::default();
        let mut numeric = TaylorPoint {
            current: out.current,
            charge: out.charge,
            conductance: out.conductance,
            capacitance: out.capacitance,
            guards: &mut ignored,
        };
        let stamp = stamp::Stamp::taylor(
            &mut numeric,
            width,
            &self.derivatives,
            input.order,
            physical::polarity(prepared),
            prepared.physical.metadata().multiplier,
        );
        if CAP <= 9 {
            physical::assemble(prepared, self.layout, &values[..width], stamp, &mut guards)
        } else {
            physical::assemble_tiled(prepared, self.layout, &values[..width], stamp, &mut guards)
        }
    }
}

impl model_kernel_api::ObservedNoiseKernel for Bsim4Kernel {
    type NoiseObservations = Bsim4NoiseObservations;

    fn noise_observations(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
    ) -> Result<Self::NoiseObservations> {
        noise::observe(prepared, self.layout, coordinates)
    }
}

impl model_kernel_api::ObservedKernel for Bsim4Kernel {
    type Metadata = Bsim4Metadata;
    type Observations = ();

    fn metadata(&self, prepared: &Self::Prepared) -> Self::Metadata {
        Bsim4Metadata {
            physical: prepared.physical.metadata(),
            layout: self.layout,
        }
    }

    fn evaluate_observed(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<()> {
        self.evaluate(prepared, coordinates, out)
    }
}

impl AcKernel for Bsim4Kernel {
    fn ac_capability(&self) -> Capability {
        Capability::Computed
    }

    fn evaluate_ac(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        omega: f64,
        out: &mut AcPoint<'_>,
    ) -> Result<()> {
        let stamp = stamp::Stamp::ac(
            out,
            self.layout.width,
            &self.derivatives,
            omega,
            prepared.physical.metadata().multiplier,
        );
        physical::assemble(
            prepared,
            self.layout,
            coordinates,
            stamp,
            &mut GuardRecorder::disabled(),
        )
    }
}
