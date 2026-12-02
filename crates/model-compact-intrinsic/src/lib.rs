//! Typed source-derived schemas for intrinsic `HiSIM`, SOI and bulk BSIM MOS compact models.
//!
//! This crate provides model/instance parameter binding and family-specific
//! constitutive routines. Binding alone is not proof of complete device support.
//! Solver-ready residual/charge artifacts are provided by separate kernel crates.

/// Exact BSIM3 physical release used by the prepared constitutive kernels.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Bsim3Revision {
    V31,
    V32(bsim3v32::Revision),
    V33,
}

impl Bsim3Revision {
    /// Exact physical artifact family identity; source schema identity is
    /// broader than the selected constitutive release.
    #[must_use = "physical revision is part of the artifact identity"]
    pub const fn artifact_family(self) -> &'static str {
        match self {
            Self::V31 => "bsim3v31",
            Self::V32(bsim3v32::Revision::V320) => "bsim3v320",
            Self::V32(bsim3v32::Revision::V322) => "bsim3v322",
            Self::V32(bsim3v32::Revision::V323) => "bsim3v323",
            Self::V32(bsim3v32::Revision::V324) => "bsim3v324",
            Self::V33 => "bsim3v33",
        }
    }

    /// Source parameter schema corresponding to this physical release.
    #[must_use = "the schema is required for native parameter binding"]
    pub const fn variant(self) -> ModelVariant {
        match self {
            Self::V31 => ModelVariant::Bsim3V1,
            Self::V32(_) => ModelVariant::Bsim3V32,
            Self::V33 => ModelVariant::Bsim3V33,
        }
    }
}

mod bsim3_common;
pub mod bsim3_noise;
pub mod bsim3v0;
pub mod bsim3v31;
pub mod bsim3v32;
pub mod bsim3v33;
mod bsim4_bias;
mod bsim4_channel_transport;
mod bsim4_charge;
mod bsim4_current;
mod bsim4_electrostatics;
mod bsim4_eot;
mod bsim4_gate_current;
mod bsim4_gidl;
mod bsim4_instance;
mod bsim4_intrinsic;
mod bsim4_material;
mod bsim4_model;
mod bsim4_native_body;
mod bsim4_native_channel;
mod bsim4_native_device;
mod bsim4_native_gate;
mod bsim4_native_junction;
mod bsim4_native_nqs;
mod bsim4_native_series;
mod bsim4_noise;
mod bsim4_numeric;
mod bsim4_occurrence;
mod bsim4_overlap;
mod bsim4_saturation;
mod bsim4_size;
mod bsim4_transport;
mod catalog;
mod defaults;
mod differential;
mod hisim2;
pub use differential::Jet;
mod hv;
mod legacy_bsim;
mod mos_junction;
mod soi3;

pub use bsim4_bias::{Bsim4Bias, Bsim4BiasPoint, PreparedBsim4Bias};
pub use bsim4_channel_transport::{Bsim4ChannelTransportPoint, PreparedBsim4ChannelTransport};
pub use bsim4_charge::{Bsim4ChargePoint, PreparedBsim4Charge};
pub use bsim4_current::{Bsim4CurrentPoint, PreparedBsim4Current};
pub use bsim4_electrostatics::{
    Bsim4BiasCoefficients, Bsim4BodyCoefficients, Bsim4Depletion, Bsim4Electrostatics,
    Bsim4GateTunneling,
};
pub use bsim4_eot::{Bsim4EotExtraction, PreparedBsim4NativeModel};
pub use bsim4_gate_current::{Bsim4GateCurrentPoint, PreparedBsim4GateCurrent};
pub use bsim4_gidl::{Bsim4GidlPoint, PreparedBsim4Gidl};
pub use bsim4_instance::Bsim4InstanceDefaults;
pub use bsim4_intrinsic::{Bsim4IntrinsicPoint, Bsim4TerminalCurrents, PreparedBsim4Intrinsic};
pub use bsim4_material::{Bsim4Material, Bsim4Oxide, Bsim4PhysicalOxide, Bsim4Semiconductor};
pub use bsim4_model::{Bsim4BinnedModel, Bsim4ModelDefaults, Bsim4SelectorReset};
pub use bsim4_native_body::{Bsim4NativeBodyBranch, Bsim4NativeBodyNetwork};
pub use bsim4_native_channel::{
    Bsim4DependentLaw, Bsim4LayoutEffects, Bsim4NativeChannel, Bsim4NativeChannelCoefficients,
    Bsim4Prerequisite, PreparedBsim4Pair,
};
pub use bsim4_native_device::{
    Bsim4NativeBias, Bsim4NativeBody, Bsim4NativeComponents, Bsim4NativeGate,
    Bsim4NativeOccurrenceMetadata, Bsim4NativeSeriesConnection, Bsim4NativeSeriesLaw,
    Bsim4QuasistaticTerminals, PreparedBsim4NativeOccurrence,
};
pub use bsim4_native_gate::{
    Bsim4NativeGateBranch, Bsim4NativeGatePoint, Bsim4NativeGateVoltages, PreparedBsim4NativeGate,
};
pub use bsim4_native_junction::PreparedBsim4NativeJunctions;
pub use bsim4_native_nqs::{
    Bsim4NativeNqsAc, Bsim4NativeNqsPoint, Bsim4NativeNqsTransient, PreparedBsim4NativeNqs,
};
pub use bsim4_native_series::{Bsim4NativeSeriesPoint, PreparedBsim4NativeSeries};
pub use bsim4_noise::{
    Bsim4NoisePartials, Bsim4NoiseSpectrum, Bsim4NoiseState, PreparedBsim4Noise,
};
pub use bsim4_occurrence::{
    Bsim4ChannelModifierResets, Bsim4ChannelModifiers, Bsim4ModifiedChannel, Bsim4ModifiedSeries,
    Bsim4OccurrenceModifiers, Bsim4PreparedGeometry, Bsim4PrimaryCoefficients,
    Bsim4SeriesModifiers, PreparedBsim4PhysicalOccurrence,
};
pub use bsim4_overlap::{Bsim4OverlapBranch, Bsim4OverlapPoint, PreparedBsim4Overlap};
pub use bsim4_saturation::{Bsim4SaturationPoint, PreparedBsim4Saturation};
pub use bsim4_size::{
    Bsim4AxisCorrections, Bsim4BinCoordinates, Bsim4BinUnit, Bsim4EffectiveSize,
    Bsim4SizeCoefficient, Bsim4SizeModel, Bsim4SizeTerms,
};
pub use bsim4_transport::{
    Bsim4ThermalMobility, Bsim4ThermalOffsets, Bsim4ThermalResistance, Bsim4ThermalTransport,
    Bsim4VelocityLimit,
};
pub use defaults::{MosPolarity, PreparedBsimSoiModel, prepare_bsim_soi_model};
pub use hisim2::{
    HiSim2ChannelPreparation, HiSim2DepletionMode, HiSim2Doping, HiSim2Electrostatics,
    HiSim2Geometry, HiSim2Junction, HiSim2JunctionDifferential, HiSim2JunctionPoint,
    HiSim2JunctionTemperature, HiSim2Mobility, HiSim2Resistance, HiSim2Temperature,
    HiSim2TransportPreparation, PreparedHiSim2Instance, PreparedHiSim2Model,
    prepare_hisim2_instance, prepare_hisim2_model,
};
pub use legacy_bsim::{
    BSIM1_REFERENCE_THERMAL_VOLTAGE, Bsim1Coefficients, Bsim2Coefficients, LegacyBsimBias,
    LegacyBsimChannel, LegacyBsimGeometry, LegacyBsimIntrinsicPoint, LegacyBsimJunction,
    LegacyBsimJunctionLaw, LegacyBsimOverlap, PreparedLegacyBsimInstance, PreparedLegacyBsimModel,
    evaluate_bsim1_intrinsic, evaluate_bsim2_intrinsic, evaluate_legacy_bsim_intrinsic,
    legacy_bsim_threshold, prepare_legacy_bsim_model,
};
pub use soi3::{
    PreparedSoi3Channel, PreparedSoi3Instance, PreparedSoi3JunctionInstance, PreparedSoi3Model,
    Soi3Artifact, Soi3ChannelBias, Soi3ChannelDifferential, Soi3ChannelLengthModulation,
    Soi3ChannelPoint, Soi3CircuitDefaults, Soi3DeviceInstance, Soi3DeviceKernel,
    Soi3Electrostatics, Soi3IntrinsicCharge, Soi3JunctionBias, Soi3JunctionCapacitance,
    Soi3JunctionDifferential, Soi3JunctionPoint, Soi3JunctionTemperature, Soi3OverlapCapacitances,
    Soi3SeriesTerminal, Soi3Temperature, Soi3ThermalStage, bind_soi3_instance,
    prepare_soi3_channel, prepare_soi3_instance, prepare_soi3_junction_batch, prepare_soi3_model,
    soi3_artifacts,
};

pub use mos_junction::{
    Bsim3BerkeleyJunction, Bsim3JunctionModel, Bsim3JunctionRules, Bsim3JunctionTemperature,
    Bsim3KneeReference, Bsim4DiffusionOverrides, Bsim4DiodeLaw, Bsim4JunctionComponent,
    Bsim4JunctionGeometry, Bsim4JunctionModel, Bsim4JunctionPerimeter, Bsim4NativeDiffusion,
    Bsim4NativeLayout, Bsim4PerimeterMode, Bsim4Revision, Bsim4Tunneling, ForwardKnee,
    MosBottomDensity, MosBottomMeasure, MosDepletionComponent, MosDepletionPoint,
    MosDepletionShape, MosDepletionTemperatureCoefficients, MosDepletionThermalLaw,
    MosDiffusionDimensions, MosDiffusionGeometry, MosDiffusionRule, MosDiffusionTerminal,
    MosJunctionBandgap, MosJunctionDepletion, MosJunctionOccurrence, MosJunctionPoint,
    MosJunctionSaturation, MosLinearReverseGeometry, MosLinearReverseJunction,
    MosLinearReverseModel, MosLinearReverseTemperature, MosSaturationFallback, MosSeriesResistance,
    MosSeriesResistanceRule, MosSidewallLengths, MosSidewallRule, PreparedBsim3Junction,
    PreparedBsim3JunctionModel, PreparedBsim4Junction, PreparedBsim4PhysicalJunction,
    PreparedMosJunction, PreparedMosLinearReverseJunction, PreparedMosLinearReverseLaw,
    mos_abrupt_junction_area_capacitance, mos_resistance_at_temperature, prepare_mos_diffusion,
};

pub use hv::{
    HiSimHvBinningGeometry, HiSimHvDepletionTransport, HiSimHvDrainBias, HiSimHvDrainCurrent,
    HiSimHvEdgeTunnelingCurrent, HiSimHvEdgeTunnelingCurrents, HiSimHvEffectiveGeometry,
    HiSimHvElectricalGradient, HiSimHvFringingCharges, HiSimHvGeneratedHeat, HiSimHvJunctionBias,
    HiSimHvJunctionCharge, HiSimHvJunctionCharges, HiSimHvJunctionCurrent, HiSimHvJunctionCurrents,
    HiSimHvLateralFieldCharge, HiSimHvThermalBranch, HiSimHvThermalJacobianRow,
    HiSimHvTransportGeometry, PreparedHiSimHvEdgeTunneling, PreparedHiSimHvFringing,
    PreparedHiSimHvInstance, PreparedHiSimHvJunctionCharges, PreparedHiSimHvJunctionDiodes,
    PreparedHiSimHvLateralFieldCharge, PreparedHiSimHvModel, PreparedHiSimHvTemperature,
    PreparedHiSimHvTransport, evaluate_hisim_hv_generated_heat, prepare_hisim_hv_edge_tunneling,
    prepare_hisim_hv_fringing, prepare_hisim_hv_instance, prepare_hisim_hv_junction_charges,
    prepare_hisim_hv_junction_diodes, prepare_hisim_hv_lateral_field_charge,
    prepare_hisim_hv_model, prepare_hisim_hv_temperature, prepare_hisim_hv_transport,
};

/// Exact ngspice model implementation selected by the SPICE model level/version.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum ModelVariant {
    /// `HiSIM2`, level 68.
    HiSim2,
    /// HiSIM-HV 1.1.x/1.2.x, level 73.
    HiSimHv1,
    /// HiSIM-HV 2.0.x/2.1.x/2.2.x or default, level 73.
    HiSimHv2,
    /// Berkeley BSIMSOI 4 and compatible versions, levels 10/58.
    BsimSoi,
    /// Fully depleted BSIM3SOI, level 55.
    Bsim3SoiFd,
    /// Dynamic depletion BSIM3SOI, level 56.
    Bsim3SoiDd,
    /// Partially depleted BSIM3SOI, level 57.
    Bsim3SoiPd,
    /// Southampton STAG SOI3, level 60.
    Soi3,
    /// Berkeley BSIM1, level 4.
    Bsim1,
    /// Berkeley BSIM2, level 5.
    Bsim2,
    /// BSIM3 3.0.x implementation, levels 8/49.
    Bsim3V0,
    /// BSIM3 3.1.x implementation, levels 8/49.
    Bsim3V1,
    /// BSIM3 3.2.x implementation, levels 8/49.
    Bsim3V32,
    /// BSIM3 3.3.x or default implementation, levels 8/49.
    Bsim3V33,
}

/// Source registration information for all intrinsic model implementations.
pub const VARIANTS: [ModelVariant; 14] = [
    ModelVariant::HiSim2,
    ModelVariant::HiSimHv1,
    ModelVariant::HiSimHv2,
    ModelVariant::BsimSoi,
    ModelVariant::Bsim3SoiFd,
    ModelVariant::Bsim3SoiDd,
    ModelVariant::Bsim3SoiPd,
    ModelVariant::Soi3,
    ModelVariant::Bsim1,
    ModelVariant::Bsim2,
    ModelVariant::Bsim3V0,
    ModelVariant::Bsim3V1,
    ModelVariant::Bsim3V32,
    ModelVariant::Bsim3V33,
];

/// Kernel availability within this producer crate, not in a consuming simulator.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum KernelStatus {
    /// Requires a separate, verified physical current/charge/derivative implementation.
    NotImplemented,
}

/// A schema lookup or binding error.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ModelError {
    /// No supported intrinsic family uses this level.
    UnknownLevel(i32),
    /// The specific HiSIM-HV version has no matching source-family implementation.
    UnknownHiSimHvVersion(String),
    /// No exact `HiSIM2` physical implementation matches the requested integer version.
    UnknownHiSim2Version(i32),
    /// The literal BSIM3 version has no matching upstream implementation.
    UnknownBsim3Version(String),
    /// No exact BSIM4 physical release matches the selector.
    UnknownBsim4Version(String),
    /// The input parameter name does not appear in the upstream table.
    UnknownParameter(String),
    /// The provided typed parameter value differs from the upstream declaration.
    WrongType {
        /// Parameter name.
        name: String,
        /// Required upstream value type.
        expected: ParameterType,
    },
    /// Non-finite real value/real vector element.
    NonFinite(String),
    /// The parameter source is for the wrong family or binding scope.
    WrongModelScope,
    /// Prepared model/instance/thermal state derives from different contexts.
    MismatchedPreparedContext,
    /// Both NMOS and PMOS true flags were set; polarity is ambiguous.
    ConflictingPolarity,
    /// Nominal circuit or model-card temperature is not positive and finite.
    InvalidNominalTemperature,
    /// An upstream explicit mode selector is outside its documented domain.
    InvalidSelector {
        /// Name of the selector.
        name: String,
        /// Out-of-domain selector value.
        value: i32,
    },
    /// A source-derived default depends on a not-yet-prepared parameter slot.
    MissingDefaultDependency(u16),
    /// Physical preparation requires a valid value for this parameter.
    InvalidPhysicalParameter(&'static str),
    /// A caller supplied an ignored/unsupported version-specific instance input.
    UnsupportedInstanceParameter(&'static str),
    /// Initial condition vector must contain 1-3 finite VDS/VGS/VBS values.
    InvalidInitialConditions(usize),
    /// A size-binned parameter became non-finite during C-source arithmetic.
    InvalidBinningParameter(u16),
    /// Embedded source-derived initialization table is invalid or corrupted.
    CorruptSourceCatalog(String),
}

impl std::fmt::Display for ModelError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::UnknownLevel(level) => write!(f, "unsupported intrinsic MOS level {level}"),
            Self::UnknownHiSimHvVersion(version) => {
                write!(f, "unsupported HiSIM-HV version '{version}'")
            }
            Self::UnknownHiSim2Version(version) => {
                write!(f, "unsupported HiSIM2 version {version}")
            }
            Self::UnknownBsim4Version(version) => {
                write!(f, "unsupported exact BSIM4 version '{version}'")
            }
            Self::UnknownBsim3Version(version) => {
                write!(f, "unsupported BSIM3 version '{version}'")
            }
            Self::UnknownParameter(name) => write!(f, "unrecognized model parameter '{name}'"),
            Self::WrongType { name, expected } => {
                write!(f, "parameter '{name}' requires {expected:?}")
            }
            Self::NonFinite(name) => write!(f, "non-finite parameter '{name}'"),
            Self::WrongModelScope => write!(
                f,
                "model preparation requires a supported family and model parameter block"
            ),
            Self::MismatchedPreparedContext => write!(
                f,
                "incompatible prepared HiSIM-HV model, instance, or thermal state"
            ),
            Self::ConflictingPolarity => write!(f, "both NMOS and PMOS flags were set"),
            Self::InvalidNominalTemperature => {
                write!(f, "invalid nominal model/circuit temperature")
            }
            Self::InvalidSelector { name, value } => {
                write!(f, "unsupported selector {name}={value}")
            }
            Self::MissingDefaultDependency(slot) => write!(
                f,
                "missing source-derived default dependency for slot {slot}"
            ),
            Self::InvalidPhysicalParameter(name) => {
                write!(f, "invalid physical parameter '{name}'")
            }
            Self::UnsupportedInstanceParameter(name) => {
                write!(f, "unsupported instance input '{name}'")
            }
            Self::InvalidInitialConditions(length) => {
                write!(f, "invalid HiSIM-HV IC vector length {length}")
            }
            Self::InvalidBinningParameter(slot) => {
                write!(f, "non-finite HiSIM-HV binned model parameter slot {slot}")
            }
            Self::CorruptSourceCatalog(problem) => write!(f, "invalid source catalog: {problem}"),
        }
    }
}

impl std::error::Error for ModelError {}

/// Distinguishes shared, immutable model parameters from instance geometry/overrides.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ParameterScope {
    /// Shared model-card parameters.
    Model,
    /// Per-device instance parameters.
    Instance,
}

/// ngspice `IFparm` input value categories. A token's textual parsing happens upstream.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ParameterType {
    /// `IF_REAL`.
    Real,
    /// `IF_INTEGER`.
    Integer,
    /// `IF_FLAG`.
    Flag,
    /// `IF_STRING`.
    Text,
    /// `IF_REALVEC`.
    RealVector,
}

/// Source-derived parameter name, alias identity, and type.
///
/// The slot is stable within a specific variant and scope. Different spellings
/// with the same upstream parameter ID share a slot, preventing false duplicates.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct ParameterSpec {
    /// Lowercase name as accepted by the ngspice model/instance table.
    pub name: &'static str,
    /// Canonical numeric slot derived from the upstream C parameter identifier.
    pub slot: u16,
    /// Declared value type.
    pub kind: ParameterType,
}

/// Already parsed, typed input value from a model card or device line.
#[derive(Clone, Debug, PartialEq)]
pub enum ParameterValue {
    /// Finite real scalar.
    Real(f64),
    /// Integer selector or scalar.
    Integer(i32),
    /// Boolean selector or flag.
    Flag(bool),
    /// Literal model string (e.g. HiSIM-HV version selector).
    Text(String),
    /// Finite real vector (e.g. initial conditions).
    RealVector(Vec<f64>),
}

impl ParameterValue {
    const fn kind(&self) -> ParameterType {
        match self {
            Self::Real(_) => ParameterType::Real,
            Self::Integer(_) => ParameterType::Integer,
            Self::Flag(_) => ParameterType::Flag,
            Self::Text(_) => ParameterType::Text,
            Self::RealVector(_) => ParameterType::RealVector,
        }
    }

    fn finite(&self) -> bool {
        match self {
            Self::Real(value) => value.is_finite(),
            Self::RealVector(values) => values.iter().all(|value| value.is_finite()),
            _ => true,
        }
    }
}

/// A dense per-scope parameter block; binds and validates names only at preparation.
///
/// Missing slots are `None`, **not** zero-valued defaults; physical model
/// preparation must supply each variant's actual default/dependency rules.
#[derive(Clone, Debug, PartialEq)]
pub struct BoundParameters {
    variant: ModelVariant,
    scope: ParameterScope,
    values: Box<[Option<ParameterValue>]>,
}

impl BoundParameters {
    /// Bind assignments in source order. As in ngspice, later assignments to the
    /// same canonical parameter (including aliases) replace earlier ones.
    ///
    /// This is a one-time operation, not a per-Newton-step API.
    ///
    /// # Errors
    /// Returns an error for an unrecognized name, wrong value type or nonfinite real.
    pub fn bind<'a>(
        variant: ModelVariant,
        scope: ParameterScope,
        inputs: impl IntoIterator<Item = (&'a str, ParameterValue)>,
    ) -> Result<Self, ModelError> {
        let specs = variant.parameters(scope);
        let slots = specs
            .iter()
            .map(|entry| usize::from(entry.slot))
            .max()
            .map_or(0, |max| max + 1);
        let mut values = vec![None; slots].into_boxed_slice();
        for (name, value) in inputs {
            let entry = variant
                .parameter(scope, name)
                .ok_or_else(|| ModelError::UnknownParameter(name.to_owned()))?;
            if value.kind() != entry.kind {
                return Err(ModelError::WrongType {
                    name: name.to_owned(),
                    expected: entry.kind,
                });
            }
            if !value.finite() {
                return Err(ModelError::NonFinite(name.to_owned()));
            }
            values[usize::from(entry.slot)] = Some(value);
        }
        Ok(Self {
            variant,
            scope,
            values,
        })
    }

    /// Retrieve a prepared parameter by slot, without names or allocations.
    #[must_use = "the lookup result distinguishes a missing slot from a bound value"]
    pub fn get_slot(&self, slot: u16) -> Option<&ParameterValue> {
        self.values.get(usize::from(slot)).and_then(Option::as_ref)
    }

    /// The exact family implementation chosen at binding.
    #[must_use = "the resolved model family determines the numerical implementation"]
    pub const fn variant(&self) -> ModelVariant {
        self.variant
    }

    /// Model versus instance parameter storage.
    #[must_use = "the returned scope distinguishes model and instance parameters"]
    pub const fn scope(&self) -> ParameterScope {
        self.scope
    }
}

impl ModelVariant {
    /// Resolve the source-family dispatch in ngspice's `inpdomod.c`.
    ///
    /// HiSIM-HV and BSIM3 dispatch between different implementations by version;
    /// other families select by level and leave version handling to model physics.
    /// Pass the first literal version token, not the final ordered setter.
    ///
    /// # Errors
    /// Returns an error for an unknown level or unsupported HiSIM-HV/BSIM3 version.
    pub fn from_level_version(level: i32, version: Option<&str>) -> Result<Self, ModelError> {
        match level {
            4 => Ok(Self::Bsim1),
            5 => Ok(Self::Bsim2),
            8 | 49 => match version {
                None => Ok(Self::Bsim3V33),
                // inpdomod.c applies its default-substring test after the
                // historical family prefixes, so it takes precedence.
                Some(ver) if ver.contains("default") || ver.starts_with("3.3") => {
                    Ok(Self::Bsim3V33)
                }
                Some(ver) if ver.starts_with("3.0") => Ok(Self::Bsim3V0),
                Some(ver) if ver.starts_with("3.1") => Ok(Self::Bsim3V1),
                Some(ver) if ver.starts_with("3.2") => Ok(Self::Bsim3V32),
                Some(ver) => Err(ModelError::UnknownBsim3Version(ver.to_owned())),
            },
            68 => Ok(Self::HiSim2),
            73 => match version {
                None => Ok(Self::HiSimHv2),
                Some(ver) if ["1.1", "1.2"].iter().any(|prefix| ver.starts_with(prefix)) => {
                    Ok(Self::HiSimHv1)
                }
                Some(ver)
                    if ["2.0", "2.1", "2.2"]
                        .iter()
                        .any(|prefix| ver.starts_with(prefix)) =>
                {
                    Ok(Self::HiSimHv2)
                }
                Some(ver) => Err(ModelError::UnknownHiSimHvVersion(ver.to_owned())),
            },
            10 | 58 => Ok(Self::BsimSoi),
            55 => Ok(Self::Bsim3SoiFd),
            56 => Ok(Self::Bsim3SoiDd),
            57 => Ok(Self::Bsim3SoiPd),
            60 => Ok(Self::Soi3),
            _ => Err(ModelError::UnknownLevel(level)),
        }
    }

    /// ngspice registration-order terminal labels; optional positions are preserved,
    /// including BSIMSOI's intentionally empty fifth terminal slot.
    #[must_use = "the terminal order determines the device connection layout"]
    pub const fn terminals(self) -> &'static [&'static str] {
        const MOS: &[&str] = &["Drain", "Gate", "Source", "Bulk"];
        const HV: &[&str] = &["Drain", "Gate", "Source", "Bulk", "Substrate", "Temp"];
        const SOI: &[&str] = &[
            "Drain", "Gate", "Source", "Backgate", "", "Body", "Temp", "Charge",
        ];
        const STAG: &[&str] = &[
            "Drain",
            "Front Gate",
            "Source",
            "Back Gate",
            "Bulk",
            "Thermal",
        ];
        match self {
            Self::HiSim2
            | Self::Bsim1
            | Self::Bsim2
            | Self::Bsim3V0
            | Self::Bsim3V1
            | Self::Bsim3V32
            | Self::Bsim3V33 => MOS,
            Self::HiSimHv1 | Self::HiSimHv2 => HV,
            Self::BsimSoi | Self::Bsim3SoiFd | Self::Bsim3SoiDd | Self::Bsim3SoiPd => SOI,
            Self::Soi3 => STAG,
        }
    }

    /// Schema recognition does not imply a physical numerical implementation.
    pub const KERNEL_STATUS: KernelStatus = KernelStatus::NotImplemented;

    /// Entire name-sorted source-derived model or instance parameter table.
    #[must_use = "the returned catalog defines valid source parameters"]
    pub fn parameters(self, scope: ParameterScope) -> &'static [ParameterSpec] {
        catalog::table(self, scope)
    }

    /// Lookup only during model/instance preparation, never during numerical evaluation.
    #[must_use = "the lookup result distinguishes an unknown parameter from a registered one"]
    pub fn parameter(self, scope: ParameterScope, name: &str) -> Option<&'static ParameterSpec> {
        let lower = name.to_ascii_lowercase();
        let table = self.parameters(scope);
        table
            .binary_search_by_key(&lower.as_str(), |entry| entry.name)
            .ok()
            .map(|index| &table[index])
    }
}
