//! Berkeley BSIM3v3.3.0 model preparation and constitutive equations.
//!
//! The physical stages are extracted from the qualified Rust implementation,
//! retaining its typed binning and independent C reference behavior. This
//! module does not allocate solver nodes, perform Newton limiting or own
//! accepted/trial history. Only the implemented physical modes are admitted.
//!
//! Copyright 2004 Regents of the University of California. BSIM3v3.3.0:
//! Min-Chie Jeng, Mansun Chan, Weidong Liu, Xuemei Xi. See package LICENSE.

mod charges;
mod dc;
mod defaults;
mod defaults_data;
mod noise;
mod nqs;
mod setup;
mod size_data;
mod temperature;
mod terminal;
pub use terminal::{TerminalPoint, TerminalStorage};

pub use charges::{ChargeEvaluation, OverlapCharges};
pub use dc::{Bias, CvIntermediates, DcEvaluation};
pub use defaults::{ModelDefaults, ModelWarning, OverlapDefaults, SelectedVersion};
pub use noise::NoiseDensities;
pub use nqs::{AcAdmittance, NQS_STATE_SCALE, NqsPoint};
pub use setup::{
    InstanceSetup, JunctionGeometry, ModelSetup, OccurrenceModifiers, OccurrencePreparation,
    size_dependent_names,
};
pub use temperature::TemperatureModel;

use crate::{
    BoundParameters, Bsim3Revision, ModelError, ModelVariant, ParameterScope, ParameterValue,
};
use model_kernel_api::taylor::{
    GuardRecorder,
    arithmetic::{Lift, Scalar, Tangent},
};
use std::sync::Arc;

/// Physical preparation or constitutive evaluation error, without deck
/// location, matrix rows or simulator policy.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Error {
    Input(ModelError),
    Domain(String),
    Checks(Vec<Diagnostic>),
    Unsupported {
        message: String,
        reference: &'static str,
    },
    Numerical {
        context: String,
        message: String,
    },
}

impl Error {
    fn unsupported(message: impl Into<String>, reference: &'static str) -> Self {
        Self::Unsupported {
            message: message.into(),
            reference,
        }
    }
}

impl From<ModelError> for Error {
    fn from(error: ModelError) -> Self {
        Self::Input(error)
    }
}

impl std::fmt::Display for Error {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Input(error) => error.fmt(formatter),
            Self::Domain(message) => formatter.write_str(message),
            Self::Checks(diagnostics) => {
                formatter.write_str("BSIM3 fatal parameter checks:")?;
                for diagnostic in diagnostics.iter().filter(|d| d.fatal) {
                    write!(formatter, " {}", diagnostic.message)?;
                }
                Ok(())
            }
            Self::Unsupported { message, reference } => {
                write!(formatter, "{message} ({reference})")
            }
            Self::Numerical { context, message } => write!(formatter, "{context}: {message}"),
        }
    }
}

impl std::error::Error for Error {}

pub type Result<T> = std::result::Result<T, Error>;

/// Nonfatal/fatal physical-model parameter diagnostic, in source check order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Diagnostic {
    pub fatal: bool,
    pub message: String,
    pub c_reference: &'static str,
}

impl Diagnostic {
    fn warning(message: impl Into<String>, c_reference: &'static str) -> Self {
        Self {
            fatal: false,
            message: message.into(),
            c_reference,
        }
    }
    fn fatal(message: impl Into<String>, c_reference: &'static str) -> Self {
        Self {
            fatal: true,
            message: message.into(),
            c_reference,
        }
    }
}

/// Resolve native instance setters in source order.
///
/// Expand IC vectors in their source
/// order. Scalar components following an IC vector override it, and later
/// vectors replace only the components that they actually specify.
/// Dimensions passed here have already undergone the deck's SCALE transform.
///
/// # Errors
/// Invalid input types, IC vector arity or nonfinite instance inputs.
pub fn bind_instance<'a>(
    inputs: impl IntoIterator<Item = (&'a str, ParameterValue)>,
) -> Result<BoundParameters> {
    let mut expanded = Vec::new();
    for (name, value) in inputs {
        if name.eq_ignore_ascii_case("ic") {
            let ParameterValue::RealVector(values) = value else {
                return Err(ModelError::WrongType {
                    name: name.into(),
                    expected: crate::ParameterType::RealVector,
                }
                .into());
            };
            if !(1..=3).contains(&values.len()) {
                return Err(ModelError::InvalidInitialConditions(values.len()).into());
            }
            expanded.extend(
                ["icvds", "icvgs", "icvbs"]
                    .into_iter()
                    .zip(values)
                    .map(|(key, value)| (key, ParameterValue::Real(value))),
            );
        } else {
            expanded.push((name, value));
        }
    }
    Ok(BoundParameters::bind(
        ModelVariant::Bsim3V33,
        ParameterScope::Instance,
        expanded,
    )?)
}

/// Immutable occurrence at a particular operating temperature. Model and
/// temperature tables are shared; the size-dependent state is occurrence-local.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedInstance<P = f64, J = crate::PreparedMosJunction> {
    model: Arc<ModelDefaults<P>>,
    temperature: Arc<TemperatureModel<P>>,
    setup: InstanceSetup<P, J>,
    junction_noise_compatible: bool,
}

/// Independent source coordinate of a prepared physical parameter germ.
///
/// The slots are the canonical model/instance catalogue identities; aliases
/// therefore select exactly the same derivative. Temperature is in kelvin.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ParameterDirection {
    Model(u16),
    Instance(u16),
    Temperature,
}

/// Prepared native v3.3 parameter coefficients, differentiated at source
/// binding and through the same temperature/geometry/check/size equations.
pub type ParameterInstance = PreparedInstance<
    model_kernel_api::taylor::arithmetic::Tangent,
    crate::PreparedBsim3Junction<model_kernel_api::taylor::arithmetic::Tangent>,
>;

/// Resolved physical storage mode. Unsupported storage does not invalidate
/// the separately qualified DC equations.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChargeMode {
    QuasiStatic,
    CapMod(i32),
    DisabledPartition,
    NonQuasiStatic { nqs_mod: i32, acnqs_mod: i32 },
}

impl ChargeMode {
    #[must_use = "only the qualified quasi-static law provides storage"]
    pub const fn available(self) -> bool {
        matches!(self, Self::QuasiStatic)
    }

    /// Whether a qualified dynamic law exists, including augmented NQS.
    #[must_use = "dynamic admission depends on the physical charge law"]
    pub const fn dynamic_available(self) -> bool {
        matches!(self, Self::QuasiStatic | Self::NonQuasiStatic { .. })
    }

    /// Whether the transient law requires a local charge-deficit coordinate.
    #[must_use = "transient NQS changes the equation layout"]
    pub const fn transient_nqs(self) -> bool {
        matches!(self, Self::NonQuasiStatic { nqs_mod: 1, .. })
    }

    /// Whether frequency-dependent channel admittance replaces the ordinary
    /// equilibrium F/Q linearization in AC analysis.
    #[must_use = "ACNQS requires a distinct frequency-dependent law"]
    pub const fn ac_nqs(self) -> bool {
        matches!(self, Self::NonQuasiStatic { acnqs_mod: 1, .. })
    }

    /// # Errors
    /// The requested dynamic law is unavailable.
    pub fn require_dynamic(self) -> Result<()> {
        if self.dynamic_available() {
            Ok(())
        } else {
            self.require()
        }
    }

    /// # Errors
    /// The selected mode does not provide the quasi-static-only contract.
    pub fn require(self) -> Result<()> {
        match self {
            Self::QuasiStatic => Ok(()),
            Self::CapMod(cap_mod) => Err(Error::unsupported(
                format!("BSIM3 capMod={cap_mod} charge model (requires capMod 0–3)"),
                "src/spicelib/devices/bsim3/b3ld.c (charge model selector)",
            )),
            Self::DisabledPartition => Err(Error::unsupported(
                "BSIM3 negative XPART disables storage",
                "b3ld.c (charge computation bypass)",
            )),
            Self::NonQuasiStatic { .. } => Err(Error::unsupported(
                "BSIM3 NQS requires explicit dynamic admission (nqsMod/acnqsMod)",
                "src/spicelib/devices/bsim3/b3ld.c (NQS charge partition and qdef)",
            )),
        }
    }
}

/// One consistent DC and, when available, charge evaluation of the same intrinsic bias.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Point<S = f64> {
    pub dc: DcEvaluation<S>,
    pub charge: Option<ChargeEvaluation<S>>,
}

impl<P, J> PreparedInstance<P, J> {
    #[must_use = "the prepared geometry and diagnostics describe this occurrence"]
    pub const fn setup(&self) -> &InstanceSetup<P, J> {
        &self.setup
    }
}

impl<P: Scalar, J> PreparedInstance<P, J> {
    /// Absolute temperature of this prepared occurrence, including its offset.
    #[must_use = "the prepared occurrence temperature is required for thermal evaluation"]
    pub fn temperature_k(&self) -> P {
        self.temperature.temp
    }

    /// Absolute nominal model temperature in kelvin.
    #[must_use = "nominal temperature identifies the prepared model reference"]
    pub fn nominal_temperature_k(&self) -> P {
        self.temperature.tnom
    }

    /// Resolved storage-law capability, independent of the DC equations.
    #[must_use = "the mode determines whether charge and noise can be evaluated"]
    pub fn charge_mode(&self) -> ChargeMode {
        let cap_mod = self.model.values.capmod.value;
        if !(0..=3).contains(&cap_mod) {
            ChargeMode::CapMod(cap_mod)
        } else if self.model.values.xpart.value.value() < 0. {
            ChargeMode::DisabledPartition
        } else if self.setup.nqs_mod != 0 || self.setup.acnqs_mod != 0 {
            ChargeMode::NonQuasiStatic {
                nqs_mod: self.setup.nqs_mod,
                acnqs_mod: self.setup.acnqs_mod,
            }
        } else {
            ChargeMode::QuasiStatic
        }
    }
}

trait JunctionLaw<P: Scalar> {
    fn evaluate<S: Scalar + Lift<P>>(
        &self,
        voltage: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> std::result::Result<crate::MosJunctionPoint<S>, crate::ModelError>;
}

impl JunctionLaw<f64> for crate::PreparedMosJunction {
    fn evaluate<S: Scalar + Lift<f64>>(
        &self,
        voltage: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> std::result::Result<crate::MosJunctionPoint<S>, crate::ModelError> {
        self.evaluate_law(voltage, site, guards)
    }
}

impl<P: Scalar> JunctionLaw<P> for crate::PreparedBsim3Junction<P> {
    fn evaluate<S: Scalar + Lift<P>>(
        &self,
        voltage: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> std::result::Result<crate::MosJunctionPoint<S>, crate::ModelError> {
        self.evaluate_law(voltage, site, guards)
    }
}

impl<P: Scalar, J> PreparedInstance<P, J> {
    /// Common mode-selected DC and junction evaluation.
    fn evaluate_dc<S: Scalar + Lift<P>, const PHYSICAL: bool>(
        &self,
        bias: Bias<S>,
        gmin: f64,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<(DcEvaluation<S>, [crate::MosJunctionPoint<S>; 2])>
    where
        J: JunctionLaw<P>,
    {
        if ![bias.vbs, bias.vgs, bias.vds]
            .into_iter()
            .all(Scalar::is_finite)
            || !gmin.is_finite()
            || gmin < 0.
        {
            return Err(Error::Domain(
                "invalid BSIM3 bias or junction regularization".into(),
            ));
        }
        let [drain, source] = &self.setup.junctions;
        let junctions = [
            drain.evaluate(bias.vbs - bias.vds, 160, guards)?,
            source.evaluate(bias.vbs, 164, guards)?,
        ];
        let dc = dc::DcModel {
            model: &self.model,
            temperature: &self.temperature,
            setup: &self.setup,
        }
        .evaluate_law::<S, PHYSICAL>(bias, gmin, junctions, guards)?;
        Ok((dc, junctions))
    }
}

impl PreparedInstance {
    /// The physical release used for this occurrence.
    #[must_use = "physical revision is part of the model identity"]
    pub fn revision(&self) -> Bsim3Revision {
        self.model.revision()
    }

    /// Native instance L ask. v3.2 applies LMLT again on readback;
    /// the actual drawn geometry is `setup().length`.
    #[must_use = "native readback is distinct from effective geometry"]
    pub fn reported_length(&self) -> f64 {
        self.model.scale_length(self.setup.length)
    }

    /// Critical junction voltage used by native trial limiting, in volts.
    #[must_use = "the critical voltage is needed to limit trial junction voltages"]
    pub fn critical_voltage(&self) -> f64 {
        self.temperature.vcrit
    }

    /// The selected model supplies a known channel/flicker noise law.
    #[must_use = "noise capability is determined by the selected model"]
    pub fn noise_available(&self) -> bool {
        let mode = self.charge_mode();
        (mode.available()
            || (matches!(self.revision(), Bsim3Revision::V32(_)) && mode.dynamic_available()))
            && self.junction_noise_compatible
            && (1..=if self.model.revision() == Bsim3Revision::V33 {
                6
            } else {
                4
            })
                .contains(&self.model.values.noimod.value)
    }

    /// Evaluate the native physical current and charge equations. Voltages
    /// are intrinsic, source-referenced and normalized by model polarity.
    /// Multiplicity and solver junction regularization remain explicit.
    ///
    /// # Errors
    /// Nonfinite input/output or failure of a declared physical law.
    pub fn evaluate(&self, bias: Bias, gmin: f64) -> Result<Point> {
        self.evaluate_with_charge(bias, gmin, self.charge_mode().available())
    }

    fn evaluate_with_charge(&self, bias: Bias, gmin: f64, include_charge: bool) -> Result<Point> {
        let (dc, junctions) =
            self.evaluate_dc::<f64, false>(bias, gmin, &mut GuardRecorder::disabled())?;
        let charge = if include_charge {
            Some(
                charges::ChargeModel {
                    model: &self.model,
                    setup: &self.setup,
                }
                .evaluate_law::<f64, false>(
                    &dc,
                    bias,
                    junctions,
                    &mut GuardRecorder::disabled(),
                )?,
            )
        } else {
            None
        };
        Ok(Point { dc, charge })
    }

    /// Evaluate native noise generators consistently with the same bias and
    /// physical temperature used for the current/charge point.
    ///
    /// # Errors
    /// Unsupported noise law or nonfinite physical result.
    pub fn noise(&self, bias: Bias, gmin: f64) -> Result<NoiseDensities> {
        if !self.noise_available() {
            return Err(Error::unsupported(
                "BSIM3 noise is not qualified for this physical policy",
                "BSIM3 noise preparation",
            ));
        }
        // The native noise law consumes the equilibrium inversion charge,
        // before any NQS terminal partition or relaxation-state correction.
        let point = self.evaluate_with_charge(bias, gmin, true)?;
        let charge = point
            .charge
            .ok_or_else(|| Error::Domain("missing qualified BSIM3 charge sample".into()))?;
        noise::NoiseModel {
            model: &self.model,
            setup: &self.setup,
        }
        .densities(&point.dc, &charge, self.temperature.temp)
    }
}

impl ParameterInstance {
    /// Evaluate a prepared parameter germ with fixed intrinsic terminal bias.
    /// The caller selects storage admission, and the same constitutive law
    /// provides both charge and current observations.
    ///
    /// # Errors
    /// Invalid germ, bias or unsupported requested storage law.
    pub fn parameter_sample(
        &self,
        bias: Bias<Tangent>,
        gmin: f64,
        include_charge: bool,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Point<Tangent>> {
        let (dc, junctions) = self.evaluate_dc::<Tangent, true>(bias, gmin, guards)?;
        let charge = if include_charge {
            self.charge_mode().require_dynamic()?;
            Some(
                charges::ChargeModel {
                    model: &self.model,
                    setup: &self.setup,
                }
                .evaluate_law::<Tangent, true>(&dc, bias, junctions, guards)?,
            )
        } else {
            None
        };
        Ok(Point { dc, charge })
    }
}
