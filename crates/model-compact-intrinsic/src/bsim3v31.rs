//! Berkeley BSIM3 v3.1 model-only preparation (ngspice `bsim3v1`).
//!
//! This distinct revision shares the typed model fields and common defaults
//! with v3.3, but does not admit v3.3 temperature or constitutive equations.
//! Copyright 1990 Regents of the University of California. See LICENSE.

mod junction;
mod noise;
mod nqs;
pub use crate::bsim3_noise::NoiseDensities;
pub use crate::bsim3v33::{AcAdmittance, NQS_STATE_SCALE, NqsPoint};

use crate::{
    BoundParameters, ModelError, ModelVariant, MosPolarity, ParameterScope, ParameterValue,
    PreparedBsim3Junction,
    bsim3v33::{
        Error, OverlapDefaults, Result,
        defaults::{
            ModelValues, apply_common_defaults, apply_revision_literals, derive_capacitances,
        },
    },
};

/// Model-only result of the v3.1 setup pass, before instance and temperature
/// processing. Only v3.1 catalog entries are observable.
#[derive(Clone, Debug, PartialEq)]
pub struct ModelDefaults {
    pub(crate) values: ModelValues,
    version: f64,
    version_given: bool,
    /// Resolved physical model polarity.
    pub polarity: MosPolarity,
    /// Oxide capacitance density (F/m²).
    pub oxide_capacitance: f64,
}

impl ModelDefaults {
    /// Prepare a model selected by the first native VERSION token. Its
    /// subsequent numeric setter remains a diagnostic parameter; it cannot
    /// change the physical family already selected by the parser.
    ///
    /// # Errors
    /// Wrong selected revision, parameter scope/type or invalid nominal
    /// temperature.
    pub fn prepare(
        source: &BoundParameters,
        polarity: MosPolarity,
        nominal_temperature_k: f64,
        first_version: &str,
    ) -> Result<Self> {
        if ModelVariant::from_level_version(49, Some(first_version))? != ModelVariant::Bsim3V1
            || source.variant() != ModelVariant::Bsim3V1
            || source.scope() != ParameterScope::Model
        {
            return Err(ModelError::WrongModelScope.into());
        }
        if !nominal_temperature_k.is_finite() || nominal_temperature_k <= 0. {
            return Err(ModelError::InvalidNominalTemperature.into());
        }
        let spec = ModelVariant::Bsim3V1
            .parameter(ParameterScope::Model, "version")
            .ok_or_else(|| ModelError::UnknownParameter("version".into()))?;
        let (version, version_given) = match source.get_slot(spec.slot) {
            Some(ParameterValue::Real(value)) => (*value, true),
            None => (3.1, false),
            _ => return Err(Error::Input(ModelError::WrongModelScope)),
        };
        let mut values = ModelValues::from_bound(source, &mut |_, value| value)?;
        apply_revision_literals(&mut values, 2);
        apply_common_defaults(
            &mut values,
            polarity == MosPolarity::Nmos,
            nominal_temperature_k,
        );
        let oxide_capacitance = derive_capacitances(&mut values, OverlapDefaults::Berkeley);
        Ok(Self {
            values,
            version,
            version_given,
            polarity,
            oxide_capacitance,
        })
    }

    /// The native numeric setup value, including the numeric VERSION setter.
    /// Later-revision parameters are not exposed even when common storage
    /// reserves a field for them.
    #[must_use = "The lookup returns the requested model value without changing the model."]
    pub fn get(&self, name: &str) -> Option<f64> {
        match ModelValues::canonical(ModelVariant::Bsim3V1, name)? {
            "version" => Some(self.version),
            canonical => self.values.get(canonical),
        }
    }

    /// Whether the parameter's native given bit is set.
    #[must_use = "The result reports whether a parameter was supplied."]
    pub fn is_given(&self, name: &str) -> bool {
        ModelValues::canonical(ModelVariant::Bsim3V1, name).is_some_and(|canonical| match canonical
        {
            "version" => self.version_given,
            "nmos" | "pmos" => true,
            field => self.values.given(field),
        })
    }
}

/// Defaulted physical geometry and independently supplied diffusion measures.
/// Lengths are SI, after source SCALE processing.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InstanceGeometry {
    /// Drawn channel length in metres.
    pub length: f64,
    /// Drawn channel width in metres.
    pub width: f64,
    /// Multiplicity of the physical device.
    pub multiplier: f64,
    /// Effective occurrence NQS selector (instance overrides model).
    pub nqs_mod: i32,
    /// Drain and source area in m², respectively.
    pub areas: [f64; 2],
    /// Drain and source perimeter in metres, respectively.
    pub perimeters: [f64; 2],
    /// Drain and source series-resistance squares.
    pub squares: [f64; 2],
}

/// Size/temperature-adjusted parameters before the native model-check pass.
/// This is an intermediate preparation stage, not an executable kernel.
#[derive(Clone, Debug, PartialEq)]
pub struct SizePreparation {
    /// Drawn geometry, including the native HDIF fallback.
    pub instance: InstanceGeometry,
    pub(crate) adjusted: crate::bsim3v33::setup::AdjustedSize,
}

impl SizePreparation {
    /// Effective DC and C–V lengths and widths, in metres.
    #[must_use = "The returned dimensions describe the prepared channel."]
    pub const fn effective_dimensions(&self) -> [f64; 4] {
        let geometry = self.adjusted.geometry;
        [
            geometry.leff,
            geometry.weff,
            geometry.leff_cv,
            geometry.weff_cv,
        ]
    }

    /// The binned and temperature-adjusted numerical coefficient. Unknown
    /// and later-revision fields are not exposed.
    #[must_use = "The lookup returns the requested size-dependent coefficient."]
    pub fn coefficient(&self, name: &str) -> Option<f64> {
        let canonical = ModelValues::canonical(ModelVariant::Bsim3V1, name)?;
        self.adjusted.binned.get(canonical)
    }

    /// Native bulk-charge factor, low-field mobility, saturation velocity
    /// and intrinsic resistance parameter, respectively.
    #[must_use = "The returned coefficients describe the prepared thermal state."]
    pub const fn thermal_coefficients(&self) -> [f64; 4] {
        let thermal = &self.adjusted.thermal;
        [
            thermal.abulkcvfactor,
            thermal.u0temp,
            thermal.vsattemp,
            thermal.rds0,
        ]
    }
}

impl ModelDefaults {
    /// Resolve drawn and effective geometry and the native pre-check
    /// size-dependent temperature stage. Does not perform model checks,
    /// threshold derivation, or admit any unqualified constitutive mode.
    ///
    /// # Errors
    /// Wrong instance schema, nonpositive geometry or multiplier, invalid
    /// temperature, or nonfinite size-dependent coefficients.
    pub fn prepare_size(
        &self,
        source: &BoundParameters,
        temperature_k: f64,
    ) -> Result<SizePreparation> {
        use crate::bsim3v33::setup::{AdjustedSize, Geometry, SizeRevision};
        if source.variant() != ModelVariant::Bsim3V1 || source.scope() != ParameterScope::Instance {
            return Err(ModelError::WrongModelScope.into());
        }
        let nominal = self.get("tnom").ok_or(ModelError::WrongModelScope)?;
        if !temperature_k.is_finite() || temperature_k <= 0. {
            return Err(Error::Domain(
                "BSIM3 v3.1 requires positive temperature".into(),
            ));
        }
        let real = |name: &str, default: f64| {
            let spec = ModelVariant::Bsim3V1
                .parameter(ParameterScope::Instance, name)
                .ok_or_else(|| ModelError::UnknownParameter(name.into()))?;
            match source.get_slot(spec.slot) {
                Some(ParameterValue::Real(value)) => Ok(*value),
                None => Ok(default),
                _ => Err(ModelError::WrongModelScope),
            }
        };
        let length = real("l", 5e-6)?;
        let width = real("w", 5e-6)?;
        let multiplier = real("m", 1.)?;
        if length <= 0. || width <= 0. || multiplier <= 0. {
            return Err(Error::Domain(
                "BSIM3 v3.1 requires positive drawn geometry and multiplicity".into(),
            ));
        }
        let (area, perimeter) = if self.is_given("hdif") {
            let hdif = self.get("hdif").ok_or(ModelError::WrongModelScope)?;
            (width * 2. * hdif, 4.0_f64.mul_add(hdif, 2. * width))
        } else {
            (0., 0.)
        };
        let nqs_spec = ModelVariant::Bsim3V1
            .parameter(ParameterScope::Instance, "nqsmod")
            .ok_or(ModelError::WrongModelScope)?;
        let nqs_mod = match source.get_slot(nqs_spec.slot) {
            Some(ParameterValue::Integer(value)) => *value,
            None => self
                .values
                .integer("nqsmod")
                .ok_or(ModelError::WrongModelScope)?,
            _ => return Err(ModelError::WrongModelScope.into()),
        };
        let instance = InstanceGeometry {
            length,
            width,
            multiplier,
            nqs_mod,
            areas: [real("ad", area)?, real("as", area)?],
            perimeters: [real("pd", perimeter)?, real("ps", perimeter)?],
            squares: [real("nrd", 1.)?, real("nrs", 1.)?],
        };
        let geometry = Geometry::new(&self.values, length, width, SizeRevision::V31)?;
        let adjusted = AdjustedSize::new(
            &self.values,
            temperature_k,
            nominal,
            geometry,
            SizeRevision::V31,
        )?;
        let prepared = SizePreparation { instance, adjusted };
        if !prepared.adjusted.binned.is_finite()
            || !prepared
                .thermal_coefficients()
                .into_iter()
                .chain(instance.areas)
                .chain(instance.perimeters)
                .all(f64::is_finite)
        {
            return Err(Error::Domain("nonfinite BSIM3 v3.1 size parameter".into()));
        }
        Ok(prepared)
    }
}

use crate::bsim3v33::{
    Diagnostic, TemperatureModel,
    dc::DcModel,
    setup::{
        CheckContext, ElectrostaticModel, Electrostatics, ModelChecks, SizeRevision,
        derive_electrostatics,
    },
};

pub use crate::bsim3v33::{Bias, ChargeEvaluation, DcEvaluation};
use std::sync::Arc;

/// Accepted model-level temperature and overlap state. The original model card
/// stays immutable; native PARAMCHK overlap resets persist only after a
/// successful occurrence preparation.
#[derive(Clone, Debug, PartialEq)]
pub struct ModelSetup {
    defaults: Arc<ModelDefaults>,
    temperature: Arc<TemperatureModel>,
    checks: ModelChecks,
    junction_model: junction::JunctionModel,
}

/// Fully checked size-dependent physical inputs, before bias evaluation.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedInstance {
    pub(crate) model: Arc<ModelDefaults>,
    temperature: Arc<TemperatureModel>,
    pub(crate) size: SizePreparation,
    pub(crate) electrostatics: Electrostatics,
    /// Corrected drain and source perimeters, independently per occurrence.
    pub perimeters: [f64; 2],
    /// Source, drain and bulk overlaps, respectively, in farads.
    pub overlaps: [f64; 3],
    /// Physical drain and source junction laws, respectively, before multiplicity.
    pub junctions: [PreparedBsim3Junction; 2],
    /// Diagnostics in the native setup/check/threshold order.
    pub warnings: Vec<Diagnostic>,
}

/// One scalar physical sample; native observations exclude multiplicity.
#[derive(Clone, Debug)]
pub struct TerminalSample {
    pub bias: Bias,
    pub dc: DcEvaluation,
    pub charge: ChargeEvaluation,
    pub terminal: crate::bsim3v33::TerminalPoint,
}

impl ModelSetup {
    /// Prepare the model-wide thermal state using the native v3.1 equations.
    /// No later temperature-dependent junction capacitance coefficients apply.
    ///
    /// # Errors
    /// Invalid physical temperature or nonfinite temperature quantities.
    pub fn new(defaults: ModelDefaults, temperature_k: f64) -> Result<Self> {
        let temperature =
            TemperatureModel::from_values(&defaults.values, temperature_k, SizeRevision::V31)?;
        let checks = ModelChecks::from_values(&defaults.values);
        let junction_model = junction::JunctionModel::new(&defaults, &temperature)?;
        Ok(Self {
            defaults: Arc::new(defaults),
            temperature: Arc::new(temperature),
            checks,
            junction_model,
        })
    }

    /// Model-level operating temperature values by physical name.
    #[must_use = "temperature values are inputs to the physical junction law"]
    pub fn temperature_value(&self, name: &str) -> Option<f64> {
        self.temperature.get(name)
    }

    /// Check the size-dependent parameters and derive the native electrostatic
    /// state. Failed candidates cannot alter accepted model overlap defaults.
    ///
    /// # Errors
    /// Invalid occurrence binding, fatal native parameter checks or nonfinite
    /// physical preparation.
    pub fn prepare_instance(&mut self, source: &BoundParameters) -> Result<PreparedInstance> {
        let temp = self
            .temperature
            .get("temp")
            .ok_or(ModelError::WrongModelScope)?;
        let mut size = self.defaults.prepare_size(source, temp)?;
        let mut checks = self.checks;
        let mut warnings = Vec::new();
        size.adjusted = size
            .adjusted
            .check_common(
                &self.defaults.values,
                &mut checks,
                CheckContext {
                    version_warning: false,
                    revision: SizeRevision::V31,
                    native_junctions: true,
                    perimeters: size.instance.perimeters,
                },
                &mut warnings,
            )?
            .0;
        let geometry = size.adjusted.geometry;
        let mut perimeters = size.instance.perimeters;
        if ["cjsw", "cjswg"]
            .into_iter()
            .any(|name| self.defaults.get(name).is_some_and(|value| value > 0.))
        {
            perimeters = perimeters.map(|value| value.max(geometry.weff));
        }
        let electrostatics = derive_electrostatics(
            ElectrostaticModel {
                values: &self.defaults.values,
                polarity: if self.defaults.polarity == MosPolarity::Nmos {
                    1.
                } else {
                    -1.
                },
                cox: self.defaults.oxide_capacitance,
                revision: SizeRevision::V31,
            },
            &mut size.adjusted.binned,
            geometry,
            &self.temperature,
            &mut warnings,
        );
        let cf = size.adjusted.binned.cf;
        let overlaps = [
            (checks.cgso + cf) * geometry.weff_cv,
            (checks.cgdo + cf) * geometry.weff_cv,
            checks.cgbo * geometry.leff_cv,
        ];
        let rsh = self
            .defaults
            .get("rsh")
            .ok_or(ModelError::WrongModelScope)?;
        let resistances = size.instance.squares.map(|squares| (rsh * squares).max(0.));
        let [drain_area, source_area] = size.instance.areas;
        let [drain_perimeter, source_perimeter] = perimeters;
        let [drain_resistance, source_resistance] = resistances;
        let junctions = [
            self.junction_model.prepare(
                drain_area,
                drain_perimeter,
                geometry.weff,
                drain_resistance,
            )?,
            self.junction_model.prepare(
                source_area,
                source_perimeter,
                geometry.weff,
                source_resistance,
            )?,
        ];
        let result = PreparedInstance {
            model: Arc::clone(&self.defaults),
            temperature: Arc::clone(&self.temperature),
            size,
            electrostatics,
            perimeters,
            overlaps,
            junctions,
            warnings,
        };
        if !result.size.adjusted.binned.is_finite()
            || !result
                .electrostatic_values()
                .into_iter()
                .chain(overlaps)
                .all(f64::is_finite)
        {
            return Err(Error::Domain(
                "nonfinite BSIM3 v3.1 checked preparation".into(),
            ));
        }
        self.checks = checks;
        Ok(result)
    }
}

impl PreparedInstance {
    /// Evaluate the polarity-normalized intrinsic channel and junction DC law.
    /// Multiplicity and solver regularization remain external.
    /// # Errors
    /// Invalid biases or nonrepresentable physical outputs.
    pub fn evaluate_dc(&self, bias: Bias) -> Result<DcEvaluation> {
        self.evaluate_dc_law::<f64, false>(
            bias,
            &mut model_kernel_api::taylor::GuardRecorder::disabled(),
        )
    }

    pub(crate) fn evaluate_dc_law<
        S: model_kernel_api::taylor::arithmetic::Scalar,
        const PHYSICAL: bool,
    >(
        &self,
        bias: Bias<S>,
        guards: &mut model_kernel_api::taylor::GuardRecorder<'_>,
    ) -> Result<DcEvaluation<S>> {
        self.dc_and_junctions::<S, PHYSICAL>(bias, guards)
            .map(|(dc, _)| dc)
    }

    /// Evaluate conserved intrinsic, overlap and junction charge with physical
    /// derivatives. No solver regularization or multiplicity is applied.
    /// # Errors
    /// Invalid bias, unsupported selector, or nonrepresentable physical law.
    pub fn evaluate_charges(&self, bias: Bias) -> Result<ChargeEvaluation> {
        self.evaluate_charge_law(
            bias,
            &mut model_kernel_api::taylor::GuardRecorder::disabled(),
        )
    }

    pub(crate) fn evaluate_charge_law<S: model_kernel_api::taylor::arithmetic::Scalar>(
        &self,
        bias: Bias<S>,
        guards: &mut model_kernel_api::taylor::GuardRecorder<'_>,
    ) -> Result<ChargeEvaluation<S>> {
        let (dc, points) = self.dc_and_junctions::<S, true>(bias, guards)?;
        crate::bsim3v33::charges::evaluate_v31(self, &dc, bias, points, guards)
    }

    fn dc_and_junctions<S: model_kernel_api::taylor::arithmetic::Scalar, const PHYSICAL: bool>(
        &self,
        bias: Bias<S>,
        guards: &mut model_kernel_api::taylor::GuardRecorder<'_>,
    ) -> Result<(DcEvaluation<S>, [crate::MosJunctionPoint<S>; 2])> {
        if ![bias.vbs, bias.vgs, bias.vds].into_iter().all(S::is_finite) {
            return Err(Error::Domain("nonfinite BSIM3 v3.1 bias".into()));
        }
        let junctions = self
            .junctions
            .map(crate::PreparedMosJunction::BerkeleyBsim3);
        let points = [
            junctions[0].evaluate_law(bias.vbs - bias.vds, 160, guards)?,
            junctions[1].evaluate_law(bias.vbs, 164, guards)?,
        ];
        let dc = DcModel::v31(
            &self.model,
            &self.temperature,
            &self.size.adjusted,
            &self.electrostatics,
        )
        .evaluate_law::<S, PHYSICAL>(bias, 0., points, guards)?;
        Ok((dc, points))
    }

    /// One scalar constitutive evaluation, preserving the observations used
    /// to assemble the terminal residual. Active NQS keeps instantaneous
    /// extrinsic charge only; the deficit equation is evaluated separately.
    /// # Errors
    /// Invalid bias or unavailable constitutive mode.
    pub fn terminal_sample(
        &self,
        voltage: [f64; 4],
        guards: &mut model_kernel_api::taylor::GuardRecorder<'_>,
    ) -> Result<TerminalSample> {
        use crate::bsim3v33::terminal::{
            assemble_current, extrinsic_storage, terminal_bias, terminal_storage, validate_terminal,
        };
        let sign = self.sign();
        let m = self.size.instance.multiplier;
        let bias = terminal_bias(voltage, sign);
        let (dc, points) = self.dc_and_junctions::<f64, true>(bias, guards)?;
        let charge = crate::bsim3v33::charges::evaluate_v31(self, &dc, bias, points, guards)?;
        let mut terminal = assemble_current(&dc, sign, m, 1.);
        let vgb = bias.vgs - bias.vbs;
        terminal.storage = Some(if self.nqs_enabled() {
            extrinsic_storage(&charge, vgb, sign, m)
        } else {
            terminal_storage(
                &charge,
                vgb,
                sign,
                m,
                if dc.mode >= 0 { [0, 2] } else { [2, 0] },
            )
        });
        validate_terminal(&terminal)?;
        Ok(TerminalSample {
            bias,
            dc,
            charge,
            terminal,
        })
    }

    /// Physical polarity of this occurrence.
    #[must_use = "polarity defines physical terminal orientation"]
    pub fn polarity(&self) -> MosPolarity {
        self.model.polarity
    }

    /// Qualified charge and spectral selectors, independent of the bias.
    #[must_use = "selectors determine executable capabilities"]
    pub fn supports_dynamic_noise(&self) -> bool {
        matches!(self.model.values.integer("capmod"), Some(0..=2))
            && matches!(self.model.values.integer("noimod"), Some(1..=4))
    }

    /// Native zero-bias threshold after checked size preparation.
    #[must_use = "the threshold is used by engine trial policy"]
    pub const fn threshold_parameter(&self) -> f64 {
        self.size.adjusted.binned.vth0
    }

    /// Native critical junction voltage used by engine limiting.
    #[must_use = "critical voltage is used by engine trial policy"]
    pub fn critical_voltage(&self) -> f64 {
        self.temperature.critical_voltage()
    }

    /// Complete physical quasi-static terminal current and charge, in D/G/S/B
    /// order, including device polarity and parallel multiplicity.
    /// Series-resistance branches remain external.
    /// # Errors
    /// Nonfinite input/output, unqualified selector, or NQS requiring its
    /// independent charge-deficit coordinate.
    pub fn terminal_point(&self, voltage: [f64; 4]) -> Result<crate::bsim3v33::TerminalPoint> {
        self.terminal_law(
            voltage,
            &mut model_kernel_api::taylor::GuardRecorder::disabled(),
        )
    }

    /// Exact physical, one-sided normalized-time terminal Taylor germ.
    /// # Errors
    /// Nonrepresentable constitutive law or transient NQS.
    pub fn terminal_taylor(
        &self,
        voltage: &[model_kernel_api::taylor::arithmetic::Series; 4],
        guards: &mut model_kernel_api::taylor::GuardRecorder<'_>,
    ) -> Result<crate::bsim3v33::TerminalPoint<model_kernel_api::taylor::arithmetic::Series>> {
        self.terminal_law(*voltage, guards)
    }

    /// Whether this occurrence has an independent channel charge-deficit state.
    /// The v3.1 native relaxation block is reached only by CAPMOD=1/2,
    /// with nonnegative XPART. CAPMOD=0 retains its quasi-static storage.
    #[must_use = "state selection determines the equation layout"]
    pub fn nqs_enabled(&self) -> bool {
        self.size.instance.nqs_mod != 0
            && matches!(self.model.values.integer("capmod"), Some(1 | 2))
            && self.model.get("xpart").is_some_and(|x| x >= 0.)
    }

    fn sign(&self) -> f64 {
        match self.model.polarity {
            MosPolarity::Nmos => 1.,
            MosPolarity::Pmos => -1.,
        }
    }

    fn terminal_law<S: model_kernel_api::taylor::arithmetic::Scalar>(
        &self,
        voltage: [S; 4],
        guards: &mut model_kernel_api::taylor::GuardRecorder<'_>,
    ) -> Result<crate::bsim3v33::TerminalPoint<S>> {
        use crate::bsim3v33::terminal::{assemble_current, terminal_storage, validate_terminal};
        if self.nqs_enabled() {
            return Err(Error::Domain(
                "BSIM3 v3.1 NQS requires a deficit coordinate".into(),
            ));
        }
        let sign = self.sign();
        let m = self.size.instance.multiplier;
        let bias = crate::bsim3v33::terminal::terminal_bias(voltage, sign);
        let (dc, points) = self.dc_and_junctions::<S, true>(bias, guards)?;
        let charge = crate::bsim3v33::charges::evaluate_v31(self, &dc, bias, points, guards)?;
        let orientation = if dc.mode >= 0 { [0, 2] } else { [2, 0] };
        let mut result = assemble_current(&dc, sign, m, 1.);
        result.storage = Some(terminal_storage(
            &charge,
            bias.vgs - bias.vbs,
            sign,
            m,
            orientation,
        ));
        validate_terminal(&result)?;
        Ok(result)
    }

    /// Checked size and temperature-adjusted coefficients.
    #[must_use = "the size is the checked occurrence's physical input"]
    pub const fn size(&self) -> &SizePreparation {
        &self.size
    }

    /// Drain and source series conductances before parallel multiplicity.
    #[must_use = "the conductances define physical source/drain series branches"]
    pub fn series_conductances(&self) -> [f64; 2] {
        self.junctions.map(|junction| {
            let resistance = junction.resistance_ohm();
            if resistance > 0. {
                resistance.recip()
            } else {
                0.
            }
        })
    }

    /// Native derived electrostatic quantities by name, or a checked binned
    /// coefficient. The internal flat-band voltage is not a model-card setter.
    #[must_use = "the returned option identifies a physical prepared quantity"]
    pub fn coefficient(&self, name: &str) -> Option<f64> {
        let e = &self.electrostatics;
        Some(match name {
            "nch" | "npeak" => e.npeak,
            "phi" => e.phi,
            "sqrtphi" => e.sqrt_phi,
            "phis3" => e.phis3,
            "xdep0" => e.xdep0,
            "sqrtxdep0" => e.sqrtxdep0,
            "litl" => e.litl,
            "vbi" => e.vbi,
            "cdep0" => e.cdep0,
            "vbsc" => e.vbsc,
            "theta0vb0" => e.theta0vb0,
            "thetarout" => e.thetarout,
            "vfb" => self.size.adjusted.binned.vfb,
            field => self.size.coefficient(field)?,
        })
    }

    const fn electrostatic_values(&self) -> [f64; 12] {
        let e = &self.electrostatics;
        [
            e.npeak,
            e.phi,
            e.sqrt_phi,
            e.phis3,
            e.xdep0,
            e.sqrtxdep0,
            e.litl,
            e.vbi,
            e.cdep0,
            e.vbsc,
            e.theta0vb0,
            e.thetarout,
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use model_kernel_api::taylor::{GuardRecorder, GuardTrace, arithmetic::Series};

    fn germ(value: f64, rate: f64) -> model_kernel_api::Result<Series> {
        let mut coefficients = [0.; 13];
        coefficients[..3].copy_from_slice(&[value, rate, -0.02 * rate]);
        Series::from_coefficients(coefficients)
    }

    fn sample(germ: Series, time: f64) -> f64 {
        (0..=germ.order())
            .rev()
            .fold(0., |sum: f64, n| sum.mul_add(time, germ.coefficient(n)))
    }

    fn check_chain<const N: usize>(
        current: Series,
        partials: [Series; N],
        coordinates: [Series; N],
        context: &str,
    ) {
        for (n, degree) in (1_u32..).take(12).enumerate() {
            let mut sum = 0.;
            let mut scale = 0.;
            for (slope, coordinate) in partials.into_iter().zip(coordinates) {
                for (k, factor) in (1_u32..=degree).rev().enumerate() {
                    let term = slope.coefficient(k)
                        * f64::from(factor)
                        * coordinate.coefficient(n - k + 1);
                    sum += term;
                    scale += term.abs();
                }
            }
            let actual = f64::from(degree) * current.coefficient(n + 1);
            let tolerance =
                2e-8_f64.mul_add(actual.abs().max(sum.abs()), 128. * f64::EPSILON * scale);
            assert!(
                actual.is_finite() && sum.is_finite() && (actual - sum).abs() <= tolerance,
                "{context} degree={degree}: {actual:.17e} != {sum:.17e}; tolerance {tolerance:.3e}"
            );
        }
    }

    #[test]
    fn full_order_channel_physical_germs_obey_current_derivatives()
    -> std::result::Result<(), Box<dyn std::error::Error>> {
        use ParameterValue::{Integer, Real};
        for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
            for mobility in 1..=3 {
                let source = BoundParameters::bind(
                    ModelVariant::Bsim3V1,
                    ParameterScope::Model,
                    [
                        ("mobmod", Integer(mobility)),
                        ("k1", Real(0.5)),
                        ("k2", Real(-0.02)),
                        ("rdsw", Real(80.)),
                        ("prwg", Real(0.2)),
                        ("prwb", Real(0.1)),
                        ("a0", Real(1.5)),
                        ("ags", Real(3.)),
                        ("b0", Real(-1e-6)),
                        ("b1", Real(1e-6)),
                        ("alpha0", Real(2e-7)),
                        ("beta0", Real(2.)),
                    ],
                )?;
                let defaults = ModelDefaults::prepare(&source, polarity, 300.15, "3.1")?;
                let mut setup = ModelSetup::new(defaults, 345.15)?;
                let occurrence = BoundParameters::bind(
                    ModelVariant::Bsim3V1,
                    ParameterScope::Instance,
                    [("l", Real(0.7e-6)), ("w", Real(2e-6))],
                )?;
                let instance = setup.prepare_instance(&occurrence)?;
                for gate in [-0.5, 0.6, 1.5, 3.] {
                    for drain in [-1.2, -0.02, 0., 0.02, 1.2] {
                        for body in [-0.8, 0.15] {
                            for rate in [-0.04, 0.04] {
                                let bias = Bias {
                                    vgs: germ(gate, 0.08)?,
                                    vds: germ(drain, rate)?,
                                    vbs: germ(body, -0.03)?,
                                };
                                let mut trace = GuardTrace::default();
                                let dc = instance.evaluate_dc_law::<_, true>(
                                    bias,
                                    &mut GuardRecorder::new(&mut trace),
                                )?;
                                let coordinates = [dc.vgs, dc.vds, dc.vbs];
                                let context = format!(
                                    "{polarity:?} MOBMOD={mobility} VGS={gate} VDS={drain} VBS={body} rate={rate}"
                                );
                                check_chain(
                                    dc.ids,
                                    [dc.gm, dc.gds, dc.gmbs],
                                    coordinates,
                                    &format!("ids {context}"),
                                );
                                check_chain(
                                    dc.isub,
                                    [dc.gbgs, dc.gbds, dc.gbbs],
                                    coordinates,
                                    &format!("isub {context}"),
                                );
                                // Taylor reconstruction is valid only on the
                                // selected side of every executed guard.
                                // In particular CLM activates 1e-10 V past
                                // the effective drain drop, extremely close
                                // to the zero-VDS germ. Localize the test's
                                // sample to the actual constitutive segment.
                                let mut time = 0.001;
                                let (point, time) = loop {
                                    let mut scalar_trace = GuardTrace::default();
                                    let point = instance.evaluate_dc_law::<_, true>(
                                        Bias {
                                            vgs: sample(bias.vgs, time),
                                            vds: sample(bias.vds, time),
                                            vbs: sample(bias.vbs, time),
                                        },
                                        &mut GuardRecorder::new(&mut scalar_trace),
                                    )?;
                                    if trace.records().iter().map(|g| (g.site, g.selected)).eq(
                                        scalar_trace.records().iter().map(|g| (g.site, g.selected)),
                                    ) {
                                        break (point, time);
                                    }
                                    time *= 0.5;
                                    assert!(
                                        time > 1e-13,
                                        "no representable sample inside the selected germ"
                                    );
                                };
                                for (label, series, value) in [
                                    ("ids", dc.ids, point.ids),
                                    ("isub", dc.isub, point.isub),
                                    ("qinv", dc.dc_inversion_charge, point.dc_inversion_charge),
                                ] {
                                    let observed = sample(series, time);
                                    let tolerance = 2e-8 * observed.abs().max(value.abs());
                                    assert!(
                                        (observed - value).abs() <= tolerance,
                                        "{polarity:?} MOBMOD={mobility} {label} VGS={gate} VDS={drain} VBS={body} rate={rate}: {observed:.17e} != {value:.17e}"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn full_order_terminal_charge_conservation_and_chain()
    -> std::result::Result<(), Box<dyn std::error::Error>> {
        use ParameterValue::{Integer, Real};
        for capmod in 0..=2 {
            for xpart in [0., 0.5, 1., -1.] {
                for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
                    let source = BoundParameters::bind(
                        ModelVariant::Bsim3V1,
                        ParameterScope::Model,
                        [
                            ("capmod", Integer(capmod)),
                            ("xpart", Real(xpart)),
                            ("tox", Real(8e-9)),
                            ("k1", Real(0.5)),
                            ("k2", Real(-0.02)),
                            ("ngate", Real(5e19)),
                            ("cgso", Real(1e-10)),
                            ("cgdo", Real(2e-10)),
                            ("cgbo", Real(1e-10)),
                            ("cgsl", Real(3e-10)),
                            ("cgdl", Real(4e-10)),
                            ("ckappa", Real(0.6)),
                            ("dlc", Real(2e-8)),
                            ("dwc", Real(3e-8)),
                        ],
                    )?;
                    let defaults = ModelDefaults::prepare(&source, polarity, 300.15, "3.1")?;
                    let mut setup = ModelSetup::new(defaults, 345.15)?;
                    let occurrence = BoundParameters::bind(
                        ModelVariant::Bsim3V1,
                        ParameterScope::Instance,
                        [
                            ("l", Real(0.7e-6)),
                            ("w", Real(2e-6)),
                            ("m", Real(3.)),
                            ("ad", Real(2e-12)),
                            ("as", Real(3e-12)),
                            ("pd", Real(5e-6)),
                            ("ps", Real(6e-6)),
                        ],
                    )?;
                    let instance = setup.prepare_instance(&occurrence)?;
                    let sign = if polarity == MosPolarity::Nmos {
                        1.
                    } else {
                        -1.
                    };
                    for (drain, gate, body) in [
                        (-1.2, -0.5, -0.8),
                        (-0.04, 0.8, 0.13),
                        (0., 1.5, -0.8),
                        (0., 2.5, 0.13),
                        (0.04, -0.2, -0.8),
                        (1.2, 0.8, -0.8),
                        (1.2, 2.5, 0.13),
                    ] {
                        for rate in [-0.04, 0.04] {
                            let voltage = [
                                germ(sign * drain + 0.2, sign * rate)?,
                                germ(sign * gate + 0.2, sign * 0.08)?,
                                germ(0.2, 0.)?,
                                germ(sign * body + 0.2, -sign * 0.03)?,
                            ];
                            let mut trace = GuardTrace::default();
                            let terminal = instance
                                .terminal_taylor(&voltage, &mut GuardRecorder::new(&mut trace))?;
                            let storage = terminal.storage.ok_or("missing Taylor storage")?;
                            let context = format!(
                                "{polarity:?} capmod={capmod} xpart={xpart} vds={drain} vgs={gate} vbs={body} rate={rate}"
                            );
                            for row in 0..4 {
                                check_chain(
                                    storage.charge[row],
                                    storage.capacitance[row],
                                    voltage,
                                    &format!("charge row={row} {context}"),
                                );
                            }
                            for n in 0..=12 {
                                let charges = storage.charge.map(|q| q.coefficient(n));
                                let tolerance = 128.
                                    * f64::EPSILON
                                    * charges.iter().map(|q| q.abs()).sum::<f64>();
                                assert!(
                                    charges.iter().sum::<f64>().abs() <= tolerance,
                                    "{context}: KCL degree={n}"
                                );
                                for row in 0..4 {
                                    for entries in [
                                        storage.capacitance[row].map(|c| c.coefficient(n)),
                                        storage
                                            .capacitance
                                            .each_ref()
                                            .map(|r| r[row].coefficient(n)),
                                    ] {
                                        let tolerance = 128.
                                            * f64::EPSILON
                                            * entries.iter().map(|v| v.abs()).sum::<f64>();
                                        assert!(
                                            entries.iter().sum::<f64>().abs() <= tolerance,
                                            "{context}: capacitance KCL degree={n} row={row}"
                                        );
                                    }
                                }
                            }
                            let mut time = 0.001;
                            let (point, time) = loop {
                                let mut point_trace = GuardTrace::default();
                                let point = instance.terminal_law(
                                    voltage.map(|v| sample(v, time)),
                                    &mut GuardRecorder::new(&mut point_trace),
                                )?;
                                if trace
                                    .records()
                                    .iter()
                                    .map(|g| (g.site, g.selected))
                                    .eq(point_trace.records().iter().map(|g| (g.site, g.selected)))
                                {
                                    break (point.storage.ok_or("missing scalar storage")?, time);
                                }
                                time *= 0.5;
                                assert!(
                                    time > 1e-13,
                                    "{context}: no representable same-branch sample"
                                );
                            };
                            let charge_scale = point.charge.iter().map(|q| q.abs()).sum::<f64>();
                            for (actual, expected) in storage.charge.into_iter().zip(point.charge) {
                                let actual = sample(actual, time);
                                let tolerance = 2e-8_f64.mul_add(
                                    actual.abs().max(expected.abs()),
                                    128. * f64::EPSILON * charge_scale,
                                );
                                assert!(
                                    (actual - expected).abs() <= tolerance,
                                    "{context}: sampled charge {actual:.17e} != {expected:.17e}"
                                );
                            }
                        }
                    }
                }
            }
        }
        // Every instance selector is independently bound, not taken from the model alone.
        let source = BoundParameters::bind(
            ModelVariant::Bsim3V1,
            ParameterScope::Model,
            [("nqsmod", Integer(1))],
        )?;
        let defaults = ModelDefaults::prepare(&source, MosPolarity::Nmos, 300.15, "3.1")?;
        let mut setup = ModelSetup::new(defaults, 300.15)?;
        let qs = setup.prepare_instance(&BoundParameters::bind(
            ModelVariant::Bsim3V1,
            ParameterScope::Instance,
            [("nqsmod", Integer(0))],
        )?)?;
        let nqs = setup.prepare_instance(&BoundParameters::bind(
            ModelVariant::Bsim3V1,
            ParameterScope::Instance,
            [],
        )?)?;
        assert!(qs.terminal_point([0.1, 1., 0., 0.]).is_ok());
        assert!(nqs.terminal_point([0.1, 1., 0., 0.]).is_err());
        Ok(())
    }

    #[test]
    fn full_order_nqs_augmented_physical_chain_and_ac()
    -> std::result::Result<(), Box<dyn std::error::Error>> {
        use ParameterValue::{Integer, Real};
        for capmod in [1, 2] {
            for xpart in [0., 0.5, 1.] {
                for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
                    let source = BoundParameters::bind(
                        ModelVariant::Bsim3V1,
                        ParameterScope::Model,
                        [
                            ("capmod", Integer(capmod)),
                            ("xpart", Real(xpart)),
                            ("nqsmod", Integer(1)),
                            ("k1", Real(0.5)),
                            ("k2", Real(-0.02)),
                            ("elm", Real(4.)),
                            ("cgso", Real(1e-10)),
                            ("cgdo", Real(2e-10)),
                            ("cgsl", Real(3e-10)),
                            ("cgdl", Real(4e-10)),
                            ("ckappa", Real(0.6)),
                            ("cgbo", Real(1e-10)),
                        ],
                    )?;
                    let defaults = ModelDefaults::prepare(&source, polarity, 300.15, "3.1")?;
                    let mut setup = ModelSetup::new(defaults, 345.15)?;
                    let occurrence = BoundParameters::bind(
                        ModelVariant::Bsim3V1,
                        ParameterScope::Instance,
                        [
                            ("l", Real(0.7e-6)),
                            ("w", Real(2e-6)),
                            ("m", Real(3.)),
                            ("ad", Real(2e-12)),
                            ("as", Real(3e-12)),
                            ("pd", Real(5e-6)),
                            ("ps", Real(6e-6)),
                        ],
                    )?;
                    let instance = setup.prepare_instance(&occurrence)?;
                    let sign = instance.sign();
                    for (drain, gate, body) in [
                        (-1.2, 1.8, -0.8),
                        (-0.04, 0.8, 0.13),
                        (0., 1.5, -0.8),
                        (0.04, -0.2, -0.8),
                        (1.2, 2.5, 0.13),
                    ] {
                        for rate in [-0.04, 0.04] {
                            let voltage = [
                                germ(sign * drain + 0.2, sign * rate)?,
                                germ(sign * gate + 0.2, sign * 0.08)?,
                                germ(0.2, 0.)?,
                                germ(sign * body + 0.2, -sign * 0.03)?,
                            ];
                            let deficit = germ(sign * 1e-6, sign * rate * 1e-6)?;
                            let coords = [voltage[0], voltage[1], voltage[2], voltage[3], deficit];
                            let mut trace = GuardTrace::default();
                            let point = instance.nqs_taylor(
                                &voltage,
                                &deficit,
                                &mut GuardRecorder::new(&mut trace),
                            )?;
                            let context = format!(
                                "{polarity:?} capmod={capmod} xpart={xpart} vds={drain} vgs={gate} vbs={body} rate={rate}"
                            );
                            for row in 0..5 {
                                check_chain(
                                    point.current[row],
                                    point.conductance[row],
                                    coords,
                                    &format!("NQS F row={row} {context}"),
                                );
                                check_chain(
                                    point.charge[row],
                                    point.capacitance[row],
                                    coords,
                                    &format!("NQS Q row={row} {context}"),
                                );
                            }
                            for n in 0..=12 {
                                for values in [&point.current[..4], &point.charge[..4]] {
                                    let sum = values.iter().map(|q| q.coefficient(n)).sum::<f64>();
                                    let scale =
                                        values.iter().map(|q| q.coefficient(n).abs()).sum::<f64>();
                                    assert!(
                                        sum.abs() <= 128. * f64::EPSILON * scale,
                                        "{context}: NQS terminal KCL degree={n}"
                                    );
                                }
                            }
                            let mut time = 0.001;
                            let (scalar, time) =
                                loop {
                                    let mut scalar_trace = GuardTrace::default();
                                    let scalar = instance.nqs_law(
                                        voltage.map(|v| sample(v, time)),
                                        sample(deficit, time),
                                        &mut GuardRecorder::new(&mut scalar_trace),
                                    )?;
                                    if trace.records().iter().map(|g| (g.site, g.selected)).eq(
                                        scalar_trace.records().iter().map(|g| (g.site, g.selected)),
                                    ) {
                                        break (scalar, time);
                                    }
                                    time *= 0.5;
                                    assert!(time > 1e-13, "{context}: no representable NQS sample");
                                };
                            for (series, expected) in [
                                (&point.current, &scalar.current),
                                (&point.charge, &scalar.charge),
                            ] {
                                let scale = expected.iter().map(|v| v.abs()).sum::<f64>();
                                for (actual, expected) in series.iter().zip(expected) {
                                    let actual = sample(*actual, time);
                                    let tolerance = 2e-8_f64.mul_add(
                                        actual.abs().max(expected.abs()),
                                        128. * f64::EPSILON * scale,
                                    );
                                    assert!(
                                        (actual - expected).abs() <= tolerance,
                                        "{context}: NQS reconstruction {actual:.17e} != {expected:.17e}"
                                    );
                                }
                            }
                        }
                        // Compare the analytical four-terminal frequency law
                        // against the independent complex augmented Schur complement.
                        let context = format!(
                            "{polarity:?} capmod={capmod} xpart={xpart} vds={drain} vgs={gate} vbs={body}"
                        );
                        let voltage = [sign * drain, sign * gate, 0., sign * body];
                        let point = instance.nqs_point(voltage, 0.)?;
                        let rr = point.conductance[4][4];
                        let rate = rr / point.capacitance[4][4];
                        for omega in [0., rate * 1e-3, rate, rate * 1e3] {
                            let ac = instance.ac_admittance(voltage, omega)?;
                            let ri = omega * point.capacitance[4][4];
                            let norm = rr.mul_add(rr, ri * ri);
                            for i in 0..4 {
                                for j in 0..4 {
                                    let product =
                                        point.conductance[i][4] * omega * point.capacitance[4][j];
                                    let re = point.conductance[i][j] - product * ri / norm;
                                    let im = omega
                                        .mul_add(point.capacitance[i][j], -product * rr / norm);
                                    for (actual, expected, scale) in [
                                        (
                                            ac.real[i][j],
                                            re,
                                            point.conductance[i][j].abs()
                                                + (product * ri / norm).abs(),
                                        ),
                                        (
                                            ac.imaginary[i][j],
                                            im,
                                            (omega * point.capacitance[i][j]).abs()
                                                + (product * rr / norm).abs(),
                                        ),
                                    ] {
                                        let tolerance = 2e-13_f64.mul_add(
                                            actual.abs().max(expected.abs()),
                                            128. * f64::EPSILON * scale,
                                        );
                                        assert!(
                                            (actual - expected).abs() <= tolerance,
                                            "{context}: AC Schur {actual:.17e} != {expected:.17e}"
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
}
