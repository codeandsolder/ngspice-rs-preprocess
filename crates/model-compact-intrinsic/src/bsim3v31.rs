//! Berkeley BSIM3 v3.1 model-only preparation (ngspice `bsim3v1`).
//!
//! This distinct revision shares the typed model fields and common defaults
//! with v3.3, but does not admit v3.3 temperature or constitutive equations.
//! Copyright 1990 Regents of the University of California. See LICENSE.

mod junction;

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
    values: ModelValues,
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
        let mut values = ModelValues::from_bound(source)?;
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
    adjusted: crate::bsim3v33::setup::AdjustedSize,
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
        let instance = InstanceGeometry {
            length,
            width,
            multiplier,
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
        );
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
    setup::{
        CheckContext, ElectrostaticModel, Electrostatics, ModelChecks, SizeRevision,
        derive_electrostatics,
    },
};

/// Accepted model-level temperature and overlap state. The original model card
/// stays immutable; native PARAMCHK overlap resets persist only after a
/// successful occurrence preparation.
#[derive(Clone, Debug, PartialEq)]
pub struct ModelSetup {
    defaults: ModelDefaults,
    temperature: TemperatureModel,
    checks: ModelChecks,
    junction_model: junction::JunctionModel,
}

/// Fully checked size-dependent physical inputs, before bias evaluation.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedInstance {
    size: SizePreparation,
    electrostatics: Electrostatics,
    /// Corrected drain and source perimeters, independently per occurrence.
    pub perimeters: [f64; 2],
    /// Source, drain and bulk overlaps, respectively, in farads.
    pub overlaps: [f64; 3],
    /// Physical drain and source junction laws, respectively, before multiplicity.
    pub junctions: [PreparedBsim3Junction; 2],
    /// Diagnostics in the native setup/check/threshold order.
    pub warnings: Vec<Diagnostic>,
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
            defaults,
            temperature,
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
