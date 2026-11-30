//! Berkeley BSIM3 v3.1 model-only preparation (ngspice `bsim3v1`).
//!
//! This distinct revision shares the typed model fields and common defaults
//! with v3.3, but does not admit v3.3 temperature or constitutive equations.
//! Copyright 1990 Regents of the University of California. See LICENSE.

use crate::{
    BoundParameters, ModelError, ModelVariant, MosPolarity, ParameterScope, ParameterValue,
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
