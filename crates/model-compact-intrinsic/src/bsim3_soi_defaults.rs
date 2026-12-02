//! Model-card setup for the distinct BSIM3SOI level 55/56/57 implementations.
//! Reference: ngspice 47, `bsim3soi_fd/dd/pd` setup and model setters.
//! Copyright 1990, 1999 Regents of the University of California; see package LICENSE.
mod extrinsic_charge;
mod geometry;
mod rules;
mod temperature;
mod topology;
pub use extrinsic_charge::Bsim3SoiChargePoint;
pub use geometry::{
    Bsim3SoiDimensions, Bsim3SoiGeometry, Bsim3SoiOccurrenceGeometry, Bsim3SoiPdDimensions,
    prepare_bsim3_soi_geometry,
};
pub use temperature::{
    Bsim3SoiDiffusionCharge, Bsim3SoiElectrostatics, Bsim3SoiFdFilm, Bsim3SoiGatePoint,
    Bsim3SoiJunction, Bsim3SoiLeakagePoint, Bsim3SoiLocalDensities, Bsim3SoiLocalTransport,
    Bsim3SoiMaterial, Bsim3SoiPdCoefficients, Bsim3SoiPreparedOccurrence, Bsim3SoiSurfaceState,
    Bsim3SoiThermalPoint, Bsim3SoiTransport, prepare_bsim3_soi_occurrence,
};
pub use topology::{Bsim3SoiBodyMode, Bsim3SoiInternalNode, Bsim3SoiNode, Bsim3SoiTopology};

use crate::{
    BoundParameters, ModelError, ModelVariant, MosPolarity, ParameterScope, ParameterValue,
};

const OXIDE_PERMITTIVITY: f64 = 3.453_133e-11;
// The native setup uses a rounded decimal value rather than full precision pi.
const SOURCE_PI: f64 = 3_141_592_654.0 / 1e9;

/// Model-card defaults and given bits, before geometry and temperature binning.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedBsim3SoiModel {
    parameters: BoundParameters,
    given: Box<[bool]>,
    polarity: MosPolarity,
    diffusion_temperature_exponent: f64,
}

impl PreparedBsim3SoiModel {
    /// Prepared registered model-card slots; `TNOM` is in kelvin.
    #[must_use = "prepared coefficients supply later occurrence preparation"]
    pub const fn parameters(&self) -> &BoundParameters {
        &self.parameters
    }

    /// Original model-card presence, including aliases, before defaults.
    #[must_use = "given bits select physical setup branches"]
    pub fn explicitly_given(&self, slot: u16) -> bool {
        self.given.get(usize::from(slot)).copied().unwrap_or(false)
    }

    /// Resolved MOSFET polarity.
    #[must_use = "polarity selects the constitutive law"]
    pub const fn polarity(&self) -> MosPolarity {
        self.polarity
    }

    /// Internal diffusion-current temperature exponent. FD/DD expose `XDIF`
    /// as an alias of `XBJT`, while their actual diffusion exponent remains 2.
    #[must_use = "the diffusion exponent is distinct from the bipolar exponent"]
    pub const fn diffusion_temperature_exponent(&self) -> f64 {
        self.diffusion_temperature_exponent
    }
}

struct Setup<'a> {
    source: &'a BoundParameters,
    prepared: BoundParameters,
}

impl Setup<'_> {
    fn slot(&self, name: &str) -> Result<u16, ModelError> {
        let specs = self.source.variant().parameters(ParameterScope::Model);
        specs
            .binary_search_by_key(&name, |spec| spec.name)
            .map(|index| specs[index].slot)
            .map_err(|_| ModelError::UnknownParameter(name.to_owned()))
    }

    fn get(&self, name: &str) -> Result<Option<&ParameterValue>, ModelError> {
        Ok(self.prepared.get_slot(self.slot(name)?))
    }

    fn real(&self, name: &str) -> Result<f64, ModelError> {
        match self.get(name)? {
            Some(ParameterValue::Real(value)) => Ok(*value),
            _ => Err(ModelError::MissingDefaultDependency(self.slot(name)?)),
        }
    }

    fn given(&self, name: &str) -> Result<bool, ModelError> {
        Ok(self.source.get_slot(self.slot(name)?).is_some())
    }

    fn default(&mut self, name: &str, value: ParameterValue) -> Result<(), ModelError> {
        let slot = self.slot(name)?;
        let dst = &mut self.prepared.values[usize::from(slot)];
        if dst.is_none() {
            if !value.finite() {
                return Err(ModelError::NonFinite(name.to_owned()));
            }
            *dst = Some(value);
        }
        Ok(())
    }

    fn constants(
        &mut self,
        real: &[(&str, f64)],
        integer: &[(&str, i32)],
    ) -> Result<(), ModelError> {
        for &(name, value) in real {
            self.default(name, ParameterValue::Real(value))?;
        }
        for &(name, value) in integer {
            self.default(name, ParameterValue::Integer(value))?;
        }
        Ok(())
    }

    fn normalize_given(&mut self, nominal_temperature: f64) -> Result<(), ModelError> {
        let tnom = self.slot("tnom")?;
        let temperature = if self.given("tnom")? {
            self.real("tnom")? + 273.15
        } else {
            nominal_temperature
        };
        if !temperature.is_finite() || temperature <= 0.0 {
            return Err(ModelError::InvalidNominalTemperature);
        }
        self.prepared.values[usize::from(tnom)] = Some(ParameterValue::Real(temperature));
        for (name, threshold) in [("nch", 1e20), ("ngate", 1e23)] {
            let slot = self.slot(name)?;
            if let Some(ParameterValue::Real(value)) = &mut self.prepared.values[usize::from(slot)]
                && *value > threshold
            {
                *value *= 1e-6;
            }
        }
        Ok(())
    }

    #[expect(
        clippy::imprecise_flops,
        reason = "Native setup uses a rounded log argument; preserve reference arithmetic"
    )]
    #[expect(
        clippy::suboptimal_flops,
        reason = "Native setup uses separately rounded overlap products; preserve cancellation boundaries"
    )]
    fn dependent(&mut self, polarity: MosPolarity, pd: bool) -> Result<f64, ModelError> {
        let nmos = polarity == MosPolarity::Nmos;
        let mobility_three = matches!(self.get("mobmod")?, Some(ParameterValue::Integer(3)));
        for (name, value) in [
            ("vth0", if nmos { 0.7 } else { -0.7 }),
            ("u0", if nmos { 0.067 } else { 0.025 }),
            ("uc", if mobility_three { -0.0465 } else { -0.0465e-9 }),
            ("uc1", if mobility_three { -0.056 } else { -0.056e-9 }),
            ("noia", if nmos { 1e20 } else { 9.9e18 }),
            ("noib", if nmos { 5e4 } else { 2.4e3 }),
            ("noic", if nmos { -1.4e-12 } else { 1.4e-12 }),
        ] {
            self.default(name, ParameterValue::Real(value))?;
        }
        for (target, source) in [
            ("dsub", "drout"),
            ("xj", "tsi"),
            ("dwc", "wint"),
            ("dlc", "lint"),
        ] {
            self.default(target, ParameterValue::Real(self.real(source)?))?;
        }
        if pd {
            self.default("xdif", ParameterValue::Real(self.real("xbjt")?))?;
            self.default("toxqm", ParameterValue::Real(self.real("tox")?))?;
        }
        let tox = self.real("tox")?;
        if tox <= 0.0 {
            return Err(ModelError::InvalidPhysicalParameter("tox"));
        }
        self.default(
            "cf",
            ParameterValue::Real(2.0 * OXIDE_PERMITTIVITY / SOURCE_PI * (1.0 + 0.4e-6 / tox).ln()),
        )?;
        let cox = OXIDE_PERMITTIVITY / tox;
        let dlc = self.real("dlc")?;
        let explicit_overlap = self.given("dlc")? && dlc > 0.0;
        for (target, edge) in [("cgdo", "cgdl"), ("cgso", "cgsl")] {
            let value = if explicit_overlap {
                dlc * cox - self.real(edge)?
            } else {
                0.6 * self.real("xj")? * cox
            };
            self.default(target, ParameterValue::Real(value))?;
        }
        if pd { self.real("xdif") } else { Ok(2.0) }
    }
}

/// Apply the registered model-card defaults for the exact FD, DD or PD variant.
///
/// No instance size, temperature-dependent physical laws or terminal equations
/// are evaluated here. Parameters defaulted only in later stages remain absent.
///
/// # Errors
/// Rejects a wrong family/scope, conflicting polarity flags, invalid temperature,
/// invalid oxide thickness, unsupported `DDMOD`, nonfinite derived coefficients,
/// and missing dependencies.
pub fn prepare_bsim3_soi_model(
    source: &BoundParameters,
    nominal_temperature_kelvin: f64,
) -> Result<PreparedBsim3SoiModel, ModelError> {
    if source.scope() != ParameterScope::Model
        || !matches!(
            source.variant(),
            ModelVariant::Bsim3SoiFd | ModelVariant::Bsim3SoiDd | ModelVariant::Bsim3SoiPd
        )
    {
        return Err(ModelError::WrongModelScope);
    }
    if !nominal_temperature_kelvin.is_finite() || nominal_temperature_kelvin <= 0.0 {
        return Err(ModelError::InvalidNominalTemperature);
    }
    let mut setup = Setup {
        source,
        prepared: source.clone(),
    };
    let nmos = matches!(setup.get("nmos")?, Some(ParameterValue::Flag(true)));
    let pmos = matches!(setup.get("pmos")?, Some(ParameterValue::Flag(true)));
    if nmos && pmos {
        return Err(ModelError::ConflictingPolarity);
    }
    let polarity = if pmos {
        MosPolarity::Pmos
    } else {
        MosPolarity::Nmos
    };
    setup.normalize_given(nominal_temperature_kelvin)?;
    setup.constants(rules::COMMON_REAL, rules::COMMON_INTEGER)?;
    let pd = source.variant() == ModelVariant::Bsim3SoiPd;
    if pd {
        // The PD parameter table advertises DDMOD, but the native model
        // setter has no such case and rejects it. Do not silently admit it.
        if setup.given("ddmod")? {
            return Err(ModelError::InvalidPhysicalParameter("ddmod"));
        }
        setup.constants(rules::PD_REAL, rules::PD_INTEGER)?;
    } else {
        setup.constants(rules::FD_DD_REAL, &[])?;
    }
    let diffusion_temperature_exponent = setup.dependent(polarity, pd)?;
    Ok(PreparedBsim3SoiModel {
        parameters: setup.prepared,
        given: source.values.iter().map(Option::is_some).collect(),
        polarity,
        diffusion_temperature_exponent,
    })
}
