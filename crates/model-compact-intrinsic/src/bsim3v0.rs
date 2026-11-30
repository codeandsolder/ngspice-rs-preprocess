//! BSIM3 3.0 model-card setup from the Berkeley b3v0mpar.c/b3v0set.c.
//! Copyright 1990 Regents of the University of California; Min-Chie Jeng,
//! Mansun Chan. See the package license.
//!
//! This stage deliberately precedes size binning, temperature-dependent
//! channel preparation and evaluation. It does not expose a solver kernel.

mod size;
mod size_data;

pub use crate::bsim3_common::noise::NoiseDensities;
pub use crate::bsim3_common::nqs::{AcAdmittance, NQS_STATE_SCALE, NqsPoint};
pub use crate::bsim3_common::terminal::{TerminalPoint, TerminalStorage};

pub use size::{
    Bsim3V0Bias, Bsim3V0BodyWarning, Bsim3V0ChannelPoint, Bsim3V0ChargePoint, Bsim3V0Diffusion,
    Bsim3V0Geometry, Bsim3V0InstanceSetup, Bsim3V0Junctions, Bsim3V0TerminalSample,
    size_dependent_names,
};

use crate::{
    BoundParameters, ModelError, ModelVariant, MosPolarity, ParameterScope, ParameterType,
    ParameterValue,
};

const VARIANT: ModelVariant = ModelVariant::Bsim3V0;
const EPS_OXIDE: f64 = 3.453_133e-11;
// The original setup uses 3.141592654 rather than mathematical pi.
const SETUP_PI: f64 = f64::from_bits(0x4009_21fb_5452_4550);

/// Immutable model-card values after the native setters and setup defaults.
#[derive(Clone, Debug, PartialEq)]
pub struct Bsim3V0ModelSetup {
    source: BoundParameters,
    given: Box<[bool]>,
    values: BoundParameters,
    polarity: MosPolarity,
    oxide_capacitance: f64,
}

fn literal_default(name: &str) -> f64 {
    match name {
        "tox" => 150e-10,
        "cdsc" => 2.4e-4,
        "xj" => 0.15e-6,
        "vsat" => 8e4,
        "at" => 3.3e4,
        "nfactor" | "a0" | "a2" | "wr" | "lln" | "lwn" | "lmax" | "wln" | "wwn" | "wmax" | "pb"
        | "pbsw" | "ef" | "af" => 1.,
        "keta" => -0.047,
        "nsub" => 6e16,
        "nch" => 1.7e17,
        "vbm" => -5.,
        "xt" => 1.55e-7,
        "kt1" => -0.11,
        "kt2" => 0.022,
        "k3" => 80.,
        "w0" => 2.5e-6,
        "nlx" => 1.74e-7,
        "dvt0" => 2.2,
        "dvt1" => 0.53,
        "dvt2" | "dvt2w" => -0.032,
        "dvt1w" => 5.3e6,
        "drout" => 0.56,
        "ua" => 2.25e-9,
        "ua1" => 4.31e-9,
        "ub" => 5.87e-19,
        "ub1" => -7.61e-18,
        "ute" => -1.5,
        "voff" => -0.08,
        "delta" => 0.01,
        "eta0" => 0.08,
        "etab" => -0.07,
        "pclm" => 1.3,
        "pdiblc1" => 0.39,
        "pdiblc2" => 0.0086,
        "pscbe1" => 4.24e8,
        "pscbe2" => 1e-5,
        "beta0" => 30.,
        "elm" => 5.,
        "ckappa" | "cle" => 0.6,
        "clc" => 0.1e-6,
        "cj" => 5e-4,
        "cjsw" => 5e-10,
        "js" => 1e-4,
        "mj" => 0.5,
        "mjsw" => 0.33,
        "em" => 4.1e7,
        // All remaining real slots are zero-initialized in the native model.
        // Dependent defaults are applied separately below.
        _ => 0.,
    }
}

fn setter_real(name: &str, value: f64) -> f64 {
    match name {
        "nch" | "lnch" | "wnch" | "pnch" if value > 1e20 => value * 1e-6,
        "ngate" | "lngate" | "wngate" | "pngate" if value > 1e23 => value * 1e-6,
        "u0" | "lu0" | "wu0" | "pu0" if value > 1. => value * 1e-4,
        "tnom" => value + 273.15,
        _ => value,
    }
}

fn slot(name: &str) -> Result<u16, ModelError> {
    VARIANT
        .parameter(ParameterScope::Model, name)
        .map(|spec| spec.slot)
        .ok_or_else(|| ModelError::UnknownParameter(name.to_owned()))
}

impl Bsim3V0ModelSetup {
    /// Resolve the ordered model setters for the already-selected v3.0 family.
    /// The caller supplies the model type polarity (before explicit flag setters), and the circuit's
    /// nominal temperature in kelvin. Explicit TNOM is supplied in Celsius.
    ///
    /// # Errors
    /// Unknown parameters, invalid types, invalid nominal temperature,
    /// oxide thickness or non-finite derived defaults.
    pub fn prepare<'a>(
        inputs: impl IntoIterator<Item = (&'a str, ParameterValue)>,
        polarity: MosPolarity,
        nominal_temperature: f64,
    ) -> Result<Self, ModelError> {
        let inputs: Vec<_> = inputs.into_iter().collect();
        let source = BoundParameters::bind(VARIANT, ParameterScope::Model, inputs.iter().cloned())?;
        let mut values = BoundParameters::bind(VARIANT, ParameterScope::Model, [])?;
        let mut given = vec![false; values.values.len()].into_boxed_slice();
        let mut polarity = polarity;
        let pmos = polarity == MosPolarity::Pmos;
        for spec in VARIANT.parameters(ParameterScope::Model) {
            let value = match spec.kind {
                ParameterType::Real => ParameterValue::Real(0.),
                ParameterType::Integer => ParameterValue::Integer(0),
                ParameterType::Flag => ParameterValue::Flag(match spec.name {
                    "nmos" => !pmos,
                    "pmos" => pmos,
                    _ => return Err(ModelError::UnknownParameter(spec.name.to_owned())),
                }),
                _ => return Err(ModelError::WrongModelScope),
            };
            values.values[usize::from(spec.slot)] = Some(value);
        }
        // The three v3.0 length-dependent narrow-width setters have distinct
        // assignment and given-bit destinations in b3v0mpar.c.
        for (name, value) in inputs {
            let name = name.to_ascii_lowercase();
            let (destination, flag) = match name.as_str() {
                "ldvt0w" => ("ldvt0w", "ldvt0"),
                "ldvt1w" => ("ldvt1", "ldvt1w"),
                "ldvt2w" => ("ldvt2", "ldvt2w"),
                other => (other, other),
            };
            let value = match value {
                ParameterValue::Real(value) => ParameterValue::Real(setter_real(&name, value)),
                ParameterValue::Integer(value) => ParameterValue::Integer(value),
                ParameterValue::Flag(value) => {
                    if value {
                        polarity = match name.as_str() {
                            "nmos" => MosPolarity::Nmos,
                            "pmos" => MosPolarity::Pmos,
                            _ => return Err(ModelError::WrongModelScope),
                        };
                    }
                    continue;
                }
                _ => return Err(ModelError::WrongModelScope),
            };
            values.values[usize::from(slot(destination)?)] = Some(value);
            given[usize::from(slot(flag)?)] = true;
        }
        for spec in VARIANT.parameters(ParameterScope::Model) {
            let index = usize::from(spec.slot);
            if given[index] {
                continue;
            }
            match spec.kind {
                ParameterType::Real => {
                    values.values[index] = Some(ParameterValue::Real(literal_default(spec.name)));
                }
                ParameterType::Integer => {
                    values.values[index] =
                        Some(ParameterValue::Integer(i32::from(spec.name != "nqsmod")));
                }
                _ => {}
            }
        }
        // A declared model type and ordered true flags share the native type bit.
        for (name, value) in [
            ("nmos", polarity == MosPolarity::Nmos),
            ("pmos", polarity == MosPolarity::Pmos),
        ] {
            let index = usize::from(slot(name)?);
            values.values[index] = Some(ParameterValue::Flag(value));
            given[index] = true;
        }
        let mut setup = Self {
            source,
            given,
            values,
            polarity,
            oxide_capacitance: 0.,
        };
        setup.apply_defaults(nominal_temperature)?;
        Ok(setup)
    }

    fn real(&self, name: &str) -> Result<f64, ModelError> {
        match self.get_slot(slot(name)?) {
            Some(ParameterValue::Real(value)) => Ok(*value),
            _ => Err(ModelError::WrongModelScope),
        }
    }

    fn integer(&self, name: &str) -> Result<i32, ModelError> {
        match self.get_slot(slot(name)?) {
            Some(ParameterValue::Integer(value)) => Ok(*value),
            _ => Err(ModelError::WrongModelScope),
        }
    }

    fn set_default(&mut self, name: &str, value: f64) -> Result<(), ModelError> {
        let index = slot(name)?;
        if !self.is_given(index) {
            self.values.values[usize::from(index)] = Some(ParameterValue::Real(value));
        }
        Ok(())
    }

    fn apply_defaults(&mut self, nominal_temperature: f64) -> Result<(), ModelError> {
        let pmos = self.polarity == MosPolarity::Pmos;
        let mobility_three = matches!(
            self.get_slot(slot("mobmod")?),
            Some(ParameterValue::Integer(3))
        );
        let tox = self.real("tox")?;
        if tox <= 0. {
            return Err(ModelError::InvalidPhysicalParameter("tox"));
        }
        self.oxide_capacitance = EPS_OXIDE / tox;
        self.set_default("tnom", nominal_temperature)?;
        let temperature = self.real("tnom")?;
        if !temperature.is_finite() || temperature <= 0. {
            return Err(ModelError::InvalidNominalTemperature);
        }
        self.set_default("vth0", if pmos { -0.7 } else { 0.7 })?;
        self.set_default("u0", if pmos { 0.025 } else { 0.067 })?;
        // Setup repeats the base mobility conversion if still above unity.
        let u0 = self.real("u0")?;
        if u0 > 1. {
            self.values.values[usize::from(slot("u0")?)] = Some(ParameterValue::Real(u0 / 1e4));
        }
        self.set_default("uc", if mobility_three { -0.0465 } else { -0.0465e-9 })?;
        self.set_default("uc1", if mobility_three { -0.056 } else { -0.056e-9 })?;
        self.set_default("dsub", self.real("drout")?)?;
        self.set_default("dlc", self.real("lint")?)?;
        self.set_default("dwc", self.real("wint")?)?;
        // Preserve the native operation order, as in the v3.3 setup.
        let fringe_argument = 1. + 0.4e-6 / tox;
        self.set_default("cf", 2. * EPS_OXIDE / SETUP_PI * fringe_argument.ln())?;
        let dlc = self.real("dlc")?;
        for (name, correction) in [("cgso", "cgsl"), ("cgdo", "cgdl")] {
            let overlap = if self.is_given(slot("dlc")?) && dlc > 0. {
                let overlap_capacitance = dlc * self.oxide_capacitance;
                (overlap_capacitance - self.real(correction)?).max(0.)
            } else {
                0.6 * self.real("xj")? * self.oxide_capacitance
            };
            self.set_default(name, overlap)?;
        }
        self.set_default("noia", if pmos { 9.9e18 } else { 1e20 })?;
        self.set_default("noib", if pmos { 2.4e3 } else { 5e4 })?;
        self.set_default("noic", if pmos { 1.4e-12 } else { -1.4e-12 })?;
        if !self.oxide_capacitance.is_finite()
            || self
                .values
                .values
                .iter()
                .flatten()
                .any(|value| !value.finite())
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM3v0 model defaults",
            ));
        }
        Ok(())
    }

    /// The physical polarity selected before setup.
    #[must_use = "polarity controls normalization and defaults"]
    pub const fn polarity(&self) -> MosPolarity {
        self.polarity
    }

    /// Oxide capacitance per unit area (F/m²).
    #[must_use = "oxide capacitance is a prepared physical coefficient"]
    pub const fn oxide_capacitance(&self) -> f64 {
        self.oxide_capacitance
    }

    /// Effective setup value at a v3.0 model catalog slot.
    #[must_use = "the lookup distinguishes a registered slot"]
    pub fn get_slot(&self, slot: u16) -> Option<&ParameterValue> {
        self.values.get_slot(slot)
    }

    /// Native physical given bit, after source-order setter application.
    #[must_use = "given bits affect later native preparation rules"]
    pub fn is_given(&self, slot: u16) -> bool {
        self.given.get(usize::from(slot)).copied().unwrap_or(false)
    }

    /// Original explicitly supplied value before unit conversion and defaulting.
    #[must_use = "given values affect later native preparation rules"]
    pub fn given(&self, slot: u16) -> Option<&ParameterValue> {
        self.source.get_slot(slot)
    }
}
