//! Exact BSIM4 native instance input and setup, before electrical topology.

mod catalog;

use std::collections::{BTreeMap, BTreeSet};

use crate::{
    Bsim4BinnedModel, Bsim4DiffusionOverrides, Bsim4ModelDefaults, Bsim4Revision,
    Bsim4SelectorReset, ModelError, ParameterType, ParameterValue,
};

type Result<T> = std::result::Result<T, ModelError>;

struct Input(&'static str, &'static str, ParameterType, u8, bool, u8);

const INITIAL_CONDITIONS: [&str; 3] = ["icvds", "icvgs", "icvbs"];
const INHERITED: [&str; 8] = [
    "rbdb", "rbsb", "rbpb", "rbps", "rbpd", "xgw", "ngcon", "geomod",
];
const SELECTORS: [(&str, i32); 5] = [
    ("rbodymod", 2),
    ("rgatemod", 3),
    ("rgeomod", 1),
    ("trnqsmod", 1),
    ("acnqsmod", 1),
];

impl Bsim4Revision {
    fn instance_input(self, name: &str) -> Option<&'static Input> {
        catalog::INPUTS
            .iter()
            .find(|row| row.5 & self.mask() != 0 && row.0.eq_ignore_ascii_case(name))
    }

    /// The exact native instance source parameter type.
    #[must_use = "the exact instance schema determines the accepted value type"]
    pub fn instance_parameter_type(self, name: &str) -> Option<ParameterType> {
        Some(self.instance_input(name)?.2)
    }

    /// Canonical source assignment identity, including native aliases.
    #[must_use = "aliases must bind the same numeric candidate slot"]
    pub fn canonical_instance_parameter(self, name: &str) -> Option<&'static str> {
        Some(self.instance_input(name)?.1)
    }

    /// Native instance keywords, excluding output-only measurements.
    pub fn instance_parameters(self) -> impl Iterator<Item = (&'static str, ParameterType)> {
        catalog::INPUTS
            .iter()
            .filter_map(move |row| (row.5 & self.mask() != 0).then_some((row.0, row.2)))
    }
}

/// Native instance setup, retaining omission versus explicit zero.
///
/// Holds a reference to the model that provided inherited defaults. Source
/// geometry scaling is performed once at input, not at every preparation.
#[derive(Clone, Debug)]
pub struct Bsim4InstanceDefaults<'a> {
    model: &'a Bsim4ModelDefaults,
    values: BTreeMap<&'static str, f64>,
    given: BTreeSet<&'static str>,
    resets: Vec<Bsim4SelectorReset>,
}

impl<'a> Bsim4InstanceDefaults<'a> {
    /// The original model that supplied the instance's inherited defaults.
    #[must_use = "the bound instance retains its original model"]
    pub const fn model(&self) -> &'a Bsim4ModelDefaults {
        self.model
    }

    /// Apply ordered native inputs and model-dependent instance defaults.
    ///
    /// The native SCALE argument is not an HSPICE source policy. If the
    /// caller already resolved physical SI dimensions, use SCALE = 1.
    ///
    /// # Errors
    /// Wrong parameter type, unknown keyword, invalid scale, nonfinite
    /// numeric input, or initial condition vector outside length 1–3.
    pub fn prepare<'b>(
        model: &'a Bsim4ModelDefaults,
        inputs: impl IntoIterator<Item = (&'b str, ParameterValue)>,
        scale: f64,
    ) -> Result<Self> {
        if !scale.is_finite() || scale <= 0. {
            return Err(ModelError::InvalidPhysicalParameter("SCALE"));
        }
        let mut instance = Self {
            model,
            values: catalog::INPUTS
                .iter()
                .filter(|row| row.5 & model.revision().mask() != 0 && row.1 != "ic")
                .map(|row| (row.1, 0.))
                .chain(INITIAL_CONDITIONS.map(|key| (key, 0.)))
                .collect(),
            given: BTreeSet::new(),
            resets: Vec::new(),
        };
        for (name, value) in inputs {
            instance.assign(name, value, scale)?;
        }
        instance.setup()?;
        Ok(instance)
    }

    fn assign(&mut self, name: &str, value: ParameterValue, scale: f64) -> Result<()> {
        let input = self
            .model
            .revision()
            .instance_input(name)
            .ok_or_else(|| ModelError::UnknownParameter(name.to_owned()))?;
        if value.kind() != input.2 {
            return Err(ModelError::WrongType {
                name: name.to_owned(),
                expected: input.2,
            });
        }
        if !value.finite() {
            return Err(ModelError::NonFinite(name.to_owned()));
        }
        let mut numeric = match value {
            ParameterValue::Real(value) => value,
            ParameterValue::Integer(value) => f64::from(value),
            ParameterValue::Flag(value) => f64::from(u8::from(value)),
            ParameterValue::RealVector(values) => {
                if !(1..=3).contains(&values.len()) {
                    return Err(ModelError::InvalidInitialConditions(values.len()));
                }
                for (key, value) in INITIAL_CONDITIONS.into_iter().zip(values) {
                    self.values.insert(key, value);
                    self.given.insert(key);
                }
                return Ok(());
            }
            ParameterValue::Text(_) => return Err(ModelError::WrongModelScope),
        };
        for _ in 0..input.3 {
            numeric *= scale;
        }
        if !numeric.is_finite() {
            return Err(ModelError::NonFinite(name.to_owned()));
        }
        self.values.insert(input.1, numeric);
        if input.4 {
            self.given.insert(input.1);
        }
        Ok(())
    }

    fn default(&mut self, key: &'static str, value: f64) {
        if !self.given.contains(key) {
            self.values.insert(key, value);
        }
    }

    fn setup(&mut self) -> Result<()> {
        for key in ["l", "w"] {
            self.default(key, 5e-6);
        }
        for key in ["m", "nf", "nrd", "nrs", "mulu0"] {
            self.default(key, 1.);
        }
        self.default("sd", 2. * self.model.required("dmcg")?);
        for key in INHERITED {
            self.default(key, self.model.required(key)?);
        }
        for (key, max) in SELECTORS {
            let model_value = self.model.required(key)?;
            if self.given.contains(key) {
                let supplied = self.required(key)?;
                if !(0. ..=f64::from(max)).contains(&supplied) {
                    self.values.insert(key, model_value);
                    self.resets.push(Bsim4SelectorReset {
                        field: key,
                        supplied,
                        replacement: model_value,
                    });
                }
            } else {
                self.default(key, model_value);
            }
        }
        Ok(())
    }

    fn canonical(&self, name: &str) -> Option<&'static str> {
        if let Some(key) = INITIAL_CONDITIONS
            .into_iter()
            .find(|key| key.eq_ignore_ascii_case(name))
        {
            return Some(key);
        }
        let key = self.model.revision().instance_input(name)?.1;
        (key != "ic").then_some(key)
    }

    /// Numeric instance value in physical units, after setup.
    #[must_use = "resolved coefficients determine physical preparation"]
    pub fn get(&self, name: &str) -> Option<f64> {
        self.values.get(self.canonical(name)?).copied()
    }

    /// Native given bit (OFF has no native given bit).
    #[must_use = "source provenance controls native default precedence"]
    pub fn is_given(&self, name: &str) -> Option<bool> {
        Some(self.given.contains(self.canonical(name)?))
    }

    pub(crate) fn required(&self, name: &'static str) -> Result<f64> {
        self.get(name)
            .ok_or(ModelError::InvalidPhysicalParameter(name))
    }

    #[must_use = "selector resets describe the effective physical model"]
    pub fn resets(&self) -> &[Bsim4SelectorReset] {
        &self.resets
    }

    /// Explicit IC voltages in VDS, VGS, VBS order; omitted entries remain
    /// absent so the circuit can supply its normal initial conditions.
    #[must_use = "explicit startup constraints must retain their given status"]
    pub fn initial_conditions(&self) -> [Option<f64>; 3] {
        INITIAL_CONDITIONS.map(|key| self.given.contains(key).then(|| self.values[key]))
    }

    /// Explicit drain/source diffusion geometry overrides, in SI.
    ///
    /// A native default NRS/NRD of one does not mean that one square was
    /// supplied. The topology preparation still needs the given bit.
    #[must_use = "explicit geometry controls physical diffusion preparation"]
    pub fn diffusion_overrides(&self) -> [Bsim4DiffusionOverrides; 2] {
        [["ad", "pd", "nrd"], ["as", "ps", "nrs"]].map(|[a, p, r]| {
            let given = |key| self.given.contains(key).then(|| self.values[key]);
            Bsim4DiffusionOverrides {
                area_m2: given(a),
                perimeter_m: given(p),
                squares: given(r),
            }
        })
    }

    /// Bind the native instance's size to its original model.
    ///
    /// # Errors
    /// Nonpositive effective dimensions or invalid parallel multiplier.
    pub fn bin(&self) -> Result<Bsim4BinnedModel> {
        if self.required("m")? <= 0. {
            return Err(ModelError::InvalidPhysicalParameter("M"));
        }
        self.model.bin(
            self.required("l")?,
            self.required("w")?,
            self.required("nf")?,
        )
    }
}
