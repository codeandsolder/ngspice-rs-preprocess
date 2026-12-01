//! Exact-release, model-only Berkeley BSIM4 preparation.
//!
//! The generated catalog contains typed input facts and a shared, immutable
//! setup-rule program from the three pinned releases. No C code or
//! simulator state is needed at runtime. Model defaults run once, before
//! effective dimensions, coefficient binning, or temperature preparation.

mod catalog;

use crate::{
    Bsim4AxisCorrections, Bsim4BinUnit, Bsim4EffectiveSize, Bsim4Revision, Bsim4SizeCoefficient,
    Bsim4SizeModel, Bsim4SizeTerms, ModelError, MosPolarity, ParameterType, ParameterValue,
};

type Result<T> = std::result::Result<T, ModelError>;

struct Field(&'static str, u8);
struct Input(&'static str, u16, InputKind, Conversion, u8);

#[derive(Clone, Copy)]
enum InputKind {
    Real,
    Integer,
    Version,
    Nmos,
    Pmos,
}

impl InputKind {
    const fn parameter_type(self) -> ParameterType {
        match self {
            Self::Real => ParameterType::Real,
            Self::Integer => ParameterType::Integer,
            Self::Version => ParameterType::Text,
            Self::Nmos | Self::Pmos => ParameterType::Flag,
        }
    }
}

#[derive(Clone, Copy)]
enum Conversion {
    None,
    Celsius,
    Doping(f64),
}

#[derive(Clone, Copy)]
enum Predicate {
    Given(u16),
    Equal(u16, i32),
    Not(u16),
    And(u16, u16),
    Or(u16, u16),
}

#[derive(Clone, Copy)]
enum ValueRule {
    Literal(f64),
    Copy(u16),
    Choose(u16, f64, f64),
    Nominal,
    Fringe(u16, u16),
}

#[derive(Clone, Copy)]
enum Rule {
    Set(u16, ValueRule),
    Unless(u16, usize),
    Skip(usize),
}

/// A source-provided integer model selector reset by the reference setup.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4SelectorReset {
    pub field: &'static str,
    pub supplied: f64,
    pub replacement: f64,
}

/// Exact model-only defaults, including given bits and native source aliases.
///
/// Numeric integer selectors are exactly representable in the dense scalar
/// block; their source input types are checked before assignment.
#[derive(Clone, Debug, PartialEq)]
pub struct Bsim4ModelDefaults {
    revision: Bsim4Revision,
    values: Box<[f64]>,
    given: Box<[bool]>,
    version: String,
    resets: Vec<Bsim4SelectorReset>,
}

/// Exact-release size-dependent coefficients before thermal and dependent
/// physical transformations. Every coefficient in the selected native
/// revision's binning stage has a resolved value.
#[derive(Clone, Debug, PartialEq)]
pub struct Bsim4BinnedModel {
    pub size: Bsim4EffectiveSize,
    coefficients: Box<[(&'static str, f64)]>,
}

impl Bsim4BinnedModel {
    #[must_use = "resolved coefficients determine physical preparation"]
    pub fn get(&self, canonical: &str) -> Option<f64> {
        let index = self
            .coefficients
            .binary_search_by_key(&canonical, |(name, _)| *name)
            .ok()?;
        Some(self.coefficients[index].1)
    }

    #[must_use = "the binned values define the prepared channel"]
    pub fn coefficients(&self) -> &[(&'static str, f64)] {
        &self.coefficients
    }
}

impl Bsim4Revision {
    /// Select only an explicitly supported physical release. The source
    /// aliases identify the exact release, not arbitrary version prefixes.
    ///
    /// # Errors
    /// The version is not one of the qualified release identities.
    pub fn select(version: &str) -> Result<Self> {
        match version {
            "4.5" | "4.50" | "4.5.0" => Ok(Self::V450),
            "4.64" | "4.6.4" => Ok(Self::V464),
            "4.7" | "4.70" | "4.7.0" => Ok(Self::V470),
            _ => Err(ModelError::UnknownBsim4Version(version.to_owned())),
        }
    }

    #[must_use = "the source revision identifies the selected physical law"]
    pub const fn version(self) -> &'static str {
        match self {
            Self::V450 => "4.5.0",
            Self::V464 => "4.6.4",
            Self::V470 => "4.7.0",
        }
    }

    const fn program(self) -> &'static [u16] {
        match self {
            Self::V450 => catalog::V5,
            Self::V464 => catalog::V6,
            Self::V470 => catalog::V7,
        }
    }

    fn input(self, name: &str) -> Option<&'static Input> {
        let name = name.to_ascii_lowercase();
        let index = catalog::INPUTS
            .binary_search_by_key(&name.as_str(), |input| input.0)
            .ok()?;
        let spec = &catalog::INPUTS[index];
        (spec.4 & self.mask() != 0).then_some(spec)
    }

    fn field(self, canonical: &str) -> Option<usize> {
        let name = canonical.to_ascii_lowercase();
        let index = catalog::FIELDS
            .binary_search_by_key(&name.as_str(), |field| field.0)
            .ok()?;
        (catalog::FIELDS[index].1 & self.mask() != 0).then_some(index)
    }

    /// Exact native source keyword type (including aliases).
    #[must_use = "the exact model schema determines the accepted value type"]
    pub fn model_parameter_type(self, name: &str) -> Option<ParameterType> {
        Some(self.input(name)?.2.parameter_type())
    }

    /// Source keywords accepted by the selected model parameter table.
    pub fn model_parameters(self) -> impl Iterator<Item = (&'static str, ParameterType)> {
        catalog::INPUTS.iter().filter_map(move |input| {
            (input.4 & self.mask() != 0).then_some((input.0, input.2.parameter_type()))
        })
    }
}

impl Bsim4ModelDefaults {
    /// Apply ordered, typed model assignments and exact native setup rules.
    /// Source-specific unit scaling and occurrence policies are outside this
    /// function. Explicit zero and omission retain distinct given bits.
    ///
    /// # Errors
    /// Unknown or wrong-type source field, mismatched revision, nonfinite
    /// input or nonrepresentable model default.
    pub fn prepare<'a>(
        revision: Bsim4Revision,
        inputs: impl IntoIterator<Item = (&'a str, ParameterValue)>,
        nominal_temperature_k: f64,
    ) -> Result<Self> {
        if !nominal_temperature_k.is_finite() || nominal_temperature_k <= 0. {
            return Err(ModelError::InvalidNominalTemperature);
        }
        let mut model = Self {
            revision,
            values: vec![0.; catalog::FIELDS.len()].into_boxed_slice(),
            given: vec![false; catalog::FIELDS.len()].into_boxed_slice(),
            version: revision.version().to_owned(),
            resets: Vec::new(),
        };
        for (name, value) in inputs {
            model.assign(name, value)?;
        }
        model.setup(nominal_temperature_k)?;
        Ok(model)
    }

    fn assign(&mut self, name: &str, value: ParameterValue) -> Result<()> {
        let spec = self
            .revision
            .input(name)
            .ok_or_else(|| ModelError::UnknownParameter(name.to_owned()))?;
        if value.kind() != spec.2.parameter_type() {
            return Err(ModelError::WrongType {
                name: name.to_owned(),
                expected: spec.2.parameter_type(),
            });
        }
        if !value.finite() {
            return Err(ModelError::NonFinite(name.to_owned()));
        }
        let field = usize::from(spec.1);
        let numeric = match value {
            ParameterValue::Real(value) => match spec.3 {
                Conversion::None => value,
                Conversion::Celsius => value + 273.15,
                Conversion::Doping(threshold) => {
                    if value > threshold {
                        value * 1e-6
                    } else {
                        value
                    }
                }
            },
            ParameterValue::Integer(value) => f64::from(value),
            ParameterValue::Flag(false) => return Ok(()),
            ParameterValue::Flag(true) => {
                if matches!(spec.2, InputKind::Nmos) {
                    1.
                } else {
                    -1.
                }
            }
            ParameterValue::Text(version) => {
                if Bsim4Revision::select(&version)? != self.revision {
                    return Err(ModelError::UnknownBsim4Version(version));
                }
                self.version = version;
                self.given[field] = true;
                return Ok(());
            }
            ParameterValue::RealVector(_) => return Err(ModelError::WrongModelScope),
        };
        if !numeric.is_finite() {
            return Err(ModelError::NonFinite(name.to_owned()));
        }
        self.values[field] = numeric;
        self.given[field] = true;
        Ok(())
    }

    fn predicate(&self, index: u16) -> bool {
        match catalog::PREDICATES[usize::from(index)] {
            Predicate::Given(slot) => self.given[usize::from(slot)],
            Predicate::Equal(slot, expected) => {
                self.values[usize::from(slot)].to_bits() == f64::from(expected).to_bits()
            }
            Predicate::Not(inner) => !self.predicate(inner),
            Predicate::And(left, right) => self.predicate(left) && self.predicate(right),
            Predicate::Or(left, right) => self.predicate(left) || self.predicate(right),
        }
    }

    fn value(&self, rule: ValueRule, nominal: f64) -> f64 {
        match rule {
            ValueRule::Literal(value) => value,
            ValueRule::Copy(slot) => self.values[usize::from(slot)],
            ValueRule::Choose(test, yes, no) => {
                if self.predicate(test) {
                    yes
                } else {
                    no
                }
            }
            ValueRule::Nominal => nominal,
            ValueRule::Fringe(epsrox, toxe) => {
                // Rounded PI is the literal of all three native setup routines.
                const SETUP_PI: f64 = f64::from_bits(0x4009_21fb_5452_4550);
                const EPS0: f64 = 8.85418e-12;
                2. * self.values[usize::from(epsrox)] * EPS0 / SETUP_PI
                    * (0.4e-6 / self.values[usize::from(toxe)]).ln_1p()
            }
        }
    }

    fn setup(&mut self, nominal: f64) -> Result<()> {
        let program = self.revision.program();
        let mut pc = 0;
        while let Some(&opcode) = program.get(pc) {
            pc += 1;
            match catalog::RULES[usize::from(opcode)] {
                Rule::Unless(test, skip) => {
                    if !self.predicate(test) {
                        pc += skip;
                    }
                }
                Rule::Skip(skip) => pc += skip,
                Rule::Set(slot, rule) => {
                    let field = usize::from(slot);
                    let value = self.value(rule, nominal);
                    let name = catalog::FIELDS[field].0;
                    if !value.is_finite() {
                        return Err(ModelError::InvalidPhysicalParameter(name));
                    }
                    if self.given[field]
                        && self.values[field].to_bits() != value.to_bits()
                        && self
                            .revision
                            .input(name)
                            .is_some_and(|input| matches!(input.2, InputKind::Integer))
                    {
                        self.resets.push(Bsim4SelectorReset {
                            field: name,
                            supplied: self.values[field],
                            replacement: value,
                        });
                    }
                    self.values[field] = value;
                }
            }
        }
        if self.required("tnom")? <= 0. {
            return Err(ModelError::InvalidNominalTemperature);
        }
        Ok(())
    }

    #[must_use = "the exact release identifies the physical model"]
    pub const fn revision(&self) -> Bsim4Revision {
        self.revision
    }

    #[must_use = "polarity determines normalized terminal orientation"]
    pub fn polarity(&self) -> MosPolarity {
        if self.values[catalog::TYPE] > 0. {
            MosPolarity::Nmos
        } else {
            MosPolarity::Pmos
        }
    }

    #[must_use = "the source revision identifies the selected physical law"]
    pub fn version(&self) -> &str {
        &self.version
    }

    #[must_use = "selector resets describe the effective physical model"]
    pub fn resets(&self) -> &[Bsim4SelectorReset] {
        &self.resets
    }

    /// Read a canonical native model field, excluding the version string.
    #[must_use = "resolved coefficients determine physical preparation"]
    pub fn get(&self, canonical: &str) -> Option<f64> {
        let slot = self.revision.field(canonical)?;
        (slot != catalog::VERSION).then_some(self.values[slot])
    }

    /// Read the native given bit, including values overwritten by a coupled
    /// source default (e.g. a shared gate leakage coefficient).
    #[must_use = "source provenance controls native default precedence"]
    pub fn is_given(&self, canonical: &str) -> Option<bool> {
        Some(self.given[self.revision.field(canonical)?])
    }

    /// Resolved native value addressed by its accepted source keyword.
    /// The catalog resolves aliases, units and release availability.
    pub(crate) fn source_value(&self, name: &'static str) -> Result<f64> {
        let input = self
            .revision
            .input(name)
            .ok_or(ModelError::InvalidPhysicalParameter(name))?;
        let slot = usize::from(input.1);
        if slot == catalog::VERSION {
            return Err(ModelError::InvalidPhysicalParameter(name));
        }
        Ok(self.values[slot])
    }

    pub(crate) fn required(&self, name: &'static str) -> Result<f64> {
        self.get(name)
            .ok_or(ModelError::InvalidPhysicalParameter(name))
    }

    fn axis(&self, names: [&'static str; 10]) -> Result<Bsim4AxisCorrections> {
        Ok(Bsim4AxisCorrections {
            dc_offset_m: self.required(names[0])?,
            dc_terms: Bsim4SizeTerms {
                length: self.required(names[1])?,
                width: self.required(names[2])?,
                cross: self.required(names[3])?,
            },
            length_exponent: self.required(names[4])?,
            width_exponent: self.required(names[5])?,
            cv_offset_m: Some(self.required(names[6])?),
            cv_terms: [
                Some(self.required(names[7])?),
                Some(self.required(names[8])?),
                Some(self.required(names[9])?),
            ],
        })
    }

    /// Resolved native size laws, after the exact model default rules.
    ///
    /// # Errors
    /// A required physical size field is unavailable.
    pub fn size_model(&self) -> Result<Bsim4SizeModel> {
        Ok(Bsim4SizeModel {
            xl_m: self.required("xl")?,
            xw_m: self.required("xw")?,
            length: self.axis([
                "lint", "ll", "lw", "lwl", "lln", "lwn", "dlc", "llc", "lwc", "lwlc",
            ])?,
            width: self.axis([
                "wint", "wl", "ww", "wwl", "wln", "wwn", "dwc", "wlc", "wwc", "wwlc",
            ])?,
            junction_offset_m: Some(self.required("dwj")?),
        })
    }

    /// Prepare all exact release size-dependent coefficients and dimensions.
    /// This is deliberately not the temperature-dependent channel artifact.
    ///
    /// # Errors
    /// Invalid dimensions or nonrepresentable coefficient expansion.
    pub fn bin(&self, length_m: f64, total_width_m: f64, fingers: f64) -> Result<Bsim4BinnedModel> {
        let size = self
            .size_model()?
            .prepare(length_m, total_width_m, fingers)?;
        let unit = if matches!(self.required("binunit")?, 1.) {
            Bsim4BinUnit::Micrometre
        } else {
            Bsim4BinUnit::Metre
        };
        let coordinates = size.bin_coordinates(unit)?;
        let coefficients = self
            .revision
            .binned_coefficients()
            .map(|name| {
                let term = |prefix| {
                    self.get(&format!("{prefix}{name}"))
                        .ok_or(ModelError::InvalidPhysicalParameter(name))
                };
                let value = coordinates.evaluate(Bsim4SizeCoefficient {
                    base: self.required(name)?,
                    length: term("l")?,
                    width: term("w")?,
                    cross: term("p")?,
                })?;
                Ok((name, value))
            })
            .collect::<Result<Vec<_>>>()?
            .into_boxed_slice();
        Ok(Bsim4BinnedModel { size, coefficients })
    }
}
