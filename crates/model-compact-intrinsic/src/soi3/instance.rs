//! Occurrence setup in the original STAG setup/temperature phase order.

use super::temperature::{Soi3Temperature, prepare_temperature};
use super::{CELSIUS_ZERO, PreparedSoi3Model, given, positive, real, set_real, slot};
use crate::{
    BoundParameters, ModelError, ModelVariant, ParameterScope, ParameterType, ParameterValue,
};

/// Circuit-wide inputs used by SOI3 occurrence setup.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Soi3CircuitDefaults {
    /// Ambient temperature in kelvin.
    pub temperature_kelvin: f64,
    /// Default MOS drawn length in metres.
    pub length_m: f64,
    /// Default MOS drawn width in metres.
    pub width_m: f64,
}

/// The electrical prime-node topology and unscaled series conductance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Soi3SeriesTerminal {
    /// Whether setup allocates an internal prime node.
    pub prime_node: bool,
    /// Conductance of one device, before multiplication by M, in siemens.
    pub conductance_s: f64,
}

/// One stage of the STAG thermal ladder, per device before M scaling.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Soi3ThermalStage {
    /// Thermal resistance in K/W.
    pub resistance: f64,
    /// Thermal capacitance in J/K.
    pub capacitance: f64,
}

/// Prepared electrical and thermal occurrence, before nonlinear evaluation.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedSoi3Instance {
    parameters: BoundParameters,
    temperature: Soi3Temperature,
    overlap: Soi3OverlapCapacitances,
    effective_length: f64,
    thermal_area: f64,
    thermal: [Soi3ThermalStage; 5],
    drain: Soi3SeriesTerminal,
    source: Soi3SeriesTerminal,
}

/// Gate overlap capacitances in farads, per device before M scaling.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Soi3OverlapCapacitances {
    /// Front gate to source, drain and body, in that order.
    pub front: [f64; 3],
    /// Back gate to source, drain and body, in that order.
    pub back: [f64; 3],
}

impl PreparedSoi3Instance {
    /// Source-resolved overlap capacitances.
    #[must_use = "the overlap coefficients define terminal charge"]
    pub const fn overlap(&self) -> Soi3OverlapCapacitances {
        self.overlap
    }

    /// Temperature-adjusted physical coefficients at ambient.
    #[must_use = "the prepared temperature coefficients define the physical law"]
    pub const fn temperature(&self) -> &Soi3Temperature {
        &self.temperature
    }

    /// Resolved instance slots; RT/CT remain per-device and TEMP is kelvin.
    #[must_use = "the resolved slots define occurrence preparation"]
    pub const fn parameters(&self) -> &BoundParameters {
        &self.parameters
    }

    /// Metallurgical channel length in metres, after the source's LD correction.
    #[must_use = "the effective length determines transport and charge"]
    pub const fn effective_length(&self) -> f64 {
        self.effective_length
    }

    /// Setup-phase thermal area in square metres.
    #[must_use = "the setup area determines thermal geometry"]
    pub const fn thermal_area(&self) -> f64 {
        self.thermal_area
    }

    /// All five thermal input stages, including inactive trailing stages.
    #[must_use = "the thermal stages define the heat-flow network"]
    pub const fn thermal_stages(&self) -> &[Soi3ThermalStage; 5] {
        &self.thermal
    }

    /// Number of active thermal nodes (nonzero resistance prefix). Zero means
    /// the external thermal terminal is constrained by a zero-voltage branch.
    #[must_use = "the active stage count determines equation topology"]
    pub fn thermal_nodes(&self) -> usize {
        self.thermal
            .iter()
            .take_while(|stage| stage.resistance != 0.0)
            .count()
    }

    /// Drain series branch.
    #[must_use = "the drain series branch determines terminal binding"]
    pub const fn drain(&self) -> Soi3SeriesTerminal {
        self.drain
    }

    /// Source series branch.
    #[must_use = "the source series branch determines terminal binding"]
    pub const fn source(&self) -> Soi3SeriesTerminal {
        self.source
    }
}

/// Resolve SOI3's ordered scalar and vector initial-condition setters.
///
/// # Errors
/// Returns an error for an invalid parameter, nonfinite value or IC arity
/// outside one through four (VDS, VGFS, VGBS, VBS).
pub fn bind_soi3_instance<'a>(
    inputs: impl IntoIterator<Item = (&'a str, ParameterValue)>,
) -> Result<BoundParameters, ModelError> {
    let mut expanded = Vec::new();
    for (name, value) in inputs {
        if name.eq_ignore_ascii_case("ic") {
            let ParameterValue::RealVector(values) = value else {
                return Err(ModelError::WrongType {
                    name: name.into(),
                    expected: ParameterType::RealVector,
                });
            };
            if !(1..=4).contains(&values.len()) {
                return Err(ModelError::InvalidInitialConditions(values.len()));
            }
            expanded.extend(
                ["icvds", "icvgfs", "icvgbs", "icvbs"]
                    .into_iter()
                    .zip(values)
                    .map(|(key, value)| (key, ParameterValue::Real(value))),
            );
        } else {
            expanded.push((name, value));
        }
    }
    BoundParameters::bind(ModelVariant::Soi3, ParameterScope::Instance, expanded)
}

fn model_given(model: &PreparedSoi3Model, name: &str) -> Result<bool, ModelError> {
    Ok(model.explicitly_given(slot(model.parameters(), name)?))
}

fn fill_instance(source: &BoundParameters) -> Result<BoundParameters, ModelError> {
    if source.variant() != ModelVariant::Soi3 || source.scope() != ParameterScope::Instance {
        return Err(ModelError::WrongModelScope);
    }
    if given(source, "ic")? {
        // A collapsed vector cannot recover source-order overrides.
        return Err(ModelError::UnsupportedInstanceParameter(
            "ic: use bind_soi3_instance",
        ));
    }
    let mut card = source.clone();
    for spec in ModelVariant::Soi3.parameters(ParameterScope::Instance) {
        if card.get_slot(spec.slot).is_some() {
            continue;
        }
        let value = match spec.kind {
            ParameterType::Real => {
                ParameterValue::Real(if matches!(spec.name, "m" | "nrd" | "nrs") {
                    1.0
                } else {
                    0.0
                })
            }
            ParameterType::Flag => ParameterValue::Flag(false),
            _ => continue,
        };
        card.values[usize::from(spec.slot)] = Some(value);
    }
    for name in ["nrd", "nrs"] {
        if real(&card, name)? == 0.0 {
            set_real(&mut card, name, 1.0)?;
        }
        positive(&card, name)?;
    }
    positive(&card, "m")?;
    Ok(card)
}

fn series(
    model: &PreparedSoi3Model,
    direct: &'static str,
    width_scaled: &'static str,
    squares: f64,
    width: f64,
) -> Result<Soi3SeriesTerminal, ModelError> {
    let card = model.parameters();
    let resistance = real(card, direct)?;
    let sheet = real(card, "rsh")?;
    let scaled = real(card, width_scaled)?;
    let prime_node = resistance != 0.0 || sheet != 0.0 || scaled != 0.0;
    let selected = if model_given(model, direct)? {
        resistance
    } else if model_given(model, "rsh")? {
        sheet * squares
    } else if model_given(model, width_scaled)? {
        scaled / (width * 1.0e6)
    } else {
        0.0
    };
    let conductance_s = if selected == 0.0 {
        0.0
    } else {
        selected.recip()
    };
    if !conductance_s.is_finite() || selected < 0.0 || !selected.is_finite() {
        return Err(ModelError::InvalidPhysicalParameter(direct));
    }
    Ok(Soi3SeriesTerminal {
        prime_node,
        conductance_s,
    })
}

fn thermal_setup(
    model: &PreparedSoi3Model,
    source: &BoundParameters,
    card: &mut BoundParameters,
) -> Result<(f64, [Soi3ThermalStage; 5]), ModelError> {
    let parameters = model.parameters();
    let feature = real(parameters, "fmin")? * 1e-6;
    // The C setup calculates this before the temperature stage supplies default L/W.
    let width = 2.0_f64.mul_add(feature, real(card, "w")?);
    let length = 4.0_f64.mul_add(feature, real(card, "l")?);
    let area = width * length;
    if width < 0.0 || length < 0.0 || !area.is_finite() {
        return Err(ModelError::InvalidPhysicalParameter("thermal area"));
    }
    if !given(source, "rt")? {
        let conductivity = real(parameters, "kox")?;
        let resistance = if model_given(model, "rta")? {
            real(parameters, "rta")? / area
        } else if conductivity == 0.0 {
            0.0
        } else {
            real(parameters, "tob")? / (conductivity * area)
        };
        set_real(card, "rt", resistance)?;
    }
    if !given(source, "ct")? {
        let capacitance = if model_given(model, "cta")? {
            real(parameters, "cta")? * area
        } else {
            real(parameters, "dsi")? * real(parameters, "shsi")? * area * real(parameters, "tb")?
        };
        set_real(card, "ct", capacitance)?;
    }
    let mut stages = [Soi3ThermalStage::default(); 5];
    for (stage, (r, c)) in stages.iter_mut().zip([
        ("rt", "ct"),
        ("rt1", "ct1"),
        ("rt2", "ct2"),
        ("rt3", "ct3"),
        ("rt4", "ct4"),
    ]) {
        let resistance = real(card, r)?;
        let capacitance = real(card, c)?;
        if resistance < 0.0 || capacitance < 0.0 {
            return Err(ModelError::InvalidPhysicalParameter("thermal ladder"));
        }
        *stage = Soi3ThermalStage {
            resistance,
            capacitance,
        };
    }
    Ok((area, stages))
}

fn resolve_geometry(
    model: &PreparedSoi3Model,
    source: &BoundParameters,
    card: &mut BoundParameters,
    circuit: Soi3CircuitDefaults,
) -> Result<f64, ModelError> {
    for (name, fallback) in [("l", circuit.length_m), ("w", circuit.width_m)] {
        if !given(source, name)? {
            set_real(card, name, fallback)?;
        }
        positive(card, name)?;
    }
    let ld_twice = 2.0 * real(model.parameters(), "ld")?;
    let length = real(card, "l")?;
    let effective = length - ld_twice;
    if effective <= 0.0 {
        set_real(card, "l", length + ld_twice)?;
        Ok(length)
    } else if effective.is_finite() {
        Ok(effective)
    } else {
        Err(ModelError::InvalidPhysicalParameter("effective length"))
    }
}

fn overlap(
    model: &PreparedSoi3Model,
    raw: &BoundParameters,
    card: &BoundParameters,
    effective_length: f64,
) -> Result<Soi3OverlapCapacitances, ModelError> {
    let p = model.parameters();
    let width = real(card, "w")?;
    let ld = real(p, "ld")?;
    let fmin = real(p, "fmin")? * 1e-6;
    let e = model.electrostatics();
    let front_default = [
        ld * width * e.front_oxide,
        ld * width * e.front_oxide,
        effective_length * 0.1 * fmin * e.front_oxide,
    ];
    let back_sd = 2.0_f64.mul_add(fmin, ld) * width * e.back_oxide;
    let back_default = [
        back_sd,
        back_sd,
        effective_length * 0.1_f64.mul_add(fmin, width) * e.back_oxide,
    ];
    let mut front = front_default;
    let mut back = back_default;
    for (i, (name, measure)) in [
        ("cgfso", width),
        ("cgfdo", width),
        ("cgfbo", effective_length),
    ]
    .into_iter()
    .enumerate()
    {
        if model_given(model, name)? {
            front[i] = real(p, name)? * measure;
        }
    }
    for (i, (name, area)) in [("cgbso", "as"), ("cgbdo", "ad"), ("cgbbo", "ab")]
        .into_iter()
        .enumerate()
    {
        let factor = real(p, name)?;
        if model_given(model, name)? && (factor == 0.0 || given(raw, area)?) {
            back[i] = factor * real(card, area)?;
        }
    }
    if !front.into_iter().chain(back).all(f64::is_finite) {
        return Err(ModelError::InvalidPhysicalParameter(
            "SOI3 overlap capacitance",
        ));
    }
    Ok(Soi3OverlapCapacitances { front, back })
}

/// Prepare an occurrence using source-order geometry, thermal, resistance and
/// ambient-temperature rules. This is setup only, not a physical I/Q kernel.
///
/// # Errors
/// Returns an error for a wrong family/scope, unordered IC vector, or
/// invalid/nonfinite geometry, thermal or resistance parameters.
pub fn prepare_soi3_instance(
    model: &PreparedSoi3Model,
    source: &BoundParameters,
    circuit: Soi3CircuitDefaults,
) -> Result<PreparedSoi3Instance, ModelError> {
    let mut parameters = fill_instance(source)?;
    let (thermal_area, thermal) = thermal_setup(model, source, &mut parameters)?;
    let effective_length = resolve_geometry(model, source, &mut parameters, circuit)?;
    let temperature = if !given(source, "temp")? || thermal[0].resistance != 0.0 {
        circuit.temperature_kelvin
    } else {
        real(&parameters, "temp")? + CELSIUS_ZERO
    };
    set_real(&mut parameters, "temp", temperature)?;
    positive(&parameters, "temp")?;
    let width = real(&parameters, "w")?;
    let drain = series(model, "rd", "rdw", real(&parameters, "nrd")?, width)?;
    let overlap = overlap(model, source, &parameters, effective_length)?;
    let source = series(model, "rs", "rsw", real(&parameters, "nrs")?, width)?;
    let temperature = prepare_temperature(model, &parameters)?;
    Ok(PreparedSoi3Instance {
        parameters,
        temperature,
        overlap,
        effective_length,
        thermal_area,
        thermal,
        drain,
        source,
    })
}
