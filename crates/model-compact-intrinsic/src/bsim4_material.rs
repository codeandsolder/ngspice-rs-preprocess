//! Model-level oxide and semiconductor preparation for the three exact
//! BSIM4 revisions. This precedes size-dependent electrostatics.
//!
//! The physical oxide in noncompatibility material mode is calculated
//! later by the reference's bias-dependent EOT extraction, not here.

use crate::{Bsim4ModelDefaults, Bsim4Revision, ModelError};

type Result<T> = std::result::Result<T, ModelError>;

// Reference literals in b4v[567]temp.c, intentionally not modern CODATA.
pub const EPS0: f64 = 8.854_18e-12;
const EPSSI: f64 = 1.035_94e-10;
const KBOQ: f64 = 8.617_087e-5;
const REFERENCE_TEMPERATURE: f64 = 300.15;

const fn finite(value: f64, field: &'static str) -> Result<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(field))
    }
}

fn positive(value: f64, field: &'static str) -> Result<f64> {
    if value.is_finite() && value > 0. {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(field))
    }
}

/// Oxide thickness and capacitance used by the electrical equations.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4Oxide {
    pub electrical_thickness_m: f64,
    pub mobility_reference_thickness_m: f64,
    pub electrical_permittivity_f_per_m: f64,
    pub electrical_capacitance_f_per_m2: f64,
    /// Available for conventional oxide and material compatibility mode.
    /// Otherwise EOT extraction must resolve this at a later stage.
    pub physical: Option<Bsim4PhysicalOxide>,
    /// Explicit, inconsistent DTOX is ignored when both thicknesses are given.
    pub ignored_thickness_difference: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4PhysicalOxide {
    pub thickness_m: f64,
    pub capacitance_f_per_m2: f64,
}

/// Nominal and operating semiconductor constants. Intrinsic concentration
/// is in cm^-3, matching the native doping coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4Semiconductor {
    pub custom_material: bool,
    pub permittivity_f_per_m: f64,
    pub intrinsic_concentration_per_cm3: f64,
    pub nominal_bandgap_ev: f64,
    pub operating_bandgap_ev: f64,
    pub nominal_thermal_voltage_v: f64,
    pub operating_thermal_voltage_v: f64,
    pub characteristic_length_factor: f64,
}

/// Model-level overlap coefficients, prior to size-dependent fringing and
/// width/length multiplication. Array order: drain, source, bulk.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4Material {
    pub oxide: Bsim4Oxide,
    pub semiconductor: Bsim4Semiconductor,
    pub overlap_per_m: [f64; 3],
}

#[derive(Clone, Copy)]
struct Thickness {
    electrical: f64,
    physical: f64,
    mobility_reference: f64,
    ignored_difference: bool,
}

impl Thickness {
    fn resolve(model: &Bsim4ModelDefaults, custom: bool, compatible: bool) -> Result<Self> {
        let electrical_name = if custom { "eot" } else { "toxe" };
        let scale = if custom {
            model.required("epsrox")? / 3.9
        } else {
            1.
        };
        let mut result = Self {
            electrical: model.required(electrical_name)?,
            physical: model.required("toxp")?,
            mobility_reference: model.required("toxm")?,
            ignored_difference: false,
        };
        if !custom || compatible {
            let delta = model.required("dtox")?;
            let electrical_given = model.is_given(electrical_name) == Some(true);
            let physical_given = model.is_given("toxp") == Some(true);
            match (electrical_given, physical_given) {
                (true, false) => result.physical = result.electrical.mul_add(scale, -delta),
                (false, true) => {
                    result.electrical = (result.physical + delta) / scale;
                    if model.revision() == Bsim4Revision::V470
                        && model.is_given("toxm") != Some(true)
                    {
                        result.mobility_reference = result.electrical;
                    }
                }
                (true, true) if model.is_given("dtox") == Some(true) => {
                    let scaled_electrical = result.electrical * scale;
                    let difference = scaled_electrical - (result.physical + delta);
                    result.ignored_difference = if custom {
                        difference.abs() > 1e-20
                    } else {
                        difference != 0.
                    };
                }
                _ => {}
            }
        }
        Ok(result)
    }
}

fn oxide(model: &Bsim4ModelDefaults, custom: bool, compatible: bool) -> Result<Bsim4Oxide> {
    let thickness = Thickness::resolve(model, custom, compatible)?;
    let relative = positive(model.required("epsrox")?, "EPSROX")?;
    let electrical_permittivity = if custom { 3.9 * EPS0 } else { relative * EPS0 };
    let electrical = positive(thickness.electrical, "electrical oxide thickness")?;
    let physical = if !custom || compatible {
        let thickness_m = positive(thickness.physical, "TOXP")?;
        Some(Bsim4PhysicalOxide {
            thickness_m,
            capacitance_f_per_m2: positive(relative * EPS0 / thickness_m, "COXP")?,
        })
    } else {
        None
    };
    Ok(Bsim4Oxide {
        electrical_thickness_m: electrical,
        mobility_reference_thickness_m: positive(thickness.mobility_reference, "TOXM")?,
        electrical_permittivity_f_per_m: electrical_permittivity,
        electrical_capacitance_f_per_m2: positive(electrical_permittivity / electrical, "COXE")?,
        physical,
        ignored_thickness_difference: thickness.ignored_difference,
    })
}

fn semiconductor(
    model: &Bsim4ModelDefaults,
    oxide: Bsim4Oxide,
    custom: bool,
    temperature_k: f64,
) -> Result<Bsim4Semiconductor> {
    let nominal = positive(model.required("tnom")?, "TNOM")?;
    let operating = positive(temperature_k, "temperature")?;
    let (permittivity, base_gap, alpha, beta) = if custom {
        (
            positive(EPS0 * model.required("epsrsub")?, "EPSRSUB")?,
            model.required("bg0sub")?,
            model.required("tbgasub")?,
            model.required("tbgbsub")?,
        )
    } else {
        (EPSSI, 1.16, 7.02e-4, 1108.)
    };
    let gap = |temperature| {
        finite(
            base_gap - alpha * temperature * temperature / (temperature + beta),
            "bandgap",
        )
    };
    let nominal_gap = gap(nominal)?;
    let vtm0 = positive(KBOQ * nominal, "Vtm0")?;
    let ratio = nominal / REFERENCE_TEMPERATURE;
    let (ni0, exponent) = if custom {
        (
            positive(model.required("ni0sub")?, "NI0SUB")?,
            (gap(REFERENCE_TEMPERATURE)? - nominal_gap) / (2. * vtm0),
        )
    } else {
        (1.45e10, 21.556_598_1 - nominal_gap / (2. * vtm0))
    };
    Ok(Bsim4Semiconductor {
        custom_material: custom,
        permittivity_f_per_m: permittivity,
        intrinsic_concentration_per_cm3: positive(
            ni0 * ratio * ratio.sqrt() * exponent.exp(),
            "ni",
        )?,
        nominal_bandgap_ev: nominal_gap,
        operating_bandgap_ev: gap(operating)?,
        nominal_thermal_voltage_v: vtm0,
        operating_thermal_voltage_v: positive(KBOQ * operating, "Vtm")?,
        characteristic_length_factor: positive(
            (permittivity / oxide.electrical_permittivity_f_per_m * oxide.electrical_thickness_m)
                .sqrt(),
            "factor1",
        )?,
    })
}

fn overlap(model: &Bsim4ModelDefaults, oxide: Bsim4Oxide) -> Result<[f64; 3]> {
    let coxe = oxide.electrical_capacitance_f_per_m2;
    let dlc = model.required("dlc")?;
    let side = |key, correction| -> Result<f64> {
        if model.is_given(key) == Some(true) {
            model.required(key)
        } else if model.is_given("dlc") == Some(true) && dlc > 0. {
            finite(dlc.mul_add(coxe, -model.required(correction)?), key)
        } else {
            finite(0.6 * model.required("xj")? * coxe, key)
        }
    };
    Ok([
        side("cgdo", "cgdl")?,
        side("cgso", "cgsl")?,
        if model.is_given("cgbo") == Some(true) {
            model.required("cgbo")?
        } else {
            finite(2. * model.required("dwc")? * coxe, "CGBO")?
        },
    ])
}

impl Bsim4ModelDefaults {
    /// Resolve material, oxide and overlap model constants at the requested
    /// operating temperature. The result remains independent of instance size.
    ///
    /// # Errors
    /// Invalid physical thickness, permittivity, temperature or bandgap arithmetic.
    pub fn prepare_material(&self, temperature_k: f64) -> Result<Bsim4Material> {
        let custom = self.revision() != Bsim4Revision::V450 && self.required("mtrlmod")? != 0.;
        let compatible =
            self.revision() == Bsim4Revision::V470 && self.required("mtrlcompatmod")? != 0.;
        let oxide = oxide(self, custom, compatible)?;
        Ok(Bsim4Material {
            semiconductor: semiconductor(self, oxide, custom, temperature_k)?,
            overlap_per_m: overlap(self, oxide)?,
            oxide,
        })
    }
}
