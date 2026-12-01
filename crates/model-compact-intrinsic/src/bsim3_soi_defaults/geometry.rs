//! Native occurrence geometry and raw size binning, before temperature updates.
//! Copyright 1990, 1999 Regents of the University of California; see package LICENSE.
mod binning;

use super::PreparedBsim3SoiModel;
use crate::{
    BoundParameters, ModelError, ModelVariant, ParameterScope, ParameterValue,
    bsim3_common::BinningFactors,
};

/// Effective electrical and capacitive dimensions, in metres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3SoiDimensions {
    /// Effective channel length.
    pub length_m: f64,
    /// Effective channel width.
    pub width_m: f64,
}

/// Extra partially depleted layout-dependent capacitance dimensions, in metres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3SoiPdDimensions {
    /// Drain and source diode widths for the current model, respectively.
    pub diode_width: [f64; 2],
    /// Drain and source diode widths for the charge model, respectively.
    pub diode_cv_width: [f64; 2],
    /// Body-charge effective channel length.
    pub body_cv_length: f64,
    /// Backgate-charge effective channel length.
    pub backgate_cv_length: f64,
}

/// Geometry prior to the native model-check and temperature passes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3SoiGeometry {
    /// Uncorrected drawn dimensions.
    pub drawn: Bsim3SoiDimensions,
    /// Electrical channel dimensions.
    pub dc: Bsim3SoiDimensions,
    /// Front gate charge dimensions.
    pub cv: Bsim3SoiDimensions,
    /// Partially depleted geometry; absent for FD and DD.
    pub pd: Option<Bsim3SoiPdDimensions>,
    /// Family-specific bulk-charge correction.
    pub bulk_cv_factor: f64,
}

/// Prepared instance card and size coefficients before temperature and model checking.
#[derive(Clone, Debug, PartialEq)]
pub struct Bsim3SoiOccurrenceGeometry {
    parameters: BoundParameters,
    given: Box<[bool]>,
    geometry: Bsim3SoiGeometry,
    raw_binned: Box<[Option<f64>]>,
    initial_conditions: [Option<f64>; 5],
}

impl Bsim3SoiOccurrenceGeometry {
    /// The resolved instance card in source units, including inherited thermal inputs.
    #[must_use = "the instance card supplies subsequent physical preparation"]
    pub const fn parameters(&self) -> &BoundParameters {
        &self.parameters
    }

    /// Original occurrence-card presence, before defaulting.
    #[must_use = "given bits select the original initialization branches"]
    pub fn explicitly_given(&self, slot: u16) -> bool {
        self.given.get(usize::from(slot)).copied().unwrap_or(false)
    }

    /// Native geometry for this occurrence.
    #[must_use = "geometry supplies physical coefficients"]
    pub const fn geometry(&self) -> Bsim3SoiGeometry {
        self.geometry
    }

    /// Raw size coefficient at the model slot, before later native mutations.
    /// A zero base for as-yet-underived body coefficients is only an intermediate.
    #[must_use = "raw bins are required by the temperature pass"]
    pub fn raw_binned_model_slot(&self, slot: u16) -> Option<f64> {
        self.raw_binned.get(usize::from(slot)).copied().flatten()
    }

    /// Explicit initial VDS, VGS, VBS, VES and VPS; absent components stay absent.
    #[must_use = "initial conditions distinguish specified and inferred voltages"]
    pub const fn initial_conditions(&self) -> [Option<f64>; 5] {
        self.initial_conditions
    }
}

pub(super) fn slot(parameters: &BoundParameters, name: &str) -> Result<u16, ModelError> {
    let specs = parameters.variant().parameters(parameters.scope());
    specs
        .binary_search_by_key(&name, |spec| spec.name)
        .map(|index| specs[index].slot)
        .map_err(|_| ModelError::UnknownParameter(name.to_owned()))
}

pub(super) fn real(parameters: &BoundParameters, name: &str) -> Result<f64, ModelError> {
    let index = slot(parameters, name)?;
    match parameters.get_slot(index) {
        Some(ParameterValue::Real(value)) => Ok(*value),
        _ => Err(ModelError::MissingDefaultDependency(index)),
    }
}

pub(super) fn positive(value: f64, name: &'static str) -> Result<f64, ModelError> {
    if value.is_finite() && value > 0.0 {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

pub(super) const fn finite(value: f64, name: &'static str) -> Result<f64, ModelError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

fn default(
    parameters: &mut BoundParameters,
    name: &str,
    value: ParameterValue,
) -> Result<(), ModelError> {
    let index = slot(parameters, name)?;
    let target = &mut parameters.values[usize::from(index)];
    if target.is_none() {
        *target = Some(value);
    }
    Ok(())
}

fn prepare_card(
    model: &BoundParameters,
    source: &BoundParameters,
) -> Result<BoundParameters, ModelError> {
    let mut card = source.clone();
    for (name, value) in [
        ("l", 5e-6),
        ("w", 5e-6),
        ("ad", 0.0),
        ("as", 0.0),
        ("pd", 0.0),
        ("ps", 0.0),
        ("nrd", 1.0),
        ("nrs", 1.0),
        ("nrb", 1.0),
        ("m", 1.0),
        ("rth0", real(model, "rth0")?),
        ("cth0", real(model, "cth0")?),
    ] {
        default(&mut card, name, ParameterValue::Real(value))?;
    }
    for name in ["bjtoff", "debug"] {
        default(&mut card, name, ParameterValue::Integer(0))?;
    }
    // FD/DD setters omit offGiven, so native setup clears OFF even when
    // explicitly requested. PD sets offGiven and retains the card value.
    if model.variant() == ModelVariant::Bsim3SoiPd {
        default(&mut card, "off", ParameterValue::Flag(false))?;
        for (name, value) in [
            ("nbc", 0.0),
            ("nseg", 1.0),
            ("pdbcp", 0.0),
            ("psbcp", 0.0),
            ("agbcp", 0.0),
            ("aebcp", 0.0),
            ("frbody", 1.0),
        ] {
            default(&mut card, name, ParameterValue::Real(value))?;
        }
    } else {
        let off = slot(&card, "off")?;
        card.values[usize::from(off)] = Some(ParameterValue::Flag(false));
    }
    positive(real(&card, "m")?, "m")?;
    Ok(card)
}

fn initial_conditions(source: &BoundParameters) -> Result<[Option<f64>; 5], ModelError> {
    let mut result = [None; 5];
    if let Some(ParameterValue::RealVector(values)) = source.get_slot(slot(source, "ic")?) {
        if !(1..=5).contains(&values.len()) {
            return Err(ModelError::InvalidInitialConditions(values.len()));
        }
        for (target, &value) in result.iter_mut().zip(values) {
            *target = Some(value);
        }
    }
    Ok(result)
}

struct Reductions {
    dc: f64,
    cv: f64,
}

fn reductions(
    model: &BoundParameters,
    drawn: Bsim3SoiDimensions,
    width: bool,
    pd: bool,
) -> Result<Reductions, ModelError> {
    let (exponents, dc_names, cv_names, offsets) = if width {
        (
            ["wln", "wwn"],
            ["wl", "ww", "wwl"],
            ["wlc", "wwc", "wwlc"],
            ["wint", "dwc"],
        )
    } else {
        (
            ["lln", "lwn"],
            ["ll", "lw", "lwl"],
            ["llc", "lwc", "lwlc"],
            ["lint", "dlc"],
        )
    };
    let a = positive(
        drawn.length_m.powf(real(model, exponents[0])?),
        "geometry length exponent",
    )?;
    let b = positive(
        drawn.width_m.powf(real(model, exponents[1])?),
        "geometry width exponent",
    )?;
    let correction = |names: [&str; 3]| -> Result<f64, ModelError> {
        Ok(real(model, names[0])? / a
            + real(model, names[1])? / b
            + real(model, names[2])? / (a * b))
    };
    let dc = correction(dc_names)?;
    let cv = if pd { correction(cv_names)? } else { dc };
    Ok(Reductions {
        dc: real(model, offsets[0])? + dc,
        cv: real(model, offsets[1])? + cv,
    })
}

#[expect(
    clippy::suboptimal_flops,
    reason = "Native dimension reductions use separately rounded products and differences"
)]
fn pd_geometry(
    model: &BoundParameters,
    card: &BoundParameters,
    drawn: Bsim3SoiDimensions,
    length: &Reductions,
    width: &Reductions,
) -> Result<(Bsim3SoiDimensions, Bsim3SoiDimensions, Bsim3SoiPdDimensions), ModelError> {
    let contacts = real(card, "nbc")?;
    let segments = positive(real(card, "nseg")?, "nseg")?;
    let contact_width = real(model, "dwbc")?;
    let dc = Bsim3SoiDimensions {
        length_m: positive(drawn.length_m - 2.0 * length.dc, "effective length")?,
        width_m: positive(
            drawn.width_m - contacts * contact_width - (2.0 - contacts) * width.dc,
            "effective width",
        )?,
    };
    let cv = Bsim3SoiDimensions {
        length_m: positive(drawn.length_m - 2.0 * length.cv, "effective CV length")?,
        width_m: positive(
            drawn.width_m - contacts * contact_width - (2.0 - contacts) * width.cv,
            "effective CV width",
        )?,
    };
    let extra = [real(card, "pdbcp")?, real(card, "psbcp")?];
    let diode_width = |width: f64| -> Result<[f64; 2], ModelError> {
        Ok([
            finite(width / segments + extra[0], "drain diode width")?,
            finite(width / segments + extra[1], "source diode width")?,
        ])
    };
    let body = positive(cv.length_m - real(model, "dlcb")?, "body CV length")?;
    let backgate = positive(body + 2.0 * real(model, "dlbg")?, "backgate CV length")?;
    Ok((
        dc,
        cv,
        Bsim3SoiPdDimensions {
            diode_width: diode_width(dc.width_m)?,
            diode_cv_width: diode_width(cv.width_m)?,
            body_cv_length: body,
            backgate_cv_length: backgate,
        },
    ))
}

#[expect(
    clippy::suboptimal_flops,
    reason = "Native effective dimensions subtract a separately rounded reduction"
)]
fn dimensions(
    drawn: Bsim3SoiDimensions,
    length: f64,
    width: f64,
) -> Result<Bsim3SoiDimensions, ModelError> {
    Ok(Bsim3SoiDimensions {
        length_m: positive(drawn.length_m - 2.0 * length, "effective length")?,
        width_m: positive(drawn.width_m - 2.0 * width, "effective width")?,
    })
}

fn prepare_geometry(
    model: &BoundParameters,
    card: &BoundParameters,
) -> Result<Bsim3SoiGeometry, ModelError> {
    let drawn = Bsim3SoiDimensions {
        length_m: positive(real(card, "l")?, "l")?,
        width_m: positive(real(card, "w")?, "w")?,
    };
    let pd = model.variant() == ModelVariant::Bsim3SoiPd;
    let length = reductions(model, drawn, false, pd)?;
    let width = reductions(model, drawn, true, pd)?;
    let (dc, cv, extra) = if pd {
        let (dc, cv, extra) = pd_geometry(model, card, drawn, &length, &width)?;
        (dc, cv, Some(extra))
    } else {
        (
            dimensions(drawn, length.dc, width.dc)?,
            dimensions(drawn, length.cv, width.cv)?,
            None,
        )
    };
    let ratio = real(model, "clc")? / dc.length_m;
    let exponent = real(model, "cle")?;
    let factor = if pd {
        1.0 + ratio.powf(exponent)
    } else {
        (1.0 + ratio).powf(exponent)
    };
    Ok(Bsim3SoiGeometry {
        drawn,
        dc,
        cv,
        pd: extra,
        bulk_cv_factor: finite(factor, "bulk CV factor")?,
    })
}

fn raw_bins(
    model: &BoundParameters,
    geometry: Bsim3SoiGeometry,
) -> Result<Box<[Option<f64>]>, ModelError> {
    let index = slot(model, "binunit")?;
    let Some(ParameterValue::Integer(bin_unit)) = model.get_slot(index) else {
        return Err(ModelError::MissingDefaultDependency(index));
    };
    let factors = BinningFactors::new(geometry.dc.length_m, geometry.dc.width_m, *bin_unit);
    let extras = if model.variant() == ModelVariant::Bsim3SoiPd {
        binning::PD
    } else {
        binning::FD_DD
    };
    let mut values = vec![None; model.values.len()].into_boxed_slice();
    for &[name, l, w, p] in binning::COMMON.iter().chain(extras) {
        let index = slot(model, name)?;
        let base = match model.get_slot(index) {
            Some(ParameterValue::Real(value)) => *value,
            None if matches!(name, "k1" | "k2" | "vsdfb" | "vsdth") => 0.0,
            _ => return Err(ModelError::MissingDefaultDependency(index)),
        };
        let binned = factors.apply(base, real(model, l)?, real(model, w)?, real(model, p)?);
        if !binned.is_finite() {
            return Err(ModelError::InvalidBinningParameter(index));
        }
        values[usize::from(index)] = Some(binned);
    }
    Ok(values)
}

/// Resolve occurrence defaults, geometry and every native raw size bin.
///
/// This stage intentionally precedes temperature updates and parameter checks.
/// # Errors
/// Rejects wrong source identity, malformed initial conditions, nonpositive
/// geometry/multiplicity/segmentation and nonfinite calculated coefficients.
pub fn prepare_bsim3_soi_geometry(
    model: &PreparedBsim3SoiModel,
    source: &BoundParameters,
) -> Result<Bsim3SoiOccurrenceGeometry, ModelError> {
    let model = model.parameters();
    if source.scope() != ParameterScope::Instance || source.variant() != model.variant() {
        return Err(ModelError::WrongModelScope);
    }
    let parameters = prepare_card(model, source)?;
    let geometry = prepare_geometry(model, &parameters)?;
    Ok(Bsim3SoiOccurrenceGeometry {
        parameters,
        given: source.values.iter().map(Option::is_some).collect(),
        geometry,
        raw_binned: raw_bins(model, geometry)?,
        initial_conditions: initial_conditions(source)?,
    })
}
