//! Shared effective dimensions and size-dependent coefficients from the
//! Berkeley BSIM4 4.5.0, 4.6.4 and 4.7.0 temperature preparation routines.
//! Source lithography and model-bin selection precede this physical stage.

mod catalog;

use crate::{Bsim4Revision, ModelError};

type Result<T> = std::result::Result<T, ModelError>;

/// Length, width and cross-term corrections to an effective dimension.
/// Units follow the reference power-law exponents; no source-unit conversion
/// is performed in the physical stage.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Bsim4SizeTerms {
    pub length: f64,
    pub width: f64,
    pub cross: f64,
}

impl Bsim4SizeTerms {
    fn evaluate(self, powers: [f64; 2]) -> Result<f64> {
        let [l, w] = powers;
        let product = positive(l * w, "size correction denominator")?;
        finite(
            self.length / l + self.width / w + self.cross / product,
            "size correction",
        )
    }
}

/// One axis's independent DC and capacitance geometry corrections.
/// Missing CV terms inherit their corresponding DC values, not zero.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4AxisCorrections {
    pub dc_offset_m: f64,
    pub dc_terms: Bsim4SizeTerms,
    pub length_exponent: f64,
    pub width_exponent: f64,
    pub cv_offset_m: Option<f64>,
    pub cv_terms: [Option<f64>; 3],
}

impl Default for Bsim4AxisCorrections {
    fn default() -> Self {
        Self {
            dc_offset_m: 0.,
            dc_terms: Bsim4SizeTerms::default(),
            length_exponent: 1.,
            width_exponent: 1.,
            cv_offset_m: None,
            cv_terms: [None; 3],
        }
    }
}

impl Bsim4AxisCorrections {
    fn corrections(self, length: f64, width: f64) -> Result<[f64; 3]> {
        let powers = [
            positive(length.powf(self.length_exponent), "length power")?,
            positive(width.powf(self.width_exponent), "width power")?,
        ];
        let cv = Bsim4SizeTerms {
            length: self.cv_terms[0].unwrap_or(self.dc_terms.length),
            width: self.cv_terms[1].unwrap_or(self.dc_terms.width),
            cross: self.cv_terms[2].unwrap_or(self.dc_terms.cross),
        };
        let cv_delta = cv.evaluate(powers)?;
        let dc = finite(
            self.dc_offset_m + self.dc_terms.evaluate(powers)?,
            "DC correction",
        )?;
        let cv_offset = finite(
            self.cv_offset_m.unwrap_or(self.dc_offset_m) + cv_delta,
            "CV correction",
        )?;
        Ok([dc, cv_offset, cv_delta])
    }
}

/// Native model size parameters. XL/XW are additive mask adjustments;
/// the caller has already applied source SCALE/SCALM and LMLT/WMLT.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Bsim4SizeModel {
    pub xl_m: f64,
    pub xw_m: f64,
    pub length: Bsim4AxisCorrections,
    pub width: Bsim4AxisCorrections,
    /// DWJ; if omitted it inherits DWC, not the complete CV correction.
    pub junction_offset_m: Option<f64>,
}

/// Electrical size after native dimension corrections; widths are per finger.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4EffectiveSize {
    pub mask_length_m: f64,
    pub mask_width_per_finger_m: f64,
    pub dc_length_m: f64,
    pub dc_width_per_finger_m: f64,
    pub cv_length_m: f64,
    pub cv_width_per_finger_m: f64,
    pub junction_width_per_finger_m: f64,
    pub fingers: f64,
}

fn positive(value: f64, name: &'static str) -> Result<f64> {
    if value.is_finite() && value > 0. {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

const fn finite(value: f64, name: &'static str) -> Result<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

impl Bsim4SizeModel {
    /// Resolve common BSIM4 size laws before coefficient binning.
    ///
    /// # Errors
    /// Invalid dimensions, finger count or nonrepresentable corrections.
    pub fn prepare(
        self,
        length_m: f64,
        total_width_m: f64,
        fingers: f64,
    ) -> Result<Bsim4EffectiveSize> {
        let length_m = positive(length_m, "L")?;
        let total_width_m = positive(total_width_m, "W")?;
        if !fingers.is_finite() || fingers < 1. {
            return Err(ModelError::InvalidPhysicalParameter("NF"));
        }
        let length = positive(length_m + self.xl_m, "Lnew")?;
        let width = positive(total_width_m / fingers + self.xw_m, "Wnew")?;
        let [dl, dlc, _] = self.length.corrections(length, width)?;
        let [dw, dwc, delta] = self.width.corrections(length, width)?;
        let dwj = self
            .junction_offset_m
            .or(self.width.cv_offset_m)
            .unwrap_or(self.width.dc_offset_m)
            + delta;
        Ok(Bsim4EffectiveSize {
            mask_length_m: length,
            mask_width_per_finger_m: width,
            dc_length_m: positive(2.0_f64.mul_add(-dl, length), "Leff")?,
            dc_width_per_finger_m: positive(2.0_f64.mul_add(-dw, width), "Weff")?,
            cv_length_m: positive(2.0_f64.mul_add(-dlc, length), "LeffCV")?,
            cv_width_per_finger_m: positive(2.0_f64.mul_add(-dwc, width), "WeffCV")?,
            junction_width_per_finger_m: positive(2.0_f64.mul_add(-dwj, width), "WeffCJ")?,
            fingers,
        })
    }
}

/// Native BINUNIT coordinate scaling.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Bsim4BinUnit {
    Micrometre,
    Metre,
}

/// Inverse electrical dimensions for the native size-coefficient expansion.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4BinCoordinates {
    pub length: f64,
    pub width: f64,
    pub product: f64,
}

/// Resolved model coefficient and its L/W/P dependencies.
/// Model defaults and alias resolution precede this stage.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4SizeCoefficient {
    pub base: f64,
    pub length: f64,
    pub width: f64,
    pub cross: f64,
}

impl Bsim4EffectiveSize {
    /// Compute inverse dimensions with the release's shared BINUNIT law.
    ///
    /// # Errors
    /// Nonrepresentable bin coordinates.
    pub fn bin_coordinates(self, unit: Bsim4BinUnit) -> Result<Bsim4BinCoordinates> {
        let length = positive(self.dc_length_m, "Leff")?;
        let width = positive(self.dc_width_per_finger_m, "Weff")?;
        let (scale, area_scale) = match unit {
            Bsim4BinUnit::Micrometre => (1e-6, 1e-12),
            Bsim4BinUnit::Metre => (1., 1.),
        };
        Ok(Bsim4BinCoordinates {
            length: positive(scale / length, "Inv_L")?,
            width: positive(scale / width, "Inv_W")?,
            product: positive(
                area_scale / positive(length * width, "Leff*Weff")?,
                "Inv_LW",
            )?,
        })
    }
}

impl Bsim4BinCoordinates {
    /// Evaluate a single resolved size coefficient.
    ///
    /// # Errors
    /// Nonrepresentable result.
    pub const fn evaluate(self, coefficient: Bsim4SizeCoefficient) -> Result<f64> {
        let value = coefficient.length.mul_add(self.length, coefficient.base);
        let value = coefficient.width.mul_add(self.width, value);
        finite(
            coefficient.cross.mul_add(self.product, value),
            "binned coefficient",
        )
    }
}

impl Bsim4Revision {
    pub(crate) const fn mask(self) -> u8 {
        match self {
            Self::V450 => 1,
            Self::V464 => 2,
            Self::V470 => 4,
        }
    }

    /// Canonical native field identities binned by this exact release.
    /// These are internal field names, not necessarily source keyword aliases.
    pub fn binned_coefficients(self) -> impl Iterator<Item = &'static str> {
        let mask = self.mask();
        catalog::BINNED
            .iter()
            .filter_map(move |&(name, releases)| (releases & mask != 0).then_some(name))
    }
}
