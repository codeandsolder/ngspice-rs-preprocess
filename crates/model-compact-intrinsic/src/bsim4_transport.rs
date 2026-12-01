//! Exact-release BSIM4 size-dependent thermal transport preparation.
//!
//! The operating temperature here is already selected by the caller. The
//! native older-release temperature routine uses circuit temperature;
//! source-specific occurrence temperature policies belong upstream.

use crate::{Bsim4BinnedModel, Bsim4ModelDefaults, Bsim4Revision, ModelError};

type Result<T> = std::result::Result<T, ModelError>;

/// Temperature-dependent mobility and velocity-saturation coefficients.
/// Mobility degradation is in UA, UB, UC, UD order.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4ThermalMobility {
    pub degradation: [f64; 4],
    pub low_field_si: f64,
    pub operating_low_field_si: f64,
    pub saturation_velocity_m_per_s: f64,
    pub field_exponent: f64,
    /// Coulomb scattering, absent in 4.5.0.
    pub coulomb_scattering: Option<f64>,
}

/// Native resistance coefficients before bias-dependent evaluation.
/// External arrays are in drain/source order, each [base, minimum].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4ThermalResistance {
    pub internal: [f64; 2],
    pub external: [[f64; 2]; 2],
    /// Native negative external resistance clamps, in the same order.
    pub external_clamped: [[bool; 2]; 2],
}

/// Temperature-adjusted offset and subthreshold coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4ThermalOffsets {
    pub source_drain_flatband_v: f64,
    pub subthreshold_v: f64,
    pub capacitance_v: f64,
    pub subthreshold_factor: f64,
    pub dibl: f64,
}

/// Source-end velocity limiting derived only when VTL was explicitly given
/// and positive in the model card.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4VelocityLimit {
    pub length_m: f64,
    pub factor: f64,
}

/// Shared thermal transport stage, before dependent electrostatics and
/// occurrence-local stress or threshold/mobility modifications.
#[derive(Clone, Debug, PartialEq)]
pub struct Bsim4ThermalTransport {
    pub binned: Bsim4BinnedModel,
    pub temperature_k: f64,
    pub mobility: Bsim4ThermalMobility,
    pub resistance: Bsim4ThermalResistance,
    pub offsets: Bsim4ThermalOffsets,
    pub bulk_cv_factor: f64,
    pub velocity_limit: Option<Bsim4VelocityLimit>,
}

#[derive(Clone, Copy)]
enum ThermalLaw {
    Ratio,
    Linear,
    Power,
}

#[derive(Clone, Copy)]
struct ThermalContext {
    delta: f64,
    ratio: f64,
    law: ThermalLaw,
}

impl ThermalContext {
    fn new(model: &Bsim4ModelDefaults, temperature_k: f64) -> Result<Self> {
        if !temperature_k.is_finite() || temperature_k <= 0. {
            return Err(ModelError::InvalidPhysicalParameter("temperature"));
        }
        let nominal = model.required("tnom")?;
        let ratio = temperature_k / nominal;
        let delta = temperature_k - nominal;
        if !ratio.is_finite() || ratio <= 0. || !delta.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter("temperature ratio"));
        }
        let law = match model.required("tempmod")? {
            0. => ThermalLaw::Ratio,
            1. | 2. => ThermalLaw::Linear,
            3. if model.revision() != Bsim4Revision::V450 => ThermalLaw::Power,
            _ => return Err(ModelError::InvalidPhysicalParameter("TEMPMOD")),
        };
        Ok(Self { delta, ratio, law })
    }

    fn degradation(self, base: f64, slope: f64) -> f64 {
        match self.law {
            ThermalLaw::Ratio => slope.mul_add(self.ratio - 1., base),
            ThermalLaw::Linear => base * slope.mul_add(self.delta, 1.),
            ThermalLaw::Power => base * self.ratio.powf(slope),
        }
    }

    fn saturation_velocity(self, base: f64, slope: f64) -> f64 {
        match self.law {
            ThermalLaw::Ratio => (-slope).mul_add(self.ratio - 1., base),
            ThermalLaw::Linear | ThermalLaw::Power => base * (-slope).mul_add(self.delta, 1.),
        }
    }

    fn resistance(self, base: f64, slope: f64) -> f64 {
        match self.law {
            ThermalLaw::Ratio => slope.mul_add(self.ratio - 1., base),
            ThermalLaw::Linear | ThermalLaw::Power => base * slope.mul_add(self.delta, 1.),
        }
    }
}

const fn finite(value: f64, field: &'static str) -> Result<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(field))
    }
}

fn binned(model: &Bsim4BinnedModel, name: &'static str) -> Result<f64> {
    model
        .get(name)
        .ok_or(ModelError::InvalidPhysicalParameter(name))
}

fn mobility(
    model: &Bsim4ModelDefaults,
    size: &Bsim4BinnedModel,
    temp: ThermalContext,
) -> Result<Bsim4ThermalMobility> {
    let mut degradation = [0.; 4];
    for (out, (base, slope)) in
        degradation
            .iter_mut()
            .zip([("ua", "ua1"), ("ub", "ub1"), ("uc", "uc1"), ("ud", "ud1")])
    {
        *out = finite(
            temp.degradation(binned(size, base)?, binned(size, slope)?),
            base,
        )?;
    }
    let raw = binned(size, "u0")?;
    let low_field_si = if raw > 1. { raw / 1e4 } else { raw };
    let length_factor =
        (-binned(size, "up")?).mul_add((-size.size.dc_length_m / binned(size, "lp")?).exp(), 1.);
    let operating_low_field_si = finite(
        low_field_si * length_factor * temp.ratio.powf(binned(size, "ute")?),
        "u0temp",
    )?;
    let coulomb_scattering = if model.revision() == Bsim4Revision::V450 {
        None
    } else {
        Some(
            finite(
                binned(size, "ucs")? * temp.ratio.powf(binned(size, "ucste")?),
                "ucs",
            )?
            .max(0.),
        )
    };
    Ok(Bsim4ThermalMobility {
        degradation,
        low_field_si,
        operating_low_field_si,
        saturation_velocity_m_per_s: finite(
            temp.saturation_velocity(binned(size, "vsat")?, binned(size, "at")?),
            "vsattemp",
        )?,
        field_exponent: binned(size, "eu")?.max(0.),
        coulomb_scattering,
    })
}

fn resistance(
    model: &Bsim4ModelDefaults,
    size: &Bsim4BinnedModel,
    temp: ThermalContext,
) -> Result<Bsim4ThermalResistance> {
    let nf = size.size.fingers;
    let width_power = (size.size.junction_width_per_finger_m * 1e6).powf(binned(size, "wr")?) * nf;
    if !width_power.is_finite() || width_power <= 0. {
        return Err(ModelError::InvalidPhysicalParameter("PowWeffWr"));
    }
    let slope = binned(size, "prt")?;
    let internal = [
        finite(
            temp.resistance(binned(size, "rdsw")?, slope) * nf / width_power,
            "rds0",
        )?,
        finite(
            temp.resistance(model.required("rdswmin")?, slope) * nf / width_power,
            "rdswmin",
        )?,
    ];
    let mut external = [[0.; 2]; 2];
    let mut external_clamped = [[false; 2]; 2];
    if model.required("rdsmod")? != 0. {
        for ((out, clamped), (base, minimum)) in external
            .iter_mut()
            .zip(&mut external_clamped)
            .zip([("rdw", "rdwmin"), ("rsw", "rswmin")])
        {
            for ((value, reset), raw) in out
                .iter_mut()
                .zip(clamped)
                .zip([binned(size, base)?, model.required(minimum)?])
            {
                let corrected = finite(temp.resistance(raw, slope), base)?;
                *reset = corrected < 0.;
                *value = finite(corrected.max(0.) / width_power, base)?;
            }
        }
    }
    Ok(Bsim4ThermalResistance {
        internal,
        external,
        external_clamped,
    })
}

fn offsets(
    model: &Bsim4ModelDefaults,
    size: &Bsim4BinnedModel,
    temp: ThermalContext,
) -> Result<Bsim4ThermalOffsets> {
    let shifted = |base, slope| -> Result<f64> {
        finite(
            binned(size, base)? * binned(size, slope)?.mul_add(temp.delta, 1.),
            base,
        )
    };
    let mut result = Bsim4ThermalOffsets {
        source_drain_flatband_v: shifted("vfbsdoff", "tvfbsdoff")?,
        subthreshold_v: shifted("voff", "tvoff")?,
        capacitance_v: binned(size, "voffcv")?,
        subthreshold_factor: binned(size, "nfactor")?,
        dibl: binned(size, "eta0")?,
    };
    if model.revision() == Bsim4Revision::V470 {
        let fractional_delta = temp.delta / model.required("tnom")?;
        // In the pinned 4.7.0 implementation the size-dependent TVOFFCV
        // slot is zero-initialized but never assigned from the model.
        // Preserve the actual reference law, not its apparent intention.
        result.subthreshold_factor = finite(
            binned(size, "tnfactor")?.mul_add(fractional_delta, result.subthreshold_factor),
            "nfactor",
        )?;
        result.dibl = finite(
            binned(size, "teta0")?.mul_add(fractional_delta, result.dibl),
            "eta0",
        )?;
    }
    Ok(result)
}

fn velocity_limit(
    model: &Bsim4ModelDefaults,
    size: &Bsim4BinnedModel,
) -> Result<Option<Bsim4VelocityLimit>> {
    if model.is_given("vtl") != Some(true) || model.required("vtl")? <= 0. {
        return Ok(None);
    }
    let length_m = model.required("lc")?.max(0.);
    let leff = size.size.dc_length_m;
    let ratio = leff / binned(size, "xn")?.mul_add(leff, length_m);
    Ok(Some(Bsim4VelocityLimit {
        length_m,
        factor: finite((1. - ratio) / (1. + ratio), "tfactor")?,
    }))
}

impl Bsim4ModelDefaults {
    /// Prepare size and thermal transport together from the same model.
    ///
    /// # Errors
    /// Invalid geometry, temperature, or nonrepresentable thermal arithmetic.
    pub fn prepare_transport(
        &self,
        length_m: f64,
        total_width_m: f64,
        fingers: f64,
        temperature_k: f64,
    ) -> Result<Bsim4ThermalTransport> {
        let binned_model = self.bin(length_m, total_width_m, fingers)?;
        let temp = ThermalContext::new(self, temperature_k)?;
        Ok(Bsim4ThermalTransport {
            mobility: mobility(self, &binned_model, temp)?,
            resistance: resistance(self, &binned_model, temp)?,
            offsets: offsets(self, &binned_model, temp)?,
            bulk_cv_factor: finite(
                1. + (binned(&binned_model, "clc")? / binned_model.size.cv_length_m)
                    .powf(binned(&binned_model, "cle")?),
                "abulkCVfactor",
            )?,
            velocity_limit: velocity_limit(self, &binned_model)?,
            binned: binned_model,
            temperature_k,
        })
    }
}
