//! Size-dependent electrostatic preparation shared by the exact BSIM4
//! revisions. The size-level electrostatics precede instance stress and
//! source-specific coefficient modification.

mod body;
mod dependent;

use crate::{
    Bsim4BinnedModel, Bsim4Material, Bsim4ModelDefaults, Bsim4Revision, Bsim4ThermalTransport,
    ModelError, MosPolarity, bsim4_material::EPS0,
};

pub use body::{Bsim4BodyCoefficients, Bsim4Depletion};
pub use dependent::{Bsim4BiasCoefficients, Bsim4GateTunneling};

type Result<T> = std::result::Result<T, ModelError>;

const CHARGE_Q: f64 = 1.602_19e-19;
const REFERENCE_PI: f64 = f64::from_bits(0x4009_21fb_5452_4550);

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

fn binned(model: &Bsim4BinnedModel, field: &'static str) -> Result<f64> {
    model
        .get(field)
        .ok_or(ModelError::InvalidPhysicalParameter(field))
}

const fn polarity_sign(polarity: MosPolarity) -> f64 {
    match polarity {
        MosPolarity::Nmos => 1.,
        MosPolarity::Pmos => -1.,
    }
}

/// Geometry, thermal transport and dependent size-level coefficients
/// from one exact model and temperature.
///
/// No instance-specific stress or native/source-specific occurrence
/// modifications have been applied yet.
#[derive(Clone, Debug, PartialEq)]
pub struct Bsim4Electrostatics {
    pub material: Bsim4Material,
    pub transport: Bsim4ThermalTransport,
    pub depletion: Bsim4Depletion,
    pub body: Bsim4BodyCoefficients,
    pub bias: Bsim4BiasCoefficients,
    pub gate_tunneling: Bsim4GateTunneling,
    /// Per-finger drain/source overlap, and total bulk overlap.
    pub overlap_capacitances_f: [f64; 3],
}

impl Bsim4ModelDefaults {
    /// Prepare exact size-level electrostatics from a single model.
    ///
    /// # Errors
    /// Invalid geometry, material, temperature or nonrepresentable
    /// electrostatic coefficients.
    pub fn prepare_electrostatics(
        &self,
        length_m: f64,
        total_width_m: f64,
        fingers: f64,
        temperature_k: f64,
    ) -> Result<Bsim4Electrostatics> {
        let material = self.prepare_material(temperature_k)?;
        let transport = self.prepare_transport(length_m, total_width_m, fingers, temperature_k)?;
        let depletion = body::depletion(self, &transport.binned, material)?;
        let body = body::body(self, &transport.binned, material, depletion)?;
        let bias = dependent::bias(self, &transport, material, depletion, body)?;
        let gate_tunneling = dependent::gate_tunneling(self, &transport.binned, material)?;
        let size = transport.binned.size;
        let fringe = binned(&transport.binned, "cf")?;
        let overlap_capacitances_f = [
            finite(
                (material.overlap_per_m[0] + fringe) * size.cv_width_per_finger_m,
                "CGDO",
            )?,
            finite(
                (material.overlap_per_m[1] + fringe) * size.cv_width_per_finger_m,
                "CGSO",
            )?,
            finite(
                material.overlap_per_m[2] * size.cv_length_m * fingers,
                "CGBO",
            )?,
        ];
        Ok(Bsim4Electrostatics {
            material,
            transport,
            depletion,
            body,
            bias,
            gate_tunneling,
            overlap_capacitances_f,
        })
    }
}
