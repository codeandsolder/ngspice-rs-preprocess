//! Size-dependent electrostatic preparation shared by the exact BSIM4
//! revisions. The size-level electrostatics precede instance stress and
//! source-specific coefficient modification.

mod body;
mod dependent;

use crate::bsim4_numeric::{finite, positive};
use crate::{
    Bsim4BinnedModel, Bsim4EffectiveSize, Bsim4Material, Bsim4ModelDefaults, Bsim4ModifiedChannel,
    Bsim4PrimaryCoefficients, Bsim4Revision, Bsim4ThermalTransport, ModelError, MosPolarity,
    bsim4_material::EPS0,
};

pub use body::{Bsim4BodyCoefficients, Bsim4Depletion};
pub use dependent::{Bsim4BiasCoefficients, Bsim4GateTunneling};

type Result<T> = std::result::Result<T, ModelError>;

const CHARGE_Q: f64 = 1.602_19e-19;
const REFERENCE_PI: f64 = f64::from_bits(0x4009_21fb_5452_4550);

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

/// Exact resolved primary electrostatics, before dependent channel
/// coefficients are formed. Occurrence policy may modify these four
/// primaries without mutating the model or the shared size-bin values.
pub struct Bsim4PrimaryElectrostatics<'a> {
    model: &'a Bsim4ModelDefaults,
    material: Bsim4Material,
    transport: Bsim4ThermalTransport,
    depletion: Bsim4Depletion,
    body: Bsim4BodyCoefficients,
}

impl Bsim4ModelDefaults {
    /// Resolve material, geometry, binning, thermal transport and the
    /// primary body-effect coefficients, but not their dependent laws.
    ///
    /// # Errors
    /// Invalid model, geometry, temperature or primary coefficients.
    pub fn prepare_primary_electrostatics(
        &self,
        length_m: f64,
        total_width_m: f64,
        fingers: f64,
        temperature_k: f64,
    ) -> Result<Bsim4PrimaryElectrostatics<'_>> {
        let material = self.prepare_material(temperature_k)?;
        let transport = self.prepare_transport(length_m, total_width_m, fingers, temperature_k)?;
        let depletion = body::depletion(self, &transport.binned, material)?;
        let body = body::body(self, &transport.binned, material, depletion)?;
        Ok(Bsim4PrimaryElectrostatics {
            model: self,
            material,
            transport,
            depletion,
            body,
        })
    }

    /// Prepare exact size-level electrostatics from a single native model.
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
        self.prepare_primary_electrostatics(length_m, total_width_m, fingers, temperature_k)?
            .complete()
    }
}

impl Bsim4PrimaryElectrostatics<'_> {
    /// The physical size already selected for this occurrence.
    #[must_use = "junction and channel laws must use the same effective dimensions"]
    pub const fn size(&self) -> Bsim4EffectiveSize {
        self.transport.binned.size
    }

    /// Signed threshold, operating mobility, K1 and NFACTOR before
    /// occurrence modification.
    #[must_use = "apply physical occurrence modifiers before forming dependent coefficients"]
    pub const fn coefficients(&self) -> Bsim4PrimaryCoefficients {
        Bsim4PrimaryCoefficients {
            threshold_voltage_v: self.body.threshold_v,
            mobility_m2_per_vs: self.transport.mobility.operating_low_field_si,
            body_effect_sqrt_v: self.body.k1,
            subthreshold_factor: self.transport.offsets.subthreshold_factor,
        }
    }

    /// Complete the exact native size-level law, without an external
    /// occurrence modifier.
    ///
    /// # Errors
    /// Invalid dependent physical coefficients.
    pub fn complete(self) -> Result<Bsim4Electrostatics> {
        let Self {
            model,
            material,
            transport,
            depletion,
            body,
        } = self;
        let bias = dependent::bias(model, &transport, material, depletion, body)?;
        let gate_tunneling = dependent::gate_tunneling(model, &transport.binned, material)?;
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
                material.overlap_per_m[2] * size.cv_length_m * size.fingers,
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

    /// Complete the same physical stage using an occurrence policy's
    /// resolved primaries. Native instance DELVTO and MULU0 must not be
    /// applied again by the caller. The signed flatband shift follows the
    /// existing native DELVTO law; K1-dependent quantities are formed only
    /// after the body-effect change.
    ///
    /// # Errors
    /// A modifier bound to different primaries, or invalid coefficients.
    pub fn complete_modified(
        mut self,
        modified: Bsim4ModifiedChannel,
    ) -> Result<Bsim4Electrostatics> {
        if modified.base != self.coefficients() {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 occurrence primary identity",
            ));
        }
        let coefficients = modified.coefficients;
        self.body.threshold_v = finite(coefficients.threshold_voltage_v, "VTH0")?;
        self.body.flatband_v = finite(
            polarity_sign(self.model.polarity())
                .mul_add(modified.threshold_shift_v, self.body.flatband_v),
            "VFB",
        )?;
        self.body.k1 = finite(coefficients.body_effect_sqrt_v, "K1")?;
        self.transport.mobility.operating_low_field_si =
            finite(coefficients.mobility_m2_per_vs, "U0TEMP")?;
        self.transport.offsets.subthreshold_factor =
            finite(coefficients.subthreshold_factor, "NFACTOR")?;
        self.complete()
    }
}
