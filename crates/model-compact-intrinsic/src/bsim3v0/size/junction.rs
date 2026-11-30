//! Native BSIM3 v3.0 area-only diode and two-component depletion law.
use super::{Bsim3V0Diffusion, Bsim3V0InstanceSetup, Bsim3V0ModelSetup, REFERENCE_VT, finite};
use crate::{
    ModelError,
    mos_junction::{MosDepletionComponent, MosDepletionPoint, MosJunctionPoint, depletion_law},
};
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

const KNEE: f64 = 0.5;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Junction {
    saturation: f64,
    depletion: [MosDepletionComponent; 2],
}

impl Junction {
    pub(super) fn new(
        model: &Bsim3V0ModelSetup,
        diffusion: Bsim3V0Diffusion,
    ) -> Result<Self, ModelError> {
        let saturation = if diffusion.area <= 0. {
            1e-14
        } else {
            (model.real("js")? * diffusion.area).max(0.)
        };
        Ok(Self {
            saturation: finite(saturation, "BSIM3v0 junction saturation")?,
            depletion: [
                MosDepletionComponent::new(
                    model.real("cj")? * diffusion.area,
                    model.real("pb")?.max(0.1),
                    model.real("mj")?,
                )?,
                MosDepletionComponent::new(
                    model.real("cjsw")? * diffusion.perimeter,
                    model.real("pbsw")?.max(0.1),
                    model.real("mjsw")?,
                )?,
            ],
        })
    }

    fn evaluate<S: Scalar>(
        self,
        voltage: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<MosJunctionPoint<S>, ModelError> {
        if !voltage.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM3v0 junction voltage",
            ));
        }
        let zero = S::constant(0.);
        // Unlike the later revisions, v3.0 uses fixed reference thermal
        // voltage, and the constitutive current itself is capped at both ends.
        // The native forward Newton slope above the cap is not its derivative.
        let (current_a, conductance_s) = if self.saturation == 0. {
            (zero, zero)
        } else if !guards.select(
            site,
            GuardPredicate::Greater,
            voltage,
            S::constant(-KNEE),
            true,
        ) {
            (S::constant(-self.saturation), zero)
        } else if !guards.select(
            site + 1,
            GuardPredicate::Less,
            voltage,
            S::constant(KNEE),
            true,
        ) {
            (
                S::constant(self.saturation * (KNEE / REFERENCE_VT).exp_m1()),
                zero,
            )
        } else {
            let argument = voltage / S::constant(REFERENCE_VT);
            (
                argument.exp_m1().scale(self.saturation),
                argument.exp().scale(self.saturation / REFERENCE_VT),
            )
        };
        let depletion = depletion_law(
            voltage,
            &self.depletion,
            MosDepletionPoint {
                charge_c: zero,
                capacitance_f: zero,
            },
            site + 2,
            guards,
        )?;
        if !current_a.is_finite() || !conductance_s.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM3v0 junction current",
            ));
        }
        Ok(MosJunctionPoint {
            current_a,
            conductance_s,
            charge_c: depletion.charge_c,
            capacitance_f: depletion.capacitance_f,
        })
    }
}

/// Normalized bulk-to-drain and bulk-to-source physical junction responses.
/// No artificial circuit conductance or parallel multiplier is included.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim3V0Junctions<S = f64> {
    pub drain: MosJunctionPoint<S>,
    pub source: MosJunctionPoint<S>,
}

impl Bsim3V0InstanceSetup {
    /// Evaluate both occurrence-specific junctions at forward-positive,
    /// polarity-normalized voltages. Each terminal has disjoint guard sites.
    ///
    /// # Errors
    /// Invalid voltage or nonrepresentable physical output.
    pub fn evaluate_junctions<S: Scalar>(
        &self,
        vbd: S,
        vbs: S,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim3V0Junctions<S>, ModelError> {
        Ok(Bsim3V0Junctions {
            drain: self.drain_junction.evaluate(vbd, 30, guards)?,
            source: self.source_junction.evaluate(vbs, 33, guards)?,
        })
    }
}
