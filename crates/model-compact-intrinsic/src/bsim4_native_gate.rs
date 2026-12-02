//! Native gate electrode and distributed channel-resistance laws.
//!
//! The channel relaxation conductance is shared with the charge-deficit
//! model; its physical germ is obtained from the existing intrinsic current.

use crate::{
    Bsim4CurrentPoint, Bsim4InstanceDefaults, Bsim4NativeChannel, Bsim4NativeGate, Bsim4Revision,
    ModelError,
};
use model_kernel_api::taylor::arithmetic::Scalar;

type Result<T> = std::result::Result<T, ModelError>;

/// Gate branch voltages, in the same polarity-normalized coordinates as
/// the intrinsic channel. Only differences of these values are used.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4NativeGateVoltages<S> {
    pub external: S,
    pub midgate: S,
    pub intrinsic: S,
}

/// Physical current and conductance of one gate resistor branch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4NativeGateBranch<S> {
    pub conductance_s: S,
    pub current_a: S,
}

/// Native gate network and charge relaxation at one physical germ.
///
/// In RGATEMOD=1/2 the first branch connects external to intrinsic.
/// In mode 3 it connects external to midgate, with the second branch
/// connecting midgate to intrinsic. The noise coefficient belongs to the
/// first branch, following the selected native release's noise formula.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4NativeGatePoint<S> {
    pub external_branch: Option<Bsim4NativeGateBranch<S>>,
    pub midgate_branch: Option<Bsim4NativeGateBranch<S>>,
    pub relaxation_conductance_s: Option<S>,
    pub noise_conductance_s: S,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Relaxation {
    scale: f64,
    thermal_beta: f64,
}

impl Relaxation {
    fn evaluate<S: Scalar>(self, channel: &Bsim4CurrentPoint<S>) -> S {
        (channel.beta_a_per_v2.scale(self.thermal_beta) + channel.channel_conductance_s)
            .scale(self.scale)
    }
}

/// Prepared native gate electrode geometry and channel relaxation coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreparedBsim4NativeGate {
    revision: Bsim4Revision,
    mode: Bsim4NativeGate,
    electrode: Option<f64>,
    relaxation: Option<Relaxation>,
}

impl PreparedBsim4NativeGate {
    pub(crate) fn prepare(
        instance: &Bsim4InstanceDefaults<'_>,
        native: &Bsim4NativeChannel,
        mode: Bsim4NativeGate,
        nqs: bool,
    ) -> Result<Self> {
        let model = instance.model();
        let size = &native.size;
        let binned = &size.transport.binned;
        let electrode = if mode == Bsim4NativeGate::Direct {
            None
        } else {
            let contacts = instance.required("ngcon")?;
            if contacts < 1. {
                return Err(ModelError::InvalidPhysicalParameter("BSIM4 NGCON"));
            }
            // Native temperature stage computes this before its later
            // model-check warning/reset of contact counts other than 1/2.
            let r = model.required("rshg")?
                * (instance.required("xgw")?
                    + binned.size.junction_width_per_finger_m / 3. / contacts)
                / (contacts
                    * binned.size.fingers
                    * (binned.size.mask_length_m - model.required("xgl")?));
            let g = if r > 0. { r.recip() } else { 1e3 };
            if !g.is_finite() || g <= 0. {
                return Err(ModelError::InvalidPhysicalParameter(
                    "BSIM4 electrode conductance",
                ));
            }
            Some(g)
        };
        let relaxation = if nqs
            || matches!(
                mode,
                Bsim4NativeGate::Distributed | Bsim4NativeGate::Midgate
            ) {
            let get = |name| {
                binned
                    .get(name)
                    .ok_or(ModelError::InvalidPhysicalParameter(name))
            };
            Some(Relaxation {
                scale: get("xrcrg1")? * binned.size.fingers,
                thermal_beta: get("xrcrg2")?
                    * size.material.semiconductor.operating_thermal_voltage_v,
            })
        } else {
            None
        };
        Ok(Self {
            revision: model.revision(),
            mode,
            electrode,
            relaxation,
        })
    }

    /// Gate electrode conductance before distributed series reduction.
    #[must_use = "the native electrode is a distinct physical resistor"]
    pub const fn electrode_conductance_s(&self) -> Option<f64> {
        self.electrode
    }

    /// Evaluate the gate network and NQS relaxation from the shared channel.
    ///
    /// The caller supplies actual external, midgate and intrinsic gate
    /// voltages. All currents are normalized and precede M.
    ///
    /// # Errors
    /// Invalid or nonfinite conductance or physical current germ.
    pub fn evaluate<S: Scalar>(
        &self,
        voltages: Bsim4NativeGateVoltages<S>,
        channel: &Bsim4CurrentPoint<S>,
    ) -> Result<Bsim4NativeGatePoint<S>> {
        let electrode = self.electrode.map(S::constant);
        let mut relaxation = self.relaxation.map(|law| law.evaluate(channel));
        if self.mode == Bsim4NativeGate::Distributed {
            let g = relaxation.ok_or(ModelError::InvalidPhysicalParameter(
                "BSIM4 gate relaxation",
            ))?;
            let ge =
                electrode.ok_or(ModelError::InvalidPhysicalParameter("BSIM4 gate electrode"))?;
            relaxation = Some(g * ge / (g + ge));
        }
        if relaxation.is_some_and(|g| !g.is_finite() || g.value() <= 0.) {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 gate relaxation germ",
            ));
        }
        let branch = |g: S, drop: S| -> Result<_> {
            let current_a = g * drop;
            if !current_a.is_finite() {
                return Err(ModelError::InvalidPhysicalParameter(
                    "BSIM4 gate current germ",
                ));
            }
            Ok(Bsim4NativeGateBranch {
                conductance_s: g,
                current_a,
            })
        };
        let (external_branch, midgate_branch) = match self.mode {
            Bsim4NativeGate::Direct => (None, None),
            Bsim4NativeGate::Electrode | Bsim4NativeGate::Distributed => {
                let g = if self.mode == Bsim4NativeGate::Distributed {
                    relaxation
                } else {
                    electrode
                }
                .ok_or(ModelError::InvalidPhysicalParameter(
                    "BSIM4 external gate branch",
                ))?;
                (
                    Some(branch(g, voltages.external - voltages.intrinsic)?),
                    None,
                )
            }
            Bsim4NativeGate::Midgate => (
                Some(branch(
                    electrode
                        .ok_or(ModelError::InvalidPhysicalParameter("BSIM4 gate electrode"))?,
                    voltages.external - voltages.midgate,
                )?),
                Some(branch(
                    relaxation.ok_or(ModelError::InvalidPhysicalParameter(
                        "BSIM4 gate relaxation",
                    ))?,
                    voltages.midgate - voltages.intrinsic,
                )?),
            ),
        };
        let noise_conductance_s = if let Some(ge) = electrode {
            if self.mode == Bsim4NativeGate::Distributed && self.revision != Bsim4Revision::V450 {
                // Older 4.5 uses the full electrode noise; 4.6/4.7 use
                // the native series-reduced relaxation in this ratio.
                let g =
                    relaxation.ok_or(ModelError::InvalidPhysicalParameter("BSIM4 gate noise"))?;
                let factor = g / (g + ge);
                ge * factor * factor
            } else {
                ge
            }
        } else {
            S::constant(0.)
        };
        Ok(Bsim4NativeGatePoint {
            external_branch,
            midgate_branch,
            relaxation_conductance_s: relaxation,
            noise_conductance_s,
        })
    }
}
