//! Exact older-release BSIM4 channel charge relaxation.
//!
//! The transient deficit is an independent normalized state, not a voltage
//! approximation or accepted history. ACNQS uses a different constitutive
//! decomposition: delayed mobile charge and channel conduction, with
//! instantaneous bulk charge and leakage.

use crate::{
    Bsim4ChargePoint, Bsim4IntrinsicPoint, Bsim4ModelDefaults, Bsim4NativeChannel,
    Bsim4NativeGatePoint, Bsim4TerminalCurrents, ModelError, bsim3_common::nqs::NQS_STATE_SCALE,
};
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

const PARTITION_MAGNITUDE_SITE: u16 = 160;

/// Equilibrium mobile charge, charge relaxation and original-drain fraction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4NativeNqsPoint<S> {
    pub equilibrium_charge_c: S,
    pub relaxation_rate_per_s: S,
    pub drain_fraction: S,
}

/// Transient NQS contributions to the normalized residual.
///
/// Intrinsic quasi-static storage is replaced by the independent state
/// equation; external overlap and junction charge remain instantaneous.
/// The currents below are added to the ordinary intrinsic conduction.
/// All quantities precede device polarity and parallel multiplicity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4NativeNqsTransient<S> {
    pub relaxation_currents: Bsim4TerminalCurrents<S>,
    pub state_current: S,
    pub state_charge: S,
}

/// Native ACNQS decomposition at the DC operating point.
///
/// Apply the single-pole response to the derivatives of delayed currents
/// and charges, and retain instantaneous derivatives. The bulk charge and
/// leakage are not delayed. Extrinsic network branches are separate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4NativeNqsAc<S> {
    pub instantaneous_currents: Bsim4TerminalCurrents<S>,
    pub delayed_currents: Bsim4TerminalCurrents<S>,
    pub instantaneous_charges: Bsim4ChargePoint<S>,
    pub delayed_charges: Bsim4ChargePoint<S>,
    pub relaxation_rate_per_s: S,
}

/// Exact BSIM4 charge deficit and AC relaxation preparation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreparedBsim4NativeNqs {
    cox_wl: f64,
    small_charge_drain_fraction: f64,
    transient: bool,
    ac: bool,
}

impl PreparedBsim4NativeNqs {
    /// Physical charge per unit of the normalized native deficit coordinate.
    pub const STATE_SCALE: f64 = NQS_STATE_SCALE;

    pub(crate) fn prepare(
        model: &Bsim4ModelDefaults,
        native: &Bsim4NativeChannel,
        transient: bool,
        ac: bool,
    ) -> Result<Option<Self>> {
        if !transient && !ac {
            return Ok(None);
        }
        let xpart = model.required("xpart")?;
        if xpart < 0. {
            // With disabled intrinsic C-V the native NQS charge/rate state
            // has no well-defined dynamic equation.
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 NQS with disabled intrinsic charge",
            ));
        }
        let size = &native.size;
        let dimensions = size.transport.binned.size;
        let cox_wl = size.material.oxide.electrical_capacitance_f_per_m2
            * dimensions.cv_width_per_finger_m
            * dimensions.fingers
            * dimensions.cv_length_m;
        if !cox_wl.is_finite() || cox_wl <= 0. {
            return Err(ModelError::InvalidPhysicalParameter("BSIM4 NQS CoxWL"));
        }
        Ok(Some(Self {
            cox_wl,
            small_charge_drain_fraction: if xpart < 0.5 {
                0.4
            } else if xpart > 0.5 {
                0.
            } else {
                0.5
            },
            transient,
            ac,
        }))
    }

    /// Compute equilibrium and relaxation using the already evaluated
    /// intrinsic and gate-network samples, with exact original-side mapping.
    ///
    /// # Errors
    /// Unavailable relaxation or nonfinite constitutive germ.
    pub fn evaluate<S: Scalar>(
        &self,
        intrinsic: &Bsim4IntrinsicPoint<S>,
        gate: &Bsim4NativeGatePoint<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4NativeNqsPoint<S>> {
        let conductance =
            gate.relaxation_conductance_s
                .ok_or(ModelError::InvalidPhysicalParameter(
                    "BSIM4 NQS gate relaxation",
                ))?;
        let relaxation_rate_per_s = conductance.scale(self.cox_wl.recip());
        let equilibrium_charge_c = -(intrinsic.charges.bulk + intrinsic.charges.gate);
        let reverse = intrinsic.channel.saturation.transport.bias.reverse;
        let drain_fraction = if guards.select(
            PARTITION_MAGNITUDE_SITE,
            GuardPredicate::Greater,
            equilibrium_charge_c.abs(),
            S::constant(1e-5 * self.cox_wl),
            true,
        ) {
            // The producer has already remapped Qd/Qs to the original
            // terminals. Use the high-end ratio and complement exactly as
            // the native branch does, including reverse mode.
            let high = if reverse {
                intrinsic.charges.source
            } else {
                intrinsic.charges.drain
            };
            let fraction = high / equilibrium_charge_c;
            if reverse {
                S::constant(1.) - fraction
            } else {
                fraction
            }
        } else {
            S::constant(if reverse {
                1. - self.small_charge_drain_fraction
            } else {
                self.small_charge_drain_fraction
            })
        };
        if !relaxation_rate_per_s.is_finite()
            || relaxation_rate_per_s.value() <= 0.
            || !equilibrium_charge_c.is_finite()
            || !drain_fraction.is_finite()
        {
            return Err(ModelError::InvalidPhysicalParameter("BSIM4 NQS germ"));
        }
        Ok(Bsim4NativeNqsPoint {
            equilibrium_charge_c,
            relaxation_rate_per_s,
            drain_fraction,
        })
    }

    /// Assemble the independent transient state equation and relaxation currents.
    ///
    /// Deficit is polarity-normalized and scaled by `STATE_SCALE`.
    /// No history or timestep policy is applied.
    ///
    /// # Errors
    /// Transient NQS disabled or nonrepresentable physical germ.
    pub fn transient<S: Scalar>(
        &self,
        point: &Bsim4NativeNqsPoint<S>,
        deficit: S,
    ) -> Result<Bsim4NativeNqsTransient<S>> {
        if !self.transient {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 transient NQS disabled",
            ));
        }
        let charge = deficit.scale(Self::STATE_SCALE);
        let state_current = point.relaxation_rate_per_s * charge;
        let state_charge = charge - point.equilibrium_charge_c;
        let drain = point.drain_fraction * state_current;
        let source = (S::constant(1.) - point.drain_fraction) * state_current;
        if ![state_current, state_charge, drain, source]
            .into_iter()
            .all(Scalar::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 transient NQS germ",
            ));
        }
        Ok(Bsim4NativeNqsTransient {
            relaxation_currents: Bsim4TerminalCurrents {
                gate: -state_current,
                drain,
                source,
                bulk: S::constant(0.),
            },
            state_current,
            state_charge,
        })
    }

    /// Separate instantaneous and single-pole delayed intrinsic AC laws.
    ///
    /// This is not the transient deficit equation's AC Schur complement:
    /// native ACNQS delays channel conductance as well as mobile charge,
    /// while bulk intrinsic charge remains instantaneous.
    ///
    /// # Errors
    /// ACNQS disabled or nonrepresentable constitutive sample.
    pub fn ac<S: Scalar>(
        &self,
        point: &Bsim4NativeNqsPoint<S>,
        intrinsic: &Bsim4IntrinsicPoint<S>,
    ) -> Result<Bsim4NativeNqsAc<S>> {
        if !self.ac {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 AC NQS disabled",
            ));
        }
        let zero = S::constant(0.);
        let channel = if intrinsic.channel.saturation.transport.bias.reverse {
            -intrinsic.channel.drain_current_a
        } else {
            intrinsic.channel.drain_current_a
        };
        let q = intrinsic.charges;
        let result = Bsim4NativeNqsAc {
            instantaneous_currents: Bsim4TerminalCurrents::assemble(
                &intrinsic.channel,
                &intrinsic.gate_tunneling,
                &intrinsic.edge_leakage,
                false,
            )?,
            delayed_currents: Bsim4TerminalCurrents {
                gate: zero,
                drain: channel,
                source: -channel,
                bulk: zero,
            },
            instantaneous_charges: Bsim4ChargePoint {
                gate: -q.bulk,
                drain: zero,
                source: zero,
                bulk: q.bulk,
            },
            delayed_charges: Bsim4ChargePoint {
                gate: -point.equilibrium_charge_c,
                drain: q.drain,
                source: q.source,
                bulk: zero,
            },
            relaxation_rate_per_s: point.relaxation_rate_per_s,
        };
        if ![
            result.instantaneous_currents.drain,
            result.instantaneous_currents.source,
        ]
        .into_iter()
        .all(Scalar::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("BSIM4 AC NQS germ"));
        }
        Ok(result)
    }
}
