//! Saturation voltage, effective drain bias and velocity overshoot for
//! the three exact native BSIM4 releases.

use crate::bsim4_native_channel::Bsim4Prerequisite;
use crate::{
    Bsim4Bias, Bsim4ChannelTransportPoint, Bsim4InstanceDefaults, Bsim4ModelDefaults,
    Bsim4NativeChannel, Bsim4Revision, ModelError, PreparedBsim4ChannelTransport,
};
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

/// Saturation stage outputs in mode-selected coordinates.
///
/// Electric field and field-length are intentionally distinct: the 4.5.0 overshoot law
/// updates only the latter, whereas subsequent releases update both.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4SaturationPoint<S> {
    pub transport: Bsim4ChannelTransportPoint<S>,
    pub lambda: S,
    pub saturation_drain_v: S,
    pub effective_drain_v: S,
    pub excess_drain_v: S,
    pub overshoot_factor: S,
    pub saturation_field_v_per_m: S,
    pub saturation_field_length_v: S,
    pub saturation_early_v: S,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Lambda {
    Constant(f64),
    Rising { a1: f64, headroom: f64 },
    Falling { a1: f64, a2: f64 },
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Overshoot {
    length_coefficient: f64,
    lateral_scale: f64,
    update_field: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Saturation {
    lambda: Lambda,
    delta: f64,
    twice_thermal_voltage: f64,
    inverse_length: f64,
    overshoot: Option<Overshoot>,
}

/// Immutable native saturation preparation; reuses the same transport
/// and electrostatic stages for point and Taylor evaluation.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedBsim4Saturation {
    transport: PreparedBsim4ChannelTransport,
    saturation: Saturation,
}

impl Bsim4InstanceDefaults<'_> {
    /// Prepare a native occurrence through the saturation-voltage law.
    ///
    /// # Errors
    /// Invalid physical parameters or nonrepresentable preparation.
    pub fn prepare_saturation(&self, temperature_k: f64) -> Result<PreparedBsim4Saturation> {
        let native = self.prepare_native_channel(temperature_k)?;
        PreparedBsim4Saturation::new(self.model(), &native)
    }
}

impl PreparedBsim4Saturation {
    pub(crate) fn new(model: &Bsim4ModelDefaults, native: &Bsim4NativeChannel) -> Result<Self> {
        Ok(Self {
            transport: PreparedBsim4ChannelTransport::new(model, native)?,
            saturation: Saturation::new(model, native)?,
        })
    }

    /// Evaluate the exact saturation law using the common physical germ.
    ///
    /// # Errors
    /// Nonrepresentable bias, transport or saturation quantities.
    pub fn evaluate<S: Scalar>(
        &self,
        bias: Bsim4Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4SaturationPoint<S>> {
        let transport = self.transport.evaluate(bias, guards)?;
        self.saturation.evaluate(transport, guards)
    }
}

impl Lambda {
    fn new(model: &Bsim4ModelDefaults, a1: f64, a2: f64) -> Result<Self> {
        let (a1, a2) = if matches!(model.required("paramchk")?, 1.) {
            if a2 > 1. {
                (0., 1.)
            } else {
                (a1, a2.max(0.01))
            }
        } else {
            (a1, a2)
        };
        Ok(if a1 == 0. {
            Self::Constant(a2)
        } else if a1 > 0. {
            Self::Rising {
                a1,
                headroom: 1. - a2,
            }
        } else {
            Self::Falling { a1, a2 }
        })
    }

    fn evaluate<S: Scalar>(self, overdrive: S) -> S {
        match self {
            Self::Constant(a2) => S::constant(a2),
            Self::Rising { a1, headroom } => {
                let x = overdrive.scale(-a1).offset(headroom - 0.0001);
                S::constant(1.) - (x + (x * x).offset(0.0004 * headroom).sqrt()).scale(0.5)
            }
            Self::Falling { a1, a2 } => {
                let x = overdrive.scale(a1).offset(a2 - 0.0001);
                (x + (x * x).offset(0.0004 * a2).sqrt()).scale(0.5)
            }
        }
    }
}

impl Saturation {
    fn new(model: &Bsim4ModelDefaults, native: &Bsim4NativeChannel) -> Result<Self> {
        let size = &native.size;
        let binned = &size.transport.binned;
        let get = |name| {
            binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let lambda = Lambda::new(model, get("a1")?, get("a2")?)?;
        let delta = get("delta")?;
        if delta < 0. || !delta.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter("DELTA"));
        }
        let length = binned.size.dc_length_m;
        let overshoot = if model.is_given("lambda") == Some(true) && model.required("lambda")? > 0.
        {
            Some(Overshoot {
                length_coefficient: get("lambda")? / length,
                lateral_scale: size.depletion.lateral_length_m,
                update_field: model.revision() != Bsim4Revision::V450,
            })
        } else {
            None
        };
        Ok(Self {
            lambda,
            delta,
            twice_thermal_voltage: 2. * size.material.semiconductor.operating_thermal_voltage_v,
            inverse_length: length.recip(),
            overshoot,
        })
    }

    fn evaluate<S: Scalar>(
        self,
        transport: Bsim4ChannelTransportPoint<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4SaturationPoint<S>> {
        let bulk = transport.bulk_factor;
        let overdrive = transport.bias.effective_overdrive_v;
        let drain = transport.bias.drain_v;
        let lambda = self.lambda.evaluate(overdrive);
        let gate = overdrive.offset(self.twice_thermal_voltage);
        let velocity_resistance =
            transport.velocity_oxide_width * transport.internal_resistance_ohm;
        let base_field_length = transport.saturation_field_length_v;
        let sat = saturation_voltage(bulk, gate, lambda, velocity_resistance, base_field_length);
        let effective = effective_drain(sat, drain, self.delta, guards);
        let excess = drain - effective;
        let base_field = base_field_length.scale(self.inverse_length);
        let (overshoot, field) = self.overshoot.map_or_else(
            || (S::constant(1.), base_field),
            |law| law.evaluate(transport.mobility_m2_per_vs, excess, base_field),
        );
        let field_length = base_field_length * overshoot;
        let channel_factor = S::constant(1.) - bulk * sat.scale(0.5) / gate;
        let early =
            ((velocity_resistance * overdrive * channel_factor).scale(2.) + field_length + sat)
                / (lambda.recip().scale(2.).offset(-1.) + velocity_resistance * bulk);
        if ![
            lambda,
            sat,
            effective,
            excess,
            overshoot,
            field,
            field_length,
            early,
        ]
        .into_iter()
        .all(Scalar::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 saturation germ",
            ));
        }
        Ok(Bsim4SaturationPoint {
            transport,
            lambda,
            saturation_drain_v: sat,
            effective_drain_v: effective,
            excess_drain_v: excess,
            overshoot_factor: overshoot,
            saturation_field_v_per_m: field,
            saturation_field_length_v: field_length,
            saturation_early_v: early,
        })
    }
}

fn saturation_voltage<S: Scalar>(bulk: S, gate: S, lambda: S, resistance: S, field_length: S) -> S {
    let inverse_lambda = lambda.recip();
    let bulk_resistance = bulk * resistance;
    let a = (bulk * (bulk_resistance + inverse_lambda.offset(-1.))).scale(2.);
    let b = gate * inverse_lambda.scale(2.).offset(-1.)
        + bulk * field_length
        + (gate * bulk_resistance).scale(3.);
    let c = gate * (field_length + (gate * resistance).scale(2.));
    let discriminant = b.mul_add(b, -(a * c).scale(2.)).sqrt();
    // Rationalize the selected quadratic root, including the exact A=0
    // linear limit. For negative B use the original equivalent expression
    // to avoid cancellation. This is numerical, not a physical guard.
    if b.value() >= 0. {
        c.scale(2.) / (b + discriminant)
    } else {
        (b - discriminant) / a
    }
}

fn effective_drain<S: Scalar>(sat: S, drain: S, delta: f64, guards: &mut GuardRecorder<'_>) -> S {
    if delta == 0. {
        // With zero smoothing the constitutive law is the exact minimum;
        // record its surface rather than differentiate sqrt(x*x) at zero.
        if guards.select(23, GuardPredicate::Less, drain, sat, true) {
            drain
        } else {
            sat
        }
    } else {
        let difference = sat - drain.offset(delta);
        let root = difference.mul_add(difference, sat.scale(4. * delta)).sqrt();
        // Equivalent to the reference's two branches, without subtractive
        // cancellation at Vds=0 or a synthetic zero-drain special case.
        (sat * drain).scale(2.) / (sat + drain.offset(delta) + root)
    }
}

impl Overshoot {
    fn evaluate<S: Scalar>(self, mobility: S, excess: S, field: S) -> (S, S) {
        let x = excess / field.scale(self.lateral_scale);
        let numerator = x * x.offset(2.);
        let smooth = numerator / numerator.offset(2.);
        let factor = (S::constant(self.length_coefficient) / mobility * smooth).offset(1.);
        (
            factor,
            if self.update_field {
                field * factor
            } else {
                field
            },
        )
    }
}

impl Bsim4Prerequisite for PreparedBsim4Saturation {
    type Point<S: Scalar> = Bsim4SaturationPoint<S>;

    fn evaluate_stage<S: Scalar>(
        &self,
        voltages: Bsim4Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Self::Point<S>> {
        self.evaluate(voltages, guards)
    }
}
