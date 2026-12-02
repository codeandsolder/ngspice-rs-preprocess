//! Native bias-dependent external source/drain series branches.
//!
//! The three exact older releases use the same physical law. Terminal
//! identities do not reverse with channel mode.

use crate::{
    Bsim4Bias, Bsim4NativeChannel, Bsim4NativeSeriesConnection, Bsim4NativeSeriesLaw, ModelError,
};
use model_kernel_api::taylor::arithmetic::Scalar;

type Result<T> = std::result::Result<T, ModelError>;

/// Conductance and current entering each original external terminal.
///
/// Drain/source order, polarity-normalized voltage drops, before M.
/// An aliased terminal has no physical series branch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4NativeSeriesPoint<S> {
    pub conductance_s: S,
    pub current_a: S,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct ExternalResistance {
    minimum: f64,
    half_base: f64,
    gate: f64,
    body: f64,
    flatband: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Branch {
    Aliased,
    Ohmic(f64),
    BiasDependent {
        base_resistance: f64,
        resistance: ExternalResistance,
    },
}

/// Temperature- and geometry-prepared original drain/source series laws.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreparedBsim4NativeSeries([Branch; 2]);

impl PreparedBsim4NativeSeries {
    pub(crate) fn new(
        native: &Bsim4NativeChannel,
        law: Bsim4NativeSeriesLaw,
        connections: [Bsim4NativeSeriesConnection; 2],
    ) -> Result<Self> {
        let size = &native.size;
        let transport = &size.transport;
        let get = |name| {
            transport
                .binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let branch = |index: usize| -> Result<_> {
            let Bsim4NativeSeriesConnection::Prime { resistance_ohm, .. } = connections[index]
            else {
                return Ok(Branch::Aliased);
            };
            Ok(match law {
                Bsim4NativeSeriesLaw::Ohmic => {
                    let conductance = resistance_ohm.recip();
                    if !conductance.is_finite() || conductance <= 0. {
                        return Err(ModelError::InvalidPhysicalParameter(
                            "BSIM4 series conductance",
                        ));
                    }
                    Branch::Ohmic(conductance)
                }
                Bsim4NativeSeriesLaw::BiasDependent => {
                    let [base, minimum] = transport.resistance.external[index];
                    Branch::BiasDependent {
                        base_resistance: resistance_ohm,
                        resistance: ExternalResistance {
                            minimum,
                            half_base: base * 0.5,
                            gate: get("prwg")?,
                            body: get("prwb")?,
                            flatband: size.depletion.source_drain_flatband_v,
                        },
                    }
                }
            })
        };
        Ok(Self([branch(0)?, branch(1)?]))
    }

    /// Evaluate original-terminal series currents on a physical germ.
    ///
    /// The intrinsic bias is referenced to source prime, and the two
    /// normalized voltage drops are external minus prime (drain/source).
    /// The bulk coordinate is the intrinsic bulk, not a local diode contact.
    /// No solver row, polarity factor or parallel multiplier is applied.
    ///
    /// # Errors
    /// Singular or nonfinite constitutive germ or invalid conductance.
    pub fn evaluate<S: Scalar>(
        &self,
        intrinsic: Bsim4Bias<S>,
        drops: [S; 2],
    ) -> Result<[Option<Bsim4NativeSeriesPoint<S>>; 2]> {
        let drain = self.0[0].evaluate(
            intrinsic.gate - intrinsic.drain,
            intrinsic.bulk - intrinsic.drain,
            drops[0],
        )?;
        let source = self.0[1].evaluate(intrinsic.gate, intrinsic.bulk, drops[1])?;
        Ok([drain, source])
    }
}

/// Cancellation-resistant positive smooth part, x + sqrt(x² + delta).
/// The two algebraically identical forms have identical physical germs.
fn smooth_positive<S: Scalar>(x: S, delta: f64) -> S {
    let root = (x * x).offset(delta).sqrt();
    if x.value() < 0. {
        S::constant(delta) / (root - x)
    } else {
        x + root
    }
}

impl ExternalResistance {
    fn evaluate<S: Scalar>(self, gate: S, bulk: S) -> S {
        let effective = smooth_positive(gate.offset(-self.flatband), 1e-4).scale(0.5);
        let raw = effective.scale(self.gate).offset(1.).recip() - bulk.scale(self.body);
        smooth_positive(raw, 0.01)
            .scale(self.half_base)
            .offset(self.minimum)
    }
}

impl Branch {
    fn evaluate<S: Scalar>(
        self,
        gate: S,
        bulk: S,
        drop: S,
    ) -> Result<Option<Bsim4NativeSeriesPoint<S>>> {
        let conductance_s = match self {
            Self::Aliased => return Ok(None),
            Self::Ohmic(base) => S::constant(base),
            Self::BiasDependent {
                base_resistance,
                resistance,
            } => {
                let added = resistance.evaluate(gate, bulk);
                // Sum series resistances before inversion. This avoids
                // overflowing a conductance-times-resistance product.
                added.offset(base_resistance).recip()
            }
        };
        let current_a = conductance_s * drop;
        if conductance_s.value() <= 0. || !conductance_s.is_finite() || !current_a.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 external series germ",
            ));
        }
        Ok(Some(Bsim4NativeSeriesPoint {
            conductance_s,
            current_a,
        }))
    }
}
