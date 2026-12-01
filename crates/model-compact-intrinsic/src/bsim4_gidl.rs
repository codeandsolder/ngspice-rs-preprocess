//! Native gate-induced leakage at the original drain and source edges.
//!
//! The physical edges do not follow the mode-selected channel. Release
//! 4.5.0 shares the drain-side parameters, 4.6.4 has separate source
//! parameters, and 4.7.0 adds the exponential body-bias model.

use crate::{
    Bsim4Bias, Bsim4BiasPoint, Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4NativeChannel,
    Bsim4Revision, ModelError, PreparedBsim4Bias,
};
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

const EXP_LIMIT: f64 = 100.;
const EXP_MIN: f64 = 3.720_075_976e-44;
const EXP_MAX: f64 = 2.688_117_142e43;

/// Original diffusion-to-bulk currents in polarity-normalized coordinates.
/// Finger count is included; parallel instance multiplicity is not.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4GidlPoint<S> {
    pub drain_to_bulk_a: S,
    pub source_to_bulk_a: S,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum BodyLaw {
    Cubic { coefficient: f64 },
    Exponential { offset: f64, numerator: f64 },
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Edge {
    prefactor: f64,
    inverse_length: f64,
    field_barrier: f64,
    field_offset: f64,
    gate_weight: f64,
    body: BodyLaw,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Edges {
    drain: Option<Edge>,
    source: Option<Edge>,
}

/// Immutable edge leakage evaluator sharing the native poly-depletion law.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreparedBsim4Gidl {
    bias: PreparedBsim4Bias,
    edges: Edges,
}

impl Bsim4InstanceDefaults<'_> {
    /// Prepare gate-induced leakage at the native operating temperature.
    ///
    /// # Errors
    /// Invalid physical parameters or nonrepresentable preparation.
    pub fn prepare_gidl(&self, temperature_k: f64) -> Result<PreparedBsim4Gidl> {
        let native = self.prepare_native_channel(temperature_k)?;
        Ok(PreparedBsim4Gidl {
            bias: PreparedBsim4Bias::new(self.model(), &native)?,
            edges: Edges::new(self.model(), &native)?,
        })
    }
}

impl PreparedBsim4Gidl {
    /// Evaluate original-terminal leakage with the shared scalar or Taylor
    /// bias law.
    ///
    /// # Errors
    /// Nonrepresentable bias or edge leakage germ.
    pub fn evaluate<S: Scalar>(
        &self,
        voltages: Bsim4Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4GidlPoint<S>> {
        let bias = self.bias.evaluate(voltages, guards)?;
        self.edges.evaluate(voltages, bias, guards)
    }
}

#[derive(Clone, Copy)]
struct Names {
    amplitude: &'static str,
    barrier: &'static str,
    body: &'static str,
    onset: &'static str,
    gate: &'static str,
    offset: &'static str,
    exponent: &'static str,
}

const DRAIN: Names = Names {
    amplitude: "agidl",
    barrier: "bgidl",
    body: "cgidl",
    onset: "egidl",
    gate: "rgidl",
    offset: "fgidl",
    exponent: "kgidl",
};
const SOURCE: Names = Names {
    amplitude: "agisl",
    barrier: "bgisl",
    body: "cgisl",
    onset: "egisl",
    gate: "rgisl",
    offset: "fgisl",
    exponent: "kgisl",
};

impl Edges {
    pub(crate) fn new(model: &Bsim4ModelDefaults, native: &Bsim4NativeChannel) -> Result<Self> {
        let exponential =
            model.revision() == Bsim4Revision::V470 && matches!(model.required("gidlmod")?, 1.);
        let drain = Edge::new(native, DRAIN, exponential)?;
        let source = if model.revision() == Bsim4Revision::V450 {
            drain
        } else {
            Edge::new(native, SOURCE, exponential)?
        };
        Ok(Self { drain, source })
    }

    pub(crate) fn evaluate<S: Scalar>(
        self,
        input: Bsim4Bias<S>,
        bias: Bsim4BiasPoint<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4GidlPoint<S>> {
        let drain = self.drain.map_or_else(
            || S::constant(0.),
            |edge| {
                edge.evaluate(
                    input.drain,
                    bias.effective_gate_source_v,
                    input.bulk - input.drain,
                    32,
                    guards,
                )
            },
        );
        let source = self.source.map_or_else(
            || S::constant(0.),
            |edge| {
                edge.evaluate(
                    -input.drain,
                    bias.effective_gate_drain_v,
                    input.bulk,
                    38,
                    guards,
                )
            },
        );
        if !drain.is_finite() || !source.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter("BSIM4 GIDL germ"));
        }
        Ok(Bsim4GidlPoint {
            drain_to_bulk_a: drain,
            source_to_bulk_a: source,
        })
    }
}

impl Edge {
    fn new(native: &Bsim4NativeChannel, names: Names, exponential: bool) -> Result<Option<Self>> {
        let size = &native.size;
        let binned = &size.transport.binned;
        let get = |name| {
            binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let amplitude = get(names.amplitude)?;
        let barrier = get(names.barrier)?;
        let coefficient = get(names.body)?;
        if amplitude <= 0.
            || barrier <= 0.
            || if exponential {
                coefficient < 0.
            } else {
                coefficient <= 0.
            }
        {
            return Ok(None);
        }
        let material = size.material;
        let thickness = material.oxide.electrical_thickness_m;
        let length = if material.semiconductor.custom_material {
            material.semiconductor.permittivity_f_per_m
                / material.oxide.electrical_permittivity_f_per_m
                * thickness
        } else {
            3. * thickness
        };
        let flatband = if material.semiconductor.custom_material {
            size.depletion.source_drain_flatband_v
        } else {
            0.
        };
        let (body, gate_weight) = if exponential {
            (
                BodyLaw::Exponential {
                    offset: get(names.offset)?,
                    numerator: get(names.exponent)?,
                },
                get(names.gate)?,
            )
        } else {
            (BodyLaw::Cubic { coefficient }, 1.)
        };
        Ok(Some(Self {
            prefactor: amplitude * binned.size.junction_width_per_finger_m * binned.size.fingers,
            inverse_length: length.recip(),
            field_barrier: barrier,
            field_offset: flatband - get(names.onset)?,
            gate_weight,
            body,
        }))
    }

    fn evaluate<S: Scalar>(
        self,
        drain: S,
        gate: S,
        bulk: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> S {
        let field = (drain - gate.scale(self.gate_weight))
            .offset(self.field_offset)
            .scale(self.inverse_length);
        if !guards.select(site, GuardPredicate::Greater, field, S::constant(0.), true) {
            return S::constant(0.);
        }
        let factor = if guards.select(
            site + 1,
            GuardPredicate::Greater,
            field,
            S::constant(self.field_barrier / EXP_LIMIT),
            true,
        ) {
            (S::constant(-self.field_barrier) / field).exp()
        } else {
            S::constant(EXP_MIN)
        };
        field.scale(self.prefactor) * factor * self.body.evaluate(bulk, site + 2, guards)
    }
}

impl BodyLaw {
    fn evaluate<S: Scalar>(self, bulk: S, site: u16, guards: &mut GuardRecorder<'_>) -> S {
        match self {
            Self::Cubic { coefficient } => {
                if guards.select(site, GuardPredicate::Greater, bulk, S::constant(0.), true) {
                    S::constant(0.)
                } else {
                    let cube = -bulk * bulk * bulk;
                    cube / cube.offset(coefficient)
                }
            }
            Self::Exponential { offset, numerator } => {
                let denominator = bulk.offset(-offset);
                let positive = guards.select(
                    site,
                    GuardPredicate::Greater,
                    denominator,
                    S::constant(0.),
                    true,
                );
                let negative = guards.select(
                    site + 1,
                    GuardPredicate::Less,
                    denominator,
                    S::constant(0.),
                    true,
                );
                if !positive && !negative {
                    // The native point at the pole explicitly selects the
                    // upper exponential limit, even when KGIDL is zero.
                    return S::constant(EXP_MAX);
                }
                if denominator.value() == 0. {
                    // At the pole, the directional germ selects the
                    // one-sided limit. exp(-c/t) is flat to finite order.
                    return S::constant(if numerator == 0. {
                        1.
                    } else if (numerator > 0.) == positive {
                        EXP_MAX
                    } else {
                        0.
                    });
                }
                let boundary = denominator.scale(EXP_LIMIT);
                let predicate = if positive {
                    GuardPredicate::Less
                } else {
                    GuardPredicate::Greater
                };
                if guards.select(site + 2, predicate, S::constant(numerator), boundary, true) {
                    (S::constant(numerator) / denominator).exp()
                } else {
                    S::constant(EXP_MAX)
                }
            }
        }
    }
}
