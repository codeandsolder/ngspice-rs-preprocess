//! Native overlap storage in original terminal coordinates, independent of
//! channel direction. With RGATEMOD=3 the caller supplies the midgate node.

use crate::{
    Bsim4Bias, Bsim4Electrostatics, Bsim4InstanceDefaults, Bsim4ModelDefaults, ModelError,
    bsim3_common::charge::overlap_cv,
};
use model_kernel_api::taylor::arithmetic::Scalar;

type Result<T> = std::result::Result<T, ModelError>;

/// One gate-to-terminal overlap branch, including finger multiplicity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4OverlapBranch<S> {
    pub charge_c: S,
    pub capacitance_f: S,
}

/// Overlap storage branches; positive charge resides on the gate-side node.
/// Parallel instance multiplicity is not applied.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4OverlapPoint<S> {
    pub drain: Bsim4OverlapBranch<S>,
    pub source: Bsim4OverlapBranch<S>,
    pub bulk: Bsim4OverlapBranch<S>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Edge {
    Linear(f64),
    Smooth { base: f64, extra: f64, kappa: f64 },
}

impl Edge {
    fn evaluate<S: Scalar>(self, voltage: S) -> Bsim4OverlapBranch<S> {
        let (capacitance_f, charge_c) = match self {
            Self::Linear(capacitance) => (S::constant(capacitance), voltage.scale(capacitance)),
            Self::Smooth { base, extra, kappa } => overlap_cv(voltage, base, extra, kappa),
        };
        Bsim4OverlapBranch {
            charge_c,
            capacitance_f,
        }
    }
}

/// Immutable native overlap storage; shares the physical smooth overlap law
/// with the earlier BSIM generation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreparedBsim4Overlap {
    edges: [Edge; 2],
    bulk: Edge,
}

impl Bsim4InstanceDefaults<'_> {
    /// Prepare overlap storage at the native operating temperature.
    /// # Errors
    /// Invalid dimensions, coefficients or nonrepresentable preparation.
    pub fn prepare_overlap(&self, temperature_k: f64) -> Result<PreparedBsim4Overlap> {
        let native = self.prepare_native_channel(temperature_k)?;
        PreparedBsim4Overlap::new(self.model(), &native.size)
    }
}

impl PreparedBsim4Overlap {
    pub(crate) fn new(model: &Bsim4ModelDefaults, size: &Bsim4Electrostatics) -> Result<Self> {
        let binned = &size.transport.binned;
        let [drain, source, bulk] = size.overlap_capacitances_f;
        let fingers = binned.size.fingers;
        let width = binned.size.cv_width_per_finger_m;
        let linear = model.required("capmod")? == 0.;
        let edge = |base: f64, extra: &'static str, kappa: &'static str| -> Result<Edge> {
            let base = base * fingers;
            if !base.is_finite() {
                return Err(ModelError::InvalidPhysicalParameter("overlap base"));
            }
            if linear {
                return Ok(Edge::Linear(base));
            }
            let extra = binned
                .get(extra)
                .ok_or(ModelError::InvalidPhysicalParameter(extra))?
                * width
                * fingers;
            // All three native releases unconditionally reset size-binned
            // CKAPPAS/CKAPPAD below 0.02 in the model check.
            let kappa = binned
                .get(kappa)
                .ok_or(ModelError::InvalidPhysicalParameter(kappa))?
                .max(0.02);
            if !extra.is_finite() || !kappa.is_finite() {
                return Err(ModelError::InvalidPhysicalParameter("overlap edge"));
            }
            Ok(Edge::Smooth { base, extra, kappa })
        };
        Ok(Self {
            edges: [
                edge(drain, "cgdl", "ckappad")?,
                edge(source, "cgsl", "ckappas")?,
            ],
            bulk: Edge::Linear(bulk),
        })
    }

    /// Evaluate using polarity-normalized gate (or midgate), drain and bulk
    /// voltages relative to the original source. No channel-mode remapping.
    /// # Errors
    /// Nonrepresentable charge or capacitance germ.
    pub fn evaluate<S: Scalar>(&self, bias: Bsim4Bias<S>) -> Result<Bsim4OverlapPoint<S>> {
        let result = Bsim4OverlapPoint {
            drain: self.edges[0].evaluate(bias.gate - bias.drain),
            source: self.edges[1].evaluate(bias.gate),
            bulk: self.bulk.evaluate(bias.gate - bias.bulk),
        };
        if [result.drain, result.source, result.bulk]
            .into_iter()
            .any(|branch| !branch.charge_c.is_finite() || !branch.capacitance_f.is_finite())
        {
            return Err(ModelError::InvalidPhysicalParameter("overlap storage"));
        }
        Ok(result)
    }
}
