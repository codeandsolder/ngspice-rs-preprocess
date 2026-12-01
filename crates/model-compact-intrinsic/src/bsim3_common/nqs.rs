//! Shared conservative BSIM3 charge relaxation and exact AC elimination.
use super::terminal::{TerminalPoint, TerminalStorage, oriented_gradient};
use model_kernel_api::taylor::{
    GuardPredicate, GuardRecorder,
    arithmetic::{Lift, Scalar},
};

/// Charge (C) per unit of the signed internal deficit coordinate. This
/// explicit numerical coordinate scale is not a terminal voltage or charge.
pub const NQS_STATE_SCALE: f64 = 1e-9;

/// Physical F/Q and Jacobians in D/G/S/B/deficit order, including multiplicity.
/// The final row is an internal relaxation equation, not electrical KCL.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NqsPoint<S = f64> {
    pub current: [S; 5],
    pub charge: [S; 5],
    pub conductance: [[S; 5]; 5],
    pub capacitance: [[S; 5]; 5],
}

/// Four-terminal intrinsic AC admittance, in physical D/G/S/B order.
#[derive(Clone, Debug, PartialEq)]
pub struct AcAdmittance {
    pub real: [[f64; 4]; 4],
    pub imaginary: [[f64; 4]; 4],
}

#[derive(Clone, Copy)]
pub struct Relaxation<S = f64> {
    pub equilibrium: S,
    pub equilibrium_gradient: [S; 4],
    pub rate: S,
    pub rate_gradient: [S; 4],
    pub partition: [S; 4],
    pub partition_gradient: [[S; 4]; 4],
}

/// The early Berkeley BSIM3 releases use a fixed 40/60 current
/// partition, even when their equilibrium XPART selects another partition.
#[derive(Clone, Copy)]
pub struct FixedRelaxation<S = f64> {
    pub sign: f64,
    pub drift_per_charge: S,
    pub diffusion: S,
    pub reverse: bool,
    pub guard_site: u16,
}

impl<S: Scalar> FixedRelaxation<S> {
    pub fn evaluate(
        self,
        q: S,
        [drain, gate, bulk]: [S; 3],
        orientation: [usize; 2],
        guards: &mut GuardRecorder<'_>,
    ) -> Option<Relaxation<S>> {
        let drift = self.drift_per_charge.abs();
        let direction = if guards.select(
            self.guard_site,
            GuardPredicate::Greater,
            q,
            S::constant(0.),
            !drift.is_zero(),
        ) {
            1.
        } else {
            -1.
        };
        let rate = q.scale(direction) * drift + self.diffusion;
        if !rate.is_finite() || rate.value() <= 0. {
            return None;
        }
        let partition = if self.reverse {
            [0.6, -1., 0.4, 0.]
        } else {
            [0.4, -1., 0.6, 0.]
        };
        // Complete the reference column after multiplying independent
        // partials by the drift germ. A mixed parameter derivative can
        // cancel at large primal values; scaling the already completed
        // reference column would lose the remaining small derivative.
        let scale = drift.scale(direction * self.sign);
        Some(Relaxation {
            equilibrium: q.scale(self.sign),
            equilibrium_gradient: oriented_gradient(orientation, drain, gate, bulk),
            rate,
            rate_gradient: oriented_gradient(
                orientation,
                drain * scale,
                gate * scale,
                bulk * scale,
            ),
            partition: partition.map(S::constant),
            partition_gradient: [[S::constant(0.); 4]; 4],
        })
    }
}

pub fn augmented<S: Scalar + Lift<P>, P: Scalar>(
    terminal: &TerminalPoint<S>,
    extrinsic: &TerminalStorage<S>,
    r: Relaxation<S>,
    deficit: S,
    m: P,
) -> NqsPoint<S> {
    let z = deficit.scale(NQS_STATE_SCALE);
    let relaxation_current = (r.rate * z).scale_by(m);
    let derivative = r.rate.scale_by(m.scale(NQS_STATE_SCALE));
    let relaxation_gradient = r.rate_gradient.map(|v| (z * v).scale_by(m));
    let mut result = NqsPoint {
        current: [S::constant(0.); 5],
        charge: [S::constant(0.); 5],
        conductance: [[S::constant(0.); 5]; 5],
        capacitance: [[S::constant(0.); 5]; 5],
    };
    for i in 0..4 {
        result.current[i] = r.partition[i].mul_add(relaxation_current, terminal.current[i]);
        result.charge[i] = extrinsic.charge[i];
        result.conductance[i][4] = r.partition[i] * derivative;
        for (j, gradient) in relaxation_gradient.into_iter().enumerate() {
            result.conductance[i][j] = r.partition[i].mul_add(
                gradient,
                r.partition_gradient[i][j].mul_add(relaxation_current, terminal.conductance[i][j]),
            );
            result.capacitance[i][j] = extrinsic.capacitance[i][j];
        }
    }
    result.current[4] = relaxation_current;
    result.charge[4] = (z - r.equilibrium).scale_by(m);
    result.conductance[4][..4].copy_from_slice(&relaxation_gradient);
    result.conductance[4][4] = derivative;
    result.capacitance[4][..4].copy_from_slice(&r.equilibrium_gradient.map(|v| v.scale_by(-m)));
    result.capacitance[4][4] = S::lift(m.scale(NQS_STATE_SCALE));
    result
}

// Real/imaginary parts of 1/(1+j*x), and x^2/(1+x^2). The reciprocal
// branch avoids overflow in the high-frequency limit.
pub fn response(x: f64) -> [f64; 3] {
    if x <= 1. {
        let denominator = x.mul_add(x, 1.);
        [1. / denominator, -x / denominator, x * x / denominator]
    } else {
        let inverse = x.recip();
        let denominator = inverse.mul_add(inverse, 1.);
        [
            inverse * inverse / denominator,
            -inverse / denominator,
            1. / denominator,
        ]
    }
}

pub fn ac_relaxation(
    terminal: &TerminalPoint,
    extrinsic: &TerminalStorage,
    r: Relaxation,
    omega: f64,
    m: f64,
) -> AcAdmittance {
    let [_, imaginary, high_pass] = response(omega / r.rate);
    let mut result = AcAdmittance {
        real: terminal.conductance,
        imaginary: extrinsic.capacitance.map(|row| row.map(|v| omega * v)),
    };
    for i in 0..4 {
        for j in 0..4 {
            let gain = m * r.partition[i] * r.rate * r.equilibrium_gradient[j];
            result.real[i][j] = gain.mul_add(high_pass, result.real[i][j]);
            result.imaginary[i][j] = gain.mul_add(-imaginary, result.imaginary[i][j]);
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use model_kernel_api::taylor::arithmetic::Series;

    #[test]
    fn fixed_relaxation_completes_reference_after_parameter_scaling() {
        let partial = Series::from_coefficients([1., -1.]).unwrap();
        let small = f64::EPSILON;
        let bulk = Series::constant(small);
        let drift = Series::from_coefficients([1., 1.]).unwrap();
        for orientation in [[0, 2], [2, 0]] {
            let result = FixedRelaxation {
                sign: 1.,
                drift_per_charge: drift,
                diffusion: Series::constant(1.),
                reverse: orientation == [2, 0],
                guard_site: 60,
            }
            .evaluate(
                Series::constant(1.),
                [partial, partial, bulk],
                orientation,
                &mut GuardRecorder::disabled(),
            )
            .unwrap();
            let [high, low] = orientation;
            // Each large independent product has exactly zero first
            // coefficient. The tiny bulk derivative is preserved even
            // though the primal reference column rounds 2+eps to 2.
            assert_eq!(result.rate_gradient[high].coefficient(1), 0.);
            assert_eq!(result.rate_gradient[1].coefficient(1), 0.);
            assert_eq!(result.rate_gradient[3].coefficient(1), small);
            assert_eq!(result.rate_gradient[low].coefficient(1), -small);
        }
    }
}
