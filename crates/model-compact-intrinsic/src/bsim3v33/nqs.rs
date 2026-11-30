//! Shared BSIM3 charge relaxation (b3ld.c/b3acld.c and b3v32ld.c/b3v32acld.c).
//!
//! The caller owns the state coordinate, initialization and integration. The
//! constitutive evaluator is history-free, including its exact first derivatives.

use super::terminal::{extrinsic_storage, intrinsic_capacitance, oriented_gradient};
use super::{
    Bias, ChargeEvaluation, Error, Point, PreparedInstance, Result, TerminalPoint, TerminalStorage,
};

/// Charge (C) per unit of the signed internal deficit coordinate. This is
/// Berkeley's q-node scaling, not an electrical voltage or terminal charge.
pub const NQS_STATE_SCALE: f64 = 1e-9;

/// Physical F/Q and Jacobians in D/G/S/B/deficit order, including multiplicity.
/// The final row is an internal relaxation equation, not electrical KCL.
#[derive(Clone, Debug, PartialEq)]
pub struct NqsPoint {
    pub current: [f64; 5],
    pub charge: [f64; 5],
    pub conductance: [[f64; 5]; 5],
    pub capacitance: [[f64; 5]; 5],
}

/// Four-terminal intrinsic AC admittance, in physical D/G/S/B order.
#[derive(Clone, Debug, PartialEq)]
pub struct AcAdmittance {
    pub real: [[f64; 4]; 4],
    pub imaginary: [[f64; 4]; 4],
}

#[derive(Clone, Copy)]
struct Relaxation {
    equilibrium: f64,
    equilibrium_gradient: [f64; 4],
    rate: f64,
    rate_gradient: [f64; 4],
    partition: [f64; 4],
    partition_gradient: [[f64; 4]; 4],
}

impl Relaxation {
    fn new(
        model: &PreparedInstance,
        charge: &ChargeEvaluation,
        orientation: [usize; 2],
    ) -> Result<Self> {
        let setup = model.setup();
        let sign = f64::from(setup.polarity);
        let q = charge.qinv;
        let [gate, drain, bulk] = charge.qinv_gradient;
        let gradient = oriented_gradient(orientation, drain, gate, bulk);
        let drift = setup.tconst * q;
        let rate = drift.abs() + 16. * setup.u0temp * model.temperature.vtm / setup.leff_cv.powi(2);
        if !rate.is_finite() || rate <= 0. {
            return Err(Error::Domain("invalid BSIM3 charge relaxation rate".into()));
        }
        let rate_gradient = gradient.map(|v| sign * setup.tconst * if drift > 0. { v } else { -v });
        let cox_wl = model.model.oxide_capacitance * setup.weff_cv * setup.leff_cv;
        let (fraction, fraction_gradient) = partition(
            model.model.values.xpart.value,
            cox_wl,
            charge,
            sign,
            orientation,
        );
        let [high, low] = orientation;
        let mut partition = [0., -1., 0., 0.];
        partition[high] = fraction;
        partition[low] = 1. - fraction;
        let mut partition_gradient = [[0.; 4]; 4];
        partition_gradient[high] = fraction_gradient;
        partition_gradient[low] = fraction_gradient.map(|v| -v);
        Ok(Self {
            equilibrium: sign * q,
            equilibrium_gradient: gradient,
            rate,
            rate_gradient,
            partition,
            partition_gradient,
        })
    }
}

fn partition(
    xpart: f64,
    cox_wl: f64,
    charge: &ChargeEvaluation,
    sign: f64,
    orientation: [usize; 2],
) -> (f64, [f64; 4]) {
    let small_charge_partition = if xpart < 0.5 {
        0.4
    } else if xpart > 0.5 {
        0.
    } else {
        // The symmetric law assigns exactly half the mobile charge to each
        // end for all bias, including in the small-charge limit.
        return (0.5, [0.; 4]);
    };
    let q = charge.qinv;
    if q.abs() <= 1e-5 * cox_wl {
        (small_charge_partition, [0.; 4])
    } else {
        let fraction = charge.qdrn / q;
        let [gate, drain, bulk] = std::array::from_fn(|j| {
            let q_gradient = charge.qinv_gradient[j];
            let drain_gradient = q_gradient - charge.qsrc_gradient[j];
            sign * (-fraction).mul_add(q_gradient, drain_gradient) / q
        });
        (fraction, oriented_gradient(orientation, drain, gate, bulk))
    }
}

const fn orientation(point: &Point) -> [usize; 2] {
    if point.dc.mode >= 0 { [0, 2] } else { [2, 0] }
}

impl PreparedInstance {
    fn dynamic_sample(&self, voltage: [f64; 4], gmin: f64) -> Result<(Bias, Point)> {
        self.charge_mode().require_dynamic()?;
        let bias = self.normalized_bias(voltage);
        let point = self.evaluate_with_charge(bias, gmin, true)?;
        Ok((bias, point))
    }

    fn instantaneous_storage(&self, bias: Bias, charge: &ChargeEvaluation) -> TerminalStorage {
        extrinsic_storage(
            charge,
            bias.vgs - bias.vbs,
            f64::from(self.setup().polarity),
            self.setup().multiplier,
        )
    }

    /// Evaluate the transient NQS augmented constitutive equations at a
    /// signed physical charge-deficit coordinate (zero at DC equilibrium).
    /// No history or timestep policy is used.
    /// # Errors
    /// NQS disabled, unqualified charge selector, or nonfinite equations.
    pub fn nqs_point(&self, voltage: [f64; 4], deficit: f64, gmin: f64) -> Result<NqsPoint> {
        self.nqs_point_observed(voltage, deficit, gmin)
            .map(|(point, _)| point)
    }

    /// Assemble the augmented point and its original constitutive sample.
    /// Intrinsic equilibrium charge observations are not terminal storage.
    /// # Errors
    /// NQS disabled or invalid physical equations.
    pub fn nqs_point_observed(
        &self,
        voltage: [f64; 4],
        deficit: f64,
        gmin: f64,
    ) -> Result<(NqsPoint, Point)> {
        if self.setup().nqs_mod != 1 || !deficit.is_finite() {
            return Err(Error::Domain(
                "BSIM3 NQS requires enabled transient state and finite deficit".into(),
            ));
        }
        let (bias, point) = self.dynamic_sample(voltage, gmin)?;
        let charge = charge_of(&point)?;
        let terminal = self.conductive_terminal(&point.dc, 1.);
        let extrinsic = self.instantaneous_storage(bias, charge);
        let relaxation = Relaxation::new(self, charge, orientation(&point))?;
        let result = augmented(
            &terminal,
            &extrinsic,
            relaxation,
            deficit,
            self.setup().multiplier,
        );
        if !result
            .current
            .iter()
            .chain(&result.charge)
            .chain(result.conductance.iter().flatten())
            .chain(result.capacitance.iter().flatten())
            .all(|v| v.is_finite())
        {
            return Err(Error::Domain("nonfinite BSIM3 augmented NQS point".into()));
        }
        Ok((result, point))
    }

    /// Time-domain storage without a deficit coordinate, including ACNQS-only
    /// occurrences. The independent frequency law never replaces this charge.
    /// # Errors
    /// An unavailable charge law or a required augmented state.
    pub fn dynamic_terminal_point_observed(
        &self,
        voltage: [f64; 4],
        gmin: f64,
    ) -> Result<(TerminalPoint, Point)> {
        if self.charge_mode().transient_nqs() {
            return Err(Error::Domain(
                "BSIM3 transient NQS requires a deficit coordinate".into(),
            ));
        }
        let (bias, point) = self.dynamic_sample(voltage, gmin)?;
        let terminal = self.terminal_from_sample(bias, &point)?;
        Ok((terminal, point))
    }

    /// Exact native small-signal response with the equilibrium deficit state
    /// eliminated. ACNQS and transient NQS are distinct physical selectors.
    /// # Errors
    /// Invalid frequency or unqualified storage law.
    pub fn ac_admittance(&self, voltage: [f64; 4], omega: f64, gmin: f64) -> Result<AcAdmittance> {
        if !omega.is_finite() || omega < 0. {
            return Err(Error::Domain("invalid BSIM3 angular frequency".into()));
        }
        let (bias, point) = self.dynamic_sample(voltage, gmin)?;
        let charge = charge_of(&point)?;
        let m = self.setup().multiplier;
        let result = if self.setup().acnqs_mod == 1 {
            let relaxation = Relaxation::new(self, charge, orientation(&point))?;
            let extrinsic = self.instantaneous_storage(bias, charge);
            let response = response(omega / relaxation.rate);
            let terminal = self.conductive_terminal(&point.dc, response[0]);
            ac_filtered(&terminal, &point, &extrinsic, relaxation.rate, omega, m)?
        } else if self.setup().nqs_mod == 1 {
            let relaxation = Relaxation::new(self, charge, orientation(&point))?;
            let terminal = self.conductive_terminal(&point.dc, 1.);
            let extrinsic = self.instantaneous_storage(bias, charge);
            ac_relaxation(&terminal, &extrinsic, relaxation, omega, m)
        } else {
            let terminal = self.terminal_from_sample(bias, &point)?;
            let storage = terminal
                .storage
                .as_ref()
                .ok_or_else(|| Error::Domain("missing BSIM3 charge".into()))?;
            AcAdmittance {
                real: terminal.conductance,
                imaginary: storage.capacitance.map(|row| row.map(|v| omega * v)),
            }
        };
        if !result
            .real
            .iter()
            .flatten()
            .chain(result.imaginary.iter().flatten())
            .all(|v| v.is_finite())
        {
            return Err(Error::Domain("nonfinite BSIM3 AC admittance".into()));
        }
        Ok(result)
    }
}

fn charge_of(point: &Point) -> Result<&ChargeEvaluation> {
    point
        .charge
        .as_ref()
        .ok_or_else(|| Error::Domain("missing BSIM3 intrinsic charge".into()))
}

fn augmented(
    terminal: &TerminalPoint,
    extrinsic: &TerminalStorage,
    r: Relaxation,
    deficit: f64,
    m: f64,
) -> NqsPoint {
    let z = NQS_STATE_SCALE * deficit;
    let relaxation_current = m * r.rate * z;
    let derivative = m * NQS_STATE_SCALE * r.rate;
    let relaxation_gradient = r.rate_gradient.map(|v| m * z * v);
    let mut result = NqsPoint {
        current: [0.; 5],
        charge: [0.; 5],
        conductance: [[0.; 5]; 5],
        capacitance: [[0.; 5]; 5],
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
    result.charge[4] = m * (z - r.equilibrium);
    result.conductance[4][..4].copy_from_slice(&relaxation_gradient);
    result.conductance[4][4] = derivative;
    result.capacitance[4][..4].copy_from_slice(&r.equilibrium_gradient.map(|v| -m * v));
    result.capacitance[4][4] = m * NQS_STATE_SCALE;
    result
}

// Real/imaginary parts of 1/(1+j*x), and x^2/(1+x^2). The reciprocal
// branch avoids overflow in the high-frequency limit.
fn response(x: f64) -> [f64; 3] {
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

fn ac_relaxation(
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

fn ac_filtered(
    terminal: &TerminalPoint,
    point: &Point,
    extrinsic: &TerminalStorage,
    rate: f64,
    omega: f64,
    m: f64,
) -> Result<AcAdmittance> {
    let [_, imaginary, high_pass] = response(omega / rate);
    let [high, low] = orientation(point);
    let intrinsic = intrinsic_capacitance(charge_of(point)?, m, [high, low]);
    let d = &point.dc;
    let gradient = oriented_gradient([high, low], d.gds, d.gm, d.gmbs).map(|v| m * v);
    let mut result = AcAdmittance {
        real: terminal.conductance,
        imaginary: extrinsic.capacitance.map(|row| row.map(|v| omega * v)),
    };
    for j in 0..4 {
        let channel = [gradient[j], -gradient[j]];
        for (row, value) in [high, low].into_iter().zip(channel) {
            result.imaginary[row][j] = imaginary.mul_add(value, result.imaginary[row][j]);
        }
        for (row, value) in [
            (0, intrinsic[0][j]),
            (2, intrinsic[2][j]),
            (1, -(intrinsic[0][j] + intrinsic[2][j])),
        ] {
            result.real[row][j] = (rate * high_pass).mul_add(value, result.real[row][j]);
            result.imaginary[row][j] = (rate * -imaginary).mul_add(value, result.imaginary[row][j]);
        }
        let bulk = omega * intrinsic[3][j];
        result.imaginary[3][j] += bulk;
        result.imaginary[1][j] -= bulk;
    }
    Ok(result)
}
