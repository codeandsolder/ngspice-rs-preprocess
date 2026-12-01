//! Shared BSIM3 charge relaxation (b3ld.c/b3acld.c and b3v32ld.c/b3v32acld.c).
//!
//! The caller owns the state coordinate, initialization and integration. The
//! constitutive evaluator is history-free, including its exact first derivatives.

use super::terminal::{
    assemble_current, extrinsic_storage, intrinsic_capacitance, oriented_gradient, terminal_bias,
};
use super::{
    Bias, ChargeEvaluation, DcEvaluation, Error, Point, PreparedInstance, Result, TerminalPoint,
    TerminalStorage,
};
use model_kernel_api::taylor::{
    GuardPredicate, GuardRecorder,
    arithmetic::{Scalar, Series},
};

/// Charge (C) per unit of the signed internal deficit coordinate. This is
/// Berkeley's q-node scaling, not an electrical voltage or terminal charge.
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
struct Relaxation<S = f64> {
    equilibrium: S,
    equilibrium_gradient: [S; 4],
    rate: S,
    rate_gradient: [S; 4],
    partition: [S; 4],
    partition_gradient: [[S; 4]; 4],
}

impl<S: Scalar> Relaxation<S> {
    fn new(
        model: &PreparedInstance,
        charge: &ChargeEvaluation<S>,
        orientation: [usize; 2],
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Self> {
        let setup = model.setup();
        let sign = f64::from(setup.polarity);
        let q = charge.qinv;
        let [gate, drain, bulk] = charge.qinv_gradient;
        let gradient = oriented_gradient(orientation, drain, gate, bulk);
        let drift = q.scale(setup.tconst);
        let positive = guards.select(
            180,
            GuardPredicate::Greater,
            drift,
            S::constant(0.),
            setup.tconst != 0.,
        );
        let rate = (if positive { drift } else { -drift })
            .offset(16. * setup.u0temp * model.temperature.vtm / setup.leff_cv.powi(2));
        if !rate.is_finite() || rate.value() <= 0. {
            return Err(Error::Domain("invalid BSIM3 charge relaxation rate".into()));
        }
        let rate_gradient =
            gradient.map(|v| (if positive { v } else { -v }).scale(sign * setup.tconst));
        let cox_wl = model.model.oxide_capacitance * setup.weff_cv * setup.leff_cv;
        let (fraction, fraction_gradient) = partition(
            model.model.values.xpart.value,
            cox_wl,
            charge,
            sign,
            orientation,
            guards,
        );
        let [high, low] = orientation;
        let mut partition = [
            S::constant(0.),
            S::constant(-1.),
            S::constant(0.),
            S::constant(0.),
        ];
        partition[high] = fraction;
        partition[low] = S::constant(1.) - fraction;
        let mut partition_gradient = [[S::constant(0.); 4]; 4];
        partition_gradient[high] = fraction_gradient;
        partition_gradient[low] = fraction_gradient.map(|v| -v);
        Ok(Self {
            equilibrium: q.scale(sign),
            equilibrium_gradient: gradient,
            rate,
            rate_gradient,
            partition,
            partition_gradient,
        })
    }
}

fn partition<S: Scalar>(
    xpart: f64,
    cox_wl: f64,
    charge: &ChargeEvaluation<S>,
    sign: f64,
    orientation: [usize; 2],
    guards: &mut GuardRecorder<'_>,
) -> (S, [S; 4]) {
    let small_charge_partition = if xpart < 0.5 {
        0.4
    } else if xpart > 0.5 {
        0.
    } else {
        // The symmetric law assigns exactly half the mobile charge to each
        // end for all bias, including in the small-charge limit.
        return (S::constant(0.5), [S::constant(0.); 4]);
    };
    let q = charge.qinv;
    let negative = guards.select(181, GuardPredicate::Less, q, S::constant(0.), true);
    let magnitude = if negative { -q } else { q };
    if guards.select(
        182,
        GuardPredicate::Greater,
        magnitude,
        S::constant(1e-5 * cox_wl),
        true,
    ) {
        let fraction = charge.qdrn / q;
        let [gate, drain, bulk] = std::array::from_fn(|j| {
            let q_gradient = charge.qinv_gradient[j];
            let drain_gradient = q_gradient - charge.qsrc_gradient[j];
            (-fraction).mul_add(q_gradient, drain_gradient).scale(sign) / q
        });
        (fraction, oriented_gradient(orientation, drain, gate, bulk))
    } else {
        (S::constant(small_charge_partition), [S::constant(0.); 4])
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
            .map(|(point, _, _)| point)
    }

    /// Assemble the augmented point, its original constitutive sample, and
    /// the static contributions (five branch currents, owned relaxation,
    /// drain-to-gate and source-to-gate relaxation currents).
    /// Intrinsic equilibrium charge observations are not terminal storage.
    /// # Errors
    /// NQS disabled or invalid physical equations.
    pub fn nqs_point_observed(
        &self,
        voltage: [f64; 4],
        deficit: f64,
        gmin: f64,
    ) -> Result<(NqsPoint, Point, [f64; 8])> {
        if self.setup().nqs_mod != 1 || !deficit.is_finite() {
            return Err(Error::Domain(
                "BSIM3 NQS requires enabled transient state and finite deficit".into(),
            ));
        }
        let (bias, point) = self.dynamic_sample(voltage, gmin)?;
        let charge = charge_of(&point)?;
        let mut components = [0.; 8];
        components[..5].copy_from_slice(&self.static_terminal_components(&point.dc));
        let result = self.nqs_from_sample(
            bias,
            &point.dc,
            charge,
            deficit,
            &mut GuardRecorder::disabled(),
            |relaxation| {
                let current =
                    (relaxation.rate * self.setup().multiplier) * (deficit * NQS_STATE_SCALE);
                components[5..].copy_from_slice(&[
                    current,
                    relaxation.partition[0] * current,
                    relaxation.partition[2] * current,
                ]);
            },
        )?;
        Ok((result, point, components))
    }

    /// Exact one-sided augmented physical germ, including the independent deficit coordinate.
    ///
    /// # Errors
    /// Unavailable NQS storage or nonfinite equations.
    pub fn nqs_taylor(
        &self,
        voltage: &[Series; 4],
        deficit: &Series,
        gmin: f64,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<NqsPoint<Series>> {
        self.charge_mode().require_dynamic()?;
        if self.setup().nqs_mod != 1 || !deficit.is_finite() {
            return Err(Error::Domain(
                "BSIM3 NQS requires enabled transient state and finite deficit".into(),
            ));
        }
        let bias = terminal_bias(*voltage, f64::from(self.setup().polarity));
        let (dc, junctions) = self.evaluate_dc::<Series, true>(bias, gmin, guards)?;
        let charge = super::charges::ChargeModel {
            model: &self.model,
            setup: &self.setup,
        }
        .evaluate_law::<Series, true>(&dc, bias, junctions, guards)?;
        self.nqs_from_sample(bias, &dc, &charge, *deficit, guards, |_| {})
    }

    fn nqs_from_sample<S: Scalar>(
        &self,
        bias: Bias<S>,
        dc: &DcEvaluation<S>,
        charge: &ChargeEvaluation<S>,
        deficit: S,
        guards: &mut GuardRecorder<'_>,
        observe: impl FnOnce(&Relaxation<S>),
    ) -> Result<NqsPoint<S>> {
        let sign = f64::from(self.setup().polarity);
        let m = self.setup().multiplier;
        let terminal = assemble_current(dc, sign, m, 1.);
        let extrinsic = extrinsic_storage(charge, bias.vgs - bias.vbs, sign, m);
        let orientation = if dc.mode >= 0 { [0, 2] } else { [2, 0] };
        let relaxation = Relaxation::new(self, charge, orientation, guards)?;
        observe(&relaxation);
        let result = augmented(&terminal, &extrinsic, relaxation, deficit, m);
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
        Ok(result)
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
            let relaxation = Relaxation::new(
                self,
                charge,
                orientation(&point),
                &mut GuardRecorder::disabled(),
            )?;
            let extrinsic = self.instantaneous_storage(bias, charge);
            let response = response(omega / relaxation.rate);
            let terminal = self.conductive_terminal(&point.dc, response[0]);
            ac_filtered(&terminal, &point, &extrinsic, relaxation.rate, omega, m)?
        } else if self.setup().nqs_mod == 1 {
            let relaxation = Relaxation::new(
                self,
                charge,
                orientation(&point),
                &mut GuardRecorder::disabled(),
            )?;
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

fn augmented<S: Scalar>(
    terminal: &TerminalPoint<S>,
    extrinsic: &TerminalStorage<S>,
    r: Relaxation<S>,
    deficit: S,
    m: f64,
) -> NqsPoint<S> {
    let z = deficit.scale(NQS_STATE_SCALE);
    let relaxation_current = r.rate.scale(m) * z;
    let derivative = r.rate.scale(m * NQS_STATE_SCALE);
    let relaxation_gradient = r.rate_gradient.map(|v| z.scale(m) * v);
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
    result.charge[4] = (z - r.equilibrium).scale(m);
    result.conductance[4][..4].copy_from_slice(&relaxation_gradient);
    result.conductance[4][4] = derivative;
    result.capacitance[4][..4].copy_from_slice(&r.equilibrium_gradient.map(|v| v.scale(-m)));
    result.capacitance[4][4] = S::constant(m * NQS_STATE_SCALE);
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
