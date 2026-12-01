//! Shared BSIM3 charge relaxation (b3ld.c/b3acld.c and b3v32ld.c/b3v32acld.c).
//!
//! The caller owns the state coordinate, initialization and integration. The
//! constitutive evaluator is history-free, including its exact first derivatives.

use super::terminal::{
    assemble_current, extrinsic_storage, intrinsic_capacitance, oriented_gradient, terminal_bias,
};
use super::{
    Bias, ChargeEvaluation, DcEvaluation, Error, ParameterInstance, Point, PreparedInstance,
    Result, TerminalPoint, TerminalStorage,
};
use model_kernel_api::taylor::{
    GuardPredicate, GuardRecorder,
    arithmetic::{Lift, Scalar, Series, Tangent},
};

pub use crate::bsim3_common::nqs::{AcAdmittance, NQS_STATE_SCALE, NqsPoint};
use crate::bsim3_common::nqs::{Relaxation, ac_relaxation, augmented, response};

impl<S: Scalar> Relaxation<S> {
    fn new<P: Scalar, J>(
        model: &PreparedInstance<P, J>,
        charge: &ChargeEvaluation<S>,
        orientation: [usize; 2],
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Self>
    where
        S: Lift<P>,
    {
        let setup = model.setup();
        let sign = f64::from(setup.polarity);
        let q = charge.qinv;
        let [gate, drain, bulk] = charge.qinv_gradient;
        let gradient = oriented_gradient(orientation, drain, gate, bulk);
        let drift = q.scale_by(setup.tconst);
        let positive = guards.select(
            180,
            GuardPredicate::Greater,
            drift,
            S::constant(0.),
            !setup.tconst.is_zero(),
        );
        let rate = (if positive { drift } else { -drift }).offset_by(
            setup.u0temp.scale(16.) * model.temperature.vtm / (setup.leff_cv * setup.leff_cv),
        );
        if !rate.is_finite() || rate.value() <= 0. {
            return Err(Error::Domain("invalid BSIM3 charge relaxation rate".into()));
        }
        // Complete the dependent voltage column *after* scaling the
        // independent partials. Parameter products can cancel at first
        // order even when their primal values are large (e.g. width in
        // the drift rate); scaling a pre-completed column independently
        // then loses gauge invariance of the small mixed derivatives.
        let [gate_rate, drain_rate, bulk_rate] = [gate, drain, bulk]
            .map(|v| (if positive { v } else { -v }).scale_by(setup.tconst.scale(sign)));
        let rate_gradient = oriented_gradient(orientation, drain_rate, gate_rate, bulk_rate);
        let cox_wl = model.model.oxide_capacitance * setup.weff_cv * setup.leff_cv;
        let (fraction, fraction_gradient) = partition(
            model.model.values.xpart.value.value(),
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

fn partition<S: Scalar + Lift<P>, P: Scalar>(
    xpart: f64,
    cox_wl: P,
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
        S::lift(cox_wl.scale(1e-5)),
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

impl<P: Scalar, J> PreparedInstance<P, J> {
    fn nqs_components<S: Scalar + Lift<P>>(
        &self,
        dc: &DcEvaluation<S>,
        relaxation: &Relaxation<S>,
        deficit: S,
    ) -> [S; 8] {
        let [
            transport,
            drain_substrate,
            source_substrate,
            drain_junction,
            source_junction,
        ] = self.static_terminal_components(dc);
        let current =
            (relaxation.rate * deficit.scale(NQS_STATE_SCALE)).scale_by(self.setup().multiplier);
        [
            transport,
            drain_substrate,
            source_substrate,
            drain_junction,
            source_junction,
            current,
            relaxation.partition[0] * current,
            relaxation.partition[2] * current,
        ]
    }

    fn nqs_from_sample<S: Scalar + Lift<P>>(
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
        let result = self.nqs_from_sample(
            bias,
            &point.dc,
            charge,
            deficit,
            &mut GuardRecorder::disabled(),
            |relaxation| {
                components = self.nqs_components(&point.dc, relaxation, deficit);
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

impl ParameterInstance {
    /// Evaluate the parameter derivative of the augmented transient NQS
    /// equations at a fixed physical bias and fixed deficit coordinate.
    ///
    /// # Errors
    /// Unavailable NQS storage or nonfinite equations.
    pub fn nqs_parameter(
        &self,
        voltage: [f64; 4],
        deficit: f64,
        gmin: f64,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<(NqsPoint<Tangent>, Point<Tangent>, [Tangent; 8])> {
        self.charge_mode().require_dynamic()?;
        if self.setup().nqs_mod != 1 || !deficit.is_finite() {
            return Err(Error::Domain(
                "BSIM3 NQS requires enabled transient state and finite deficit".into(),
            ));
        }
        let bias = terminal_bias(
            voltage.map(Tangent::constant),
            f64::from(self.setup().polarity),
        );
        let point = self.parameter_sample(bias, gmin, true, guards)?;
        let charge = point
            .charge
            .as_ref()
            .ok_or_else(|| Error::Domain("missing NQS charge sample".into()))?;
        let deficit = Tangent::constant(deficit);
        let mut components = [Tangent::constant(0.); 8];
        let result =
            self.nqs_from_sample(bias, &point.dc, charge, deficit, guards, |relaxation| {
                components = self.nqs_components(&point.dc, relaxation, deficit);
            })?;
        Ok((result, point, components))
    }
}
