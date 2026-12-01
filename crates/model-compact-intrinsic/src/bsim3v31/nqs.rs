//! Native v3.1 charge-deficit law. The equilibrium XPART does not alter
//! the fixed native relaxation current partition.
use super::{
    AcAdmittance, ChargeEvaluation, DcEvaluation, Error, NqsPoint, PreparedInstance, Result,
};
use crate::{
    bsim3_common::{
        nqs::{FixedRelaxation, Relaxation, ac_relaxation, augmented},
        terminal::oriented_gradient,
    },
    bsim3v33::terminal::{assemble_current, extrinsic_storage},
};
use model_kernel_api::taylor::{
    GuardRecorder,
    arithmetic::{Scalar, Series},
};

impl PreparedInstance {
    fn relaxation<S: Scalar>(
        &self,
        dc: &DcEvaluation<S>,
        charge: &ChargeEvaluation<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Relaxation<S>> {
        let adjusted = &self.size.adjusted;
        let geometry = adjusted.geometry;
        let l2 = geometry.leff_cv.powi(2);
        let cox_wl = self.model.oxide_capacitance * geometry.weff_cv * geometry.leff_cv;
        let mobility = adjusted.thermal.u0temp;
        let reverse = dc.mode < 0;
        let orientation = if reverse { [2, 0] } else { [0, 2] };
        let [gate, drain, body] = charge.qinv_gradient;
        let equilibrium_gradient = oriented_gradient(orientation, drain, gate, body);
        FixedRelaxation {
            sign: self.sign(),
            drift_per_charge: mobility * adjusted.binned.elm / cox_wl / l2,
            diffusion: 16. * mobility * self.temperature.vtm / l2,
            reverse,
            guard_site: 180,
        }
        .evaluate(charge.qinv, equilibrium_gradient, guards)
        .ok_or_else(|| Error::Domain("invalid BSIM3 v3.1 relaxation rate".into()))
    }

    /// Physical augmented F/Q system, in D/G/S/B/deficit order.
    /// The signed deficit is measured in units of `NQS_STATE_SCALE`;
    /// zero is DC equilibrium. Integration and history are solver-owned.
    /// # Errors
    /// NQS disabled or invalid constitutive inputs/outputs.
    pub fn nqs_point(&self, voltage: [f64; 4], deficit: f64) -> Result<NqsPoint> {
        self.nqs_law(voltage, deficit, &mut GuardRecorder::disabled())
    }

    /// Augmented scalar residual and the very same constitutive observations.
    /// # Errors
    /// Disabled NQS or invalid physical equations.
    pub fn nqs_sample(
        &self,
        voltage: [f64; 4],
        deficit: f64,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<(NqsPoint, super::TerminalSample)> {
        if !self.nqs_enabled() || !deficit.is_finite() {
            return Err(Error::Domain(
                "BSIM3 v3.1 NQS requires enabled state and finite deficit".into(),
            ));
        }
        let sample = self.terminal_sample(voltage, guards)?;
        let storage = sample
            .terminal
            .storage
            .as_ref()
            .ok_or_else(|| Error::Domain("missing NQS storage".into()))?;
        let relaxation = self.relaxation(&sample.dc, &sample.charge, guards)?;
        let point = augmented(
            &sample.terminal,
            storage,
            relaxation,
            deficit,
            self.size.instance.multiplier,
        );
        if !point
            .current
            .iter()
            .chain(&point.charge)
            .chain(point.conductance.iter().flatten())
            .chain(point.capacitance.iter().flatten())
            .all(|v| v.is_finite())
        {
            return Err(Error::Domain(
                "nonfinite BSIM3 v3.1 augmented NQS point".into(),
            ));
        }
        Ok((point, sample))
    }

    /// Exact one-sided augmented physical Taylor germ.
    /// # Errors
    /// NQS disabled or nonrepresentable physical law.
    pub fn nqs_taylor(
        &self,
        voltage: &[Series; 4],
        deficit: &Series,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<NqsPoint<Series>> {
        self.nqs_law(*voltage, *deficit, guards)
    }

    pub(super) fn nqs_law<S: Scalar>(
        &self,
        voltage: [S; 4],
        deficit: S,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<NqsPoint<S>> {
        if !self.nqs_enabled() || !deficit.is_finite() {
            return Err(Error::Domain(
                "BSIM3 v3.1 NQS requires enabled state and finite deficit".into(),
            ));
        }
        let bias = crate::bsim3v33::terminal::terminal_bias(voltage, self.sign());
        let (dc, points) = self.dc_and_junctions::<S, true>(bias, guards)?;
        let charge = crate::bsim3v33::charges::evaluate_v31(self, &dc, bias, points, guards)?;
        let m = self.size.instance.multiplier;
        let terminal = assemble_current(&dc, self.sign(), m, 1.);
        let extrinsic = extrinsic_storage(&charge, bias.vgs - bias.vbs, self.sign(), m);
        let relaxation = self.relaxation(&dc, &charge, guards)?;
        let result = augmented(&terminal, &extrinsic, relaxation, deficit, m);
        if !result
            .current
            .iter()
            .chain(&result.charge)
            .chain(result.conductance.iter().flatten())
            .chain(result.capacitance.iter().flatten())
            .all(|v| v.is_finite())
        {
            return Err(Error::Domain(
                "nonfinite BSIM3 v3.1 augmented NQS point".into(),
            ));
        }
        Ok(result)
    }

    /// Physical small-signal terminal admittance at DC equilibrium,
    /// analytically eliminating the hidden deficit coordinate when active.
    /// # Errors
    /// Invalid angular frequency or nonrepresentable physical equations.
    pub fn ac_admittance(&self, voltage: [f64; 4], omega: f64) -> Result<AcAdmittance> {
        if !omega.is_finite() || omega < 0. {
            return Err(Error::Domain("invalid BSIM3 v3.1 angular frequency".into()));
        }
        let mut guards = GuardRecorder::disabled();
        let result = if self.nqs_enabled() {
            let bias = crate::bsim3v33::terminal::terminal_bias(voltage, self.sign());
            let (dc, points) = self.dc_and_junctions::<f64, true>(bias, &mut guards)?;
            let charge =
                crate::bsim3v33::charges::evaluate_v31(self, &dc, bias, points, &mut guards)?;
            let m = self.size.instance.multiplier;
            let terminal = assemble_current(&dc, self.sign(), m, 1.);
            let extrinsic = extrinsic_storage(&charge, bias.vgs - bias.vbs, self.sign(), m);
            ac_relaxation(
                &terminal,
                &extrinsic,
                self.relaxation(&dc, &charge, &mut guards)?,
                omega,
                m,
            )
        } else {
            let point = self.terminal_law(voltage, &mut guards)?;
            let storage = point
                .storage
                .ok_or_else(|| Error::Domain("missing BSIM3 v3.1 AC storage".into()))?;
            AcAdmittance {
                real: point.conductance,
                imaginary: storage.capacitance.map(|r| r.map(|v| omega * v)),
            }
        };
        if !result
            .real
            .iter()
            .flatten()
            .chain(result.imaginary.iter().flatten())
            .all(|v| v.is_finite())
        {
            return Err(Error::Domain("nonfinite BSIM3 v3.1 AC equations".into()));
        }
        Ok(result)
    }
}
