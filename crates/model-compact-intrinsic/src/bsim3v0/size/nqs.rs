//! Native BSIM3 v3.0 charge-deficit equation, with a fixed 40/60 partition.
use super::{Bsim3V0InstanceSetup, Bsim3V0TerminalSample};
use crate::{
    ModelError,
    bsim3_common::nqs::{
        AcAdmittance, FixedRelaxation, NqsPoint, Relaxation, ac_relaxation, augmented,
    },
};
use model_kernel_api::taylor::{
    GuardRecorder,
    arithmetic::{DifferentiableScalar, Scalar},
};

impl Bsim3V0InstanceSetup {
    fn relaxation<S: Scalar>(
        &self,
        sample: &Bsim3V0TerminalSample<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Relaxation<S>, ModelError> {
        let q = sample.charge.mobile;
        let [drain, gate, bulk] = sample.charge.mobile_gradient;
        let length_squared = self.geometry.leff_cv.powi(2);
        let cox_wl = self.channel_model.cox * self.geometry.weff_cv * self.geometry.leff_cv;
        FixedRelaxation {
            sign: self.sign(),
            drift_per_charge: S::constant(
                self.thermal.u0temp * self.binned.elm / cox_wl / length_squared,
            ),
            diffusion: S::constant(
                16. * self.thermal.u0temp * self.thermal_voltage / length_squared,
            ),
            reverse: sample.channel.reverse,
            guard_site: 60,
        }
        .evaluate(q, [drain, gate, bulk], [0, 2], guards)
        .ok_or(ModelError::InvalidPhysicalParameter(
            "BSIM3v0 relaxation rate",
        ))
    }

    /// Evaluate the physical augmented F/Q system and original terminal sample.
    ///
    /// The signed deficit coordinate is scaled by `NQS_STATE_SCALE`; zero is
    /// DC equilibrium. Unlike v3.3, the native relaxation-current partition
    /// is fixed and is independent of the equilibrium XPART selector.
    /// # Errors
    /// Disabled NQS or nonrepresentable physical equations.
    pub fn nqs_sample<S: DifferentiableScalar>(
        &self,
        voltage: [S; 4],
        deficit: S,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<(NqsPoint<S>, Bsim3V0TerminalSample<S>), ModelError> {
        if !self.nqs_enabled() || !deficit.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter("BSIM3v0 NQS state"));
        }
        let sample = self.terminal_sample(voltage, guards)?;
        let point = self.nqs_from_sample(&sample, deficit, guards)?;
        Ok((point, sample))
    }

    /// Evaluate only the augmented physical germ, without returning the
    /// terminal observations through an additional large series frame.
    /// # Errors
    /// Disabled NQS or nonrepresentable physical equations.
    pub fn nqs_taylor(
        &self,
        voltage: &[model_kernel_api::taylor::arithmetic::Series; 4],
        deficit: &model_kernel_api::taylor::arithmetic::Series,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<NqsPoint<model_kernel_api::taylor::arithmetic::Series>, ModelError> {
        if !self.nqs_enabled() || !deficit.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter("BSIM3v0 NQS state"));
        }
        let sample = self.terminal_sample(*voltage, guards)?;
        self.nqs_from_sample(&sample, *deficit, guards)
    }

    fn nqs_from_sample<S: Scalar>(
        &self,
        sample: &Bsim3V0TerminalSample<S>,
        deficit: S,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<NqsPoint<S>, ModelError> {
        let relaxation = self.relaxation(sample, guards)?;
        let storage = sample
            .terminal
            .storage
            .as_ref()
            .ok_or(ModelError::InvalidPhysicalParameter("BSIM3v0 NQS storage"))?;
        let point = augmented(
            &sample.terminal,
            storage,
            relaxation,
            deficit,
            self.multiplier,
        );
        if !point
            .current
            .iter()
            .chain(&point.charge)
            .chain(point.conductance.iter().flatten())
            .chain(point.capacitance.iter().flatten())
            .all(|v| v.is_finite())
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM3v0 NQS equations",
            ));
        }
        Ok(point)
    }

    /// Intrinsic physical small-signal admittance at DC equilibrium.
    /// The hidden NQS state, if enabled, is eliminated analytically.
    /// # Errors
    /// Invalid angular frequency or nonrepresentable physical equations.
    pub fn ac_admittance(&self, voltage: [f64; 4], omega: f64) -> Result<AcAdmittance, ModelError> {
        if !omega.is_finite() || omega < 0. {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM3v0 angular frequency",
            ));
        }
        let mut guards = GuardRecorder::disabled();
        let sample = self.terminal_sample(voltage, &mut guards)?;
        let storage = sample
            .terminal
            .storage
            .as_ref()
            .ok_or(ModelError::InvalidPhysicalParameter("BSIM3v0 AC storage"))?;
        let result = if self.nqs_enabled() {
            ac_relaxation(
                &sample.terminal,
                storage,
                self.relaxation(&sample, &mut guards)?,
                omega,
                self.multiplier,
            )
        } else {
            AcAdmittance {
                real: sample.terminal.conductance,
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
            return Err(ModelError::InvalidPhysicalParameter("BSIM3v0 AC equations"));
        }
        Ok(result)
    }
}
