//! Native terminal redistribution, using physical voltage coordinates.
use super::{
    Bsim3V0Bias, Bsim3V0ChannelPoint, Bsim3V0ChargePoint, Bsim3V0InstanceSetup, Bsim3V0Junctions,
};
use crate::{
    ModelError, MosPolarity,
    bsim3_common::terminal::{TerminalPoint, TerminalStorage, branch, oriented_gradient},
};
use model_kernel_api::taylor::{
    GuardRecorder,
    arithmetic::{DifferentiableScalar, Scalar},
};

/// One constitutive sample, including the unscaled normalized observations
/// and physical terminal residual. All terminal values include multiplicity.
#[derive(Clone, Debug)]
pub struct Bsim3V0TerminalSample<S = f64> {
    /// Actual physical terminal voltage differences normalized by polarity.
    pub bias: Bsim3V0Bias<S>,
    /// Intrinsic normalized DC channel and substrate currents.
    pub channel: Bsim3V0ChannelPoint<S>,
    /// Equilibrium intrinsic and overlap charges.
    pub charge: Bsim3V0ChargePoint<S>,
    /// Normalized per-occurrence junction current and charge.
    pub junctions: Bsim3V0Junctions<S>,
    /// Physical D/G/S/B currents and Jacobians. When NQS is enabled, the
    /// terminal storage contains only instantaneous overlap and junction charge.
    pub terminal: TerminalPoint<S>,
}

impl Bsim3V0InstanceSetup {
    pub(super) const fn sign(&self) -> f64 {
        match self.polarity {
            MosPolarity::Nmos => 1.,
            MosPolarity::Pmos => -1.,
        }
    }

    /// NQS has no observable state when the source explicitly disables
    /// intrinsic channel storage (XPART<0).
    #[must_use = "state selection determines the equation layout"]
    pub const fn nqs_enabled(&self) -> bool {
        self.nqs_mod != 0 && self.channel_model.xpart >= 0.
    }

    /// Evaluate the complete intrinsic physical terminal sample. Series
    /// resistance and circuit regularization are separate external branches.
    /// No history or timestep policy is used.
    ///
    /// # Errors
    /// Invalid terminal voltage or nonrepresentable physical output.
    pub fn terminal_sample<S: DifferentiableScalar>(
        &self,
        voltage: [S; 4],
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim3V0TerminalSample<S>, ModelError> {
        let [drain, gate, source, body] = voltage;
        let sign = self.sign();
        let bias = Bsim3V0Bias {
            vds: (drain - source).scale(sign),
            vgs: (gate - source).scale(sign),
            vbs: (body - source).scale(sign),
        };
        let (channel, charge) = self.evaluate_intrinsic(bias, guards)?;
        let junctions = self.evaluate_junctions(bias.vbs - bias.vds, bias.vbs, guards)?;
        let mut terminal = self.terminal_current(&channel, junctions);
        terminal.storage = Some(self.terminal_storage(charge, junctions));
        if !terminal
            .current
            .iter()
            .chain(terminal.conductance.iter().flatten())
            .all(|v| v.is_finite())
            || terminal.storage.as_ref().is_some_and(|storage| {
                !storage
                    .charge
                    .iter()
                    .chain(storage.capacitance.iter().flatten())
                    .all(|v| v.is_finite())
            })
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM3v0 terminal equations",
            ));
        }
        Ok(Bsim3V0TerminalSample {
            bias,
            channel,
            charge,
            junctions,
            terminal,
        })
    }

    /// Evaluate only the quasi-static physical terminal germ, avoiding
    /// return of the additional constitutive observations at the ABI boundary.
    /// # Errors
    /// NQS requires a deficit coordinate; invalid bias is rejected.
    pub fn terminal_taylor(
        &self,
        voltage: &[model_kernel_api::taylor::arithmetic::Series; 4],
        guards: &mut GuardRecorder<'_>,
    ) -> Result<TerminalPoint<model_kernel_api::taylor::arithmetic::Series>, ModelError> {
        if self.nqs_enabled() {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM3v0 NQS state required",
            ));
        }
        Ok(self.terminal_sample(*voltage, guards)?.terminal)
    }

    fn terminal_current<S: Scalar>(
        &self,
        channel: &Bsim3V0ChannelPoint<S>,
        junctions: Bsim3V0Junctions<S>,
    ) -> TerminalPoint<S> {
        let zero = S::constant(0.);
        let sign_m = self.sign() * self.multiplier;
        let mut point = TerminalPoint {
            current: [zero; 4],
            conductance: [[zero; 4]; 4],
            storage: None,
        };
        // v3.0's Isub branch is placed from the mode-selected *source*
        // to bulk (b3v0ld.c ceqbs/ceqbd), unlike later revisions.
        // The channel current is already signed in original D/S coordinates.
        let low = if channel.reverse { 0 } else { 2 };
        for (start, end, value, [d, g, b]) in [
            (0, 2, channel.ids, channel.dids),
            (low, 3, channel.isub, channel.disub),
        ] {
            let gradient = oriented_gradient([0, 2], d, g, b).map(|v| v.scale(self.multiplier));
            branch(
                &mut point.current,
                &mut point.conductance,
                start,
                end,
                value.scale(sign_m),
                gradient,
            );
        }
        for (end, junction) in [(0, junctions.drain), (2, junctions.source)] {
            let mut gradient = [zero; 4];
            gradient[3] = junction.conductance_s.scale(self.multiplier);
            gradient[end] = -gradient[3];
            branch(
                &mut point.current,
                &mut point.conductance,
                3,
                end,
                junction.current_a.scale(sign_m),
                gradient,
            );
        }
        point
    }

    fn terminal_storage<S: Scalar>(
        &self,
        charge: Bsim3V0ChargePoint<S>,
        junctions: Bsim3V0Junctions<S>,
    ) -> TerminalStorage<S> {
        let zero = S::constant(0.);
        let sign_m = self.sign() * self.multiplier;
        let dynamic = self.nqs_enabled();
        let mut storage = TerminalStorage {
            charge: std::array::from_fn(|i| {
                let value = if dynamic {
                    charge.overlap[i]
                } else {
                    charge.overlap[i] + charge.intrinsic[i]
                };
                value.scale(sign_m)
            }),
            capacitance: std::array::from_fn(|i| {
                let [d, g, b] = std::array::from_fn(|j| {
                    let v = charge.overlap_jacobian[i][j];
                    if dynamic {
                        v
                    } else {
                        v + charge.intrinsic_jacobian[i][j]
                    }
                });
                oriented_gradient([0, 2], d, g, b).map(|v| v.scale(self.multiplier))
            }),
        };
        for (end, junction) in [(0, junctions.drain), (2, junctions.source)] {
            let mut gradient = [zero; 4];
            gradient[3] = junction.capacitance_f.scale(self.multiplier);
            gradient[end] = -gradient[3];
            branch(
                &mut storage.charge,
                &mut storage.capacitance,
                3,
                end,
                junction.charge_c.scale(sign_m),
                gradient,
            );
        }
        storage
    }
}
