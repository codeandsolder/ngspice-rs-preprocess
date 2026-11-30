//! Depletion storage and Early-effect coordinates, definition §4.8.1–4.8.4.

use model_kernel_api::{Error, Result, taylor::arithmetic::Scalar};

use crate::{Epilayer, Prepared, Temperature, math::smooth_min};

/// NPN-normalized voltage differences at the physical junctions.
#[derive(Clone, Copy, Debug)]
pub struct JunctionBias<S> {
    pub bulk_emitter: S,
    pub sidewall_emitter: S,
    pub base_contact: S,
    pub extrinsic_collector: S,
    pub external_collector: S,
    pub substrate_collector: S,
}

/// Branch storage in coulombs and normalized Early-effect coordinates in volts.
#[derive(Clone, Copy, Debug)]
pub struct Depletion<S> {
    pub emitter_voltage: S,
    pub collector_voltage: S,
    pub bulk_emitter: S,
    pub sidewall_emitter: S,
    pub intrinsic_collector: S,
    pub extrinsic_collector: S,
    pub external_collector: S,
    pub substrate_collector: S,
    /// Partial derivative holding temperature constant, for base crowding.
    pub bulk_emitter_slope: S,
    /// Field coordinate E0EB for emitter-base tunneling.
    pub emitter_field: S,
}

struct JunctionLaw<S> {
    diffusion: S,
    grading: f64,
    ceiling: S,
}

impl<S: Scalar> JunctionLaw<S> {
    fn evaluate(&self, voltage: S, width: S, modulation: S) -> (S, S, S) {
        let cap = self.diffusion * (S::constant(1.) - self.ceiling.powf(-self.grading.recip()));
        let (limited, weight) = smooth_min(voltage, cap, width);
        let log_base = (-limited / self.diffusion).ln_1p();
        let log_power = log_base.scale(1. - self.grading);
        // 1 - m*x^p = (1-m) - m*expm1(p*log(x)).
        let integral = S::constant(1.) - modulation - modulation * log_power.exp_m1();
        let normalized = self.diffusion.scale((1. - self.grading).recip()) * integral
            + modulation * self.ceiling * (voltage - limited);
        let slope = modulation
            * (log_base.scale(-self.grading).exp() * weight
                + self.ceiling * (S::constant(1.) - weight));
        (normalized, slope, log_power.exp())
    }
}

impl Prepared {
    /// Evaluate the depletion charges used by the transport and storage laws.
    ///
    /// # Errors
    /// Invalid or nonrepresentable junction state.
    pub fn depletion<S: Scalar>(
        &self,
        temperature: Temperature<S>,
        bias: JunctionBias<S>,
        epilayer: Epilayer<S>,
    ) -> Result<Depletion<S>> {
        let model = self.model();
        let nominal = model.junctions;
        let junction = temperature.junction;
        let emitter = JunctionLaw {
            diffusion: junction.vde,
            grading: nominal.pe,
            ceiling: S::constant(3.),
        };
        let unity = S::constant(1.);
        let (emitter_voltage, emitter_slope, emitter_field) =
            emitter.evaluate(bias.bulk_emitter, junction.vde.scale(0.1), unity);
        let (sidewall, _, _) =
            emitter.evaluate(bias.sidewall_emitter, junction.vde.scale(0.1), unity);
        let variable = unity - junction.xp;
        let collector = JunctionLaw {
            diffusion: junction.vdc,
            grading: nominal.pc,
            ceiling: (S::constant(2.) - junction.xp) / variable,
        };
        let (intrinsic, _, _) = collector.evaluate(
            epilayer.charge_voltage,
            epilayer.charge_smoothing_width,
            epilayer.capacitance_ratio.powf(nominal.mc),
        );
        let constant_fraction_voltage = junction.xp * bias.base_contact;
        let collector_voltage = variable * intrinsic + constant_fraction_voltage;
        let extrinsic_charge = |voltage: S| {
            let (storage, _, _) = collector.evaluate(voltage, junction.vdc.scale(0.1), unity);
            junction.cjc.scale(1. - nominal.xcjc) * (variable * storage + junction.xp * voltage)
        };
        let substrate = JunctionLaw {
            diffusion: junction.vds,
            grading: model.substrate.ps,
            ceiling: S::constant(2.),
        };
        let (substrate_voltage, _, _) =
            substrate.evaluate(bias.substrate_collector, junction.vds.scale(0.1), unity);
        let bulk_cap = junction.cje.scale(1. - nominal.xcje);
        let point = Depletion {
            emitter_voltage,
            collector_voltage,
            bulk_emitter: bulk_cap * emitter_voltage,
            sidewall_emitter: junction.cje.scale(nominal.xcje) * sidewall,
            intrinsic_collector: junction.cjc.scale(nominal.xcjc) * collector_voltage,
            extrinsic_collector: extrinsic_charge(bias.extrinsic_collector)
                .scale(1. - model.base.xext),
            external_collector: extrinsic_charge(bias.external_collector).scale(model.base.xext),
            substrate_collector: junction.cjs * substrate_voltage,
            bulk_emitter_slope: bulk_cap * emitter_slope,
            emitter_field,
        };
        if [
            point.emitter_voltage,
            point.collector_voltage,
            point.bulk_emitter,
            point.sidewall_emitter,
            point.intrinsic_collector,
            point.extrinsic_collector,
            point.external_collector,
            point.substrate_collector,
            point.bulk_emitter_slope,
            point.emitter_field,
        ]
        .into_iter()
        .all(Scalar::is_finite)
        {
            Ok(point)
        } else {
            Err(Error::Domain("nonfinite 504.12.1 depletion state".into()))
        }
    }
}
