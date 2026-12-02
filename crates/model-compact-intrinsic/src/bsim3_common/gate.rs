//! Shared BSIM3 gate depletion, with rationalized near-threshold arithmetic.
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PolyGate {
    flat_band: f64,
    depletion: Option<f64>,
}

impl PolyGate {
    pub fn new(flat_band: f64, doping: f64, cox: f64) -> Self {
        let depletion = (doping > 1e18 && doping < 1e25)
            .then_some(1e6 * 1.602_19e-19 * 1.035_94e-10 * doping / (cox * cox));
        Self {
            flat_band,
            depletion,
        }
    }

    pub fn evaluate<S: Scalar>(
        self,
        vgs: S,
        phi: f64,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> (S, S) {
        let threshold = self.flat_band + phi;
        if let Some(t1) = self.depletion
            && guards.select(
                site,
                GuardPredicate::Greater,
                vgs,
                S::constant(threshold),
                true,
            )
        {
            let t4 = ((vgs - S::constant(threshold)).scale(2.) / S::constant(t1))
                .offset(1.)
                .sqrt();
            let t2 = (vgs - S::constant(threshold)).scale(2.) / t4.offset(1.);
            let t3 = S::constant(0.5) * t2 * t2 / S::constant(t1);
            let t7 = S::constant(1.07) - t3;
            let t6 = t7.mul_add(t7, S::constant(0.224)).sqrt();
            let t5 = t3.scale(2.24) / (S::constant(2.24) - t7 + t6);
            (
                vgs - t5,
                (t2.scale(0.5) / (S::constant(t1) * t4))
                    .mul_add(-(t7 / t6).offset(1.), S::constant(1.)),
            )
        } else {
            (vgs, S::constant(1.))
        }
    }
}
