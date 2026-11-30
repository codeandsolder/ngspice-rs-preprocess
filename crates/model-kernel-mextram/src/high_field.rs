//! Impact ionization and emitter-base tunneling, definition §§4.7.4–4.7.5.

use model_kernel_api::{Error, Result, taylor::arithmetic::Scalar};

use crate::{Avalanche, Depletion, Epilayer, Intrinsic, Polarity, Prepared, Temperature};

/// High-field currents in the NPN-normalized orientation.
#[derive(Clone, Copy, Debug)]
pub struct HighField<S> {
    /// Impact-ionization current C2 -> B2.
    pub avalanche_current: S,
    /// Unbounded ionization generation factor.
    pub generation: S,
    /// Emitter-base tunneling current E1 -> B2.
    pub tunneling_current: S,
}

/// 1-exprel(x), evaluated without cancellation at the origin.
fn exponential_remainder<S: Scalar>(argument: S) -> S {
    if argument.value().abs() > 0.125 {
        return S::constant(1.) - argument.exprel();
    }
    let mut term = S::constant(0.5);
    let mut sum = term;
    for divisor in 3..=18_u32 {
        term = term * argument.scale(f64::from(divisor).recip());
        sum = sum + term;
    }
    -argument * sum
}

fn tunneling<S: Scalar>(temperature: Temperature<S>, emitter_bias: S, field: S, grading: f64) -> S {
    let transport = temperature.transport;
    if emitter_bias.value() >= 0. || transport.izeb.value() == 0. || transport.nzeb.value() == 0. {
        return S::constant(0.);
    }
    let normalized = -emitter_bias / temperature.junction.vde;
    // Eq. 4.86b, evaluated as the reciprocal of the modified field;
    // that field diverges at the origin, while its inverse tends to zero.
    let polynomial = S::constant(grading * (grading.mul_add(-grading, 1.)))
        + normalized.scale(3. * grading * (grading - 1.))
        + normalized * normalized * normalized.offset(1. - grading).scale(6.);
    let inverse_field = normalized.powf(2. + grading).scale(6.) / polynomial;
    let field_scale = (2. - grading).exp2();
    let argument =
        emitter_bias * transport.nzeb * inverse_field.scale(field_scale) / transport.vgzeb;
    let depth = -emitter_bias * exponential_remainder(argument);
    let exponent = transport.nzeb * (S::constant(1.) - S::constant(0.5 * field_scale) / field);
    transport.izeb * depth * field * exponent.exp().scale((grading - 1.).exp2())
        / temperature.junction.vde
}

fn generation<S: Scalar>(
    prepared: &Prepared,
    temperature: Temperature<S>,
    collector_bias: S,
    epilayer: Epilayer<S>,
) -> S {
    let model = prepared.model();
    let headroom = temperature.junction.vdc - collector_bias;
    if headroom.value() <= 0. || epilayer.current.value() <= 0. {
        return S::constant(0.);
    }
    let nominal = model.collector;
    let gradient = 2. * nominal.vavl / nominal.wavl.powi(2);
    let depletion_width = (headroom.scale(2. / gradient) / epilayer.capacitance_ratio).sqrt();
    let distributed = model.avalanche == Avalanche::Distributed;
    let injection = epilayer.injection_fraction;
    let effective_width = if distributed {
        let factor = S::constant(1.) - injection.scale(0.5);
        (factor * factor).scale(nominal.wavl)
    } else {
        S::constant(nominal.wavl)
    };
    let width_ratio = depletion_width / effective_width;
    let width = depletion_width / (width_ratio * width_ratio).offset(1.).sqrt();
    let average = headroom / width;
    let field_rise = width.scale(0.5 * gradient);
    let base_field = average + field_rise * epilayer.capacitance_ratio;
    let peak = if distributed {
        let spreading = injection
            .scale(2.)
            .offset(1.)
            .scale(2. * nominal.sfh)
            .offset(1.);
        let collector_field = average
            - field_rise
                * (S::constant((1. + nominal.sfh) / 2.0_f64.mul_add(nominal.sfh, 1.))
                    - epilayer.current / (temperature.resistance.ihc * spreading));
        let delta = collector_field - base_field;
        let smoothing = (S::constant(1.) - epilayer.capacitance_ratio).scale(0.1);
        (collector_field + base_field + (delta * delta + average * average * smoothing).sqrt())
            .scale(0.5)
    } else {
        base_field
    };
    let exponent = -temperature.transport.bn / peak;
    // Eq. 4.82 as an exponential integral. This is the exact continuous
    // limit as the inverse intersection length tends to zero (Eq. 4.83).
    let inverse_length = (peak - average).scale(2.) / (peak * width);
    let ionization = match model.polarity {
        Polarity::Npn => 7.03e7,
        Polarity::Pnp => 1.58e8,
    };
    effective_width.scale(ionization)
        * exponent.exp()
        * (exponent * effective_width * inverse_length).exprel()
}

impl Prepared {
    /// Evaluate impact ionization and emitter-base tunneling.
    ///
    /// # Errors
    /// Nonrepresentable constitutive state.
    pub fn high_field<S: Scalar>(
        &self,
        temperature: Temperature<S>,
        bulk_emitter: S,
        collector_bias: S,
        depletion: Depletion<S>,
        epilayer: Epilayer<S>,
        intrinsic: Intrinsic<S>,
    ) -> Result<HighField<S>> {
        let generation = generation(self, temperature, collector_bias, epilayer);
        let avalanche_current = if epilayer.current.value() <= 0.
            || collector_bias.value() >= temperature.junction.vdc.value()
        {
            S::constant(0.)
        } else {
            let base_resistance = temperature.resistance.rbc + intrinsic.base_resistance;
            let ceiling = temperature.vt / (epilayer.current * base_resistance)
                + intrinsic.normalized_current_charge / temperature.transport.bf
                + temperature.resistance.re / base_resistance;
            epilayer.current * generation / (generation + generation / ceiling).offset(1.)
        };
        let tunneling_current = tunneling(
            temperature,
            bulk_emitter,
            depletion.emitter_field,
            self.model().junctions.pe,
        );
        if [generation, avalanche_current, tunneling_current]
            .into_iter()
            .all(Scalar::is_finite)
        {
            Ok(HighField {
                avalanche_current,
                generation,
                tunneling_current,
            })
        } else {
            Err(Error::Domain("nonfinite 504.12.1 high-field state".into()))
        }
    }
}
