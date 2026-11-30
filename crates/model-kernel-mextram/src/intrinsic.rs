//! Intrinsic charge control, base current and storage (definition
//! §§4.7.1–4.7.2, 4.7.7, 4.8.5–4.8.7, 4.10–4.11).

use model_kernel_api::{Error, Result, taylor::arithmetic::Scalar};

use crate::{Depletion, Epilayer, Prepared, Temperature, math::smooth_positive};

/// Independent normalized base coordinates, in volts.
#[derive(Clone, Copy, Debug)]
pub struct BaseBias<S> {
    pub bulk_emitter: S,
    pub sidewall_emitter: S,
    pub base_resistance: S,
}

/// Intrinsic transport and storage, before terminal polarity and stamping.
#[derive(Clone, Copy, Debug)]
pub struct Intrinsic<S> {
    pub forward_current: S,
    pub reverse_current: S,
    pub transfer_current: S,
    pub bulk_base_current: S,
    pub sidewall_base_current: S,
    pub nonideal_base_current: S,
    pub base_resistance: S,
    pub base_spreading_current: S,
    pub normalized_current_charge: S,
    pub normalized_base_charge: S,
    pub normalized_forward_density: S,
    pub normalized_reverse_density: S,
    /// Quasistatic emitter storage before excess-phase partitioning.
    pub emitter_storage: S,
    pub emitter_charge: S,
    pub forward_base_charge: S,
    pub reverse_base_charge: S,
    pub epilayer_charge: S,
    pub crowding_charge: S,
}

struct Control<S> {
    forward: S,
    reverse: S,
    forward_density: S,
    reverse_density: S,
    current_charge: S,
    base_charge: S,
    depletion_charge: S,
    /// Partial derivative of forward density with respect to Vb2e1.
    density_slope: S,
}

fn normalized_density<S: Scalar>(normalized_current: S) -> S {
    normalized_current / normalized_current.offset(1.).sqrt().offset(1.)
}

impl<S: Scalar> Control<S> {
    fn new(
        temperature: Temperature<S>,
        bulk_emitter: S,
        depletion: Depletion<S>,
        epilayer: Epilayer<S>,
    ) -> Self {
        let transport = temperature.transport;
        let forward = transport.is * (bulk_emitter / temperature.vt).exp();
        let reverse = transport.is * epilayer.reverse_exponential;
        let forward_ratio = forward.scale(4.) / transport.ik;
        let reverse_ratio = reverse.scale(4.) / transport.ik;
        let forward_density = normalized_density(forward_ratio);
        let reverse_density = normalized_density(reverse_ratio);
        let density_slope =
            forward_ratio.scale(0.5) / (temperature.vt * forward_ratio.offset(1.).sqrt());
        let emitter_early = depletion.emitter_voltage / transport.ver;
        let collector_early = depletion.collector_voltage / transport.vef;
        let neutral = emitter_early.offset(1.) + collector_early;
        // Eq. 4.178 written in terms of regular exponential quotients.
        // This is also the zero-bandgap-gradient limit, without dividing
        // by a small difference of exponentials.
        let gradient = transport.deg / temperature.vt;
        let current_neutral =
            neutral * (-collector_early * gradient).exp() * (neutral * gradient).exprel()
                / gradient.exprel();
        let injection = (forward_density + reverse_density).scale(0.5).offset(1.);
        let floor = S::constant(0.05);
        let depletion_charge = smooth_positive(neutral, floor);
        Self {
            forward,
            reverse,
            forward_density,
            reverse_density,
            density_slope,
            current_charge: smooth_positive(current_neutral, floor) * injection,
            base_charge: depletion_charge * injection,
            depletion_charge,
        }
    }
}

struct Storage<S> {
    emitter: S,
    emitter_partition: S,
    forward_base: S,
    reverse_base: S,
    epilayer: S,
    crowding: S,
}

impl<S: Scalar> Storage<S> {
    fn new(
        prepared: &Prepared,
        temperature: Temperature<S>,
        bias: BaseBias<S>,
        depletion: Depletion<S>,
        epilayer: Epilayer<S>,
        control: &Control<S>,
    ) -> Self {
        let model = prepared.model();
        let charge = model.charge;
        let storage = temperature.storage;
        let transport = temperature.transport;
        let base_scale = storage.taub * transport.ik;
        let emitter = if transport.is.value() == 0. {
            S::constant(0.)
        } else {
            // 504.12.1 correction: the stored charge is QE0*exp, not
            // QE0*expm1. Combine exponentials in log space to avoid
            // underflow of the prefactor before multiplying by exp.
            let logarithm = (transport.is / transport.ik).ln() + bias.bulk_emitter / temperature.vt;
            storage.taue * transport.ik * logarithm.scale(charge.mtau.recip()).exp()
        };
        let forward = base_scale.scale(0.5) * control.depletion_charge * control.forward_density;
        let reverse = base_scale.scale(0.5) * control.depletion_charge * control.reverse_density;
        let epilayer_charge = storage.tepi.scale(2.) * temperature.vt / temperature.resistance.rcv
            * epilayer.injection_fraction
            * (epilayer.base_density + epilayer.contact_density).offset(2.);
        let (emitter_partition, forward_base, reverse_base, crowding) = if model.distributed_base {
            let emitter_slope = emitter.scale(charge.mtau.recip()) / temperature.vt;
            let forward_slope =
                base_scale.scale(0.5) * control.depletion_charge * control.density_slope;
            let crowding = bias.base_resistance.scale(0.2)
                * (depletion.bulk_emitter_slope + forward_slope + emitter_slope);
            let repartition = forward + emitter.scale(charge.ke);
            (
                emitter.scale(1. - charge.ke),
                repartition.scale(1. - charge.xqb),
                reverse + repartition.scale(charge.xqb),
                crowding,
            )
        } else {
            (emitter, forward, reverse, S::constant(0.))
        };
        Self {
            emitter,
            emitter_partition,
            forward_base,
            reverse_base,
            epilayer: epilayer_charge,
            crowding,
        }
    }
}

impl Prepared {
    /// Evaluate intrinsic transport and diffusion storage at local bias.
    ///
    /// The nonideal base-current conductance floor is an occurrence-level
    /// solver input, not a temperature-scaled physical model parameter.
    ///
    /// # Errors
    /// Invalid conductance floor or nonrepresentable constitutive state.
    pub fn intrinsic<S: Scalar>(
        &self,
        temperature: Temperature<S>,
        bias: BaseBias<S>,
        depletion: Depletion<S>,
        epilayer: Epilayer<S>,
        gmin: f64,
    ) -> Result<Intrinsic<S>> {
        if !gmin.is_finite() || gmin < 0. {
            return Err(Error::Domain("invalid 504.12.1 conductance floor".into()));
        }
        let base = self.model().base;
        let transport = temperature.transport;
        let control = Control::new(temperature, bias.bulk_emitter, depletion, epilayer);
        let excess = (bias.bulk_emitter / temperature.vt).exp_m1();
        let reverse_excess = epilayer.reverse_exponential.offset(-1.);
        let ideal = transport.is / transport.bf;
        let recombination =
            (excess + reverse_excess) * (depletion.collector_voltage / transport.vef).offset(1.);
        let bulk_base_current = ideal.scale(1. - base.xibi)
            * (excess.scale(1. - base.xrec) + recombination.scale(base.xrec));
        let base_resistance = temperature.resistance.rbv.scale(3.) / control.base_charge;
        let storage = Storage::new(self, temperature, bias, depletion, epilayer, &control);
        let point = Intrinsic {
            forward_current: control.forward,
            reverse_current: control.reverse,
            transfer_current: (control.forward - control.reverse) / control.current_charge,
            bulk_base_current,
            sidewall_base_current: ideal.scale(base.xibi)
                * (bias.sidewall_emitter / temperature.vt).exp_m1(),
            nonideal_base_current: transport.ibf
                * (bias.bulk_emitter / temperature.vt.scale(base.mlf)).exp_m1()
                + bias.bulk_emitter.scale(gmin),
            base_resistance,
            base_spreading_current: (temperature.vt.scale(2.)
                * (bias.base_resistance / temperature.vt).exp_m1()
                + bias.base_resistance)
                / base_resistance,
            normalized_current_charge: control.current_charge,
            normalized_base_charge: control.base_charge,
            normalized_forward_density: control.forward_density,
            normalized_reverse_density: control.reverse_density,
            emitter_storage: storage.emitter,
            emitter_charge: storage.emitter_partition,
            forward_base_charge: storage.forward_base,
            reverse_base_charge: storage.reverse_base,
            epilayer_charge: storage.epilayer,
            crowding_charge: storage.crowding,
        };
        point.validate()
    }
}

impl<S: Scalar> Intrinsic<S> {
    fn validate(self) -> Result<Self> {
        if [
            self.forward_current,
            self.reverse_current,
            self.transfer_current,
            self.bulk_base_current,
            self.sidewall_base_current,
            self.nonideal_base_current,
            self.base_resistance,
            self.base_spreading_current,
            self.normalized_current_charge,
            self.normalized_base_charge,
            self.normalized_forward_density,
            self.normalized_reverse_density,
            self.emitter_storage,
            self.emitter_charge,
            self.forward_base_charge,
            self.reverse_base_charge,
            self.epilayer_charge,
            self.crowding_charge,
        ]
        .into_iter()
        .all(Scalar::is_finite)
        {
            Ok(self)
        } else {
            Err(Error::Domain("nonfinite 504.12.1 intrinsic state".into()))
        }
    }
}
