//! Temperature and parallel-device scaling (definition §4.5–4.6).
//!
//! A single scalar law serves isothermal preparation and electrothermal
//! derivatives. Temperature arguments are absolute kelvin.

use model_kernel_api::{Error, Result, taylor::arithmetic::Scalar};

use crate::{Model, Polarity};

const K_OVER_Q: f64 = 8.617_086_918_058_125e-5;
const CELSIUS_ZERO: f64 = 273.15;

macro_rules! state {
    ($(#[$meta:meta])* $name:ident { $($field:ident),+ $(,)? }) => {
        $(#[$meta])*
        #[derive(Clone, Copy, Debug)]
        pub struct $name<S> {
            $(pub $field: S,)+
        }
        impl<S: Scalar> $name<S> {
            fn finite(self) -> bool {
                $(self.$field.is_finite() &&)+ true
            }
        }
    };
}

state! {
    /// Temperature-scaled depletion voltages, capacitances and constant fraction.
    JunctionState { vde, vdc, vds, cje, cjc, cjs, xp }
}
state! {
    /// Temperature-scaled intrinsic and nonideal transport coefficients.
    TransportState { is, ik, bf, bri, ibf, ibr, vef, ver, izeb, nzeb, vgzeb, bn, deg }
}
state! {
    /// Temperature- and multiplicity-scaled ohmic elements and epilayer data.
    ResistanceState { re, rbc, rbv, rcc, rcblx, rcbli, rcv, scrcv, ihc }
}
state! {
    /// Transit times.
    StorageState { taue, taub, tepi, taur }
}
state! {
    /// Parasitic substrate transport.
    SubstrateState { iss, icss, iks }
}

/// Ambient-independent multiplicity scaling of the flicker-noise coefficients.
#[derive(Clone, Copy, Debug)]
pub struct NoiseState {
    pub kf: f64,
    pub kfn: f64,
}

/// All local-temperature-dependent coefficients used by the physical equations.
#[derive(Clone, Copy, Debug)]
pub struct Temperature<S> {
    pub kelvin: S,
    pub vt: S,
    pub junction: JunctionState<S>,
    pub transport: TransportState<S>,
    pub resistance: ResistanceState<S>,
    pub storage: StorageState<S>,
    pub substrate: SubstrateState<S>,
}

/// Validated occurrence preparation, independent of Newton coordinates.
#[derive(Clone, Copy, Debug)]
pub struct Prepared {
    model: Model,
    ambient: f64,
    reference: f64,
    multiplicity: f64,
    noise: NoiseState,
    thermal_resistance: f64,
    thermal_capacitance: f64,
}

fn positive(value: f64, name: &str) -> Result<()> {
    if value.is_finite() && value > 0. {
        Ok(())
    } else {
        Err(Error::Domain(format!("invalid 504.12.1 {name}: {value}")))
    }
}

/// Smooth maximum with stable exponential arguments, Eq. 4.205.
fn smooth_max<S: Scalar>(value: S, floor: S, width: S) -> S {
    if value.value() >= floor.value() {
        value + width * ((floor - value) / width).exp().ln_1p()
    } else {
        floor + width * ((value - floor) / width).exp().ln_1p()
    }
}

/// Multiply a signed coefficient by an exponential without intermediate
/// overflow or a zero-times-infinity indeterminacy.
fn scaled_exp<S: Scalar>(coefficient: f64, exponent: S) -> S {
    if coefficient == 0. {
        return S::constant(0.);
    }
    exponent
        .offset(coefficient.abs().ln())
        .exp()
        .scale(coefficient.signum())
}

struct Law<S> {
    temperature: S,
    vt: S,
    ratio: S,
    log_ratio: S,
    inverse_voltage_difference: S,
}

impl<S: Scalar> Law<S> {
    fn new(temperature: S, reference: f64) -> Self {
        let vt = temperature.scale(K_OVER_Q);
        let ratio = temperature.scale(reference.recip());
        // 1/VT - 1/VTR, written without subtracting nearly equal reciprocals.
        let inverse_voltage_difference =
            (S::constant(reference) - temperature) / vt.scale(reference);
        Self {
            temperature,
            vt,
            ratio,
            log_ratio: ratio.ln(),
            inverse_voltage_difference,
        }
    }

    fn power(&self, coefficient: f64, exponent: f64) -> S {
        scaled_exp(coefficient, self.log_ratio.scale(exponent))
    }

    fn activation(&self, exponent: f64, gap: f64) -> S {
        self.log_ratio.scale(exponent) - self.inverse_voltage_difference.scale(gap)
    }

    fn diffusion_voltage(&self, nominal: f64, bandgap: f64) -> S {
        let unbounded = self.ratio.scale(nominal - bandgap).offset(bandgap)
            - (self.vt * self.log_ratio).scale(3.);
        smooth_max(unbounded, S::constant(0.05), self.vt)
    }
}

impl Model {
    /// Resolve a global circuit ambient and positive parallel multiplicity.
    ///
    /// # Errors
    /// Invalid nominal data, temperature, multiplicity or derived coefficients.
    pub fn prepare(&self, global_ambient: f64, multiplicity: f64) -> Result<Prepared> {
        self.validate()?;
        positive(global_ambient, "global ambient")?;
        positive(multiplicity, "multiplicity")?;
        let ambient = global_ambient + self.temperature.dta;
        positive(ambient, "local ambient")?;
        let reference = self.temperature.tref + CELSIUS_ZERO;
        positive(reference, "reference temperature")?;
        let noise = NoiseState {
            kf: scaled_exp(self.noise.kf, (1. - self.noise.af) * multiplicity.ln()),
            kfn: scaled_exp(
                self.noise.kfn,
                (1. - (self
                    .noise
                    .af
                    .mul_add(2. - self.base.mlf, 2. * (self.base.mlf - 1.))))
                    * multiplicity.ln(),
            ),
        };
        let prepared = Prepared {
            model: *self,
            ambient,
            reference,
            multiplicity,
            noise,
            thermal_resistance: scaled_exp(
                self.thermal.rth,
                self.thermal
                    .ath
                    .mul_add((ambient / reference).ln(), -multiplicity.ln()),
            ),
            thermal_capacitance: self.thermal.cth * multiplicity,
        };
        if ![
            noise.kf,
            noise.kfn,
            prepared.thermal_resistance,
            prepared.thermal_capacitance,
        ]
        .into_iter()
        .all(f64::is_finite)
        {
            return Err(Error::Domain("nonfinite 504.12.1 occurrence data".into()));
        }
        prepared.at_ambient()?;
        Ok(prepared)
    }
}

impl Prepared {
    /// The validated nominal input parameters.
    #[must_use = "the nominal data defines all constitutive laws"]
    pub const fn model(&self) -> &Model {
        &self.model
    }

    /// The local ambient after applying the model temperature offset.
    #[must_use = "the ambient is the thermal reference"]
    pub const fn ambient(&self) -> f64 {
        self.ambient
    }

    /// Effective number of parallel devices.
    #[must_use = "parallel multiplicity controls all extensive coefficients"]
    pub const fn multiplicity(&self) -> f64 {
        self.multiplicity
    }

    /// Flicker coefficients with the documented multiplicity law.
    #[must_use = "the coefficients are used by the physical noise law"]
    pub const fn noise(&self) -> NoiseState {
        self.noise
    }

    /// Local thermal resistance at ambient, not at junction temperature.
    #[must_use = "thermal resistance controls the heat-balance residual"]
    pub const fn thermal_resistance(&self) -> f64 {
        self.thermal_resistance
    }

    /// Local stored-energy coefficient.
    #[must_use = "thermal capacitance controls the heat-balance storage"]
    pub const fn thermal_capacitance(&self) -> f64 {
        self.thermal_capacitance
    }

    /// Evaluate isothermal coefficients at local ambient.
    ///
    /// # Errors
    /// Nonrepresentable or undefined temperature-scaled coefficients.
    pub fn at_ambient(&self) -> Result<Temperature<f64>> {
        self.at_temperature(self.ambient)
    }

    /// Evaluate the exact physical coefficients at a local junction temperature.
    ///
    /// Use the same scalar law for point values and thermal derivatives.
    ///
    /// # Errors
    /// Invalid absolute temperature or nonrepresentable coefficients.
    pub fn at_temperature<S: Scalar>(&self, kelvin: S) -> Result<Temperature<S>> {
        positive(kelvin.value(), "junction temperature")?;
        let law = Law::new(kelvin, self.reference);
        let junction = self.junction(&law);
        let transport = self.transport(&law, junction);
        let state = Temperature {
            kelvin,
            vt: law.vt,
            junction,
            transport,
            resistance: self.resistance(&law),
            storage: self.storage(&law),
            substrate: self.substrate(&law),
        };
        if !(kelvin.is_finite()
            && state.vt.is_finite()
            && state.junction.finite()
            && state.transport.finite()
            && state.resistance.finite()
            && state.storage.finite()
            && state.substrate.finite())
        {
            return Err(Error::Domain(
                "nonfinite 504.12.1 temperature coefficients".into(),
            ));
        }
        Ok(state)
    }

    fn junction<S: Scalar>(&self, law: &Law<S>) -> JunctionState<S> {
        let model = self.model;
        let j = model.junctions;
        let t = model.temperature;
        let s = model.substrate;
        let vde = law.diffusion_voltage(j.vde, t.vgb);
        let vdc = law.diffusion_voltage(j.vdc, t.vgc);
        let vds = law.diffusion_voltage(s.vds, s.vgs);
        let collector_scale = (vdc.recip().scale(j.vdc))
            .powf(j.pc)
            .scale(1. - j.xp)
            .offset(j.xp);
        let m = self.multiplicity;
        JunctionState {
            vde,
            vdc,
            vds,
            cje: vde.recip().scale(j.vde).powf(j.pe).scale(j.cje * m),
            cjc: collector_scale.scale(j.cjc * m),
            cjs: vds.recip().scale(s.vds).powf(s.ps).scale(s.cjs * m),
            xp: collector_scale.recip().scale(j.xp),
        }
    }

    fn transport<S: Scalar>(&self, law: &Law<S>, junction: JunctionState<S>) -> TransportState<S> {
        let b = self.model.base;
        let j = self.model.junctions;
        let t = self.model.temperature;
        let m = self.multiplicity;
        let collector_scale = (junction.vdc.recip().scale(j.vdc))
            .powf(j.pc)
            .scale(1. - j.xp)
            .offset(j.xp);
        let (izeb, nzeb, vgzeb) = self.tunneling(law, junction.vde);
        let bn = match self.model.polarity {
            Polarity::Npn => 1.23e8,
            Polarity::Pnp => 2.04e8,
        };
        let avalanche_scale = if law.temperature.value() < 525. {
            let delta = law.temperature.offset(-300.);
            delta
                .scale(-1.6e-6)
                .offset(7.2e-4)
                .mul_add(delta, S::constant(1.))
        } else {
            S::constant(1.081)
        };
        TransportState {
            is: scaled_exp(b.is * m, law.activation(4. - t.ab - t.aqbo + t.dais, t.vgb)),
            ik: law.power(b.ik * m, 1. - t.ab),
            bf: scaled_exp(b.bf, law.activation(t.ae - t.ab - t.aqbo, t.dvgbf)),
            bri: scaled_exp(b.bri, law.activation(0., t.dvgbr)),
            ibf: scaled_exp(
                b.ibf * m,
                law.activation(2.0_f64.mul_add(-b.mlf, 6.), t.vgj / b.mlf),
            ),
            ibr: scaled_exp(b.ibr * m, law.activation(2., t.vgc / 2.)),
            vef: law.power(b.vef, t.aqbo) / collector_scale,
            ver: law.power(b.ver, t.aqbo) * junction.vde.scale(j.vde.recip()).powf(j.pe),
            izeb,
            nzeb,
            vgzeb,
            bn: avalanche_scale.scale(bn),
            deg: law.power(b.deg, t.aqbo),
        }
    }

    fn tunneling<S: Scalar>(&self, law: &Law<S>, vde: S) -> (S, S, S) {
        let t = self.model.temperature;
        let b = self.model.base;
        let reference = self.reference;
        let zero = smooth_max(
            (t.avgeb * reference).mul_add(reference / (reference + t.tvgeb), t.vgzeb),
            0.05,
            0.1,
        );
        let energy = smooth_max(
            S::constant(zero)
                - law.temperature.scale(t.avgeb) * law.temperature
                    / law.temperature.offset(t.tvgeb),
            S::constant(0.05),
            S::constant(0.1),
        );
        let ratio = energy.scale(t.vgzeb.recip());
        let voltage_ratio = vde.scale(self.model.junctions.vde.recip());
        let pe = self.model.junctions.pe;
        let nzeb = ratio.powf(1.5) * voltage_ratio.powf(pe - 1.);
        let nzeb = nzeb.scale(b.nzeb);
        let log_iz =
            ratio.ln().scale(-0.5) + voltage_ratio.ln().scale(2. - pe) + S::constant(b.nzeb) - nzeb;
        (scaled_exp(b.izeb * self.multiplicity, log_iz), nzeb, energy)
    }

    fn resistance<S: Scalar>(&self, law: &Law<S>) -> ResistanceState<S> {
        let r = self.model.resistances;
        let t = self.model.temperature;
        let m = self.multiplicity;
        ResistanceState {
            re: law.power(r.re / m, t.ae),
            rbc: law.power(r.rbc / m, t.aex),
            rbv: law.power(r.rbv / m, t.ab - t.aqbo),
            rcc: law.power(r.rcc / m, t.ac),
            rcblx: law.power(r.rcblx / m, t.acbl),
            rcbli: law.power(r.rcbli / m, t.acbl),
            rcv: law.power(r.rcv / m, t.aepi),
            scrcv: S::constant(r.scrcv / m),
            ihc: S::constant(self.model.collector.ihc * m),
        }
    }

    fn storage<S: Scalar>(&self, law: &Law<S>) -> StorageState<S> {
        let c = self.model.charge;
        let t = self.model.temperature;
        let taub = law.power(c.taub, t.aqbo + t.ab - 1.);
        let tepi = law.power(c.tepi, t.aepi - 1.);
        StorageState {
            taue: scaled_exp(c.taue, law.activation(t.ab - 2., t.dvgte)),
            taub,
            tepi,
            taur: (taub + tepi).scale(c.taur / (c.taub + c.tepi)),
        }
    }

    fn substrate<S: Scalar>(&self, law: &Law<S>) -> SubstrateState<S> {
        let s = self.model.substrate;
        let t = self.model.temperature;
        let m = self.multiplicity;
        let exponent = law.activation(4. - s.as_, s.vgs);
        let base_substrate = scaled_exp(s.iss * m, exponent);
        let collector_substrate = scaled_exp(
            s.icss * m,
            law.activation(0.5_f64.mul_add(-s.asub, 3.5), s.vgs),
        );
        let iks_exponent = if self.model.base.is > 0. && base_substrate.value() > 0. {
            law.log_ratio.scale(1. - s.as_) + law.activation(4. - t.ab - t.aqbo + t.dais, t.vgb)
                - exponent
        } else {
            law.log_ratio.scale(1. - s.as_)
        };
        SubstrateState {
            iss: base_substrate,
            icss: collector_substrate,
            iks: scaled_exp(s.iks * m, iks_exponent),
        }
    }
}
