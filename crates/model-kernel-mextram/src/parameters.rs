//! Typed model inputs in SI units, except the published Celsius reference
//! temperature. Defaults and domains follow the 504.12.1 parameter contract.
use model_kernel_api::{Error, Result};

/// Embedded transistor polarity; all constitutive equations use NPN bias.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Polarity {
    #[default]
    Npn,
    Pnp,
}

/// The three documented reverse-gain regimes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ReverseGain {
    Basic,
    #[default]
    OhmicAsymptote,
    NoOhmicAsymptote,
}

/// The weak-avalanche law or its distributed-current extension.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Avalanche {
    #[default]
    Basic,
    Distributed,
}

macro_rules! parameters {
    ($(#[$meta:meta])* $name:ident {
        $($(#[$field:meta])* $key:ident: $default:expr, $lo:expr, $hi:expr;)+
    }) => {
        $(#[$meta])*
        #[derive(Clone, Copy, Debug)]
        pub struct $name {
            $($(#[$field])* pub $key: f64,)+
        }
        impl Default for $name {
            fn default() -> Self {
                Self { $($key: $default,)+ }
            }
        }
        impl $name {
            fn assign(&mut self, name: &str, value: f64) -> Result<bool> {
                match name {
                    $(stringify!($key) => {
                        validate_scalar(name, value, $lo, $hi)?;
                        self.$key = value;
                    })+
                    _ => return Ok(false),
                }
                Ok(true)
            }

            pub(crate) fn validate(self) -> Result<()> {
                $(validate_scalar(stringify!($key), self.$key, $lo, $hi)?;)+
                Ok(())
            }
        }
    };
}

fn validate_scalar(name: &str, value: f64, lower: f64, upper: f64) -> Result<()> {
    if !value.is_finite() || !(lower..=upper).contains(&value) {
        return Err(Error::Domain(format!(
            "504.12.1 parameter {name} outside its domain: {value}"
        )));
    }
    Ok(())
}

const INF: f64 = f64::INFINITY;

parameters! {
    /// Intrinsic and extrinsic base transport.
    BaseTransport {
        /// Collector-emitter saturation current.
        is: 22e-18, 0., INF;
        /// Base high-injection knee current.
        ik: 0.1, 1e-12, INF;
        /// Reverse Early voltage.
        ver: 2.5, 0.01, INF;
        /// Forward Early voltage.
        vef: 44., 0.01, INF;
        /// Ideal forward gain.
        bf: 215., 1e-4, INF;
        /// Nonideal forward base saturation current.
        ibf: 2.7e-15, 0., INF;
        /// Forward nonideal emission coefficient.
        mlf: 2., 0.1, INF;
        /// Sidewall fraction of ideal base current.
        xibi: 0., 0., 1.;
        /// Emitter-base tunneling prefactor.
        izeb: 0., 0., INF;
        /// Tunneling exponent parameter.
        nzeb: 22., 0., INF;
        /// Intrinsic reverse gain.
        bri: 7., 1e-4, INF;
        /// Nonideal reverse base saturation current.
        ibr: 1e-15, 0., INF;
        /// Reverse-current crossover voltage.
        vlr: 0.2, -INF, INF;
        /// Extrinsic fraction of reverse injection.
        xext: 0.63, 0., 1.;
        /// Neutral-base recombination factor.
        xrec: 0., 0., INF;
        /// Bandgap difference across the base, eV.
        deg: 0., -INF, INF;
    }
}

parameters! {
    /// Epilayer and impact-ionization parameters.
    CollectorTransport {
        /// Avalanche epilayer thickness, m.
        wavl: 1.1e-6, 1e-9, INF;
        /// Avalanche curvature voltage.
        vavl: 3., 0.01, INF;
        /// Avalanche current spreading factor.
        sfh: 0.3, 0., INF;
        /// Critical velocity-saturation current.
        ihc: 4e-3, 1e-12, INF;
        /// Quasi-saturation onset smoothing.
        axi: 0.3, 0.02, INF;
    }
}

parameters! {
    /// Physical series and distributed resistances, in ohms.
    Resistances {
        /// Emitter contact.
        re: 5., 1e-3, INF;
        /// Constant base component.
        rbc: 23., 1e-3, INF;
        /// Variable base component.
        rbv: 18., 1e-3, INF;
        /// Collector contact.
        rcc: 12., 1e-3, INF;
        /// Extrinsic buried layer; zero means collapsed.
        rcblx: 0., 0., INF;
        /// Intrinsic buried layer; zero means collapsed.
        rcbli: 0., 0., INF;
        /// Unmodulated epilayer.
        rcv: 150., 1e-3, INF;
        /// Space-charge epilayer.
        scrcv: 1250., 1e-3, INF;
    }
}

parameters! {
    /// Emitter and collector junction depletion/overlap data.
    Junctions {
        /// Zero-bias emitter junction capacitance.
        cje: 73e-15, 0., INF;
        /// Emitter diffusion voltage.
        vde: 0.95, 0.05, INF;
        /// Emitter grading coefficient.
        pe: 0.4, 0.01, 0.99;
        /// Sidewall fraction of emitter capacitance.
        xcje: 0.4, 0., 1.;
        /// Emitter-base overlap capacitance.
        cbeo: 0., 0., INF;
        /// Zero-bias collector junction capacitance.
        cjc: 78e-15, 0., INF;
        /// Collector diffusion voltage.
        vdc: 0.68, 0.05, INF;
        /// Collector grading coefficient.
        pc: 0.5, 0.01, 0.99;
        /// Temperature-independent fraction of collector capacitance.
        xp: 0.35, 0., 0.99;
        /// Current modulation of collector depletion.
        mc: 0.5, 0., 1.;
        /// Fraction beneath the emitter.
        xcjc: 0.032, 0., 1.;
        /// Collector-base overlap capacitance.
        cbco: 0., 0., INF;
    }
}

parameters! {
    /// Transport storage and charge partition.
    Charge {
        /// Emitter storage nonideality.
        mtau: 1., 0.1, INF;
        /// Emitter transit time.
        taue: 2e-12, 0., INF;
        /// Base transit time.
        taub: 4.2e-12, 0., INF;
        /// Epilayer transit time.
        tepi: 41e-12, 0., INF;
        /// Reverse extrinsic transit time.
        taur: 520e-12, 0., INF;
        /// Collector-supplied fraction of base diffusion charge.
        xqb: 1. / 3., 0., 1.;
        /// Emitter charge fraction in excess phase.
        ke: 0., 0., 1.;
    }
}

parameters! {
    /// Reference temperature and material scaling parameters.
    TemperatureCoefficients {
        /// Reference temperature, degrees Celsius.
        tref: 25., -273., INF;
        /// Local ambient temperature offset, K.
        dta: 0., -INF, INF;
        /// Zero-bias base-charge exponent.
        aqbo: 0.3, -INF, INF;
        /// Emitter resistivity exponent.
        ae: 0., -INF, INF;
        /// Base resistivity exponent.
        ab: 1., -INF, INF;
        /// Epilayer resistivity exponent.
        aepi: 2.5, -INF, INF;
        /// Extrinsic-base resistivity exponent.
        aex: 0.62, -INF, INF;
        /// Collector-contact resistivity exponent.
        ac: 2., -INF, INF;
        /// Buried-layer resistivity exponent.
        acbl: 2., 0., INF;
        /// Saturation-current exponent correction.
        dais: 0., -INF, INF;
        /// Forward gain bandgap difference.
        dvgbf: 0.05, -INF, INF;
        /// Reverse gain bandgap difference.
        dvgbr: 0.045, -INF, INF;
        /// Base bandgap voltage.
        vgb: 1.17, 0.1, INF;
        /// Collector bandgap voltage.
        vgc: 1.18, 0.1, INF;
        /// Nonideal junction recombination bandgap.
        vgj: 1.15, 0.1, INF;
        /// Emitter tunneling bandgap at the reference temperature.
        vgzeb: 1.15, 0.1, INF;
        /// Tunneling bandgap temperature coefficient.
        avgeb: 4.73e-4, -INF, INF;
        /// Tunneling bandgap temperature offset.
        tvgeb: 636., 0., INF;
        /// Emitter stored-charge bandgap difference.
        dvgte: 0.05, -INF, INF;
    }
}

parameters! {
    /// Low-frequency and RF noise coefficients.
    Noise {
        /// Flicker current exponent.
        af: 2., 0.01, INF;
        /// Ideal base flicker coefficient.
        kf: 20e-12, 0., INF;
        /// Nonideal base flicker coefficient.
        kfn: 20e-12, 0., INF;
        /// Noise transit-time fraction.
        ftaun: 0., 0., 1.;
    }
}

parameters! {
    /// Collector-substrate and parasitic BCS transistor parameters.
    Substrate {
        /// Base-substrate saturation current.
        iss: 48e-18, 0., INF;
        /// Ideal substrate-collector saturation current; negative selects the documented alternative law.
        icss: -1., -INF, INF;
        /// Substrate high-injection knee current.
        iks: 250e-6, 1e-12, INF;
        /// Substrate depletion capacitance.
        cjs: 315e-15, 0., INF;
        /// Substrate diffusion voltage.
        vds: 0.62, 0.05, INF;
        /// Substrate grading exponent.
        ps: 0.34, 0.01, 0.99;
        /// Substrate bandgap voltage.
        vgs: 1.2, 0.1, INF;
        /// Substrate resistivity exponent (AS).
        as_: 1.58, -INF, INF;
        /// Minority-carrier substrate mobility exponent.
        asub: 2., -INF, INF;
    }
}

parameters! {
    /// Local thermal network.
    Thermal {
        /// Thermal resistance at the reference temperature, K/W.
        rth: 300., 0., INF;
        /// Thermal capacitance, J/K.
        cth: 3e-9, 0., INF;
        /// Thermal resistance temperature exponent.
        ath: 0., -INF, INF;
    }
}

/// Immutable physical model inputs, independent of circuit node identity.
#[derive(Clone, Copy, Debug)]
pub struct Model {
    pub polarity: Polarity,
    pub reverse_gain: ReverseGain,
    pub avalanche: Avalanche,
    /// Distributed high-frequency base effects (EXPHI).
    pub distributed_base: bool,
    /// Include reverse component of parasitic substrate transport (EXSUB).
    pub reverse_substrate: bool,
    /// Avalanche shot noise (KAVL).
    pub avalanche_noise: bool,
    /// RF noise correlation law (KC: 0, 1 or 2).
    pub rf_noise: u8,
    pub base: BaseTransport,
    pub collector: CollectorTransport,
    pub resistances: Resistances,
    pub junctions: Junctions,
    pub charge: Charge,
    pub temperature: TemperatureCoefficients,
    pub noise: Noise,
    pub substrate: Substrate,
    pub thermal: Thermal,
}

impl Default for Model {
    fn default() -> Self {
        Self {
            polarity: Polarity::default(),
            reverse_gain: ReverseGain::default(),
            avalanche: Avalanche::default(),
            distributed_base: true,
            reverse_substrate: false,
            avalanche_noise: false,
            rf_noise: 0,
            base: BaseTransport::default(),
            collector: CollectorTransport::default(),
            resistances: Resistances::default(),
            junctions: Junctions::default(),
            charge: Charge::default(),
            temperature: TemperatureCoefficients::default(),
            noise: Noise::default(),
            substrate: Substrate::default(),
            thermal: Thermal::default(),
        }
    }
}

impl Model {
    /// Set a canonical 504.12.1 physical parameter. Source-specific aliases,
    /// level selection, multiplicity and thermal topology are bound outside
    /// the nominal physical model.
    ///
    /// # Errors
    /// Unknown parameter, invalid flag or scalar outside its domain.
    pub fn set_parameter(&mut self, name: &str, value: f64) -> Result<()> {
        let name = name.to_ascii_lowercase();
        let name = if name == "as" { "as_" } else { &name };
        match name {
            "exmod" => {
                self.reverse_gain = match value {
                    0. => ReverseGain::Basic,
                    1. => ReverseGain::OhmicAsymptote,
                    2. => ReverseGain::NoOhmicAsymptote,
                    _ => return Err(flag_error(name, value)),
                }
            }
            "exavl" => {
                self.avalanche = if flag(name, value)? {
                    Avalanche::Distributed
                } else {
                    Avalanche::Basic
                }
            }
            "exphi" => self.distributed_base = flag(name, value)?,
            "exsub" => self.reverse_substrate = flag(name, value)?,
            "kavl" => self.avalanche_noise = flag(name, value)?,
            "kc" => {
                self.rf_noise = match value {
                    0. => 0,
                    1. => 1,
                    2. => 2,
                    _ => return Err(flag_error(name, value)),
                }
            }
            _ => {
                if !(self.base.assign(name, value)?
                    || self.collector.assign(name, value)?
                    || self.resistances.assign(name, value)?
                    || self.junctions.assign(name, value)?
                    || self.charge.assign(name, value)?
                    || self.temperature.assign(name, value)?
                    || self.noise.assign(name, value)?
                    || self.substrate.assign(name, value)?
                    || self.thermal.assign(name, value)?)
                {
                    return Err(Error::Domain(format!("unknown 504.12.1 parameter {name}")));
                }
            }
        }
        Ok(())
    }

    /// Validate every nominal physical parameter.
    ///
    /// # Errors
    /// Invalid parameter or an undefined transit-time ratio.
    pub fn validate(&self) -> Result<()> {
        self.base.validate()?;
        self.collector.validate()?;
        self.resistances.validate()?;
        self.junctions.validate()?;
        self.charge.validate()?;
        self.temperature.validate()?;
        self.noise.validate()?;
        self.substrate.validate()?;
        self.thermal.validate()?;
        if self.rf_noise > 2 || self.charge.taub + self.charge.tepi <= 0. {
            return Err(Error::Domain(
                "invalid 504.12.1 noise or transit-time selector".into(),
            ));
        }
        Ok(())
    }
}

fn flag_error(name: &str, value: f64) -> Error {
    Error::Domain(format!("invalid 504.12.1 flag {name}={value}"))
}

fn flag(name: &str, value: f64) -> Result<bool> {
    match value {
        0. => Ok(false),
        1. => Ok(true),
        _ => Err(flag_error(name, value)),
    }
}
