//! Native v3.0 size and temperature preparation, independent of solver state.
mod dc;
mod junction;
mod noise;
mod nqs;
mod terminal;
pub use dc::{Bsim3V0Bias, Bsim3V0ChannelPoint, Bsim3V0ChargePoint};
pub use junction::Bsim3V0Junctions;
pub use terminal::Bsim3V0TerminalSample;

use super::{Bsim3V0ModelSetup, EPS_OXIDE, VARIANT, slot};
use crate::bsim3_common::BinningFactors;
use crate::{BoundParameters, ModelError, MosPolarity, ParameterScope, ParameterValue};

const EPS_SI: f64 = 1.035_94e-10;
const CHARGE: f64 = 1.602_19e-19;
const KB_OVER_Q: f64 = 8.617_087e-5;
const REFERENCE_TEMPERATURE: f64 = 27. + 273.15;
const REFERENCE_VT: f64 = 1.380_648_52e-23 * REFERENCE_TEMPERATURE / 1.602_176_620_8e-19;
const REFERENCE_ROOT2: f64 = std::f64::consts::SQRT_2;

fn positive(value: f64, name: &'static str) -> Result<f64, ModelError> {
    if value.is_finite() && value > 0. {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

const fn finite(value: f64, name: &'static str) -> Result<f64, ModelError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

/// Drawn and effective physical dimensions in metres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3V0Geometry {
    /// Drawn channel length.
    pub length: f64,
    /// Drawn channel width.
    pub width: f64,
    /// Current-law effective length.
    pub leff: f64,
    /// Current-law effective width.
    pub weff: f64,
    /// Charge-law effective length.
    pub leff_cv: f64,
    /// Charge-law effective width.
    pub weff_cv: f64,
    /// Current-law length reduction.
    pub dl: f64,
    /// Current-law width reduction.
    pub dw: f64,
    /// Charge-law length reduction.
    pub dlc: f64,
    /// Charge-law width reduction.
    pub dwc: f64,
}

impl Bsim3V0Geometry {
    fn new(model: &Bsim3V0ModelSetup, length: f64, width: f64) -> Result<Self, ModelError> {
        positive(length, "l")?;
        positive(width, "w")?;
        let reduction = |names: [&str; 5]| -> Result<f64, ModelError> {
            let lp = length.powf(model.real(names[0])?);
            let wp = width.powf(model.real(names[1])?);
            Ok(model.real(names[2])? / lp
                + model.real(names[3])? / wp
                + model.real(names[4])? / (lp * wp))
        };
        let length_correction = reduction(["lln", "lwn", "ll", "lw", "lwl"])?;
        let width_correction = reduction(["wln", "wwn", "wl", "ww", "wwl"])?;
        // Unlike v3.3, the same size-dependent correction applies to DC and CV.
        let dl = model.real("lint")? + length_correction;
        let dw = model.real("wint")? + width_correction;
        let dlc = model.real("dlc")? + length_correction;
        let dwc = model.real("dwc")? + width_correction;
        Ok(Self {
            length,
            width,
            leff: positive(2.0_f64.mul_add(-dl, length), "leff")?,
            weff: positive(2.0_f64.mul_add(-dw, width), "weff")?,
            leff_cv: positive(2.0_f64.mul_add(-dlc, length), "leff_cv")?,
            weff_cv: positive(2.0_f64.mul_add(-dwc, width), "weff_cv")?,
            dl,
            dw,
            dlc,
            dwc,
        })
    }
}

macro_rules! define_binned_parameters {
    ($(($base:ident, $l:ident, $w:ident, $area:ident),)*) => {
        #[derive(Clone, Debug, PartialEq)]
        pub(super) struct BinnedParameters {
            $(pub(super) $base: f64,)*
        }

        impl BinnedParameters {
            fn new(model: &Bsim3V0ModelSetup, factors: BinningFactors) -> Result<Self, ModelError> {
                Ok(Self {
                    $($base: finite(factors.apply(
                        model.real(stringify!($base))?,
                        model.real(stringify!($l))?,
                        model.real(stringify!($w))?,
                        model.real(stringify!($area).trim_start_matches("r#"))?,
                    ), stringify!($base))?,)*
                })
            }

            fn get(&self, name: &str) -> Option<f64> {
                match name {
                    $(stringify!($base) => Some(self.$base),)*
                    _ => None,
                }
            }

            const fn is_finite(&self) -> bool {
                $(self.$base.is_finite() &&)* true
            }
        }

        const BINNED_NAMES: &[&str] = &[$(stringify!($base),)*];
    };
}

super::size_data::binned_fields!(define_binned_parameters);

/// The complete native v3.0 size-dependent parameter names, before derived fields.
#[must_use = "names identify the native binning contract"]
pub const fn size_dependent_names() -> &'static [&'static str] {
    BINNED_NAMES
}

/// Native nonfatal body-effect setup diagnostics.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Bsim3V0BodyWarning {
    /// K2 was supplied without its companion K1; native default K1=0.53 applies.
    MissingK1,
    /// K1 was supplied without its companion K2; native default K2=-0.0186 applies.
    MissingK2,
    /// Explicit input bypassed by the given K1/K2 body-effect branch.
    IgnoredBodyParameter(&'static str),
}

/// Derived thermal and electrostatic quantities of one prepared size.
#[derive(Clone, Debug, PartialEq)]
struct Electrostatics {
    phi: f64,
    sqrt_phi: f64,
    phi_three_halves: f64,
    xdep0: f64,
    sqrt_xdep0: f64,
    litl: f64,
    vbi: f64,
    cdep0: f64,
    vbsc: f64,
    vfb: f64,
    theta0vb0: f64,
    theta_rout: f64,
    warnings: Vec<Bsim3V0BodyWarning>,
}

impl Electrostatics {
    #[expect(
        clippy::suboptimal_flops,
        reason = "The native v3.0 temperature pass uses separate binary64 operations; retain cancellation and branch boundaries"
    )]
    fn new(
        model: &Bsim3V0ModelSetup,
        binned: &mut BinnedParameters,
        geometry: Bsim3V0Geometry,
    ) -> Result<Self, ModelError> {
        let cox = model.oxide_capacitance();
        if !model.is_given(slot("nch")?) && model.is_given(slot("gamma1")?) {
            let gamma_cox = binned.gamma1 * cox;
            binned.nch = 3.021e22 * gamma_cox * gamma_cox;
        }
        let nominal = model.real("tnom")?;
        let vtm0 = KB_OVER_Q * nominal;
        let eg = 1.16 - 7.02e-4 * nominal * nominal / (nominal + 1108.);
        let ratio = nominal / REFERENCE_TEMPERATURE;
        let ni = 1.45e10 * ratio * ratio.sqrt() * (21.556_598_1 - eg / (2. * vtm0)).exp();
        let phi = positive(2. * vtm0 * (binned.nch / ni).ln(), "phi")?;
        let sqrt_phi = phi.sqrt();
        let xdep0 = (2. * EPS_SI / (CHARGE * binned.nch * 1e6)).sqrt() * sqrt_phi;
        let litl = (3. * binned.xj * model.real("tox")?).sqrt();
        let vbi = vtm0 * (1e20 * binned.nch / (ni * ni)).ln();
        let cdep0 = (CHARGE * EPS_SI * binned.nch * 1e6 / 2. / phi).sqrt();

        let warnings = body_effect(model, binned, phi, sqrt_phi)?;
        let vbsc = if binned.k2 > 0. {
            let transition = 0.5 * binned.k1 / binned.k2;
            (0.9 * (phi - transition * transition)).clamp(-30., -3.)
        } else {
            -10.
        };
        let polarity = if model.polarity() == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        let body_shift = binned.k1 * sqrt_phi;
        let vfb = if model.is_given(slot("vth0")?) {
            polarity * binned.vth0 - phi - body_shift
        } else {
            binned.vth0 = polarity * (-1. + phi + body_shift);
            // b3v0temp sets VTH0 but leaves the zero-initialized VFB field
            // untouched when VTH0 was not given. Later revisions differ.
            0.
        };
        let characteristic = (EPS_SI / EPS_OXIDE * model.real("tox")? * xdep0).sqrt();
        let theta = |coefficient: f64| {
            let exponent = (-0.5 * coefficient * geometry.leff / characteristic).exp();
            exponent + 2. * exponent * exponent
        };
        let theta0vb0 = theta(binned.dsub);
        let theta_rout = binned.pdiblc1 * theta(binned.drout) + binned.pdiblc2;
        let result = Self {
            phi,
            sqrt_phi,
            phi_three_halves: sqrt_phi * phi,
            xdep0,
            sqrt_xdep0: xdep0.sqrt(),
            litl,
            vbi,
            cdep0,
            vbsc,
            vfb,
            theta0vb0,
            theta_rout,
            warnings,
        };
        for (name, value) in [
            ("phi", result.phi),
            ("sqrt_phi", result.sqrt_phi),
            ("phis3", result.phi_three_halves),
            ("xdep0", result.xdep0),
            ("sqrt_xdep0", result.sqrt_xdep0),
            ("litl", result.litl),
            ("vbi", result.vbi),
            ("cdep0", result.cdep0),
            ("vbsc", result.vbsc),
            ("vfb", result.vfb),
            ("theta0vb0", result.theta0vb0),
            ("thetarout", result.theta_rout),
        ] {
            finite(value, name)?;
        }
        Ok(result)
    }
}

#[expect(
    clippy::suboptimal_flops,
    reason = "The native body-effect preparation uses separate binary64 operations"
)]
fn body_effect(
    model: &Bsim3V0ModelSetup,
    binned: &mut BinnedParameters,
    phi: f64,
    sqrt_phi: f64,
) -> Result<Vec<Bsim3V0BodyWarning>, ModelError> {
    let mut warnings = Vec::new();
    let k1_given = model.is_given(slot("k1")?);
    let k2_given = model.is_given(slot("k2")?);
    if k1_given || k2_given {
        if !k1_given {
            binned.k1 = 0.53;
            warnings.push(Bsim3V0BodyWarning::MissingK1);
        }
        if !k2_given {
            binned.k2 = -0.0186;
            warnings.push(Bsim3V0BodyWarning::MissingK2);
        }
        for name in ["nsub", "xt", "vbx", "vbm", "gamma1", "gamma2"] {
            if model.is_given(slot(name)?) {
                warnings.push(Bsim3V0BodyWarning::IgnoredBodyParameter(name));
            }
        }
        return Ok(warnings);
    }
    if !model.is_given(slot("vbx")?) {
        binned.vbx = phi - 7.7348e-4 * binned.nch * binned.xt * binned.xt;
    }
    binned.vbx = -binned.vbx.abs();
    binned.vbm = -binned.vbm.abs();
    if !model.is_given(slot("gamma1")?) {
        binned.gamma1 = 5.753e-12 * binned.nch.sqrt() / model.oxide_capacitance();
    }
    if !model.is_given(slot("gamma2")?) {
        binned.gamma2 = 5.753e-12 * binned.nsub.sqrt() / model.oxide_capacitance();
    }
    let gamma_difference = binned.gamma1 - binned.gamma2;
    let body_transition = (phi - binned.vbx).sqrt() - sqrt_phi;
    let maximum_body = (phi * (phi - binned.vbm)).sqrt() - phi;
    binned.k2 = gamma_difference * body_transition / (2. * maximum_body + binned.vbm);
    binned.k1 = binned.gamma2 - 2. * binned.k2 * (phi - binned.vbm).sqrt();
    Ok(warnings)
}

#[derive(Clone, Debug, PartialEq)]
struct ThermalSize {
    abulkcvfactor: f64,
    u0temp: f64,
    vsattemp: f64,
    rds0: f64,
    cgdo: f64,
    cgso: f64,
    cgbo: f64,
}

impl ThermalSize {
    #[expect(
        clippy::suboptimal_flops,
        reason = "Native v3.0 binned temperature coefficients use separately rounded products"
    )]
    fn new(
        model: &Bsim3V0ModelSetup,
        binned: &mut BinnedParameters,
        geometry: Bsim3V0Geometry,
        temperature: f64,
    ) -> Result<Self, ModelError> {
        let ratio = temperature / model.real("tnom")?;
        let delta = ratio - 1.;
        // v3.0 uses the DC length and the *binned* temperature coefficients.
        let abulkcvfactor = 1. + (binned.clc / geometry.leff).powf(binned.cle);
        binned.ua += binned.ua1 * delta;
        binned.ub += binned.ub1 * delta;
        binned.uc += binned.uc1 * delta;
        let result = Self {
            abulkcvfactor,
            u0temp: binned.u0 * ratio.powf(binned.ute),
            vsattemp: binned.vsat - binned.at * delta,
            rds0: (binned.rdsw + binned.prt * delta) / (geometry.weff * 1e6).powf(binned.wr),
            cgdo: (model.real("cgdo")? + binned.cf) * geometry.weff_cv,
            cgso: (model.real("cgso")? + binned.cf) * geometry.weff_cv,
            cgbo: model.real("cgbo")? * geometry.leff_cv,
        };
        for (name, value) in [
            ("abulkcvfactor", result.abulkcvfactor),
            ("u0temp", result.u0temp),
            ("vsattemp", result.vsattemp),
            ("rds0", result.rds0),
            ("cgdo", result.cgdo),
            ("cgso", result.cgso),
            ("cgbo", result.cgbo),
        ] {
            finite(value, name)?;
        }
        Ok(result)
    }
}

/// Native v3.0 per-diffusion occurrence parameters before terminal evaluation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3V0Diffusion {
    /// Diffusion area in square metres.
    pub area: f64,
    /// Diffusion perimeter in metres.
    pub perimeter: f64,
    /// Sheet-resistance square count.
    pub squares: f64,
    /// Per-unit-device series conductance, or zero without a series branch.
    pub series_conductance: f64,
}

/// Prepared v3.0 occurrence, with no numerical history or matrix allocation.
#[derive(Clone, Debug, PartialEq)]
pub struct Bsim3V0InstanceSetup {
    /// Physical geometry.
    pub geometry: Bsim3V0Geometry,
    /// Physical polarity.
    pub polarity: MosPolarity,
    /// Parallel device multiplier.
    pub multiplier: f64,
    /// Native per-instance NQS selector.
    pub nqs_mod: i32,
    /// Drain diffusion.
    pub drain: Bsim3V0Diffusion,
    /// Source diffusion.
    pub source: Bsim3V0Diffusion,
    /// Initial VDS, VGS, VBS values.
    pub initial_voltages: [f64; 3],
    /// OFF flag (initialization policy).
    pub off: bool,
    /// Absolute circuit temperature in kelvin.
    pub temperature: f64,
    /// Thermal voltage (V).
    pub thermal_voltage: f64,
    /// Native junction limiting critical voltage (V).
    pub vcrit: f64,
    /// Electrostatic oxide-thickness factor.
    pub factor1: f64,
    /// Bottom junction potential clamped by the native temperature pass.
    pub pb: f64,
    /// Sidewall junction potential clamped by the native temperature pass.
    pub pbsw: f64,
    channel_model: dc::ChannelModel,
    noise_model: noise::NoiseModel,
    drain_junction: junction::Junction,
    source_junction: junction::Junction,
    binned: BinnedParameters,
    electrostatics: Electrostatics,
    thermal: ThermalSize,
}

fn instance_real(source: &BoundParameters, name: &str, default: f64) -> Result<f64, ModelError> {
    let spec = VARIANT
        .parameter(ParameterScope::Instance, name)
        .ok_or_else(|| ModelError::UnknownParameter(name.to_owned()))?;
    match source.get_slot(spec.slot) {
        Some(ParameterValue::Real(value)) => Ok(*value),
        None => Ok(default),
        _ => Err(ModelError::WrongModelScope),
    }
}

fn instance_integer(source: &BoundParameters, name: &str, default: i32) -> Result<i32, ModelError> {
    let spec = VARIANT
        .parameter(ParameterScope::Instance, name)
        .ok_or_else(|| ModelError::UnknownParameter(name.to_owned()))?;
    match source.get_slot(spec.slot) {
        Some(ParameterValue::Integer(value)) => Ok(*value),
        None => Ok(default),
        _ => Err(ModelError::WrongModelScope),
    }
}

fn diffusion(
    model: &Bsim3V0ModelSetup,
    source: &BoundParameters,
    names: [&str; 3],
) -> Result<Bsim3V0Diffusion, ModelError> {
    let squares = instance_real(source, names[2], 1.)?;
    let resistance = model.real("rsh")? * squares;
    let series_conductance = if resistance > 0. { 1. / resistance } else { 0. };
    Ok(Bsim3V0Diffusion {
        area: instance_real(source, names[0], 0.)?,
        perimeter: instance_real(source, names[1], 0.)?,
        squares,
        series_conductance: finite(series_conductance, "series_conductance")?,
    })
}

impl Bsim3V0ModelSetup {
    /// Prepare a native v3.0 occurrence at a circuit temperature in kelvin.
    /// L/W, junction areas and perimeters have already undergone source SCALE.
    /// Ordered partial IC vectors overwrite only the supplied components.
    ///
    /// # Errors
    /// Invalid source inputs, nonpositive geometry or temperatures, or
    /// nonrepresentable physical parameters.
    pub fn prepare_instance<'a>(
        &self,
        inputs: impl IntoIterator<Item = (&'a str, ParameterValue)>,
        temperature: f64,
    ) -> Result<Bsim3V0InstanceSetup, ModelError> {
        positive(temperature, "temperature")?;
        let inputs: Vec<_> = inputs.into_iter().collect();
        let source =
            BoundParameters::bind(VARIANT, ParameterScope::Instance, inputs.iter().cloned())?;
        let mut initial_voltages = [0.; 3];
        let mut off = false;
        for (name, value) in inputs {
            if name.eq_ignore_ascii_case("ic") {
                let ParameterValue::RealVector(values) = value else {
                    return Err(ModelError::WrongModelScope);
                };
                if values.is_empty() || values.len() > 3 {
                    return Err(ModelError::InvalidInitialConditions(values.len()));
                }
                initial_voltages[..values.len()].copy_from_slice(&values);
            } else if name.eq_ignore_ascii_case("off") {
                let ParameterValue::Flag(value) = value else {
                    return Err(ModelError::WrongModelScope);
                };
                off = value;
            }
        }
        let geometry = Bsim3V0Geometry::new(
            self,
            instance_real(&source, "l", 5e-6)?,
            instance_real(&source, "w", 5e-6)?,
        )?;
        let bin_unit = self.integer("binunit")?;
        let mut binned = BinnedParameters::new(
            self,
            BinningFactors::new(geometry.leff, geometry.weff, bin_unit),
        )?;
        let thermal = ThermalSize::new(self, &mut binned, geometry, temperature)?;
        let electrostatics = Electrostatics::new(self, &mut binned, geometry)?;
        if !binned.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM3v0 binned parameters",
            ));
        }
        let drain_diffusion = diffusion(self, &source, ["ad", "pd", "nrd"])?;
        let source_diffusion = diffusion(self, &source, ["as", "ps", "nrs"])?;
        Ok(Bsim3V0InstanceSetup {
            geometry,
            polarity: self.polarity(),
            multiplier: positive(instance_real(&source, "m", 1.)?, "m")?,
            nqs_mod: instance_integer(&source, "nqsmod", self.integer("nqsmod")?)?,
            drain: drain_diffusion,
            source: source_diffusion,
            initial_voltages,
            off,
            temperature,
            thermal_voltage: KB_OVER_Q * temperature,
            vcrit: REFERENCE_VT * (REFERENCE_VT / (REFERENCE_ROOT2 * 1e-14)).ln(),
            factor1: (EPS_SI / EPS_OXIDE * self.real("tox")?).sqrt(),
            pb: self.real("pb")?.max(0.1),
            pbsw: self.real("pbsw")?.max(0.1),
            channel_model: dc::ChannelModel::new(self)?,
            noise_model: noise::NoiseModel::new(self)?,
            drain_junction: junction::Junction::new(self, drain_diffusion)?,
            source_junction: junction::Junction::new(self, source_diffusion)?,
            binned,
            electrostatics,
            thermal,
        })
    }
}

impl Bsim3V0InstanceSetup {
    /// Size-binned threshold parameter in the original polarity convention.
    #[must_use = "the prepared threshold is required for physical trial limiting"]
    pub const fn threshold_parameter(&self) -> f64 {
        self.binned.vth0
    }

    /// Native nonfatal setup diagnostics in C source order.
    #[must_use = "warnings expose ignored parameters and companion defaults"]
    pub fn warnings(&self) -> &[Bsim3V0BodyWarning] {
        &self.electrostatics.warnings
    }

    /// Binned or derived internal size parameter, in native units.
    #[must_use = "the lookup distinguishes known internal size parameters"]
    pub fn pparam(&self, name: &str) -> Option<f64> {
        let g = &self.geometry;
        let e = &self.electrostatics;
        let t = &self.thermal;
        match name {
            "dl" => Some(g.dl),
            "dw" => Some(g.dw),
            "dlc" => Some(g.dlc),
            "dwc" => Some(g.dwc),
            "leff" => Some(g.leff),
            "weff" => Some(g.weff),
            "leffcv" => Some(g.leff_cv),
            "weffcv" => Some(g.weff_cv),
            "phi" => Some(e.phi),
            "sqrtphi" => Some(e.sqrt_phi),
            "phis3" => Some(e.phi_three_halves),
            "xdep0" => Some(e.xdep0),
            "sqrtxdep0" => Some(e.sqrt_xdep0),
            "litl" => Some(e.litl),
            "vbi" => Some(e.vbi),
            "cdep0" => Some(e.cdep0),
            "vbsc" => Some(e.vbsc),
            "vfb" => Some(e.vfb),
            "theta0vb0" => Some(e.theta0vb0),
            "thetarout" => Some(e.theta_rout),
            "abulkcvfactor" => Some(t.abulkcvfactor),
            "u0temp" => Some(t.u0temp),
            "vsattemp" => Some(t.vsattemp),
            "rds0" => Some(t.rds0),
            "cgdo" => Some(t.cgdo),
            "cgso" => Some(t.cgso),
            "cgbo" => Some(t.cgbo),
            _ => self.binned.get(name),
        }
    }
}
