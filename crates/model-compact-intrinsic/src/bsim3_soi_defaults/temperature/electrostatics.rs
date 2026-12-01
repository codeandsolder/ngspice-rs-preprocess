//! Common electrostatics and PD-only bipolar and CV coefficients.
use super::{
    Bsim3SoiMaterial, CHARGE, Context, EXP_LIMIT, MIN_EXP, OXIDE_PERMITTIVITY,
    SILICON_PERMITTIVITY, all_finite, limited_exp,
};
use crate::ModelError;

/// Ambient electrostatic coefficients shared by the three families.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3SoiElectrostatics {
    /// Backgate flat-band voltage.
    pub back_flat_band: f64,
    /// Surface potential.
    pub phi: f64,
    /// Square root of surface potential.
    pub sqrt_phi: f64,
    /// Surface potential to power 3/2.
    pub phi_three_halves: f64,
    /// Zero-bias depletion depth.
    pub depletion_depth: f64,
    /// Square root of zero-bias depletion depth.
    pub sqrt_depletion_depth: f64,
    /// Characteristic short-channel length.
    pub characteristic_length: f64,
    /// Built-in voltage.
    pub built_in_voltage: f64,
    /// Zero-bias depletion capacitance density.
    pub depletion_capacitance: f64,
    /// Body-voltage lower-limit coefficient.
    pub body_voltage_limit: f64,
    /// Width-corrected K1 (equals K1 for FD/DD).
    pub effective_k1: f64,
    /// Front gate flat-band voltage.
    pub flat_band: f64,
    /// DIBL zero-body-bias coefficient.
    pub theta_body: f64,
    /// Output-resistance coefficient.
    pub theta_output: f64,
}

/// Additional PD bipolar transport and capacitance-mode-three coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3SoiPdCoefficients {
    /// Bipolar base transport factor.
    pub bipolar_transport_factor: f64,
    /// Bipolar length ratio.
    pub bipolar_length_ratio: f64,
    /// Diffusion length ratio.
    pub diffusion_length_ratio: f64,
    /// Early voltage.
    pub early_voltage: f64,
    /// Zero-bias flat-band voltage for CAPMOD=3.
    pub zero_bias_flat_band: f64,
    /// One third of the Debye length.
    pub debye_length: f64,
}

#[expect(
    clippy::suboptimal_flops,
    reason = "Source body-effect derivation retains rounded products and cancellation"
)]
fn body_effect(
    c: &mut Context<'_>,
    m: &Bsim3SoiMaterial,
    phi: f64,
    sqrt_phi: f64,
) -> Result<(f64, f64), ModelError> {
    let nch = c.s("nch")?;
    let nsub = c.s("nsub")?;
    let mut vbm = c.s("vbm")?;
    if c.given("k1")? || c.given("k2")? {
        if !c.given("k1")? {
            c.set_size("k1", 0.53)?;
        }
        if !c.given("k2")? {
            c.set_size("k2", -0.0186)?;
        }
    } else {
        let xt = c.s("xt")?;
        let vbx = if c.given("vbx")? {
            c.s("vbx")?
        } else {
            phi - 7.7348e-4 * nch * xt * xt
        };
        let vbx = if vbx > 0.0 { -vbx } else { vbx };
        if vbm > 0.0 {
            vbm = -vbm;
        }
        c.set_size("vbx", vbx)?;
        c.set_size("vbm", vbm)?;
        let gamma1 = if c.given("gamma1")? {
            c.s("gamma1")?
        } else {
            5.753e-12 * nch.sqrt() / m.oxide_capacitance
        };
        let gamma2 = if c.given("gamma2")? {
            c.s("gamma2")?
        } else {
            5.753e-12 * nsub.sqrt() / m.oxide_capacitance
        };
        c.set_size("gamma1", gamma1)?;
        c.set_size("gamma2", gamma2)?;
        let t1 = (phi - vbx).sqrt() - sqrt_phi;
        let t2 = (phi * (phi - vbm)).sqrt() - phi;
        let k2 = (gamma1 - gamma2) * t1 / (2.0 * t2 + vbm);
        let k1 = gamma2 - 2.0 * k2 * (phi - vbm).sqrt();
        c.set_size("k1", k1)?;
        c.set_size("k2", k2)?;
    }
    let k1 = c.s("k1")?;
    let k2 = c.s("k2")?;
    let limit = if k2 < 0.0 {
        let t = 0.5 * k1 / k2;
        (0.9 * (phi - t * t)).clamp(-30.0, -3.0)
    } else {
        -30.0
    };
    let limit = limit.min(vbm);
    let effective = if c.pd() {
        k1 * (1.0 + c.s("k1w1")? / (c.geometry.geometry().dc.width_m + c.s("k1w2")?).max(1e-8))
    } else {
        k1
    };
    all_finite([limit, effective], "SOI body effect")?;
    Ok((limit, effective))
}

#[expect(
    clippy::suboptimal_flops,
    reason = "Native electrostatic equations preserve source rounding at threshold and DIBL"
)]
pub(super) fn prepare(
    c: &mut Context<'_>,
    m: &Bsim3SoiMaterial,
) -> Result<Bsim3SoiElectrostatics, ModelError> {
    if !c.given("nch")? && c.given("gamma1")? {
        let t = c.s("gamma1")? * m.oxide_capacitance;
        c.set_size("nch", 3.021e22 * t * t)?;
    }
    let nch = c.s("nch")?;
    let nsub = c.s("nsub")?;
    let ni = m.intrinsic_density;
    let vt = m.thermal_voltage;
    let polarity = c.polarity();
    let back_flat_band = if nsub > 0.0 {
        -polarity * vt * (nch / nsub).ln()
    } else {
        -polarity * vt * (-nch * nsub / ni / ni).ln()
    };
    let phi = 2.0 * vt * (nch / ni).ln();
    let sqrt_phi = phi.sqrt();
    let phi_three_halves = sqrt_phi * phi;
    let depletion_depth = (2.0 * SILICON_PERMITTIVITY / (CHARGE * nch * 1e6)).sqrt() * sqrt_phi;
    let sqrt_depletion_depth = depletion_depth.sqrt();
    let characteristic_length = (3.0 * c.m("xj")? * c.m("tox")?).sqrt();
    let built_in_voltage = vt * (1e20 * nch / (ni * ni)).ln();
    let depletion_capacitance = (CHARGE * SILICON_PERMITTIVITY * nch * 1e6 / 2.0 / phi).sqrt();
    let (body_voltage_limit, effective_k1) = body_effect(c, m, phi, sqrt_phi)?;
    let flat_band = if c.given("vth0")? {
        polarity * c.s("vth0")? - phi - effective_k1 * sqrt_phi
    } else {
        let vfb = -1.0;
        c.set_size("vth0", polarity * (vfb + phi + effective_k1 * sqrt_phi))?;
        vfb
    };
    let scale = (SILICON_PERMITTIVITY / OXIDE_PERMITTIVITY * c.m("tox")? * depletion_depth).sqrt();
    let l = c.geometry.geometry().dc.length_m;
    let t = (-0.5 * c.s("dsub")? * l / scale).exp();
    let theta_body = t + 2.0 * t * t;
    let t = (-0.5 * c.s("drout")? * l / scale).exp();
    let theta_output = c.s("pdiblc1")? * (t + 2.0 * t * t) + c.s("pdiblc2")?;
    all_finite(
        [
            back_flat_band,
            phi,
            sqrt_phi,
            phi_three_halves,
            depletion_depth,
            sqrt_depletion_depth,
            characteristic_length,
            built_in_voltage,
            depletion_capacitance,
            body_voltage_limit,
            effective_k1,
            flat_band,
            theta_body,
            theta_output,
        ],
        "SOI electrostatics",
    )?;
    Ok(Bsim3SoiElectrostatics {
        back_flat_band,
        phi,
        sqrt_phi,
        phi_three_halves,
        depletion_depth,
        sqrt_depletion_depth,
        characteristic_length,
        built_in_voltage,
        depletion_capacitance,
        body_voltage_limit,
        effective_k1,
        flat_band,
        theta_body,
        theta_output,
    })
}

#[expect(
    clippy::suboptimal_flops,
    reason = "Native PD bipolar and CV flat-band expressions preserve source rounding"
)]
pub(super) fn prepare_pd(
    c: &mut Context<'_>,
    m: &Bsim3SoiMaterial,
    e: &Bsim3SoiElectrostatics,
) -> Result<Bsim3SoiPdCoefficients, ModelError> {
    let g = c.geometry.geometry();
    let l = g.dc.length_m;
    let w = g.dc.width_m;
    let ln = c.m("ln")?.max(1e-15);
    c.set_model("ln", ln)?;
    let bipolar_transport_factor = limited_exp(-0.5 * l * l / ln / ln);
    let t = c.s("lbjt0")? * (1.0 / l + 1.0 / ln);
    let bipolar_length_ratio = t.powf(c.s("nbjt")?);
    let diffusion_length_ratio = 1.0 + c.m("ldif0")? * t.powf(c.m("ndif")?);
    let early_voltage = (c.s("vabjt")? + c.s("aely")? * l).max(1.0);
    let tmp1 = e.built_in_voltage - e.phi;
    let tmp2 = m.length_factor * e.sqrt_depletion_depth;
    let theta = |x: f64| {
        let t = if x > -EXP_LIMIT { x.exp() } else { MIN_EXP };
        t * (1.0 + 2.0 * t)
    };
    let t2 = c.s("dvt0w")? * theta(-0.5 * c.s("dvt1w")? * w * l / tmp2) * tmp1;
    let t3 = c.s("dvt0")? * theta(-0.5 * c.s("dvt1")? * l / tmp2) * tmp1;
    let t4 = (c.m("tox")? - c.m("dtoxcv")?) * e.phi / (w + c.s("w0")?);
    let t5 = e.effective_k1 * ((1.0 + c.s("nlx")? / l).sqrt() - 1.0) * e.sqrt_phi
        + (c.m("kt1")? + c.m("kt1l")? / l) * (m.temperature_ratio - 1.0);
    let tmp3 = c.polarity() * c.s("vth0")? - t2 - t3 + c.s("k3")? * t4 + t5;
    let zero_bias_flat_band = tmp3 - e.phi - e.effective_k1 * e.sqrt_phi;
    let nch = c.s("nch")?;
    let debye_length =
        (SILICON_PERMITTIVITY * m.nominal_thermal_voltage / (CHARGE * nch * 1e6)).sqrt() / 3.0;
    c.set_size("acde", c.s("acde")? * (nch / 2e16).powf(-0.25))?;
    all_finite(
        [
            bipolar_transport_factor,
            bipolar_length_ratio,
            diffusion_length_ratio,
            early_voltage,
            zero_bias_flat_band,
            debye_length,
        ],
        "PD bipolar/CV",
    )?;
    Ok(Bsim3SoiPdCoefficients {
        bipolar_transport_factor,
        bipolar_length_ratio,
        diffusion_length_ratio,
        early_voltage,
        zero_bias_flat_band,
        debye_length,
    })
}
