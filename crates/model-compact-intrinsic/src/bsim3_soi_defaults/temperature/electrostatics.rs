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
    ctx: &mut Context<'_>,
    material: &Bsim3SoiMaterial,
    phi: f64,
    sqrt_phi: f64,
) -> Result<(f64, f64), ModelError> {
    let nch = ctx.s("nch")?;
    let nsub = ctx.s("nsub")?;
    let mut vbm = ctx.s("vbm")?;
    if ctx.given("k1")? || ctx.given("k2")? {
        if !ctx.given("k1")? {
            ctx.set_size("k1", 0.53)?;
        }
        if !ctx.given("k2")? {
            ctx.set_size("k2", -0.0186)?;
        }
    } else {
        let xt = ctx.s("xt")?;
        let vbx = if ctx.given("vbx")? {
            ctx.s("vbx")?
        } else {
            phi - 7.7348e-4 * nch * xt * xt
        };
        let vbx = if vbx > 0.0 { -vbx } else { vbx };
        if vbm > 0.0 {
            vbm = -vbm;
        }
        ctx.set_size("vbx", vbx)?;
        ctx.set_size("vbm", vbm)?;
        let gamma1 = if ctx.given("gamma1")? {
            ctx.s("gamma1")?
        } else {
            5.753e-12 * nch.sqrt() / material.oxide_capacitance
        };
        let gamma2 = if ctx.given("gamma2")? {
            ctx.s("gamma2")?
        } else {
            5.753e-12 * nsub.sqrt() / material.oxide_capacitance
        };
        ctx.set_size("gamma1", gamma1)?;
        ctx.set_size("gamma2", gamma2)?;
        let t1 = (phi - vbx).sqrt() - sqrt_phi;
        let t2 = (phi * (phi - vbm)).sqrt() - phi;
        let k2 = (gamma1 - gamma2) * t1 / (2.0 * t2 + vbm);
        let k1 = gamma2 - 2.0 * k2 * (phi - vbm).sqrt();
        ctx.set_size("k1", k1)?;
        ctx.set_size("k2", k2)?;
    }
    let k1 = ctx.s("k1")?;
    let k2 = ctx.s("k2")?;
    let limit = if k2 < 0.0 {
        let t = 0.5 * k1 / k2;
        (0.9 * (phi - t * t)).clamp(-30.0, -3.0)
    } else {
        -30.0
    };
    let limit = limit.min(vbm);
    let effective = if ctx.pd() {
        k1 * (1.0
            + ctx.s("k1w1")? / (ctx.geometry.geometry().dc.width_m + ctx.s("k1w2")?).max(1e-8))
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
    ctx: &mut Context<'_>,
    material: &Bsim3SoiMaterial,
) -> Result<Bsim3SoiElectrostatics, ModelError> {
    if !ctx.given("nch")? && ctx.given("gamma1")? {
        let t = ctx.s("gamma1")? * material.oxide_capacitance;
        ctx.set_size("nch", 3.021e22 * t * t)?;
    }
    let nch = ctx.s("nch")?;
    let nsub = ctx.s("nsub")?;
    let ni = material.intrinsic_density;
    let vt = material.thermal_voltage;
    let polarity = ctx.polarity();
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
    let characteristic_length = (3.0 * ctx.m("xj")? * ctx.m("tox")?).sqrt();
    let built_in_voltage = vt * (1e20 * nch / (ni * ni)).ln();
    let depletion_capacitance = (CHARGE * SILICON_PERMITTIVITY * nch * 1e6 / 2.0 / phi).sqrt();
    let (body_voltage_limit, effective_k1) = body_effect(ctx, material, phi, sqrt_phi)?;
    let flat_band = if ctx.given("vth0")? {
        polarity * ctx.s("vth0")? - phi - effective_k1 * sqrt_phi
    } else {
        let vfb = -1.0;
        ctx.set_size("vth0", polarity * (vfb + phi + effective_k1 * sqrt_phi))?;
        vfb
    };
    let scale =
        (SILICON_PERMITTIVITY / OXIDE_PERMITTIVITY * ctx.m("tox")? * depletion_depth).sqrt();
    let l = ctx.geometry.geometry().dc.length_m;
    let t = (-0.5 * ctx.s("dsub")? * l / scale).exp();
    let theta_body = t + 2.0 * t * t;
    let t = (-0.5 * ctx.s("drout")? * l / scale).exp();
    let theta_output = ctx.s("pdiblc1")? * (t + 2.0 * t * t) + ctx.s("pdiblc2")?;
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
    ctx: &mut Context<'_>,
    material: &Bsim3SoiMaterial,
    electrostatics: &Bsim3SoiElectrostatics,
) -> Result<Bsim3SoiPdCoefficients, ModelError> {
    let geometry = ctx.geometry.geometry();
    let l = geometry.dc.length_m;
    let w = geometry.dc.width_m;
    let ln = ctx.m("ln")?.max(1e-15);
    ctx.set_model("ln", ln)?;
    let bipolar_transport_factor = limited_exp(-0.5 * l * l / ln / ln);
    let t = ctx.s("lbjt0")? * (1.0 / l + 1.0 / ln);
    let bipolar_length_ratio = t.powf(ctx.s("nbjt")?);
    let diffusion_length_ratio = 1.0 + ctx.m("ldif0")? * t.powf(ctx.m("ndif")?);
    let early_voltage = (ctx.s("vabjt")? + ctx.s("aely")? * l).max(1.0);
    let tmp1 = electrostatics.built_in_voltage - electrostatics.phi;
    let tmp2 = material.length_factor * electrostatics.sqrt_depletion_depth;
    let theta = |x: f64| {
        let t = if x > -EXP_LIMIT { x.exp() } else { MIN_EXP };
        t * (1.0 + 2.0 * t)
    };
    let t2 = ctx.s("dvt0w")? * theta(-0.5 * ctx.s("dvt1w")? * w * l / tmp2) * tmp1;
    let t3 = ctx.s("dvt0")? * theta(-0.5 * ctx.s("dvt1")? * l / tmp2) * tmp1;
    let t4 = (ctx.m("tox")? - ctx.m("dtoxcv")?) * electrostatics.phi / (w + ctx.s("w0")?);
    let t5 = electrostatics.effective_k1
        * ((1.0 + ctx.s("nlx")? / l).sqrt() - 1.0)
        * electrostatics.sqrt_phi
        + (ctx.m("kt1")? + ctx.m("kt1l")? / l) * (material.temperature_ratio - 1.0);
    let tmp3 = ctx.polarity() * ctx.s("vth0")? - t2 - t3 + ctx.s("k3")? * t4 + t5;
    let zero_bias_flat_band =
        tmp3 - electrostatics.phi - electrostatics.effective_k1 * electrostatics.sqrt_phi;
    let nch = ctx.s("nch")?;
    let debye_length =
        (SILICON_PERMITTIVITY * material.nominal_thermal_voltage / (CHARGE * nch * 1e6)).sqrt()
            / 3.0;
    ctx.set_size("acde", ctx.s("acde")? * (nch / 2e16).powf(-0.25))?;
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
