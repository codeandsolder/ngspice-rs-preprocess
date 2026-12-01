//! Native ambient junction-current and bottom-diffusion charge coefficients.
use super::super::extrinsic_charge::BottomChargeLaw;
use super::{Bsim3SoiMaterial, CHARGE, Context, SILICON_PERMITTIVITY, all_finite, limited_exp};
use crate::ModelError;

/// Bottom-diffusion charge interpolation for one terminal, in native units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3SoiDiffusionCharge {
    /// Buried oxide capacitance of the diffusion.
    pub box_capacitance: f64,
    /// Minimum diffusion capacitance.
    pub minimum_capacitance: f64,
    /// Quadratic coefficient below the transition.
    pub lower_coefficient: f64,
    /// Quadratic coefficient above the transition.
    pub upper_coefficient: f64,
    /// Integration constant.
    pub integration_constant: f64,
    /// Sidewall fringing capacitance.
    pub edge_capacitance: f64,
}

/// Ambient junction and diffusion charge parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3SoiJunction {
    /// Bipolar injection current density.
    pub bipolar_density: f64,
    /// Diffusion current density.
    pub diffusion_density: f64,
    /// Recombination current density.
    pub recombination_density: f64,
    /// Tunnelling current density.
    pub tunnelling_density: f64,
    /// PD high-level injection coefficient.
    pub high_injection: Option<f64>,
    /// FD/DD minimum substrate current.
    pub minimum_substrate_current: Option<f64>,
    /// Shared bottom-charge transition voltage.
    pub charge_transition: f64,
    /// Drain and source bottom-diffusion charge data.
    pub diffusion_charge: [Bsim3SoiDiffusionCharge; 2],
    pub(in super::super) bottom_charge_law: BottomChargeLaw,
}

struct Densities {
    bipolar: f64,
    diffusion: f64,
    recombination: f64,
    tunnelling: f64,
    high_injection: Option<f64>,
}

fn densities(ctx: &Context<'_>, material: &Bsim3SoiMaterial) -> Result<Densities, ModelError> {
    let ratio = material.temperature_ratio;
    let diode = ctx.s("ndiode")?;
    let xbjt = ctx.m("xbjt")?;
    let xdif = ctx.source.diffusion_temperature_exponent();
    let xrec = ctx.m("xrec")?;
    let xtun = ctx.m("xtun")?;
    let values = if ctx.pd() {
        let t = 1.115 / material.thermal_voltage * (ratio - 1.0);
        let b = limited_exp(xbjt * t / diode);
        let d = limited_exp(xdif * t / diode);
        let rec = limited_exp(xrec * t / ctx.s("nrecf0")?);
        Densities {
            bipolar: ctx.s("isbjt")? * b,
            diffusion: ctx.s("isdif")? * d,
            recombination: ctx.s("isrec")? * rec,
            tunnelling: ctx.s("istun")? * limited_exp(xtun * (ratio - 1.0)),
            high_injection: Some(ctx.s("ahli")? * b),
        }
    } else {
        let e =
            (-material.nominal_bandgap / diode / material.thermal_voltage * (1.0 - ratio)).exp();
        Densities {
            bipolar: ctx.s("isbjt")? * ratio.powf(xbjt / diode) * e,
            diffusion: ctx.s("isdif")? * ratio.powf(xdif / diode) * e,
            recombination: ctx.s("isrec")? * ratio.powf(xrec / diode / 2.0) * e.sqrt(),
            tunnelling: ctx.s("istun")? * ratio.powf(xtun / ctx.s("ntun")?),
            high_injection: None,
        }
    };
    all_finite(
        [
            values.bipolar,
            values.diffusion,
            values.recombination,
            values.tunnelling,
            values.high_injection.unwrap_or(0.0),
        ],
        "SOI junction densities",
    )?;
    Ok(values)
}

struct Bottom {
    flat_band: f64,
    threshold: f64,
    minimum_density: f64,
    same_polarity: bool,
}

#[expect(
    clippy::suboptimal_flops,
    reason = "Native diffusion thresholds use separately rounded products and sums"
)]
fn bottom(ctx: &mut Context<'_>, material: &Bsim3SoiMaterial) -> Result<Bottom, ModelError> {
    let nsub = ctx.s("nsub")?;
    let ni = material.intrinsic_density;
    let vt = material.thermal_voltage;
    let polarity = ctx.polarity();
    let same_polarity = (nsub > 0.0 && polarity > 0.0) || (nsub < 0.0 && polarity < 0.0);
    if !ctx.given("vsdfb")? {
        let flat_band = if nsub > 0.0 {
            -polarity * (vt * (1e20 * nsub / ni / ni).ln() - 0.3)
        } else if nsub < 0.0 {
            -polarity * (vt * (-1e20 / nsub).ln() + 0.3)
        } else {
            ctx.s("vsdfb")?
        };
        ctx.set_size("vsdfb", flat_band)?;
    }
    let flat_band = ctx.s("vsdfb")?;
    let phi = 2.0 * vt * (nsub.abs() / ni).ln();
    let gamma = 5.753e-12 * nsub.abs().sqrt() / material.box_capacitance;
    if !ctx.given("vsdth")? {
        let threshold = if same_polarity {
            flat_band + phi + gamma * phi.sqrt()
        } else {
            flat_band - phi - gamma * phi.sqrt()
        };
        ctx.set_size("vsdth", threshold)?;
    }
    let threshold = ctx.s("vsdth")?;
    let minimum_density = if ctx.given("csdmin")? {
        ctx.m("csdmin")?
    } else {
        let thickness = (2.0 * SILICON_PERMITTIVITY * phi / (CHARGE * nsub.abs() * 1e6)).sqrt();
        let density = SILICON_PERMITTIVITY / thickness;
        density * material.box_capacitance / (density + material.box_capacitance)
    };
    ctx.set_model("csdmin", minimum_density)?;
    all_finite(
        [flat_band, threshold, minimum_density],
        "SOI bottom capacitance",
    )?;
    Ok(Bottom {
        flat_band,
        threshold,
        minimum_density,
        same_polarity,
    })
}

#[expect(
    clippy::suboptimal_flops,
    reason = "Native bottom-charge interpolation preserves separately rounded products"
)]
#[expect(
    clippy::imprecise_flops,
    reason = "The original native edge-capacitance law rounds the logarithm argument before evaluating ln"
)]
fn diffusion_charge(
    ctx: &Context<'_>,
    material: &Bsim3SoiMaterial,
    b: &Bottom,
) -> Result<(f64, [Bsim3SoiDiffusionCharge; 2]), ModelError> {
    let asd = ctx.m("asd")?;
    let (span, origin) = if b.same_polarity {
        (b.threshold - b.flat_band, b.flat_band)
    } else {
        (b.flat_band - b.threshold, b.threshold)
    };
    let transition = origin + asd * span;
    let geometry = ctx.geometry.geometry();
    // PD uses drawn width, FD/DD use effective DC width.
    let width = if ctx.pd() {
        geometry.drawn.width_m
    } else {
        geometry.dc.width_m
    };
    // Deliberately retain the rounded argument to log from the source.
    let edge_factor = ctx.m("csdesw")? * (1.0 + ctx.m("tsi")? / ctx.m("tbox")?).ln();
    let terminal = |area: f64, perimeter: f64| -> Result<Bsim3SoiDiffusionCharge, ModelError> {
        let box_capacitance = material.box_capacitance * area;
        let minimum_capacitance = b.minimum_density * area;
        let (difference, base) = if b.same_polarity {
            (box_capacitance - minimum_capacitance, minimum_capacitance)
        } else {
            (minimum_capacitance - box_capacitance, box_capacitance)
        };
        let t = difference / span / span;
        let lower_coefficient = t / asd;
        let upper_coefficient = t / (1.0 - asd);
        let integration_constant = span * difference * (1.0 + asd) / 3.0 - base * origin;
        let edge_capacitance = if perimeter > width {
            edge_factor * (perimeter - width)
        } else {
            0.0
        };
        all_finite(
            [
                box_capacitance,
                minimum_capacitance,
                lower_coefficient,
                upper_coefficient,
                integration_constant,
                edge_capacitance,
            ],
            "SOI diffusion charge",
        )?;
        Ok(Bsim3SoiDiffusionCharge {
            box_capacitance,
            minimum_capacitance,
            lower_coefficient,
            upper_coefficient,
            integration_constant,
            edge_capacitance,
        })
    };
    all_finite([transition], "SOI charge transition")?;
    Ok((
        transition,
        [
            terminal(ctx.i("ad")?, ctx.i("pd")?)?,
            terminal(ctx.i("as")?, ctx.i("ps")?)?,
        ],
    ))
}

pub(super) fn prepare(
    ctx: &mut Context<'_>,
    material: &Bsim3SoiMaterial,
) -> Result<Bsim3SoiJunction, ModelError> {
    let d = densities(ctx, material)?;
    let b = bottom(ctx, material)?;
    let (charge_transition, diffusion_charge) = diffusion_charge(ctx, material, &b)?;
    let minimum_substrate_current = if ctx.pd() {
        None
    } else {
        Some(
            0.05 * ctx.geometry.geometry().dc.width_m
                * ctx.m("tsi")?
                * ctx.s("isdif")?.max(ctx.s("isrec")?),
        )
    };
    all_finite(
        [minimum_substrate_current.unwrap_or(0.0)],
        "SOI minimum substrate current",
    )?;
    Ok(Bsim3SoiJunction {
        bipolar_density: d.bipolar,
        diffusion_density: d.diffusion,
        recombination_density: d.recombination,
        tunnelling_density: d.tunnelling,
        high_injection: d.high_injection,
        minimum_substrate_current,
        charge_transition,
        diffusion_charge,
        bottom_charge_law: BottomChargeLaw::prepare(
            ctx.pd(),
            b.minimum_density,
            b.same_polarity,
            b.flat_band,
            b.threshold,
        ),
    })
}
