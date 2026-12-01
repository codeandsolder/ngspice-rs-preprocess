//! Native ambient junction-current and bottom-diffusion charge coefficients.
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
}

struct Densities {
    bipolar: f64,
    diffusion: f64,
    recombination: f64,
    tunnelling: f64,
    high_injection: Option<f64>,
}

fn densities(c: &Context<'_>, m: &Bsim3SoiMaterial) -> Result<Densities, ModelError> {
    let r = m.temperature_ratio;
    let diode = c.s("ndiode")?;
    let xbjt = c.m("xbjt")?;
    let xdif = c.source.diffusion_temperature_exponent();
    let xrec = c.m("xrec")?;
    let xtun = c.m("xtun")?;
    let values = if c.pd() {
        let t = 1.115 / m.thermal_voltage * (r - 1.0);
        let b = limited_exp(xbjt * t / diode);
        let d = limited_exp(xdif * t / diode);
        let rec = limited_exp(xrec * t / c.s("nrecf0")?);
        Densities {
            bipolar: c.s("isbjt")? * b,
            diffusion: c.s("isdif")? * d,
            recombination: c.s("isrec")? * rec,
            tunnelling: c.s("istun")? * limited_exp(xtun * (r - 1.0)),
            high_injection: Some(c.s("ahli")? * b),
        }
    } else {
        let e = (-m.nominal_bandgap / diode / m.thermal_voltage * (1.0 - r)).exp();
        Densities {
            bipolar: c.s("isbjt")? * r.powf(xbjt / diode) * e,
            diffusion: c.s("isdif")? * r.powf(xdif / diode) * e,
            recombination: c.s("isrec")? * r.powf(xrec / diode / 2.0) * e.sqrt(),
            tunnelling: c.s("istun")? * r.powf(xtun / c.s("ntun")?),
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
fn bottom(c: &mut Context<'_>, m: &Bsim3SoiMaterial) -> Result<Bottom, ModelError> {
    let nsub = c.s("nsub")?;
    let ni = m.intrinsic_density;
    let vt = m.thermal_voltage;
    let polarity = c.polarity();
    let same_polarity = (nsub > 0.0 && polarity > 0.0) || (nsub < 0.0 && polarity < 0.0);
    if !c.given("vsdfb")? {
        let flat_band = if nsub > 0.0 {
            -polarity * (vt * (1e20 * nsub / ni / ni).ln() - 0.3)
        } else if nsub < 0.0 {
            -polarity * (vt * (-1e20 / nsub).ln() + 0.3)
        } else {
            c.s("vsdfb")?
        };
        c.set_size("vsdfb", flat_band)?;
    }
    let flat_band = c.s("vsdfb")?;
    let phi = 2.0 * vt * (nsub.abs() / ni).ln();
    let gamma = 5.753e-12 * nsub.abs().sqrt() / m.box_capacitance;
    if !c.given("vsdth")? {
        let threshold = if same_polarity {
            flat_band + phi + gamma * phi.sqrt()
        } else {
            flat_band - phi - gamma * phi.sqrt()
        };
        c.set_size("vsdth", threshold)?;
    }
    let threshold = c.s("vsdth")?;
    let minimum_density = if c.given("csdmin")? {
        c.m("csdmin")?
    } else {
        let thickness = (2.0 * SILICON_PERMITTIVITY * phi / (CHARGE * nsub.abs() * 1e6)).sqrt();
        let density = SILICON_PERMITTIVITY / thickness;
        density * m.box_capacitance / (density + m.box_capacitance)
    };
    c.set_model("csdmin", minimum_density)?;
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
fn diffusion_charge(
    c: &Context<'_>,
    m: &Bsim3SoiMaterial,
    b: &Bottom,
) -> Result<(f64, [Bsim3SoiDiffusionCharge; 2]), ModelError> {
    let asd = c.m("asd")?;
    let (span, origin) = if b.same_polarity {
        (b.threshold - b.flat_band, b.flat_band)
    } else {
        (b.flat_band - b.threshold, b.threshold)
    };
    let transition = origin + asd * span;
    let g = c.geometry.geometry();
    // PD uses drawn width, FD/DD use effective DC width.
    let width = if c.pd() {
        g.drawn.width_m
    } else {
        g.dc.width_m
    };
    // Deliberately retain the rounded argument to log from the source.
    let edge_factor = c.m("csdesw")? * (1.0 + c.m("tsi")? / c.m("tbox")?).ln();
    let terminal = |area: f64, perimeter: f64| -> Result<Bsim3SoiDiffusionCharge, ModelError> {
        let box_capacitance = m.box_capacitance * area;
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
            terminal(c.i("ad")?, c.i("pd")?)?,
            terminal(c.i("as")?, c.i("ps")?)?,
        ],
    ))
}

pub(super) fn prepare(
    c: &mut Context<'_>,
    m: &Bsim3SoiMaterial,
) -> Result<Bsim3SoiJunction, ModelError> {
    let d = densities(c, m)?;
    let b = bottom(c, m)?;
    let (charge_transition, diffusion_charge) = diffusion_charge(c, m, &b)?;
    let minimum_substrate_current = if c.pd() {
        None
    } else {
        Some(
            0.05 * c.geometry.geometry().dc.width_m
                * c.m("tsi")?
                * c.s("isdif")?.max(c.s("isrec")?),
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
    })
}
