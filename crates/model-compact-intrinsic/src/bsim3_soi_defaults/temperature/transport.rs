//! Ambient mobility, series, overlap and thermal resistance preparation.
use super::super::extrinsic_charge::OverlapLaw;
use super::{Bsim3SoiMaterial, Context, all_finite, positive};
use crate::ModelError;

/// Ambient transport and passive coefficients, before any electrical bias.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3SoiTransport {
    /// UA, UB, UC before temperature modification (for self-heating).
    pub nominal_mobility_coefficients: [f64; 3],
    /// Mobility at ambient temperature.
    pub mobility: f64,
    /// Saturation velocity at ambient temperature.
    pub saturation_velocity: f64,
    /// Width-dependent resistance normalization.
    pub resistance_denominator: f64,
    /// Intrinsic source/drain resistance at ambient temperature.
    pub intrinsic_resistance: f64,
    /// Thermal resistance.
    pub thermal_resistance: f64,
    /// Thermal capacitance.
    pub thermal_capacitance: f64,
    /// Internal body resistance.
    pub body_resistance: f64,
    /// External body contact resistance.
    pub external_body_resistance: f64,
    /// Drain and source external series conductance.
    pub series_conductance: [f64; 2],
    /// Gate overlap capacitances to drain, source and backgate.
    pub overlap_capacitance: [f64; 3],
    pub(in super::super) overlap_law: OverlapLaw,
    /// PD quantum-oxide tunnelling prefactor; absent for FD/DD.
    pub oxide_ratio: Option<f64>,
}

#[expect(
    clippy::float_cmp,
    reason = "Native fatal checks compare denominators with zero exactly"
)]
fn check(
    ctx: &mut Context<'_>,
    mobility: f64,
    velocity: f64,
    rds: &mut f64,
) -> Result<(), ModelError> {
    let geometry = ctx.geometry.geometry();
    let w = geometry.dc.width_m;
    let l = geometry.dc.length_m;
    for (name, invalid) in [
        ("nlx", ctx.s("nlx")? < -l),
        ("nch", ctx.s("nch")? <= 0.0),
        ("ngate", !(0.0..=1e25).contains(&ctx.s("ngate")?)),
        ("dvt1", ctx.s("dvt1")? < 0.0),
        ("dvt1w", ctx.s("dvt1w")? < 0.0),
        ("w0", ctx.s("w0")? == -w),
        ("b1", ctx.s("b1")? == -w),
        ("dsub", ctx.s("dsub")? < 0.0),
        ("delta", ctx.s("delta")? < 0.0),
        ("pclm", ctx.s("pclm")? <= 0.0),
        ("drout", ctx.s("drout")? < 0.0),
        ("clc", ctx.m("clc")? < 0.0),
        ("ambient mobility", mobility <= 0.0),
        ("ambient saturation velocity", velocity <= 0.0),
    ] {
        if invalid {
            return Err(ModelError::InvalidPhysicalParameter(name));
        }
    }
    if ctx.pd() {
        positive(ctx.m("tox")? - ctx.m("dtoxcv")?, "CV oxide thickness")?;
    } else if ctx.m("dvbd1")? < 0.0 {
        return Err(ModelError::InvalidPhysicalParameter("dvbd1"));
    }
    if ctx.m("cjswg")? > 0.0 {
        for name in ["pd", "ps"] {
            ctx.set_instance(name, ctx.i(name)?.max(w))?;
        }
    }
    if ctx.checked()? {
        if ctx.pd() {
            if ctx.m("toxref")? < 0.0 {
                return Err(ModelError::InvalidPhysicalParameter("toxref"));
            }
            positive(ctx.m("toxqm")?, "toxqm")?;
            // Native checker prints a fatal message for deltavox but does not
            // set Fatal_Flag. Actual numerical domains are checked separately.
        }
        let a2 = ctx.s("a2")?;
        if a2 < 0.01 {
            ctx.set_size("a2", 0.01)?;
        } else if a2 > 1.0 {
            ctx.set_size("a2", 1.0)?;
            ctx.set_size("a1", 0.0)?;
        }
        if ctx.s("rdsw")? < 0.0 {
            ctx.set_size("rdsw", 0.0)?;
            *rds = 0.0;
        } else if *rds > 0.0 && *rds < 0.001 {
            *rds = 0.0;
        }
        for name in ["cgdo", "cgso", "cgeo"] {
            ctx.set_model(name, ctx.m(name)?.max(0.0))?;
        }
    }
    Ok(())
}

fn overlap(ctx: &Context<'_>) -> Result<([f64; 3], OverlapLaw), ModelError> {
    let geometry = ctx.geometry.geometry();
    let [drain_width, source_width] = geometry
        .pd
        .map_or([geometry.cv.width_m; 2], |pd| pd.diode_cv_width);
    let overlap_capacitance = [
        (ctx.m("cgdo")? + ctx.m("cf")?) * drain_width,
        (ctx.m("cgso")? + ctx.m("cf")?) * source_width,
        ctx.m("cgeo")? * geometry.cv.length_m,
    ];
    let overlap_law = OverlapLaw {
        edge: [ctx.s("cgdl")? * drain_width, ctx.s("cgsl")? * source_width],
        kappa: ctx.s("ckappa")?,
    };
    all_finite(overlap_capacitance, "SOI overlap capacitance")?;
    all_finite(
        [overlap_law.edge[0], overlap_law.edge[1], overlap_law.kappa],
        "SOI overlap law",
    )?;
    Ok((overlap_capacitance, overlap_law))
}

#[expect(
    clippy::suboptimal_flops,
    reason = "Native thermal, mobility and resistance equations use separately rounded products"
)]
pub(super) fn prepare(
    ctx: &mut Context<'_>,
    material: &Bsim3SoiMaterial,
) -> Result<Bsim3SoiTransport, ModelError> {
    let geometry = ctx.geometry.geometry();
    let w = geometry.dc.width_m;
    let l = geometry.dc.length_m;
    let t = material.temperature_ratio - 1.0;
    let nominal_mobility_coefficients = [ctx.s("ua")?, ctx.s("ub")?, ctx.s("uc")?];
    let resistance_denominator = positive((w * 1e6).powf(ctx.s("wr")?), "resistance denominator")?;
    let (thermal_resistance, thermal_capacitance, body_resistance, oxide_ratio) =
        if geometry.pd.is_some() {
            let segments = ctx.i("nseg")?;
            let width = positive(w + ctx.m("wth0")?, "thermal width")?;
            let body = ctx.m("rbody")?;
            let halo = ctx.m("rhalo")?;
            let oxide = positive(ctx.m("toxqm")?, "toxqm")?;
            (
                ctx.i("rth0")? / width * segments,
                ctx.i("cth0")? * width / segments,
                ctx.i("frbody")? * body * halo / (2.0 * body + halo * l) * w / segments,
                Some((ctx.m("toxref")? / oxide).powf(ctx.m("ntox")?) / oxide / oxide),
            )
        } else {
            (
                ctx.i("rth0")? * (ctx.m("tbox")? / ctx.m("tsi")?).sqrt() / w,
                ctx.i("cth0")? * ctx.m("tsi")?,
                ctx.m("rbody")? * w / l,
                None,
            )
        };
    for ((name, coefficient), nominal) in [("ua", "ua1"), ("ub", "ub1"), ("uc", "uc1")]
        .into_iter()
        .zip(nominal_mobility_coefficients)
    {
        ctx.set_size(name, nominal + ctx.m(coefficient)? * t)?;
    }
    let u0 = ctx.s("u0")?;
    let u0 = if u0 > 1.0 { u0 / 1e4 } else { u0 };
    ctx.set_size("u0", u0)?;
    let mobility = u0 * material.temperature_ratio.powf(ctx.m("ute")?);
    let saturation_velocity = ctx.s("vsat")? - ctx.m("at")? * t;
    let mut intrinsic_resistance = (ctx.s("rdsw")? + ctx.m("prt")? * t) / resistance_denominator;
    check(
        ctx,
        mobility,
        saturation_velocity,
        &mut intrinsic_resistance,
    )?;
    let (overlap_capacitance, overlap_law) = overlap(ctx)?;
    let sheet = ctx.m("rsh")?;
    let conductance = |squares: f64| {
        let resistance = sheet * squares;
        if resistance > 0.0 {
            1.0 / resistance
        } else {
            0.0
        }
    };
    let series_conductance = [conductance(ctx.i("nrd")?), conductance(ctx.i("nrs")?)];
    let external_body_resistance = ctx.i("nrb")? * ctx.m("rbsh")?;
    all_finite(
        [
            mobility,
            saturation_velocity,
            intrinsic_resistance,
            thermal_resistance,
            thermal_capacitance,
            body_resistance,
            external_body_resistance,
            series_conductance[0],
            series_conductance[1],
            oxide_ratio.unwrap_or(0.0),
        ],
        "SOI transport",
    )?;
    Ok(Bsim3SoiTransport {
        nominal_mobility_coefficients,
        mobility,
        saturation_velocity,
        resistance_denominator,
        intrinsic_resistance,
        thermal_resistance,
        thermal_capacitance,
        body_resistance,
        external_body_resistance,
        series_conductance,
        overlap_capacitance,
        overlap_law,
        oxide_ratio,
    })
}
