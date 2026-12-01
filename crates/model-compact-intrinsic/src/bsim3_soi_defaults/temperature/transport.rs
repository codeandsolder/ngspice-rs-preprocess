//! Ambient mobility, series, overlap and thermal resistance preparation.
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
    /// PD quantum-oxide tunnelling prefactor; absent for FD/DD.
    pub oxide_ratio: Option<f64>,
}

#[expect(
    clippy::float_cmp,
    reason = "Native fatal checks compare denominators with zero exactly"
)]
fn check(
    c: &mut Context<'_>,
    mobility: f64,
    velocity: f64,
    rds: &mut f64,
) -> Result<(), ModelError> {
    let g = c.geometry.geometry();
    let w = g.dc.width_m;
    let l = g.dc.length_m;
    for (name, invalid) in [
        ("nlx", c.s("nlx")? < -l),
        ("nch", c.s("nch")? <= 0.0),
        ("ngate", !(0.0..=1e25).contains(&c.s("ngate")?)),
        ("dvt1", c.s("dvt1")? < 0.0),
        ("dvt1w", c.s("dvt1w")? < 0.0),
        ("w0", c.s("w0")? == -w),
        ("b1", c.s("b1")? == -w),
        ("dsub", c.s("dsub")? < 0.0),
        ("delta", c.s("delta")? < 0.0),
        ("pclm", c.s("pclm")? <= 0.0),
        ("drout", c.s("drout")? < 0.0),
        ("clc", c.m("clc")? < 0.0),
        ("ambient mobility", mobility <= 0.0),
        ("ambient saturation velocity", velocity <= 0.0),
    ] {
        if invalid {
            return Err(ModelError::InvalidPhysicalParameter(name));
        }
    }
    if c.pd() {
        positive(c.m("tox")? - c.m("dtoxcv")?, "CV oxide thickness")?;
    } else if c.m("dvbd1")? < 0.0 {
        return Err(ModelError::InvalidPhysicalParameter("dvbd1"));
    }
    if c.m("cjswg")? > 0.0 {
        for name in ["pd", "ps"] {
            c.set_instance(name, c.i(name)?.max(w))?;
        }
    }
    if c.checked()? {
        if c.pd() {
            if c.m("toxref")? < 0.0 {
                return Err(ModelError::InvalidPhysicalParameter("toxref"));
            }
            positive(c.m("toxqm")?, "toxqm")?;
            // Native checker prints a fatal message for deltavox but does not
            // set Fatal_Flag. Actual numerical domains are checked separately.
        }
        let a2 = c.s("a2")?;
        if a2 < 0.01 {
            c.set_size("a2", 0.01)?;
        } else if a2 > 1.0 {
            c.set_size("a2", 1.0)?;
            c.set_size("a1", 0.0)?;
        }
        if c.s("rdsw")? < 0.0 {
            c.set_size("rdsw", 0.0)?;
            *rds = 0.0;
        } else if *rds > 0.0 && *rds < 0.001 {
            *rds = 0.0;
        }
        for name in ["cgdo", "cgso", "cgeo"] {
            c.set_model(name, c.m(name)?.max(0.0))?;
        }
    }
    Ok(())
}

#[expect(
    clippy::suboptimal_flops,
    reason = "Native thermal, mobility and resistance equations use separately rounded products"
)]
pub(super) fn prepare(
    c: &mut Context<'_>,
    m: &Bsim3SoiMaterial,
) -> Result<Bsim3SoiTransport, ModelError> {
    let g = c.geometry.geometry();
    let w = g.dc.width_m;
    let l = g.dc.length_m;
    let t = m.temperature_ratio - 1.0;
    let nominal_mobility_coefficients = [c.s("ua")?, c.s("ub")?, c.s("uc")?];
    let resistance_denominator = positive((w * 1e6).powf(c.s("wr")?), "resistance denominator")?;
    let (thermal_resistance, thermal_capacitance, body_resistance, oxide_ratio) = if g.pd.is_some()
    {
        let segments = c.i("nseg")?;
        let width = positive(w + c.m("wth0")?, "thermal width")?;
        let body = c.m("rbody")?;
        let halo = c.m("rhalo")?;
        let oxide = positive(c.m("toxqm")?, "toxqm")?;
        (
            c.i("rth0")? / width * segments,
            c.i("cth0")? * width / segments,
            c.i("frbody")? * body * halo / (2.0 * body + halo * l) * w / segments,
            Some((c.m("toxref")? / oxide).powf(c.m("ntox")?) / oxide / oxide),
        )
    } else {
        (
            c.i("rth0")? * (c.m("tbox")? / c.m("tsi")?).sqrt() / w,
            c.i("cth0")? * c.m("tsi")?,
            c.m("rbody")? * w / l,
            None,
        )
    };
    for ((name, coefficient), nominal) in [("ua", "ua1"), ("ub", "ub1"), ("uc", "uc1")]
        .into_iter()
        .zip(nominal_mobility_coefficients)
    {
        c.set_size(name, nominal + c.m(coefficient)? * t)?;
    }
    let u0 = c.s("u0")?;
    let u0 = if u0 > 1.0 { u0 / 1e4 } else { u0 };
    c.set_size("u0", u0)?;
    let mobility = u0 * m.temperature_ratio.powf(c.m("ute")?);
    let saturation_velocity = c.s("vsat")? - c.m("at")? * t;
    let mut intrinsic_resistance = (c.s("rdsw")? + c.m("prt")? * t) / resistance_denominator;
    check(c, mobility, saturation_velocity, &mut intrinsic_resistance)?;
    let [drain_width, source_width] = g.pd.map_or([g.cv.width_m; 2], |pd| pd.diode_cv_width);
    let overlap_capacitance = [
        (c.m("cgdo")? + c.m("cf")?) * drain_width,
        (c.m("cgso")? + c.m("cf")?) * source_width,
        c.m("cgeo")? * g.cv.length_m,
    ];
    let sheet = c.m("rsh")?;
    let conductance = |squares: f64| {
        let resistance = sheet * squares;
        if resistance > 0.0 {
            1.0 / resistance
        } else {
            0.0
        }
    };
    let series_conductance = [conductance(c.i("nrd")?), conductance(c.i("nrs")?)];
    let external_body_resistance = c.i("nrb")? * c.m("rbsh")?;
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
            overlap_capacitance[0],
            overlap_capacitance[1],
            overlap_capacitance[2],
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
        oxide_ratio,
    })
}
