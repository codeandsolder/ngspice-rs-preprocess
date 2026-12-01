//! Layout-dependent native BSIM4 preparation.

use super::{
    Bsim4Electrostatics, Bsim4InstanceDefaults, Bsim4LayoutEffects, Bsim4ModelDefaults, Result,
    finite, positive,
};
use crate::{Bsim4Revision, ModelError};

const STRESS_DELTA: f64 = 1e-9;

fn shape(
    model: &Bsim4ModelDefaults,
    length: f64,
    width: f64,
    keys: [&'static str; 5],
) -> Result<f64> {
    let l = positive(length.powf(model.required(keys[0])?), "stress length power")?;
    let w = positive(width.powf(model.required(keys[1])?), "stress width power")?;
    finite(
        1. + model.required(keys[2])? / l
            + model.required(keys[3])? / w
            + model.required(keys[4])? / (l * w),
        "stress shape",
    )
}

fn averaged_inverse(first: f64, spacing: f64, nf: f64) -> Result<f64> {
    // The pinned implementation uses an integer loop against real NF:
    // a fractional count evaluates ceil(NF) terms and divides by NF.
    if nf.ceil() > f64::from(i32::MAX) {
        return Err(ModelError::InvalidPhysicalParameter("stress NF"));
    }
    let mut sum = 0.;
    for index in 0..i32::MAX {
        let i = f64::from(index);
        if i >= nf {
            break;
        }
        sum += 1. / nf / positive(i.mul_add(spacing, first), "stress distance")?;
    }
    finite(sum, "stress inverse distance")
}

fn stress(
    model: &Bsim4ModelDefaults,
    instance: &Bsim4InstanceDefaults<'_>,
    electrostatics: &Bsim4Electrostatics,
    result: &mut Bsim4LayoutEffects,
) -> Result<()> {
    let size = electrostatics.transport.binned.size;
    let nf = size.fingers;
    let length = instance.required("l")?;
    let sa = instance.required("sa")?;
    let sb = instance.required("sb")?;
    let sd = instance.required("sd")?;
    if !(sa > 0. && sb > 0. && (matches!(nf, 1.) || nf > 1. && sd > 0.)) {
        return Ok(());
    }
    result.stress_active = true;
    let width = size.mask_width_per_finger_m + model.required("wlod")?.max(0.);
    let mobility_shape = shape(
        model,
        size.mask_length_m,
        width,
        ["llodku0", "wlodku0", "lku0", "wku0", "pku0"],
    )?;
    let vth_shape = shape(
        model,
        size.mask_length_m,
        width,
        ["llodvth", "wlodvth", "lkvth0", "wkvth0", "pkvth0"],
    )?;
    let vth_shape = vth_shape.mul_add(vth_shape, STRESS_DELTA).sqrt();
    let thermal = electrostatics.transport.temperature_k / model.required("tnom")? - 1.;
    let mobility_shape =
        mobility_shape.mul_add(model.required("tku0")?.mul_add(thermal, 1.), STRESS_DELTA);
    let half_length = 0.5 * length;
    let reference = 1. / positive(model.required("saref")? + half_length, "SAREF")?
        + 1. / positive(model.required("sbref")? + half_length, "SBREF")?;
    let effective = averaged_inverse(sa + half_length, sd + length, nf)?
        + averaged_inverse(sb + half_length, sd + length, nf)?;
    let factor = model.required("ku0")? / mobility_shape;
    let rho = factor * effective;
    let rho_ref = factor * reference;
    result.stress_mobility_factor = finite((1. + rho) / (1. + rho_ref), "stress mobility")?;
    let kvsat = model.required("kvsat")?;
    result.stress_velocity_parameter_clamped = !(-1. ..=1.).contains(&kvsat);
    let kvsat = kvsat.clamp(-1., 1.);
    result.stress_velocity_factor = finite(
        kvsat.mul_add(rho, 1.) / kvsat.mul_add(rho_ref, 1.),
        "stress VSAT",
    )?;
    let offset = effective - reference;
    result.threshold_shift_v =
        finite(model.required("kvth0")? / vth_shape * offset, "stress VTH0")?;
    result.k2_shift = finite(
        model.required("stk2")? / vth_shape.powf(model.required("lodk2")?) * offset,
        "stress K2",
    )?;
    result.dibl_shift = finite(
        model.required("steta0")? / vth_shape.powf(model.required("lodeta0")?) * offset,
        "stress ETA0",
    )?;
    Ok(())
}

fn well(
    model: &Bsim4ModelDefaults,
    instance: &Bsim4InstanceDefaults<'_>,
    electrostatics: &Bsim4Electrostatics,
    result: &mut Bsim4LayoutEffects,
) -> Result<()> {
    let keys = ["sca", "scb", "scc", "sc"];
    for (out, key) in result.well_coefficients.iter_mut().zip(keys) {
        *out = instance.required(key)?;
    }
    if matches!(model.required("wpemod")?, 0.) {
        return Ok(());
    }
    let [_, _, _, sc] = result.well_coefficients;
    if keys[..3]
        .iter()
        .all(|key| instance.is_given(key) != Some(true))
        && instance.is_given("sc") == Some(true)
        && sc > 0.
    {
        let width = instance.required("w")? / electrostatics.transport.binned.size.fingers;
        let reference = positive(model.required("scref")?, "SCREF")?;
        let end = sc + width;
        let integral = |slope: f64, intercept: f64, exponent: f64| {
            let at = |x: f64| {
                slope.mul_add(x, intercept * reference) * (-exponent * x / reference).exp()
            };
            (at(sc) - at(end)) / width
        };
        let reference_squared = reference * reference;
        result.well_coefficients = [
            finite(reference_squared / (sc * end), "SCA")?,
            finite(integral(0.1, 0.01, 10.), "SCB")?,
            finite(integral(0.05, 0.0025, 20.), "SCC")?,
            sc,
        ];
    }
    if model.revision() != Bsim4Revision::V450 {
        for (value, clamped) in result
            .well_coefficients
            .iter_mut()
            .zip(&mut result.well_clamped)
        {
            *clamped = *value < 0.;
            *value = value.max(0.);
        }
    }
    let [sca, scb, scc, _] = result.well_coefficients;
    let effective = model
        .required("wec")?
        .mul_add(scc, model.required("web")?.mul_add(scb, sca));
    result.well_effective = finite(effective, "SCEFF")?;
    let binned = &electrostatics.transport.binned;
    let coefficient = |name| {
        binned
            .get(name)
            .ok_or(ModelError::InvalidPhysicalParameter(name))
    };
    result.threshold_shift_v = finite(
        coefficient("kvth0we")?.mul_add(effective, result.threshold_shift_v),
        "WPE VTH0",
    )?;
    result.k2_shift = finite(
        coefficient("k2we")?.mul_add(effective, result.k2_shift),
        "WPE K2",
    )?;
    let mobility = finite(coefficient("ku0we")?.mul_add(effective, 1.), "WPE mobility")?;
    result.well_mobility_clamped = mobility <= 0.;
    result.well_mobility_factor = mobility.max(0.);
    Ok(())
}

pub(super) fn effects(
    model: &Bsim4ModelDefaults,
    instance: &Bsim4InstanceDefaults<'_>,
    electrostatics: &Bsim4Electrostatics,
) -> Result<Bsim4LayoutEffects> {
    let mut result = Bsim4LayoutEffects::default();
    stress(model, instance, electrostatics, &mut result)?;
    well(model, instance, electrostatics, &mut result)?;
    Ok(result)
}
