//! Nominal doping, surface potential and body-effect laws.

use super::{
    Bsim4BinnedModel, Bsim4Material, Bsim4ModelDefaults, Bsim4Revision, CHARGE_Q, EPS0, Result,
    binned, finite, polarity_sign, positive,
};

/// Nominal depletion and built-in junction potential coefficients.
/// Doping concentrations use native cm^-3 units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4Depletion {
    pub doping_per_cm3: f64,
    pub surface_potential_v: f64,
    pub sqrt_surface_potential: f64,
    pub surface_potential_power_3_2: f64,
    pub depletion_width_m: f64,
    pub sqrt_depletion_width: f64,
    pub lateral_length_m: f64,
    pub built_in_potential_v: f64,
    pub source_drain_flatband_v: f64,
    pub depletion_capacitance_f_per_m2: f64,
    pub debye_length_m: f64,
    pub accumulation_coefficient: f64,
}

/// Body-effect coefficients and flatband/threshold values after native
/// source-given/default precedence, before occurrence modifiers.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4BodyCoefficients {
    pub gamma1: f64,
    pub gamma2: f64,
    pub vbx_v: f64,
    pub vbm_v: f64,
    pub k1: f64,
    pub k2: f64,
    pub flatband_v: f64,
    pub threshold_v: f64,
}

fn work_function(
    model: &Bsim4ModelDefaults,
    size: &Bsim4BinnedModel,
    material: Bsim4Material,
) -> Result<f64> {
    let sub = material.semiconductor;
    let nsd = positive(binned(size, "nsd")?, "NSD")?;
    let vtm0 = sub.nominal_thermal_voltage_v;
    if sub.custom_material {
        let half_gap = 0.5 * sub.nominal_bandgap_ev;
        let fermi = (vtm0 * (nsd / sub.intrinsic_concentration_per_cm3).ln()).min(half_gap);
        let source_work =
            polarity_sign(model.polarity()).mul_add(-fermi, model.required("easub")? + half_gap);
        finite(model.required("phig")? - source_work, "VF BSD")
    } else {
        let ngate = binned(size, "ngate")?;
        finite(
            if ngate > 0. {
                vtm0 * (ngate / nsd).ln()
            } else {
                0.
            },
            "VF BSD",
        )
    }
}

pub(super) fn depletion(
    model: &Bsim4ModelDefaults,
    size: &Bsim4BinnedModel,
    material: Bsim4Material,
) -> Result<Bsim4Depletion> {
    let sub = material.semiconductor;
    let oxide = material.oxide;
    let doping = if model.is_given("ndep") != Some(true) && model.is_given("gamma1") == Some(true) {
        let product = binned(size, "gamma1")? * oxide.electrical_capacitance_f_per_m2;
        3.012_48e22 * product * product
    } else {
        binned(size, "ndep")?
    };
    let doping = positive(doping, "NDEP")?;
    let phi = positive(
        sub.nominal_thermal_voltage_v.mul_add(
            (doping / sub.intrinsic_concentration_per_cm3).ln(),
            binned(size, "phin")?,
        ) + 0.4,
        "phi",
    )?;
    let sqrt_phi = phi.sqrt();
    let charge_density = positive(CHARGE_Q * doping * 1e6, "depletion charge density")?;
    let epssub = sub.permittivity_f_per_m;
    let xdep = positive((2. * epssub / charge_density).sqrt() * sqrt_phi, "Xdep0")?;
    let lateral_ratio = if model.revision() == Bsim4Revision::V450 {
        3.
    } else if sub.custom_material {
        epssub / oxide.electrical_permittivity_f_per_m
    } else {
        3. * 3.9 * EPS0 / oxide.electrical_permittivity_f_per_m
    };
    let ni = sub.intrinsic_concentration_per_cm3;
    let ni_squared = ni * ni;
    let nsd = positive(binned(size, "nsd")?, "NSD")?;
    Ok(Bsim4Depletion {
        doping_per_cm3: doping,
        surface_potential_v: phi,
        sqrt_surface_potential: sqrt_phi,
        surface_potential_power_3_2: finite(sqrt_phi * phi, "phis3")?,
        depletion_width_m: xdep,
        sqrt_depletion_width: xdep.sqrt(),
        lateral_length_m: finite(
            (lateral_ratio * binned(size, "xj")? * oxide.electrical_thickness_m).sqrt(),
            "litl",
        )?,
        built_in_potential_v: finite(
            sub.nominal_thermal_voltage_v * (nsd * doping / ni_squared).ln(),
            "Vbi",
        )?,
        source_drain_flatband_v: work_function(model, size, material)?,
        depletion_capacitance_f_per_m2: finite(
            (charge_density * epssub / 2. / phi).sqrt(),
            "cdep0",
        )?,
        debye_length_m: finite(
            (epssub * sub.nominal_thermal_voltage_v / charge_density).sqrt() / 3.,
            "ldeb",
        )?,
        accumulation_coefficient: finite(
            binned(size, "acde")? * (doping / 2e16).powf(-0.25),
            "ACDE",
        )?,
    })
}

fn resolve_k(
    model: &Bsim4ModelDefaults,
    size: &Bsim4BinnedModel,
    material: Bsim4Material,
    depletion: Bsim4Depletion,
) -> Result<Bsim4BodyCoefficients> {
    let phi = depletion.surface_potential_v;
    let sqrt_phi = depletion.sqrt_surface_potential;
    let doping = depletion.doping_per_cm3;
    let mut result = Bsim4BodyCoefficients {
        gamma1: binned(size, "gamma1")?,
        gamma2: binned(size, "gamma2")?,
        vbx_v: binned(size, "vbx")?,
        vbm_v: binned(size, "vbm")?,
        k1: binned(size, "k1")?,
        k2: binned(size, "k2")?,
        flatband_v: binned(size, "vfb")?,
        threshold_v: binned(size, "vth0")?,
    };
    let k1_given = model.is_given("k1") == Some(true);
    let k2_given = model.is_given("k2") == Some(true);
    if k1_given || k2_given {
        if !k1_given {
            result.k1 = 0.53;
        }
        if !k2_given {
            result.k2 = -0.0186;
        }
        return Ok(result);
    }
    let coxe = material.oxide.electrical_capacitance_f_per_m2;
    if model.is_given("vbx") != Some(true) {
        let xt = binned(size, "xt")?;
        result.vbx_v = (7.7348e-4 * doping * xt).mul_add(-xt, phi);
    }
    result.vbx_v = -result.vbx_v.abs();
    result.vbm_v = -result.vbm_v.abs();
    if model.is_given("gamma1") != Some(true) {
        result.gamma1 = 5.753e-12 * doping.sqrt() / coxe;
    }
    if model.is_given("gamma2") != Some(true) {
        result.gamma2 = 5.753e-12 * binned(size, "nsub")?.sqrt() / coxe;
    }
    let t0 = result.gamma1 - result.gamma2;
    let t1 = (phi - result.vbx_v).sqrt() - sqrt_phi;
    let t2 = (phi * (phi - result.vbm_v)).sqrt() - phi;
    result.k2 = finite(t0 * t1 / 2.0_f64.mul_add(t2, result.vbm_v), "K2")?;
    result.k1 = finite(
        (2. * result.k2).mul_add(-(phi - result.vbm_v).sqrt(), result.gamma2),
        "K1",
    )?;
    Ok(result)
}

pub(super) fn body(
    model: &Bsim4ModelDefaults,
    size: &Bsim4BinnedModel,
    material: Bsim4Material,
    depletion: Bsim4Depletion,
) -> Result<Bsim4BodyCoefficients> {
    let mut result = resolve_k(model, size, material, depletion)?;
    let phi = depletion.surface_potential_v;
    let sqrt_phi = depletion.sqrt_surface_potential;
    let sign = polarity_sign(model.polarity());
    let vth_given = model.is_given("vth0") == Some(true);
    if model.is_given("vfb") != Some(true) {
        result.flatband_v = if vth_given {
            result
                .k1
                .mul_add(-sqrt_phi, sign.mul_add(result.threshold_v, -phi))
        } else if material.semiconductor.custom_material
            && model.is_given("phig") == Some(true)
            && model.is_given("nsub") == Some(true)
        {
            let sub = material.semiconductor;
            let half_gap = 0.5 * sub.nominal_bandgap_ev;
            let fermi = (sub.nominal_thermal_voltage_v
                * (positive(binned(size, "nsub")?, "NSUB")? / sub.intrinsic_concentration_per_cm3)
                    .ln())
            .min(half_gap);
            model.required("phig")? - sign.mul_add(fermi, model.required("easub")? + half_gap)
        } else {
            -1.
        };
    }
    if !vth_given {
        result.threshold_v = sign * result.k1.mul_add(sqrt_phi, result.flatband_v + phi);
    }
    result.flatband_v = finite(result.flatband_v, "VFB")?;
    result.threshold_v = finite(result.threshold_v, "VTH0")?;
    Ok(result)
}
