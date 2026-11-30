//! Bias-independent coefficients used by the intrinsic channel and charge laws.

use super::{
    Bsim4BinnedModel, Bsim4BodyCoefficients, Bsim4Depletion, Bsim4Material, Bsim4ModelDefaults,
    Bsim4Revision, Bsim4ThermalTransport, REFERENCE_PI, Result, binned, finite, positive,
};
use crate::MosPolarity;

/// Inversion smoothing, short-channel and zero-bias flatband coefficients.
/// The zero-bias flatband factor excludes the instance threshold term.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4BiasCoefficients {
    pub k1_oxide_scaled: f64,
    pub theta0vb0: f64,
    pub theta_rout: f64,
    pub inversion_smoothing: f64,
    pub cv_inversion_smoothing: Option<f64>,
    pub subthreshold_offset_v: f64,
    pub cv_offset_v: Option<f64>,
    pub zero_bias_flatband_factor_v: f64,
}

/// Gate-current prefactors and exponential coefficients. Edge prefactors
/// are ordered drain/source; 4.5.0 uses the same length for both edges.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4GateTunneling {
    pub oxide_ratio: f64,
    pub edge_oxide_ratio: f64,
    pub channel_prefactor: f64,
    pub channel_exponent: f64,
    pub edge_prefactors: [f64; 2],
    pub edge_exponent: f64,
}

fn theta(argument: f64) -> Result<f64> {
    const EXP_THRESHOLD: f64 = 34.;
    const MAX_EXP: f64 = 5.834_617_425e14;
    const MIN_EXP: f64 = 1.713_908_431e-15;
    finite(argument, "short channel exponent")?;
    if argument >= EXP_THRESHOLD {
        return Ok(1. / (MAX_EXP - 2.));
    }
    let exponential = argument.exp();
    let delta = exponential - 1.;
    finite(
        exponential / delta.mul_add(delta, 2. * exponential * MIN_EXP),
        "short channel theta",
    )
}

fn zero_bias_factor(
    model: &Bsim4ModelDefaults,
    transport: &Bsim4ThermalTransport,
    material: Bsim4Material,
    depletion: Bsim4Depletion,
    body: Bsim4BodyCoefficients,
    k1_oxide: f64,
) -> Result<f64> {
    let size = &transport.binned;
    let leff = size.size.dc_length_m;
    let weff = size.size.dc_width_per_finger_m;
    let phi = depletion.surface_potential_v;
    let sqrt_phi = depletion.sqrt_surface_potential;
    let length_scale =
        material.semiconductor.characteristic_length_factor * depletion.sqrt_depletion_width;
    let built_in_delta = depletion.built_in_potential_v - phi;
    let narrow = binned(size, "dvt0w")?
        * theta(binned(size, "dvt1w")? * weff * leff / length_scale)?
        * built_in_delta;
    let short = binned(size, "dvt0")?
        * theta(binned(size, "dvt1")? * leff / length_scale)?
        * built_in_delta;
    let narrow_width = material.oxide.electrical_thickness_m * phi / (weff + binned(size, "w0")?);
    let pocket = (1. + binned(size, "lpe0")? / leff).sqrt();
    let ratio_delta = transport.temperature_k / model.required("tnom")? - 1.;
    let kt1 = binned(size, "kt1")?;
    let thermal = if matches!(model.required("tempmod")?, 0. | 1.) {
        (kt1 + binned(size, "kt1l")? / leff) * ratio_delta
    } else {
        -kt1 * ratio_delta
    };
    let body_temperature = (k1_oxide * (pocket - 1.)).mul_add(sqrt_phi, thermal);
    let value = binned(size, "k3")?.mul_add(narrow_width, -narrow - short) + body_temperature;
    finite((-body.k1).mul_add(sqrt_phi, value - phi), "vfbzbfactor")
}

pub(super) fn bias(
    model: &Bsim4ModelDefaults,
    transport: &Bsim4ThermalTransport,
    material: Bsim4Material,
    depletion: Bsim4Depletion,
    body: Bsim4BodyCoefficients,
) -> Result<Bsim4BiasCoefficients> {
    let size = &transport.binned;
    let leff = size.size.dc_length_m;
    let length_scale = positive(
        (material.semiconductor.permittivity_f_per_m
            / material.oxide.electrical_permittivity_f_per_m
            * material.oxide.electrical_thickness_m
            * depletion.depletion_width_m)
            .sqrt(),
        "electrostatic length scale",
    )?;
    let k1_oxide_scaled = finite(
        body.k1 * material.oxide.electrical_thickness_m
            / material.oxide.mobility_reference_thickness_m,
        "K1OX",
    )?;
    let theta0vb0 = theta(binned(size, "dsub")? * leff / length_scale)?;
    let theta_rout = finite(
        binned(size, "pdibl1")?.mul_add(
            theta(binned(size, "drout")? * leff / length_scale)?,
            binned(size, "pdibl2")?,
        ),
        "thetaRout",
    )?;
    let has_cv = model.revision() != Bsim4Revision::V450;
    Ok(Bsim4BiasCoefficients {
        k1_oxide_scaled,
        theta0vb0,
        theta_rout,
        inversion_smoothing: finite(0.5 + binned(size, "minv")?.atan() / REFERENCE_PI, "mstar")?,
        cv_inversion_smoothing: if has_cv {
            Some(finite(
                0.5 + binned(size, "minvcv")?.atan() / REFERENCE_PI,
                "mstarcv",
            )?)
        } else {
            None
        },
        subthreshold_offset_v: finite(
            transport.offsets.subthreshold_v + model.required("voffl")? / leff,
            "voffcbn",
        )?,
        cv_offset_v: if has_cv {
            Some(finite(
                transport.offsets.capacitance_v + model.required("voffcvl")? / leff,
                "voffcbncv",
            )?)
        } else {
            None
        },
        zero_bias_flatband_factor_v: zero_bias_factor(
            model,
            transport,
            material,
            depletion,
            body,
            k1_oxide_scaled,
        )?,
    })
}

pub(super) fn gate_tunneling(
    model: &Bsim4ModelDefaults,
    size: &Bsim4BinnedModel,
    material: Bsim4Material,
) -> Result<Bsim4GateTunneling> {
    let toxe = material.oxide.electrical_thickness_m;
    let toxref = positive(model.required("toxref")?, "TOXREF")?;
    let ntox = binned(size, "ntox")?;
    let edge = positive(binned(size, "poxedge")?, "POXEDGE")?;
    let oxide_ratio = finite(
        (ntox * (toxref / toxe).ln()).exp() / toxe / toxe,
        "ToxRatio",
    )?;
    let edge_oxide_ratio = finite(
        (ntox * (toxref / (toxe * edge)).ln()).exp() / toxe / toxe / edge / edge,
        "ToxRatioEdge",
    )?;
    let (a, b) = match model.polarity() {
        MosPolarity::Nmos => (4.972_32e-7, 7.456_69e11),
        MosPolarity::Pmos => (3.425_37e-7, 1.166_45e12),
    };
    let source_length = model.required("dlcig")?;
    let drain_length = if model.revision() == Bsim4Revision::V450 {
        source_length
    } else {
        model.required("dlcigd")?
    };
    let prefactor = |length| {
        finite(
            a * size.size.dc_width_per_finger_m * length * edge_oxide_ratio,
            "AechvbEdge",
        )
    };
    Ok(Bsim4GateTunneling {
        oxide_ratio,
        edge_oxide_ratio,
        channel_prefactor: finite(
            a * (size.size.dc_width_per_finger_m * size.size.dc_length_m * oxide_ratio),
            "Aechvb",
        )?,
        channel_exponent: finite(-b * toxe, "Bechvb")?,
        edge_prefactors: [prefactor(drain_length)?, prefactor(source_length)?],
        edge_exponent: finite(-b * toxe * edge, "BechvbEdge")?,
    })
}
