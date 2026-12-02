//! Native physical oxide resolution and custom-material EOT extraction.
//!
//! The native temperature routine stores TOXP/COXP on the model, not the
//! instance. Preparation therefore resolves a complete ordered model
//! group and shares the final occurrence's extracted oxide.

use crate::bsim4_numeric::positive;
use crate::{
    Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4NativeChannel, Bsim4PhysicalOxide,
    Bsim4Revision, ModelError, MosPolarity,
    bsim4_bias::{Poly, slope_factor, theta},
    bsim4_material::EPS0,
};
use model_kernel_api::taylor::{GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

/// Diagnostics from one native custom-material EOT extraction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4EotExtraction {
    pub oxide: Bsim4PhysicalOxide,
    pub surface_potential_v: f64,
    pub effective_gate_v: f64,
    pub threshold_v: f64,
    pub overdrive_v: f64,
    pub centroid_m: f64,
    pub iterations: u8,
}

/// Native channel preparation for all occurrences of one exact model.
///
/// The physical oxide is shared, with the final extraction selected in
/// native instance traversal order. The per-occurrence channels retain
/// their own size and local coefficients.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedBsim4NativeModel {
    pub channels: Vec<Bsim4NativeChannel>,
    pub physical_oxide: Bsim4PhysicalOxide,
    pub eot_extraction: Option<Bsim4EotExtraction>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Centroid {
    amplitude: f64,
    exponent: f64,
}

impl Centroid {
    pub(crate) fn prepare(model: &Bsim4ModelDefaults) -> Result<Self> {
        let (a, b) = if model.revision() == Bsim4Revision::V450 {
            (1., 1.)
        } else {
            (model.required("ados")?, model.required("bdos")?)
        };
        Ok(Self {
            amplitude: a * 1.9e-9,
            exponent: 0.7 * b,
        })
    }

    pub(crate) fn evaluate<S: Scalar>(self, overdrive: S, thickness: f64) -> S {
        let argument = overdrive.scale(1. / (2e8 * thickness));
        S::constant(self.amplitude) / argument.ln().scale(self.exponent).exp().offset(1.)
    }
}

impl Bsim4ModelDefaults {
    /// Prepare all occurrences sharing this native model, in native
    /// instance traversal order. Do not pass an arbitrary deck order if
    /// the native elaborator reverses it.
    ///
    /// # Errors
    /// Empty group, mixed model identities, invalid occurrence or oxide.
    pub fn prepare_native_model(
        &self,
        occurrences: &[Bsim4InstanceDefaults<'_>],
        temperature_k: f64,
    ) -> Result<PreparedBsim4NativeModel> {
        let channels = occurrences
            .iter()
            .map(|instance| {
                if !std::ptr::eq(instance.model(), self) {
                    return Err(ModelError::InvalidPhysicalParameter(
                        "mixed native BSIM4 model group",
                    ));
                }
                instance.prepare_native_channel(temperature_k)
            })
            .collect::<Result<Vec<_>>>()?;
        self.complete_native_model(channels)
    }

    pub(crate) fn complete_native_model(
        &self,
        channels: Vec<Bsim4NativeChannel>,
    ) -> Result<PreparedBsim4NativeModel> {
        let mut physical = None;
        let mut eot = None;
        for native in &channels {
            if let Some(oxide) = native.size.material.oxide.physical {
                physical = Some(oxide);
            } else {
                let extracted = EotReference::new(self, native)?.extract(self, native)?;
                physical = Some(extracted.oxide);
                eot = Some(extracted);
            }
        }
        Ok(PreparedBsim4NativeModel {
            channels,
            physical_oxide: physical.ok_or(ModelError::InvalidPhysicalParameter(
                "empty native BSIM4 model group",
            ))?,
            eot_extraction: eot,
        })
    }
}

#[derive(Clone, Copy)]
struct EotReference {
    phi: f64,
    gate: f64,
    threshold: f64,
    centroid_bias: f64,
}

impl EotReference {
    fn new(model: &Bsim4ModelDefaults, native: &Bsim4NativeChannel) -> Result<Self> {
        let size = &native.size;
        let binned = &size.transport.binned;
        let get = |name| {
            binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let sub = size.material.semiconductor;
        let oxide = size.material.oxide;
        let depletion = size.depletion;
        let temperature = positive(model.required("tempeot")?, "TEMPEOT")?;
        let thermal = 8.617_087e-5 * temperature;
        let ni = sub.intrinsic_concentration_per_cm3;
        let doping = depletion.doping_per_cm3;
        let phi = positive(
            thermal.mul_add((doping / ni).ln(), get("phin")?) + 0.4,
            "EOT surface potential",
        )?;
        let sign = if model.polarity() == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        let gate = sign * model.required("vddeot")?;
        let poly = Poly::prepare(
            native.local.flatband_v + phi,
            get("ngate")?,
            model.required("epsrgate")? * EPS0,
            oxide.electrical_capacitance_f_per_m2,
        )?;
        let gate = poly.map_or(gate, |p| {
            p.evaluate(gate, 0, &mut GuardRecorder::disabled())
        });
        let length = positive(model.required("leffeot")?, "LEFFEOT")?;
        let width = positive(model.required("weffeot")?, "WEFFEOT")?;
        let built_in = thermal * (get("nsd")? * doping / (ni * ni)).ln();
        let threshold = Self::threshold(
            model,
            native,
            EotBias {
                phi,
                built_in,
                thermal,
                temperature,
                length,
                width,
            },
        )?;
        let flatband = sign.mul_add(native.local.threshold_v, -native.local.flatband_v) - phi;
        let centroid_bias = positive(
            gate - threshold + (4. * flatband).max(0.),
            "EOT centroid bias",
        )?;
        Ok(Self {
            phi,
            gate,
            threshold,
            centroid_bias,
        })
    }

    fn threshold(
        model: &Bsim4ModelDefaults,
        native: &Bsim4NativeChannel,
        bias: EotBias,
    ) -> Result<f64> {
        let size = &native.size;
        let binned = &size.transport.binned;
        let get = |name| {
            binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let depletion = size.depletion;
        let sub = size.material.semiconductor;
        let oxide = size.material.oxide;
        let sign = if model.polarity() == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        let length = bias.length;
        let scale = sub.characteristic_length_factor * depletion.sqrt_depletion_width;
        let mut guards = GuardRecorder::disabled();
        let short = theta(get("dvt1")? * length / scale, 0, false, &mut guards);
        let narrow = theta(
            get("dvt1w")? * bias.width * length / scale,
            0,
            false,
            &mut guards,
        );
        let shift =
            get("dvt0")?.mul_add(short, get("dvt0w")? * narrow) * (bias.built_in - bias.phi);
        let ratio = bias.temperature / model.required("tnom")? - 1.;
        let sqrt_phi = bias.phi.sqrt();
        let thermal_shift = (get("kt1")? + get("kt1l")? / length).mul_add(
            ratio,
            size.bias.k1_oxide_scaled * ((1. + get("lpe0")? / length).sqrt() - 1.) * sqrt_phi,
        );
        let narrow_width = oxide.electrical_thickness_m * bias.phi / (bias.width + get("w0")?);
        let pocket_root = (1. + get("lpeb")? / length).sqrt();
        let body_shift = ((size.bias.k1_oxide_scaled - size.body.k1) * sqrt_phi)
            .mul_add(pocket_root, sign * native.local.threshold_v);
        let mut threshold = get("k3")?.mul_add(narrow_width, body_shift - shift) + thermal_shift;
        let pocket = get("dvtp0")?;
        if pocket > 0. {
            let depletion_cap = sub.permittivity_f_per_m / depletion.depletion_width_m;
            let raw = (size
                .transport
                .offsets
                .subthreshold_factor
                .mul_add(depletion_cap, get("cdsc")? * short)
                + get("cit")?)
                / oxide.electrical_capacitance_f_per_m2;
            let n = slope_factor(raw, 0, false, &mut guards);
            threshold = (n * bias.thermal).mul_add((2. * pocket / length).ln_1p(), threshold);
        }
        if !threshold.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter("EOT threshold"));
        }
        Ok(threshold)
    }

    fn extract(
        self,
        model: &Bsim4ModelDefaults,
        native: &Bsim4NativeChannel,
    ) -> Result<Bsim4EotExtraction> {
        let material = native.size.material;
        let oxide = material.oxide;
        let electrical = oxide.electrical_thickness_m;
        // Custom-material reference uses the electrical SiO2 permittivity
        // (3.9 EPS0), not the supplied physical high-K permittivity here.
        let ratio =
            oxide.electrical_permittivity_f_per_m / material.semiconductor.permittivity_f_per_m;
        let centroid_law = Centroid::prepare(model)?;
        let mut thickness = electrical;
        let mut centroid = 0.;
        let mut iterations = 0;
        for iteration in 1..=5 {
            centroid = centroid_law.evaluate(self.centroid_bias, thickness);
            let next = positive(ratio.mul_add(-centroid, electrical), "extracted TOXP")?;
            let difference = (next - thickness).abs();
            thickness = next;
            iterations = iteration;
            if difference <= 1e-12 {
                break;
            }
        }
        Ok(Bsim4EotExtraction {
            oxide: Bsim4PhysicalOxide {
                thickness_m: thickness,
                capacitance_f_per_m2: positive(
                    oxide.electrical_permittivity_f_per_m / thickness,
                    "extracted COXP",
                )?,
            },
            surface_potential_v: self.phi,
            effective_gate_v: self.gate,
            threshold_v: self.threshold,
            overdrive_v: self.gate - self.threshold,
            centroid_m: centroid,
            iterations,
        })
    }
}

#[derive(Clone, Copy)]
struct EotBias {
    phi: f64,
    built_in: f64,
    thermal: f64,
    temperature: f64,
    length: f64,
    width: f64,
}
