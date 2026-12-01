//! `HiSIM2` layout-dependent impurity and mobility preparation.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2Geometry, HiSim2Temperature,
    instance::{occurrence_real, positive},
    integer, real,
    temperature::{ELECTRON_CHARGE, INTRINSIC_CARRIER_REFERENCE, binned},
    transport::{HiSim2TransportPreparation, prepare_transport},
};
use crate::{BoundParameters, ModelError, ModelVariant, MosPolarity, ParameterScope};

// Material constants from the original HiSIM2 evaluation environment.
pub(super) const SILICON_PERMITTIVITY: f64 = 1.034_943e-10;
const VACUUM_PERMITTIVITY: f64 = 8.854_187_8e-12;
const INVERSE_VT_300: f64 = 38.682_83;
const DOPING_FLOOR: f64 = 1e21;
const DOPING_SMOOTHING: f64 = 1e4;
const EXTENSION_LENGTH_SMOOTHING: f64 = 1e-10;

/// Layout-corrected impurity profile.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2Doping {
    /// Channel background concentration in inverse cubic meters.
    pub channel_m3: f64,
    /// Pocket concentration after DFM and well-proximity corrections.
    pub pocket_m3: f64,
    /// Effective pocket concentration after layout stress and width corrections.
    pub effective_pocket_m3: f64,
    /// Extended pocket concentration.
    pub extension_m3: f64,
    /// Effective substrate concentration including both pocket terms.
    pub substrate_m3: f64,
    /// Dimensionless pocket-overlap logarithm.
    pub pocket_overlap_log: f64,
}

/// Layout- and temperature-dependent scattering coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2Mobility {
    /// Coulomb scattering coefficients.
    pub coulomb: [f64; 2],
    /// DFM-corrected phonon coefficient before geometry/stress scaling.
    pub phonon_reference: f64,
    /// Geometry- and stress-corrected phonon coefficient.
    pub phonon: f64,
    /// Temperature-scaled inverse phonon coefficients.
    pub phonon_temperature: [f64; 2],
    /// Surface roughness scattering coefficient.
    pub roughness: f64,
    /// Effective-field coefficients for depletion and inversion charge.
    pub effective_field: [f64; 2],
    /// Length-corrected inversion coefficient.
    pub inversion_length: f64,
}

/// Prepared depletion-mode coefficients; absent for enhancement-mode devices.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionMode {
    /// Physical thickness of the doped depletion layer in meters.
    pub layer_thickness_m: f64,
    /// Effective depletion-layer doping concentration.
    pub doping_m3: f64,
    /// Depletion-layer twice-Fermi and junction built-in potentials.
    pub potentials_v: [f64; 2],
    /// Temperature-scaled inverse phonon coefficients.
    pub phonon_temperature: [f64; 2],
    /// Depletion-mode saturation velocity.
    pub velocity_m_s: f64,
    /// Length-dependent leakage coefficient.
    pub leakage: f64,
    /// Length-corrected mobility coefficients (front, then back channel).
    pub mobility: [[f64; 2]; 2],
    /// Effective drain-bias coefficients.
    pub drain_bias: [f64; 2],
}

/// Prepared electrostatic constants used by the surface-potential equations.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2Electrostatics {
    /// Charge density and its product with silicon permittivity.
    pub charge_density: [f64; 2],
    /// Bulk charge coefficient and intrinsic-carrier ratio squared.
    pub bulk_charge: [f64; 2],
    /// Twice-Fermi potential at actual temperature and at source reference
    /// temperature, including a reference value without pockets.
    pub bulk_potentials_v: [f64; 3],
    /// Overlap-region twice-Fermi potential and charge coefficient.
    pub overlap: [f64; 2],
    /// Depletion-width coefficients for substrate and pocket.
    pub depletion_width: [f64; 2],
    /// Pocket-overlap potential at actual temperature.
    pub pocket_overlap_v: f64,
    /// STI charge coefficients (reference amplitude, temperature-scaled
    /// amplitude, and intrinsic-carrier ratio squared).
    pub sti: [f64; 3],
    /// Gate oxide permittivity.
    pub oxide_permittivity: f64,
    /// Polysilicon depletion coefficient.
    pub poly_depletion: f64,
}

/// Prepared layout and channel material state, before bias-dependent evaluation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ChannelPreparation {
    /// Corrected impurity profile.
    pub doping: HiSim2Doping,
    /// Mobility and scattering coefficients.
    pub mobility: HiSim2Mobility,
    /// Electrostatic constants.
    pub electrostatics: HiSim2Electrostatics,
    /// Additional coefficients for depletion-mode devices.
    pub depletion_mode: Option<HiSim2DepletionMode>,
    /// Geometry, substrate-current and fringe modifiers, including SC3 limiting.
    pub transport: HiSim2TransportPreparation,
}

pub(super) struct Inputs<'a> {
    pub(super) model: &'a BoundParameters,
    occurrence: &'a BoundParameters,
    source: &'a BoundParameters,
    values: &'a [Option<f64>],
    pub(super) geometry: HiSim2Geometry,
    pub(super) temperature: &'a HiSim2Temperature,
}

impl Inputs<'_> {
    pub(super) fn model(&self, name: &str) -> Result<f64, ModelError> {
        real(self.model, name)
    }

    pub(super) fn bin(&self, name: &str) -> Result<f64, ModelError> {
        binned(self.values, name)
    }

    fn occurrence(&self, name: &str) -> Result<f64, ModelError> {
        occurrence_real(self.occurrence, name)
    }

    fn model_flag(&self, name: &str) -> Result<bool, ModelError> {
        Ok(integer(self.model, name)? != 0)
    }

    fn given(&self, name: &str) -> Result<bool, ModelError> {
        let index = ModelVariant::HiSim2
            .parameter(ParameterScope::Instance, name)
            .map(|spec| spec.slot)
            .ok_or_else(|| ModelError::UnknownParameter(name.to_owned()))?;
        Ok(self.source.get_slot(index).is_some())
    }

    pub(super) fn length_um(&self) -> f64 {
        self.geometry.gate_length_m * 1e6
    }

    pub(super) fn width_um(&self) -> f64 {
        self.geometry.gate_width_per_finger_m * 1e6
    }

    fn length_factor(&self, coefficient: &str, exponent: &str) -> Result<f64, ModelError> {
        Ok(1. + self.model(coefficient)? / self.length_um().powf(self.model(exponent)?))
    }

    fn width_factor(&self, coefficient: &str, exponent: &str) -> Result<f64, ModelError> {
        Ok(1. + self.model(coefficient)? / self.width_um().powf(self.model(exponent)?))
    }
}

fn smooth_lower(value: f64, bound: f64, delta: f64) -> f64 {
    let shifted = value - bound - delta;
    let root = shifted.hypot((4. * (bound * delta).abs()).sqrt());
    bound + shifted.midpoint(root)
}

fn smooth_upper(value: f64, bound: f64, delta: f64) -> f64 {
    let shifted = bound - value - delta;
    let root = shifted.hypot((4. * (bound * delta).abs()).sqrt());
    bound - shifted.midpoint(root)
}

#[derive(Clone, Copy)]
struct Stress {
    reference: f64,
    actual: Option<f64>,
}

impl Stress {
    fn prepare(input: &Inputs<'_>) -> Result<Self, ModelError> {
        let length = input.occurrence("l")?;
        let half_length = 0.5 * length;
        let reference = 2.
            / ((input.model("saref")? + half_length).recip()
                + (input.model("sbref")? + half_length).recip());
        let sa = input.occurrence("sa")?;
        let sb = input.occurrence("sb")?;
        let sd = input.occurrence("sd")?;
        let fingers = input.occurrence("nf")?;
        if sa <= 0. || sb <= 0. || (!fingers.total_cmp(&1.).is_eq() && (fingers <= 1. || sd <= 0.))
        {
            return Ok(Self {
                reference,
                actual: None,
            });
        }
        // The native setup enumerates integer finger indices against a real
        // NF, including the final partial finger. Its loop counter is int.
        if fingers.ceil() > f64::from(i32::MAX) {
            return Err(ModelError::InvalidPhysicalParameter("finger count"));
        }
        let sum: f64 = (0..i32::MAX)
            .map(f64::from)
            .take_while(|&index| index < fingers)
            .map(|index| {
                let offset = index.mul_add(sd + length, half_length);
                (sa + offset).recip() + (sb + offset).recip()
            })
            .sum();
        Ok(Self {
            reference: positive(reference, "reference diffusion length")?,
            actual: Some(positive(2. * fingers / sum, "diffusion length")?),
        })
    }

    fn factor(self, input: &Inputs<'_>, names: [&str; 3]) -> Result<f64, ModelError> {
        let Some(actual) = self.actual else {
            return Ok(1.);
        };
        let distance = input.bin(names[0])?;
        let coefficient = (1. + input.bin(names[1])?).recip();
        let exponent = input.bin(names[2])?;
        Ok(coefficient.mul_add((distance / actual).powf(exponent), 1.)
            / coefficient.mul_add((distance / self.reference).powf(exponent), 1.))
    }
}

struct Profile {
    channel: f64,
    pocket: f64,
    extension: f64,
    phonon: f64,
}

impl Profile {
    fn prepare(input: &Inputs<'_>) -> Result<Self, ModelError> {
        let mut profile = Self {
            channel: input.bin("nsubc")?,
            pocket: input.bin("nsubp")?,
            extension: input.model("npext")? * 1e6 * input.width_factor("npextw", "npextwp")?,
            phonon: input.bin("mueph1")?,
        };
        if integer(input.model, "codfm")? == 1 && input.given("nsubcdfm")? {
            let replacement = positive(input.occurrence("nsubcdfm")? * 1e6, "DFM doping")?;
            profile.phonon *= input
                .occurrence("mphdfm")?
                .mul_add(replacement.ln() - profile.channel.ln(), 1.);
            profile.pocket += replacement - profile.channel;
            profile.extension += replacement - profile.channel;
            profile.channel = replacement;
        }
        let proximity = input.model("wec")?.mul_add(
            input.occurrence("scc")?,
            input
                .model("web")?
                .mul_add(input.occurrence("scb")?, input.occurrence("sca")?),
        );
        for (value, coefficient) in [
            (&mut profile.channel, "nsubcwpe"),
            (&mut profile.pocket, "nsubpwpe"),
            (&mut profile.extension, "npextwpe"),
        ] {
            *value = smooth_lower(
                (input.model(coefficient)? * 1e6).mul_add(proximity, *value),
                DOPING_FLOOR,
                DOPING_SMOOTHING,
            );
        }
        Ok(profile)
    }

    fn doping(mut self, input: &Inputs<'_>, stress: Stress) -> Result<HiSim2Doping, ModelError> {
        let pocket_floor = input.model("nsubpfac")?;
        if pocket_floor < 1. {
            let delta = input.model("nsubpdlt")?;
            let slope = 2. * (1. - pocket_floor) / input.model("nsubpl")?;
            let factor = slope.mul_add(input.length_um(), 2_f64.mul_add(pocket_floor, -1.));
            self.pocket *= smooth_lower(smooth_upper(factor, 1., delta), pocket_floor, delta);
        }
        let effective_pocket = self.pocket
            * input.width_factor("nsubpw", "nsubpwp")?
            * stress.factor(input, ["nsubpsti1", "nsubpsti2", "nsubpsti3"])?;
        let width_factor =
            input.width_factor("nsubcw", "nsubcwp")? * input.width_factor("nsubcw2", "nsubcwp2")?;
        self.channel *= smooth_upper(
            width_factor,
            input.model("nsubcmax")? * 1e6 / self.channel,
            0.01,
        ) * stress.factor(input, ["nsubcsti1", "nsubcsti2", "nsubcsti3"])?;
        if self.channel <= 0. && input.model_flag("coerrrep")? {
            self.channel = DOPING_FLOOR;
        }
        let channel = positive(self.channel, "channel doping")?;
        let pocket = positive(self.pocket, "pocket doping")?;
        let effective_pocket = positive(effective_pocket, "effective pocket doping")?;
        let length = input.geometry.gate_length_m;
        let pocket_length = input.model("lp")?;
        let substrate = if length > pocket_length {
            channel.mul_add(length - pocket_length, effective_pocket * pocket_length) / length
        } else {
            (effective_pocket - channel)
                .mul_add((pocket_length - length) / pocket_length, effective_pocket)
        };
        let half = 0.5_f64.mul_add(length, -pocket_length);
        let extension = half.midpoint(half.hypot(2. * EXTENSION_LENGTH_SMOOTHING));
        let extension_length = input.model("lpext")?.max(0.);
        let effective_extension = extension * extension_length / (extension + extension_length);
        let substrate = positive(
            (effective_extension / length).mul_add(self.extension - channel, substrate),
            "substrate doping",
        )?;
        let overlap = if length <= 2. * pocket_length {
            let concentration = (-(effective_pocket - channel)).mul_add(
                length / pocket_length,
                2_f64.mul_add(effective_pocket, -channel),
            );
            (positive(concentration, "overlap doping")? / channel).ln()
        } else {
            0.
        };
        Ok(HiSim2Doping {
            channel_m3: channel,
            pocket_m3: pocket,
            effective_pocket_m3: effective_pocket,
            extension_m3: self.extension,
            substrate_m3: substrate,
            pocket_overlap_log: overlap,
        })
    }
}

fn mobility(
    input: &Inputs<'_>,
    stress: Stress,
    phonon_reference: f64,
) -> Result<HiSim2Mobility, ModelError> {
    let length = input.length_um();
    let width = input.width_um();
    let phonon = phonon_reference
        * (1.
            + input.model("muephw")?
                / input
                    .model("muepwd")?
                    .mul_add(1e6, width)
                    .powf(input.model("muepwp")?))
        * (1.
            + input.model("muephl")?
                / input
                    .model("muepld")?
                    .mul_add(1e6, length)
                    .powf(input.model("mueplp")?))
        * input.width_factor("muephw2", "muepwp2")?
        * input.length_factor("muephl2", "mueplp2")?
        * (1. + input.model("muephs")? / (length * width).powf(input.model("muepsp")?))
        * stress.factor(input, ["muesti1", "muesti2", "muesti3"])?;
    let phonon = positive(phonon, "phonon mobility")?;
    let ratio = input.temperature.kelvin / input.temperature.nominal_kelvin;
    let thermal = ratio.powf(input.bin("muetmp")?) / phonon;
    let length_term = length.powf(input.model("ndeplp")?);
    let width_term = width.powf(input.model("ndepwp")?);
    let depletion_field = input.bin("ndep")? * length_term
        / (length_term + input.model("ndepl")?).max(1e-8)
        * width_term
        / (width_term + input.model("ndepw")?).max(1e-8)
        / SILICON_PERMITTIVITY;
    Ok(HiSim2Mobility {
        coulomb: [
            input.bin("muecb0")? * length.powf(input.model("muecb0lp")?),
            input.bin("muecb1")? * length.powf(input.model("muecb1lp")?),
        ],
        phonon_reference,
        phonon,
        phonon_temperature: [thermal, thermal * input.model("mueph0")?],
        roughness: input.model("muesr0")?
            * input.length_factor("muesrl", "mueslp")?
            * input.width_factor("muesrw", "mueswp")?,
        effective_field: [depletion_field, input.bin("ninv")? / SILICON_PERMITTIVITY],
        inversion_length: input.model("ninvd")? * input.length_factor("ninvdl", "ninvdlp")?,
    })
}

fn depletion_mode(
    input: &Inputs<'_>,
    doping: HiSim2Doping,
) -> Result<Option<HiSim2DepletionMode>, ModelError> {
    if !input.model_flag("codep")? {
        return Ok(None);
    }
    let doping_m3 =
        (input.model("ndepm")? * 1e6 * input.length_factor("ndepml", "ndepmlp")?).max(DOPING_FLOOR);
    let thermal_voltage = input.temperature.thermal_voltage_v;
    let carrier = input.temperature.intrinsic_carrier_density_m3;
    let ratio = input.temperature.kelvin / input.temperature.nominal_kelvin;
    let phonon = ratio.powf(input.model("depmuetmp")?)
        / positive(input.model("depmueph1")?, "depletion phonon mobility")?;
    let scaled = |name, coefficient, exponent, floor: f64| -> Result<f64, ModelError> {
        Ok((input.model(name)? * input.length_factor(coefficient, exponent)?).max(floor))
    };
    Ok(Some(HiSim2DepletionMode {
        layer_thickness_m: positive(input.model("tndep")?, "depletion layer thickness")?,
        doping_m3,
        potentials_v: [
            2. * thermal_voltage * (doping_m3 / carrier).ln(),
            thermal_voltage * (doping_m3 * doping.substrate_m3 / carrier / carrier).ln(),
        ],
        phonon_temperature: [phonon, phonon * input.model("depmueph0")?],
        velocity_m_s: scaled("depvmax", "depvmaxl", "depvmaxlp", 0.)? / 100.,
        leakage: scaled("depleak", "depleakl", "depleaklp", 0.)?,
        mobility: [
            [
                scaled("depmue0", "depmue0l", "depmue0lp", 1.)?,
                scaled("depmue1", "depmue1l", "depmue1lp", 0.)?,
            ],
            [
                scaled("depmueback0", "depmueback0l", "depmueback0lp", 0.)?,
                scaled("depmueback1", "depmueback1l", "depmueback1lp", 0.)?,
            ],
        ],
        drain_bias: [
            scaled("depvdsef1", "depvdsef1l", "depvdsef1lp", 0.)?,
            scaled("depvdsef2", "depvdsef2l", "depvdsef2lp", 0.1)?,
        ],
    }))
}

fn electrostatics(
    input: &Inputs<'_>,
    doping: HiSim2Doping,
    depletion: Option<HiSim2DepletionMode>,
) -> Result<HiSim2Electrostatics, ModelError> {
    let bulk = depletion.map_or(doping.substrate_m3, |mode| mode.doping_m3);
    let thermal_voltage = input.temperature.thermal_voltage_v;
    let carrier = input.temperature.intrinsic_carrier_density_m3;
    let charge = ELECTRON_CHARGE * doping.substrate_m3;
    let bulk_coefficient =
        (2. * SILICON_PERMITTIVITY * ELECTRON_CHARGE * bulk * thermal_voltage).sqrt();
    let overlap = input.bin("nover")?;
    let overlap_coefficients = if overlap == 0. {
        [0.; 2]
    } else {
        [
            2. * thermal_voltage * (overlap / carrier).ln(),
            (2. * SILICON_PERMITTIVITY * ELECTRON_CHARGE * overlap * thermal_voltage).sqrt(),
        ]
    };
    let sti_doping = positive(input.bin("nsti")?, "STI doping")?;
    let sti_amplitude = (2. * ELECTRON_CHARGE * sti_doping * SILICON_PERMITTIVITY).sqrt();
    Ok(HiSim2Electrostatics {
        charge_density: [charge, charge * SILICON_PERMITTIVITY],
        bulk_charge: [bulk_coefficient, (carrier / bulk).powi(2)],
        bulk_potentials_v: [
            2. * thermal_voltage * (doping.substrate_m3 / carrier).ln(),
            2. / INVERSE_VT_300 * (doping.substrate_m3 / INTRINSIC_CARRIER_REFERENCE).ln(),
            2. / INVERSE_VT_300 * (doping.channel_m3 / INTRINSIC_CARRIER_REFERENCE).ln(),
        ],
        overlap: overlap_coefficients,
        depletion_width: [
            (2. * SILICON_PERMITTIVITY / ELECTRON_CHARGE / doping.substrate_m3).sqrt(),
            (2. * SILICON_PERMITTIVITY / ELECTRON_CHARGE / doping.pocket_m3).sqrt(),
        ],
        pocket_overlap_v: doping.pocket_overlap_log * thermal_voltage,
        sti: [
            sti_amplitude,
            sti_amplitude * thermal_voltage.sqrt(),
            (carrier / sti_doping).powi(2),
        ],
        oxide_permittivity: VACUUM_PERMITTIVITY * input.model("kappa")?,
        poly_depletion: (1. + input.length_um().recip()).powf(input.model("pgd4")?)
            * input.bin("pgd1")?,
    })
}

pub(super) fn prepare_channel(
    model: &BoundParameters,
    occurrence: &BoundParameters,
    source: &BoundParameters,
    values: &[Option<f64>],
    geometry: HiSim2Geometry,
    temperature: &HiSim2Temperature,
    polarity: MosPolarity,
) -> Result<HiSim2ChannelPreparation, ModelError> {
    let input = Inputs {
        model,
        occurrence,
        source,
        values,
        geometry,
        temperature,
    };
    let stress = Stress::prepare(&input)?;
    let profile = Profile::prepare(&input)?;
    let mobility = mobility(&input, stress, profile.phonon)?;
    let doping = profile.doping(&input, stress)?;
    let depletion_mode = depletion_mode(&input, doping)?;
    let electrostatics = electrostatics(&input, doping, depletion_mode)?;
    let transport = prepare_transport(&input, doping, &electrostatics, polarity)?;
    Ok(HiSim2ChannelPreparation {
        doping,
        mobility,
        electrostatics,
        depletion_mode,
        transport,
    })
}
