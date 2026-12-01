//! Enhancement-mode channel-length modulation, mobility and drift current.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2BiasDifferential, HiSim2ChannelChargePoint, HiSim2ChannelPreparation,
    HiSim2EnhancementInput, HiSim2EnhancementPoint, HiSim2Geometry, HiSim2SurfaceZone,
    HiSim2SymmetryAddition, HiSim2Temperature,
    bias::symmetry_polynomial,
    channel::SILICON_PERMITTIVITY,
    electrostatic::smooth_zero,
    instance::positive,
    real,
    temperature::{ELECTRON_CHARGE, binned},
};
use crate::{BoundParameters, ModelError, differential::Jet};

const NATIVE_EPSILON: f64 = 10. * f64::EPSILON;
const SOURCE_FLOOR: f64 = 1e-50;
const MINIMUM_CHANNEL_LENGTH: f64 = 1e-9;
const CLM_REFERENCE_FIELD_SQUARED: f64 = 1e9;
const SQUARE_CENTIMETERS_PER_M2: f64 = 1e4;
const CENTIMETERS_PER_METER: f64 = 100.;
const COULOMB_REFERENCE_DENSITY: f64 = ELECTRON_CHARGE * SQUARE_CENTIMETERS_PER_M2 * 1e11;
const LONGITUDINAL_SMOOTHING: f64 = 0.2;
const PARASITIC_SURFACE_REFERENCE: f64 = 1.1;
const PARASITIC_SURFACE_SMOOTHING: f64 = 0.05;
const PARASITIC_SYMMETRY: f64 = 0.01;

type D = Jet<f64, 3>;

/// Internal-bias coordinates and charge-law outputs needed for channel conduction.
/// All differential fields use normalized VBS, VDS, VGS derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ConductionInput {
    /// Normalized internal body, drain and gate voltage.
    pub bias: [f64; 3],
    /// Native voltage symmetry addition.
    pub symmetry: HiSim2SymmetryAddition,
    /// Source-side surface potential.
    pub source: HiSim2BiasDifferential,
    /// Nonnegative channel-end surface-potential drop.
    pub difference: HiSim2BiasDifferential,
    /// Quantum-corrected oxide capacitance per area.
    pub oxide_capacitance: HiSim2BiasDifferential,
    /// Source-side inversion charge density.
    pub source_inversion: HiSim2BiasDifferential,
    /// Channel-averaged bulk charge density.
    pub bulk: HiSim2BiasDifferential,
    /// Channel-averaged inversion charge density.
    pub inversion: HiSim2BiasDifferential,
    /// Drift-diffusion integral before mobility and geometry.
    pub drift_diffusion: HiSim2BiasDifferential,
    /// Weak-to-strong inversion interpolation weight.
    pub transition_weight: HiSim2BiasDifferential,
    /// Drain symmetry weighting of channel-length modulation.
    pub symmetry_weight: HiSim2BiasDifferential,
    /// Source electrostatic region.
    pub zone: HiSim2SurfaceZone,
}

pub(super) const fn jet(field: HiSim2BiasDifferential) -> D {
    D {
        value: field.value,
        gradient: field.gradient,
    }
}

impl HiSim2ConductionInput {
    /// Compose the independently differentiated charge laws with the
    /// converged electrostatic bias Jacobians.
    #[must_use = "the resulting derivatives determine the channel conductance"]
    pub fn from_channel(
        input: HiSim2EnhancementInput,
        electrostatics: &HiSim2EnhancementPoint,
        charge: &HiSim2ChannelChargePoint,
    ) -> Self {
        let body = D::coordinate(input.bias[0], 0);
        let gate = jet(electrostatics.effective_gate);
        let cox = jet(electrostatics.gate.oxide_capacitance_f_m2);
        let source = jet(electrostatics.source);
        let difference = jet(electrostatics.difference);
        let coordinates = [body, gate, cox, source, difference];
        let compose = |field: super::HiSim2CoordinateDifferential<5>| HiSim2BiasDifferential {
            value: field.value,
            gradient: std::array::from_fn(|i| {
                field
                    .partials
                    .into_iter()
                    .zip(coordinates)
                    .fold(0., |sum, (partial, coordinate)| {
                        partial.mul_add(coordinate.gradient[i], sum)
                    })
            }),
        };
        Self {
            bias: input.bias,
            symmetry: input.symmetry,
            source: electrostatics.source,
            difference: electrostatics.difference,
            oxide_capacitance: electrostatics.gate.oxide_capacitance_f_m2,
            source_inversion: compose(charge.source_inversion),
            bulk: compose(charge.bulk),
            inversion: compose(charge.inversion),
            drift_diffusion: compose(charge.drift_diffusion),
            transition_weight: compose(charge.transition_weight),
            symmetry_weight: electrostatics.gate.symmetry_weight,
            zone: charge.zone,
        }
    }
}

/// Intrinsic channel conduction prior to series resistance, STI and other terminal currents.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ConductionPoint {
    /// Pinch-off potential used by channel-length modulation.
    pub pinch_off: HiSim2BiasDifferential,
    /// Channel-length reduction, in meters.
    pub length_reduction: HiSim2BiasDifferential,
    /// Remaining conductive channel length, in meters.
    pub channel_length: HiSim2BiasDifferential,
    /// Transverse effective field, in volts per centimeter.
    pub transverse_field: HiSim2BiasDifferential,
    /// Universal mobility, in square meters per volt-second.
    pub universal_mobility: HiSim2BiasDifferential,
    /// Smoothed longitudinal field, in volts per meter.
    pub longitudinal_field: HiSim2BiasDifferential,
    /// Velocity-limited mobility, in square meters per volt-second.
    pub mobility: HiSim2BiasDifferential,
    /// Main drift-diffusion channel current before multiplicity.
    pub drift_current: HiSim2BiasDifferential,
    /// PTL and GDL parasitic channel contribution before multiplicity.
    pub parasitic_current: HiSim2BiasDifferential,
    /// Sum of the drift and parasitic channel currents, before series resistance.
    pub current: HiSim2BiasDifferential,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct ChannelLength {
    nominal: f64,
    depletion_width: f64,
    charge_density: f64,
    coefficients: [f64; 3],
    modifier: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Mobility {
    effective_field: [f64; 2],
    inversion_length: f64,
    potential_smoothing: f64,
    coulomb: [f64; 2],
    phonon: [f64; 2],
    roughness: [f64; 2],
    saturation_velocity: f64,
    velocity_exponent: VelocityExponent,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum VelocityExponent {
    Linear,
    Quadratic,
    General(f64),
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Parasitic {
    ptl: f64,
    ptp: f64,
    pt2: f64,
    pt4: f64,
    gdl: f64,
}

/// Frozen enhancement-mode channel transport coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2Conduction {
    thermal_voltage: f64,
    width: f64,
    length: ChannelLength,
    mobility: Mobility,
    parasitic: Parasitic,
}

fn positive_root_difference(linear: D, constant: D) -> D {
    let root = linear.hypot(constant.sqrt());
    if linear.value >= 0. {
        constant / (root + linear) * 0.5
    } else {
        (root - linear) * 0.5
    }
}

impl ChannelLength {
    fn evaluate(self, input: &HiSim2ConductionInput, vt: f64) -> [D; 3] {
        let source = jet(input.source);
        let difference = jet(input.difference);
        let end = source + difference;
        if matches!(
            input.zone,
            HiSim2SurfaceZone::Accumulation | HiSim2SurfaceZone::Depletion
        ) {
            return [
                end,
                D::constant(0.),
                D::constant(self.nominal.max(MINIMUM_CHANNEL_LENGTH)),
            ];
        }
        let [clm1, clm2, clm3] = self.coefficients;
        let drain = D::coordinate(input.bias[1], 1);
        let body = D::coordinate(input.bias[0], 0);
        let gap = drain - difference;
        let enabled = clm2 >= NATIVE_EPSILON || clm3 >= NATIVE_EPSILON;
        let candidate = if enabled { gap * clm1 } else { D::constant(0.) };
        let bound = gap - NATIVE_EPSILON;
        let extra = if candidate.value > bound.value {
            bound
        } else {
            candidate
        };
        let pinch_off = end + extra;
        if !enabled {
            return [
                pinch_off,
                D::constant(0.),
                D::constant(self.nominal.max(MINIMUM_CHANNEL_LENGTH)),
            ];
        }
        let width = (end - body).sqrt() * self.depletion_width;
        let inversion = jet(input.source_inversion);
        let inverse_density = D::constant(SILICON_PERMITTIVITY)
            / (inversion / width * clm3 + clm2 * self.charge_density);
        let current_scale = jet(input.drift_diffusion) * vt / inversion;
        let field_squared =
            extra * (2. * self.charge_density / SILICON_PERMITTIVITY) + CLM_REFERENCE_FIELD_SQUARED;
        let linear =
            (current_scale * 2. + field_squared * inverse_density) * inverse_density / self.nominal;
        let constant = field_squared * inverse_density * inverse_density * 4.;
        let reduction = positive_root_difference(linear, constant)
            * jet(input.symmetry_weight)
            * self.modifier
            * jet(input.transition_weight);
        let length = (-reduction + self.nominal).max(MINIMUM_CHANNEL_LENGTH);
        [pinch_off, reduction, length]
    }
}

impl Mobility {
    fn velocity_factor(self, ratio: D) -> D {
        match self.velocity_exponent {
            VelocityExponent::Linear => D::constant(1.) / (ratio + 1.),
            VelocityExponent::Quadratic => D::constant(1.) / ratio.hypot(D::constant(1.)),
            VelocityExponent::General(exponent) => {
                if ratio.value <= 1. {
                    (ratio.powf(exponent) + 1.).powf(-exponent.recip())
                } else {
                    // Avoid overflowing the velocity power before its reciprocal root.
                    let inverse = D::constant(1.) / ratio;
                    inverse * (inverse.powf(exponent) + 1.).powf(-exponent.recip())
                }
            }
        }
    }

    fn evaluate(self, input: &HiSim2ConductionInput, length: D, vt: f64) -> [D; 4] {
        let drop = jet(input.difference);
        let smoothing = D::constant(self.potential_smoothing);
        let pdsz = drop * (drop / (drop.hypot(smoothing) + smoothing));
        let [depletion, inversion] = self.effective_field;
        let field = (jet(input.bulk) * depletion + jet(input.inversion) * inversion)
            / (pdsz * self.inversion_length + 1.);
        let density = jet(input.inversion) / COULOMB_REFERENCE_DENSITY;
        let coulomb = density * self.coulomb[1] + self.coulomb[0];
        let scattering = D::constant(1.) / coulomb
            + field.powf(self.phonon[1]) * self.phonon[0]
            + field.powf(self.roughness[0]) / self.roughness[1];
        let universal = D::constant(SQUARE_CENTIMETERS_PER_M2.recip()) / scattering;
        let normalized_current =
            jet(input.drift_diffusion) * vt / (jet(input.source_inversion) + SOURCE_FLOOR) / length;
        let longitudinal = normalized_current
            .hypot(D::constant(LONGITUDINAL_SMOOTHING * self.saturation_velocity) / universal);
        let ratio = (universal / self.saturation_velocity * normalized_current)
            .hypot(D::constant(LONGITUDINAL_SMOOTHING));
        let limited = universal * self.velocity_factor(ratio);
        [field, universal, longitudinal, limited]
    }
}

impl Parasitic {
    fn integral(self, input: &HiSim2ConductionInput, vt: f64) -> D {
        let drop = jet(input.difference);
        if self.ptl == 0. && self.gdl == 0. {
            return D::constant(0.);
        }
        let body = D::coordinate(input.bias[0], 0);
        let drain = D::coordinate(input.bias[1], 1);
        let shift = D {
            value: input.symmetry.voltage,
            gradient: [input.symmetry.body_slope, input.symmetry.drain_slope, 0.],
        };
        let shifted_body = body + shift;
        let shifted_drain = drain + shift * 2.;
        let cox = jet(input.oxide_capacitance);
        let mut correction = shifted_drain * self.gdl;
        if self.ptl != 0. {
            let gap = drain - drop;
            let (value, slope) = symmetry_polynomial(gap.value, PARASITIC_SYMMETRY);
            let surface = jet(input.source)
                + D {
                    value,
                    gradient: gap.gradient.map(|d| d * slope),
                };
            let potential = smooth_zero(
                -surface + PARASITIC_SURFACE_REFERENCE,
                PARASITIC_SURFACE_SMOOTHING,
            ) + SOURCE_FLOOR;
            let drain_factor =
                shifted_drain * ((surface - shifted_body) * self.pt4 + self.pt2) + 1.;
            correction = correction + potential.powf(self.ptp) * self.ptl * drain_factor;
        }
        drop * cox * correction.max(0.) / vt
    }
}

impl HiSim2Conduction {
    /// Evaluate intrinsic channel conduction and its complete normalized-bias Jacobian.
    ///
    /// The caller performs orientation, body confinement and any internal series
    /// resistance solve. This law excludes STI, junctions and gate leakage.
    ///
    /// # Errors
    /// Nonphysical coordinates, singular transport coefficients or nonfinite outputs.
    pub fn evaluate(
        self,
        input: &HiSim2ConductionInput,
    ) -> Result<HiSim2ConductionPoint, ModelError> {
        if !input.bias.into_iter().all(f64::is_finite)
            || input.bias[1] < 0.
            || input.difference.value < 0.
            || input.oxide_capacitance.value <= 0.
            || ![
                input.source,
                input.difference,
                input.oxide_capacitance,
                input.source_inversion,
                input.bulk,
                input.inversion,
                input.drift_diffusion,
                input.transition_weight,
                input.symmetry_weight,
            ]
            .into_iter()
            .map(jet)
            .all(D::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "channel conduction input",
            ));
        }
        let [pinch_off, reduction, length] = self.length.evaluate(input, self.thermal_voltage);
        let zero = D::constant(0.);
        let ([field, universal, longitudinal, mobility], drift, parasitic) =
            if input.zone == HiSim2SurfaceZone::Accumulation {
                ([zero; 4], zero, zero)
            } else {
                let fields = self.mobility.evaluate(input, length, self.thermal_voltage);
                let factor = fields[3] * self.width * self.thermal_voltage / length;
                (
                    fields,
                    jet(input.drift_diffusion) * factor,
                    self.parasitic.integral(input, self.thermal_voltage) * factor,
                )
            };
        let current = drift + parasitic;
        if ![
            pinch_off,
            reduction,
            length,
            field,
            universal,
            longitudinal,
            mobility,
            drift,
            parasitic,
            current,
        ]
        .into_iter()
        .all(D::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "channel conduction output",
            ));
        }
        Ok(HiSim2ConductionPoint {
            pinch_off: pinch_off.into(),
            length_reduction: reduction.into(),
            channel_length: length.into(),
            transverse_field: field.into(),
            universal_mobility: universal.into(),
            longitudinal_field: longitudinal.into(),
            mobility: mobility.into(),
            drift_current: drift.into(),
            parasitic_current: parasitic.into(),
            current: current.into(),
        })
    }
}

pub(super) fn prepare_conduction(
    model: &BoundParameters,
    values: &[Option<f64>],
    channel: &HiSim2ChannelPreparation,
    geometry: HiSim2Geometry,
    temperature: &HiSim2Temperature,
) -> Result<HiSim2Conduction, ModelError> {
    let mobility = channel.mobility;
    let exponent = positive(real(model, "bb")?, "velocity exponent")?;
    let exponent = if (exponent - 1.).abs() <= NATIVE_EPSILON {
        VelocityExponent::Linear
    } else if (exponent - 2.).abs() <= NATIVE_EPSILON {
        VelocityExponent::Quadratic
    } else {
        VelocityExponent::General(exponent)
    };
    Ok(HiSim2Conduction {
        thermal_voltage: temperature.thermal_voltage_v,
        width: geometry.effective_width_m,
        length: ChannelLength {
            nominal: geometry.effective_length_m,
            depletion_width: channel.electrostatics.depletion_width[0],
            charge_density: channel.electrostatics.charge_density[0],
            coefficients: [
                binned(values, "clm1")?,
                binned(values, "clm2")?,
                binned(values, "clm3")?,
            ],
            modifier: channel.transport.channel_modulation,
        },
        mobility: Mobility {
            effective_field: mobility
                .effective_field
                .map(|value| value / CENTIMETERS_PER_METER),
            inversion_length: mobility.inversion_length,
            potential_smoothing: positive(real(model, "vzadd0")?, "mobility smoothing")?.sqrt(),
            coulomb: mobility.coulomb,
            phonon: [mobility.phonon_temperature[0], real(model, "mueph0")?],
            roughness: [
                mobility.roughness,
                positive(binned(values, "muesr1")?, "roughness mobility")?,
            ],
            saturation_velocity: temperature.saturation_velocity_m_s,
            velocity_exponent: exponent,
        },
        parasitic: Parasitic {
            ptl: channel.transport.parasitic_channel[0],
            ptp: real(model, "ptp")?,
            pt2: real(model, "pt2")?,
            pt4: channel.transport.parasitic_channel[1],
            gdl: channel.transport.parasitic_channel[2],
        },
    })
}
