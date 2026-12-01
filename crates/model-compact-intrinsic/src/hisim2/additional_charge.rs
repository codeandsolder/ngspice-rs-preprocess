//! Gate overlap, fringing, and lateral-field charges.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2BiasPreparation, HiSim2ChannelPreparation, HiSim2Geometry, HiSim2IntrinsicChannelPoint,
    HiSim2Orientation, HiSim2SurfaceZone, HiSim2Temperature, PreparedHiSim2Model,
    channel::SILICON_PERMITTIVITY,
    channel_charge::charge_coordinates,
    electrostatic::{BiasSeed, compose, jet},
    integer,
    overlap::{DopedOverlap, OverlapMode, smooth_limit},
    real, slot,
    temperature::binned,
};
use crate::{ModelError, differential::Jet};

type D = Jet<f64, 3>;
const EPS: f64 = 10. * f64::EPSILON;
const LATERAL_MINIMUM_INTEGRAL: f64 = 1e-15;
const LATERAL_SMOOTHING: f64 = 1e-3;
const LATERAL_SHIFT: f64 = 1.;
const LATERAL_MINIMUM_LENGTH: f64 = 1e-9;
const OVERLAP_SURFACE_REFERENCE: f64 = 1.2;

#[derive(Clone, Copy, Debug, PartialEq)]
enum GateOverlap {
    Linear,
    Undoped {
        slope: f64,
        magnitude: f64,
        area_coefficient: f64,
    },
    Doped(DopedOverlap),
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Overlap {
    mode: GateOverlap,
    diffusion: [f64; 2],
    body: f64,
    fringe: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Lateral {
    coefficient: f64,
    body_coefficient: f64,
    partition: f64,
    clm: f64,
    thermal_voltage: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct AdditionalCharge {
    overlap: Option<Overlap>,
    lateral: Option<Lateral>,
}

/// Separate fields preserve the sign guards for reverse-body extrapolation.
#[derive(Clone, Copy)]
pub(super) struct LocalAdditional {
    pub(super) gate_overlap: [D; 3],
    pub(super) fringe: [D; 2],
    pub(super) lateral: D,
}

impl Overlap {
    fn gate_charge(
        self,
        [body, drain, gate]: [D; 3],
        point: &HiSim2IntrinsicChannelPoint,
        orientation: HiSim2Orientation,
    ) -> [D; 3] {
        let [cd, cs] = match orientation {
            HiSim2Orientation::Normal => self.diffusion,
            HiSim2Orientation::Reverse => [self.diffusion[1], self.diffusion[0]],
        };
        let mut charges = [(gate - drain) * cd, gate * cs, (gate - body) * self.body];
        if let GateOverlap::Undoped {
            slope,
            magnitude,
            area_coefficient,
        } = self.mode
        {
            let source = jet(point.electrostatics.source);
            let end = jet(point.electrostatics.drain) - drain;
            for ((q, voltage), surface) in charges[..2]
                .iter_mut()
                .zip([gate - drain, gate])
                .zip([end, source])
            {
                *q = *q + voltage * area_coefficient
                    - (voltage + magnitude) * slope * (-surface + OVERLAP_SURFACE_REFERENCE);
            }
        }
        charges
    }
}

impl Lateral {
    fn charge(
        self,
        bias: [f64; 3],
        [body, drain, _]: [D; 3],
        point: &HiSim2IntrinsicChannelPoint,
        seed: BiasSeed,
    ) -> D {
        let mut charge = body * self.body_coefficient;
        if self.coefficient != 0. {
            let source = jet(point.electrostatics.source);
            let coordinates = charge_coordinates(bias[0], &point.electrostatics, seed);
            let density = |field: super::HiSim2CoordinateDifferential<5>| {
                compose(field.value, field.partials, coordinates)
            };
            let no_inversion = matches!(
                point.charge.zone,
                HiSim2SurfaceZone::Accumulation | HiSim2SurfaceZone::Depletion
            );
            let integral = density(point.charge.drift_diffusion);
            let pinch_off = if no_inversion {
                let candidate =
                    jet(point.electrostatics.drain) * (1. - self.clm) + (source + drain) * self.clm;
                let bound = source + drain - EPS;
                if candidate.value > bound.value {
                    bound
                } else {
                    candidate
                }
            } else {
                jet(point.conduction.pinch_off)
            };
            let field_drop = if no_inversion || integral.value < LATERAL_MINIMUM_INTEGRAL {
                D::constant(0.)
            } else {
                // Ec*Leff cancels the metallurgical length in the native expression.
                integral * self.thermal_voltage / (density(point.charge.source_inversion) + 1e-20)
            };
            let end = smooth_limit(
                source + field_drop + LATERAL_SHIFT,
                pinch_off + LATERAL_SHIFT,
                LATERAL_SMOOTHING,
            ) - LATERAL_SHIFT;
            charge = charge + (end - source - drain) * ((1. - self.clm) * self.coefficient);
        }
        charge * jet(point.electrostatics.gate.symmetry_weight)
    }
}

impl AdditionalCharge {
    pub(super) fn local(
        self,
        bias: [f64; 3],
        point: &HiSim2IntrinsicChannelPoint,
        orientation: HiSim2Orientation,
        seed: BiasSeed,
    ) -> LocalAdditional {
        let voltages = seed.coordinates(bias);
        let zero = D::constant(0.);
        let (gate_overlap, fringe) = self.overlap.map_or(([zero; 3], [zero; 2]), |overlap| {
            let [_, drain, gate] = voltages;
            (
                overlap.gate_charge(voltages, point, orientation),
                [(gate - drain) * overlap.fringe, gate * overlap.fringe],
            )
        });
        let lateral = self
            .lateral
            .map_or(zero, |law| law.charge(bias, voltages, point, seed));
        LocalAdditional {
            gate_overlap,
            fringe,
            lateral,
        }
    }

    pub(super) fn doped(
        self,
        bias: [f64; 3],
        confinement: HiSim2BiasPreparation,
    ) -> Result<[[D; 2]; 2], ModelError> {
        if let Some(Overlap {
            mode: GateOverlap::Doped(law),
            ..
        }) = self.overlap
        {
            law.evaluate(bias, confinement)
        } else {
            Ok([[D::constant(0.); 2]; 2])
        }
    }

    pub(super) fn partition(self) -> f64 {
        self.lateral.map_or(0.5, |law| law.partition)
    }
}

fn prepare_overlap(
    model: &PreparedHiSim2Model,
    values: &[Option<f64>],
    channel: &HiSim2ChannelPreparation,
    geometry: HiSim2Geometry,
    temperature: &HiSim2Temperature,
) -> Result<Option<Overlap>, ModelError> {
    let parameters = model.parameters();
    if integer(parameters, "coadov")? != 1 {
        return Ok(None);
    }
    let oxide = channel.electrostatics.oxide_permittivity / real(parameters, "tox")?;
    let width = geometry.effective_width_m;
    let length = binned(values, "lover")?;
    let area = length * width;
    let nonlinear = integer(parameters, "coovlp")? >= 1 && length > 0.;
    let capacitance = |name| -> Result<f64, ModelError> {
        if model.explicitly_given(slot(name)?) {
            Ok(binned(values, name)? * width)
        } else {
            Ok(if nonlinear { 0. } else { oxide * area })
        }
    };
    let mode = if !nonlinear {
        GateOverlap::Linear
    } else if binned(values, "nover")? == 0. {
        GateOverlap::Undoped {
            slope: real(parameters, "ovslp")? / 100. * oxide * width,
            magnitude: real(parameters, "ovmag")?,
            area_coefficient: oxide * area,
        }
    } else {
        let [potential, coefficient] = channel.electrostatics.overlap;
        let vt = temperature.thermal_voltage_v;
        GateOverlap::Doped(DopedOverlap {
            area,
            oxide,
            coefficient,
            thermal_voltage: vt,
            log_carrier: -potential / vt,
            minimum: temperature.bandgap_ev - potential,
            flatband: binned(values, "vfbover")?,
            mode: match integer(parameters, "coqovsm")? {
                1 => OverlapMode::Iterative,
                x if x > 0 => OverlapMode::SmoothedApproximation,
                _ => OverlapMode::DepletionApproximation,
            },
        })
    };
    Ok(Some(Overlap {
        mode,
        diffusion: [capacitance("cgdo")?, capacitance("cgso")?],
        body: real(parameters, "cgbo")? * geometry.gate_length_m,
        fringe: channel.transport.fringing_capacitance_f,
    }))
}

pub(super) fn prepare_additional_charge(
    model: &PreparedHiSim2Model,
    values: &[Option<f64>],
    channel: &HiSim2ChannelPreparation,
    geometry: HiSim2Geometry,
    temperature: &HiSim2Temperature,
) -> Result<AdditionalCharge, ModelError> {
    let parameters = model.parameters();
    let overlap = prepare_overlap(model, values, channel, geometry, temperature)?;
    let lateral = if integer(parameters, "coqy")? == 1 {
        let distance = real(parameters, "xqy")?;
        let coefficient = if distance == 0. {
            0.
        } else {
            1.3 * SILICON_PERMITTIVITY
                * geometry.effective_width_m
                * channel.electrostatics.depletion_width[0]
                / distance.max(LATERAL_MINIMUM_LENGTH)
        };
        Some(Lateral {
            coefficient,
            body_coefficient: channel.transport.lateral_charge,
            partition: real(parameters, "qyrat")?,
            clm: binned(values, "clm1")?,
            thermal_voltage: temperature.thermal_voltage_v,
        })
    } else {
        None
    };
    Ok(AdditionalCharge { overlap, lateral })
}
