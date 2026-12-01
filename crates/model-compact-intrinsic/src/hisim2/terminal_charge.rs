//! Intrinsic enhancement-channel quasi-static terminal charge integration.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2BiasDifferential, HiSim2ChannelSolution, HiSim2Geometry,
    channel_charge::charge_coordinates,
    electrostatic::{BiasSeed, compose},
};
use crate::differential::Jet;

/// Signed charge in normalized terminal coordinates, before polarity and
/// multiplicity transformation. Derivatives refer to confined external
/// biases, including the implicit series-resistance map.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2IntrinsicChargePoint {
    /// Bulk charge in coulombs.
    pub bulk: HiSim2BiasDifferential,
    /// Total inversion charge in coulombs.
    pub inversion: HiSim2BiasDifferential,
    /// Normalized drain charge in coulombs.
    pub drain: HiSim2BiasDifferential,
    /// Normalized source charge in coulombs.
    pub source: HiSim2BiasDifferential,
    /// Gate charge in coulombs.
    pub gate: HiSim2BiasDifferential,
}

pub(super) fn integrate(
    geometry: HiSim2Geometry,
    solution: &HiSim2ChannelSolution,
) -> HiSim2IntrinsicChargePoint {
    let local = integrate_intrinsic(
        geometry,
        solution.internal_bias[0].value,
        &solution.intrinsic,
        BiasSeed::Voltage,
    );
    let external = |field| solution.external_differential(field);
    HiSim2IntrinsicChargePoint {
        bulk: external(local.bulk),
        inversion: external(local.inversion),
        drain: external(local.drain),
        source: external(local.source),
        gate: external(local.gate),
    }
}

pub(super) fn integrate_intrinsic(
    geometry: HiSim2Geometry,
    body: f64,
    point: &super::HiSim2IntrinsicChannelPoint,
    seed: BiasSeed,
) -> HiSim2IntrinsicChargePoint {
    let coordinates = charge_coordinates(body, &point.electrostatics, seed);
    let density = |field: super::HiSim2CoordinateDifferential<5>| -> Jet<f64, 3> {
        compose(field.value, field.partials, coordinates)
    };
    // Native integrated charge uses the metallurgical length, not Lch.
    let area = -geometry.effective_width_m * geometry.effective_length_m;
    let bulk = density(point.charge.bulk) * area;
    let inversion = density(point.charge.inversion) * area;
    let drain = inversion * density(point.charge.drain_fraction);
    HiSim2IntrinsicChargePoint {
        bulk: bulk.into(),
        inversion: inversion.into(),
        drain: drain.into(),
        source: (inversion - drain).into(),
        gate: (-bulk - inversion).into(),
    }
}
