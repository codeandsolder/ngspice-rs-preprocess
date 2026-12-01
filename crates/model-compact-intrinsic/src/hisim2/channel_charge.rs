//! Enhancement-mode channel charge and drift-diffusion integrals for `HiSIM2`.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2Electrostatics, HiSim2SurfaceZone, HiSim2Temperature,
    poisson::{POLYNOMIAL_LIMIT, WEAK_ZONE_LIMIT, bulk_component, charge_components},
};
use crate::{ModelError, differential::Jet};

type D = Jet<f64, 5>;
const CHARGE_FLOOR: f64 = 10. * f64::EPSILON;

/// Independent coordinates of the channel charge law.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ChannelChargeInput {
    /// Normalized internal body-to-source voltage.
    pub body_v: f64,
    /// Corrected effective gate voltage.
    pub effective_gate_v: f64,
    /// Oxide capacitance per area.
    pub oxide_capacitance: f64,
    /// Source-side surface potential.
    pub source_v: f64,
    /// Nonnegative drain-side minus source-side surface potential.
    pub difference_v: f64,
}

impl HiSim2ChannelChargeInput {
    const fn coordinates(self) -> [f64; 5] {
        [
            self.body_v,
            self.effective_gate_v,
            self.oxide_capacitance,
            self.source_v,
            self.difference_v,
        ]
    }
}

/// A channel charge or transport integral with its five independent partials.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ChargeDifferential {
    /// Physical value in the units of the containing field.
    pub value: f64,
    /// Partials in body, gate, oxide capacitance, source potential, difference order.
    pub partials: [f64; 5],
}

impl From<D> for HiSim2ChargeDifferential {
    fn from(value: D) -> Self {
        Self {
            value: value.value,
            partials: value.gradient,
        }
    }
}

/// Intrinsic channel charge densities and drift-diffusion integrals before
/// mobility, channel-length modulation, overlap and terminal assembly.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ChannelChargePoint {
    /// Source-side depletion charge density.
    pub source_bulk: HiSim2ChargeDifferential,
    /// Source-side inversion charge density.
    pub source_inversion: HiSim2ChargeDifferential,
    /// Channel-averaged bulk charge density, signed in accumulation.
    pub bulk: HiSim2ChargeDifferential,
    /// Channel-averaged inversion charge density.
    pub inversion: HiSim2ChargeDifferential,
    /// Drain fraction of the inversion charge.
    pub drain_fraction: HiSim2ChargeDifferential,
    /// Native Fdd integral divided by the surface-potential difference.
    pub current_density_factor: HiSim2ChargeDifferential,
    /// Native Idd drift-diffusion integral, before mobility and geometry.
    pub drift_diffusion: HiSim2ChargeDifferential,
    /// Quintic interpolation between weak and strong inversion.
    pub transition_weight: HiSim2ChargeDifferential,
    /// Source electrostatic region.
    pub zone: HiSim2SurfaceZone,
}

/// Frozen enhancement-mode channel charge coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ChannelCharge {
    thermal_voltage: f64,
    bulk_coefficient: f64,
    log_carrier_ratio: f64,
}

#[derive(Clone, Copy)]
struct BulkMoments {
    square: D,
    root: D,
    cube: D,
}

fn bulk_moments(chi: D, bulk: D) -> BulkMoments {
    if chi.value < POLYNOMIAL_LIMIT {
        BulkMoments {
            square: bulk * bulk + CHARGE_FLOOR,
            root: bulk + CHARGE_FLOOR,
            cube: bulk * bulk * bulk + CHARGE_FLOOR,
        }
    } else {
        BulkMoments {
            square: chi - 1.,
            root: bulk,
            cube: (chi - 1.) * bulk,
        }
    }
}

fn charge_jets(chi: D, log_carrier: D) -> (D, D) {
    let c = charge_components(chi.value, log_carrier.value);
    let bulk = D {
        value: c.bulk,
        gradient: chi.gradient.map(|d| d * c.bulk_slope),
    };
    let inversion = D {
        value: c.inversion,
        gradient: std::array::from_fn(|i| {
            c.inversion_slope
                .mul_add(chi.gradient[i], 0.5 * c.inversion * log_carrier.gradient[i])
        }),
    };
    (bulk, inversion)
}

fn charge_hypot(bulk: D, inversion: D) -> D {
    let root = bulk.value.hypot(inversion.value);
    if root == 0. {
        return D::constant(0.);
    }
    D {
        value: root,
        gradient: std::array::from_fn(|i| {
            (bulk.value / root).mul_add(
                bulk.gradient[i],
                inversion.value / root * inversion.gradient[i],
            )
        }),
    }
}

fn eighth_root_plus_one(x: D) -> [D; 4] {
    let square = x * x;
    let fourth = square * square;
    let eighth = fourth * fourth;
    let root4 = (eighth + 1.).sqrt();
    let root2 = root4.sqrt();
    [root2.sqrt(), root2, root4, eighth]
}

fn alpha(overdrive: D, channel_drop: D) -> D {
    // Native eighth-order ceiling of channel_drop / overdrive. Form its
    // complement by rationalizing each square root in the saturated branch:
    // u^8 - 1 = (u-1)(u+1)(u²+1)(u⁴+1).
    if channel_drop.value > overdrive.value {
        let [root, root2, root4, eighth] = eighth_root_plus_one(overdrive / channel_drop);
        eighth / (root * (root + 1.) * (root2 + 1.) * (root4 + 1.))
    } else if overdrive.value == 0. {
        D::constant(1.)
    } else {
        let ratio = channel_drop / overdrive;
        let [root, ..] = eighth_root_plus_one(ratio);
        -ratio / root + 1.
    }
}

#[derive(Clone, Copy)]
struct IntegralState {
    gate: D,
    capacitance: D,
    source: D,
    difference: D,
    chi: D,
    source_moments: BulkMoments,
    source_bulk: D,
    source_inversion: D,
    zone: HiSim2SurfaceZone,
}

impl HiSim2ChannelCharge {
    fn state(self, input: HiSim2ChannelChargeInput) -> IntegralState {
        let [body, gate, capacitance, source, difference] =
            std::array::from_fn(|i| D::coordinate(input.coordinates()[i], i));
        let chi = (source - body) / self.thermal_voltage;
        let log_carrier = body / self.thermal_voltage + self.log_carrier_ratio;
        let (bulk, inversion) = charge_jets(chi, log_carrier);
        let source_moments = bulk_moments(chi, bulk);
        let source_bulk = source_moments.root * self.bulk_coefficient;
        let root = charge_hypot(bulk, inversion);
        let source_inversion =
            inversion * (inversion / (root + source_moments.root)) * self.bulk_coefficient;
        let zone = if chi.value < WEAK_ZONE_LIMIT {
            HiSim2SurfaceZone::Depletion
        } else if chi.value < POLYNOMIAL_LIMIT {
            HiSim2SurfaceZone::Transition
        } else {
            HiSim2SurfaceZone::Inversion
        };
        IntegralState {
            gate,
            capacitance,
            source,
            difference,
            chi,
            source_moments,
            source_bulk,
            source_inversion,
            zone,
        }
    }

    fn conducting(self, state: &IntegralState) -> [D; 6] {
        let vt = self.thermal_voltage;
        let coefficient = self.bulk_coefficient;
        let moments = state.source_moments;
        let eta = state.difference / (moments.square * vt);
        let root = (eta + 1.).sqrt();
        let reciprocal = D::constant(1.) / (root + 1.);
        // Cancel the common polynomial factors of the source's moment ratios:
        // (root^4+root^2+1)/(root^3+1) = root+1/(root+1).
        let f00 = reciprocal / moments.root;
        let f10 = moments.root * (root + reciprocal) * (2. / 3.);
        let f30 = moments.cube * (root * (root * root + 1.) + reciprocal) * (4. * vt / 15.);
        let fdd = (state.capacitance * (state.gate - state.source - state.difference * 0.5 + vt)
            + (f00 - f10) * coefficient)
            / vt;
        let idd = state.difference * fdd;
        if state.zone == HiSim2SurfaceZone::Depletion {
            return [
                state.source_bulk,
                state.source_inversion,
                D::constant(0.5),
                fdd,
                idd,
                D::constant(0.),
            ];
        }
        let drain_chi = state.chi + state.difference / vt;
        let (bulk, slope) = bulk_component(drain_chi.value);
        let drain_bulk = D {
            value: bulk,
            gradient: drain_chi.gradient.map(|d| d * slope),
        };
        let drain_moments = bulk_moments(drain_chi, drain_bulk);
        let f11 = state.source * f10 + drain_moments.cube * (2. * vt / 3.) - f30;
        let qbnm = ((state.gate + vt) * f10 - f11) * state.capacitance
            + (-moments.square - state.difference / (2. * vt) + 0.5) * coefficient;
        let bulk = qbnm * coefficient / (fdd * vt);
        // F10 - Xi0p12 = Xi0p12 * eta*(2*root+1)/(3*(root+1)^2).
        let delta = moments.root * eta * (root * 2. + 1.) * reciprocal * reciprocal / 3.;
        let channel_drop =
            state.difference + delta * (D::constant(2. * coefficient) / state.capacitance);
        let partition = alpha(state.source_inversion / state.capacitance, channel_drop);
        let numerator = partition * (partition + 1.) + 1.;
        let denominator = partition + 1.;
        let inversion = state.source_inversion * (numerator * (2. / 3.) / denominator);
        // Algebraically identical native partition, expressed around its
        // exact symmetric limit rather than subtracting 0.1 from 0.6.
        let fraction = ((partition - 1.) * (partition * (partition + 3.) + 1.) * 0.1
            / (denominator * numerator)
            + 0.5)
            .min(0.5);
        if state.zone == HiSim2SurfaceZone::Transition {
            let transition = (state.chi - WEAK_ZONE_LIMIT) / (POLYNOMIAL_LIMIT - WEAK_ZONE_LIMIT);
            let weight =
                transition * transition * transition * (transition * (transition * 6. - 15.) + 10.);
            let complement = -weight + 1.;
            [
                (bulk * weight + state.source_bulk * complement).max(0.),
                (inversion * weight + state.source_inversion * complement).max(0.),
                fraction * weight + complement * 0.5,
                fdd,
                idd,
                weight,
            ]
        } else {
            [bulk, inversion, fraction, fdd, idd, D::constant(1.)]
        }
    }

    /// Evaluate intrinsic charge densities and drift-diffusion integrals.
    ///
    /// The caller supplies the converged enhancement-mode surface potentials.
    /// No source bypass, mobility or parasitic charge is applied here.
    ///
    /// # Errors
    /// Invalid physical coordinates or nonfinite constitutive output.
    pub fn evaluate(
        self,
        input: HiSim2ChannelChargeInput,
    ) -> Result<HiSim2ChannelChargePoint, ModelError> {
        if !input.coordinates().into_iter().all(f64::is_finite)
            || input.oxide_capacitance <= 0.
            || input.difference_v < 0.
        {
            return Err(ModelError::InvalidPhysicalParameter("channel charge input"));
        }
        let (source_bulk, source_inversion, values, zone) = if input.effective_gate_v < input.body_v
        {
            let gate = D::coordinate(input.effective_gate_v, 1);
            let source = D::coordinate(input.source_v, 3);
            let cox = D::coordinate(input.oxide_capacitance, 2);
            let bulk = cox * (gate - source);
            let zero = D::constant(0.);
            (
                bulk,
                zero,
                [bulk, zero, D::constant(0.5), zero, zero, zero],
                HiSim2SurfaceZone::Accumulation,
            )
        } else {
            if input.source_v < input.body_v {
                return Err(ModelError::InvalidPhysicalParameter(
                    "channel charge surface potential",
                ));
            }
            let state = self.state(input);
            (
                state.source_bulk,
                state.source_inversion,
                self.conducting(&state),
                state.zone,
            )
        };
        let [bulk, inversion, fraction, fdd, idd, weight] = values;
        if ![
            source_bulk,
            source_inversion,
            bulk,
            inversion,
            fraction,
            fdd,
            idd,
            weight,
        ]
        .into_iter()
        .all(D::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "channel charge output",
            ));
        }
        Ok(HiSim2ChannelChargePoint {
            source_bulk: source_bulk.into(),
            source_inversion: source_inversion.into(),
            bulk: bulk.into(),
            inversion: inversion.into(),
            drain_fraction: fraction.into(),
            current_density_factor: fdd.into(),
            drift_diffusion: idd.into(),
            transition_weight: weight.into(),
            zone,
        })
    }
}

pub(super) fn prepare_charge(
    electrostatics: &HiSim2Electrostatics,
    temperature: &HiSim2Temperature,
) -> HiSim2ChannelCharge {
    HiSim2ChannelCharge {
        thermal_voltage: temperature.thermal_voltage_v,
        bulk_coefficient: electrostatics.bulk_charge[0],
        log_carrier_ratio: electrostatics.bulk_charge[1].ln(),
    }
}
