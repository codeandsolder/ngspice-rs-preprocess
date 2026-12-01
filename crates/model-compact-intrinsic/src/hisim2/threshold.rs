//! Short-channel, pocket and narrow-width threshold laws for `HiSIM2`.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2ChannelPreparation, HiSim2Geometry,
    channel::SILICON_PERMITTIVITY,
    electrostatic::{smooth_upper, smooth_zero},
    instance::positive,
    integer, real,
    temperature::{ELECTRON_CHARGE, binned},
};
use crate::{BoundParameters, ModelError, differential::Jet};

type D = Jet<f64, 5>;

const BODY_BOUND: f64 = 0.95;
const POCKET_BOUND: f64 = 0.93;
const THRESHOLD_SMOOTHING: f64 = 1e-3;
const RECIPROCAL_SMOOTHING: f64 = 1e-2;
const RECIPROCAL_ROOT_LIMIT: f64 = 0.01;
const SOURCE_FLOOR: f64 = 1e-50;

/// Independent threshold-law coordinates; all voltages are polarity normalized.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ThresholdInput {
    /// Symmetry-shifted body voltage.
    pub shifted_body_v: f64,
    /// Symmetry-shifted drain voltage.
    pub shifted_drain_v: f64,
    /// Inverse corrected oxide capacitance per area.
    pub inverse_oxide_capacitance: f64,
    /// Quantum-dependent accumulation limit.
    pub minimum_surface_v: f64,
    /// Trial reciprocal surface potential (unused without CORECIP).
    pub reciprocal_surface_v: f64,
}

impl HiSim2ThresholdInput {
    const fn coordinates(self) -> [f64; 5] {
        [
            self.shifted_body_v,
            self.shifted_drain_v,
            self.inverse_oxide_capacitance,
            self.minimum_surface_v,
            self.reciprocal_surface_v,
        ]
    }
}

/// A threshold component and its independent-coordinate partial derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ThresholdDifferential {
    /// Voltage in volts.
    pub value: f64,
    /// Partials in shifted body, shifted drain, inverse oxide, minimum
    /// surface potential and reciprocal surface potential order.
    pub partials: [f64; 5],
}

impl From<D> for HiSim2ThresholdDifferential {
    fn from(value: D) -> Self {
        Self {
            value: value.value,
            partials: value.gradient,
        }
    }
}

/// Evaluated threshold corrections and operating-point threshold.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ThresholdPoint {
    /// Drain-induced short-channel correction.
    pub short_channel: HiSim2ThresholdDifferential,
    /// Pocket-induced short-channel correction.
    pub pocket: HiSim2ThresholdDifferential,
    /// Narrow-channel correction.
    pub narrow_width: HiSim2ThresholdDifferential,
    /// Total threshold reduction including the prepared width/length offset.
    pub reduction: HiSim2ThresholdDifferential,
    /// Reported operating-point threshold.
    pub threshold: HiSim2ThresholdDifferential,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Pocket {
    length: f64,
    scale: f64,
    coefficients: [f64; 3],
    background_charge: f64,
    background_potential: f64,
    overlap: f64,
    body_correction: [f64; 2],
    drain_offset: f64,
    drain_coefficient: f64,
}

/// Frozen threshold electrostatics of an occurrence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2Threshold {
    bulk: f64,
    reference_bulk: f64,
    twice_charge: f64,
    flatband: f64,
    nominal_oxide_inverse: f64,
    short_scale: f64,
    short_coefficients: [f64; 4],
    width_capacitance: f64,
    width_offset: f64,
    geometry_offset: f64,
    pocket: Option<Pocket>,
    depletion_eta: Option<f64>,
    reciprocal: bool,
}

fn reciprocal_root(value: D) -> D {
    if value.value > RECIPROCAL_ROOT_LIMIT {
        value.sqrt()
    } else {
        let root = RECIPROCAL_ROOT_LIMIT.sqrt();
        (value - RECIPROCAL_ROOT_LIMIT) / (2. * root) + root
    }
}

impl Pocket {
    fn drain_shift(self, drain: D, enhancement: bool) -> D {
        if self.drain_coefficient == 0. {
            return D::constant(0.);
        }
        let voltage = drain + self.drain_offset;
        let floor = if enhancement { SOURCE_FLOOR } else { 0. };
        D::constant(self.drain_coefficient) / (voltage * voltage + floor)
    }

    fn evaluate(
        self,
        threshold: HiSim2Threshold,
        coordinates: [D; 5],
        potential: D,
        charge: D,
        quantum_active: bool,
    ) -> D {
        let [body, drain, inverse, _, surface] = coordinates;
        let [first, second, third] = self.coefficients;
        if threshold.reciprocal {
            // In the native evaluator codqb is permanently zero in this branch.
            let difference =
                inverse * (threshold.twice_charge.sqrt() - self.background_charge) + self.overlap;
            let surface_offset = surface - body;
            let smooth = smooth_zero(surface_offset, RECIPROCAL_SMOOTHING)
                + if quantum_active { 0. } else { SOURCE_FLOOR };
            difference
                * inverse
                * self.scale
                * smooth.sqrt()
                * (surface_offset * (third / self.length) + drain * second + first)
                - self.drain_shift(drain, true)
        } else {
            let [bs1, bs2] = self.body_correction;
            let denominator = smooth_zero(-body + bs2 + SOURCE_FLOOR, THRESHOLD_SMOOTHING.sqrt());
            let corrected_body = smooth_upper(
                body + D::constant(bs1) / denominator,
                POCKET_BOUND * threshold.reference_bulk,
                THRESHOLD_SMOOTHING,
            );
            let corrected_charge =
                ((-corrected_body + threshold.reference_bulk) * threshold.twice_charge).sqrt();
            let pocket_threshold = charge * inverse + threshold.reference_bulk + self.overlap;
            let background_threshold =
                ((-body + self.background_potential).sqrt() * self.background_charge) * inverse
                    + self.background_potential;
            (pocket_threshold - background_threshold)
                * inverse
                * self.scale
                * potential.sqrt()
                * (potential * (third / self.length) + drain * second + first)
                + (charge - corrected_charge) * inverse
                - self.drain_shift(drain, threshold.depletion_eta.is_none())
        }
    }
}

impl HiSim2Threshold {
    pub(super) const fn flatband(self) -> f64 {
        self.flatband
    }

    /// Whether a coupled reciprocal surface-potential solve is required.
    #[must_use = "reciprocity determines the electrostatic solve"]
    pub const fn reciprocal(self) -> bool {
        self.reciprocal
    }

    /// Evaluate the source threshold corrections at independent coordinates.
    ///
    /// The caller composes these partials with bias and reciprocal-state
    /// derivatives. Unlike the native handwritten Jacobian, the returned
    /// partials differentiate all voltage dependencies of the actual law.
    ///
    /// # Errors
    /// Nonfinite input/output, nonpositive inverse capacitance or singular geometry.
    pub fn evaluate(
        self,
        input: HiSim2ThresholdInput,
        quantum_active: bool,
    ) -> Result<HiSim2ThresholdPoint, ModelError> {
        if !input.coordinates().into_iter().all(f64::is_finite)
            || input.inverse_oxide_capacitance <= 0.
        {
            return Err(ModelError::InvalidPhysicalParameter("threshold input"));
        }
        let [body, drain, inverse, minimum, surface] =
            std::array::from_fn(|i| D::coordinate(input.coordinates()[i], i));
        let body_bound = BODY_BOUND * self.reference_bulk;
        let confined = smooth_upper(body, body_bound, THRESHOLD_SMOOTHING);
        let potential = -confined + self.reference_bulk + drain * self.depletion_eta.unwrap_or(0.);
        let charge = if self.reciprocal {
            D::constant(self.twice_charge.sqrt())
        } else {
            ((-body + self.reference_bulk) * self.twice_charge).sqrt()
        };
        let [sc1, sc2, sc3, sc4] = self.short_coefficients;
        let short = if self.reciprocal {
            let offset = surface - body;
            let factor = offset * sc3 + drain * sc2 + drain * offset * sc4 + sc1;
            inverse * self.short_scale * factor * reciprocal_root(offset + minimum)
        } else {
            let factor = potential * sc3 + drain * sc2 + drain * potential * sc4 + sc1;
            inverse * self.short_scale * factor * potential.sqrt()
        };
        let pocket = self.pocket.map_or_else(
            || D::constant(0.),
            |p| {
                p.evaluate(
                    self,
                    [body, drain, inverse, minimum, surface],
                    potential,
                    charge,
                    quantum_active,
                )
            },
        );
        // Algebraically identical to invCox - 1/(Cox + WFC/Weff), but
        // avoids subtracting two nearly equal inverses for small WFC.
        let width_ratio = inverse * self.width_capacitance;
        let width = charge * inverse * width_ratio / (width_ratio + 1.) + self.width_offset;
        let reduction = short + pocket + width + self.geometry_offset;
        let report_charge = if self.depletion_eta.is_some() {
            ((-body + self.bulk) * self.twice_charge).sqrt()
        } else {
            D::constant((self.bulk * self.twice_charge).sqrt())
        };
        let threshold =
            report_charge * self.nominal_oxide_inverse + self.bulk + self.flatband - reduction;
        if ![short, pocket, width, reduction, threshold]
            .into_iter()
            .all(D::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("threshold output"));
        }
        Ok(HiSim2ThresholdPoint {
            short_channel: short.into(),
            pocket: pocket.into(),
            narrow_width: width.into(),
            reduction: reduction.into(),
            threshold: threshold.into(),
        })
    }
}

pub(super) fn prepare_threshold(
    model: &BoundParameters,
    values: &[Option<f64>],
    channel: &HiSim2ChannelPreparation,
    geometry: HiSim2Geometry,
) -> Result<HiSim2Threshold, ModelError> {
    let electro = channel.electrostatics;
    let [bulk, reference_bulk, background_potential] = electro.bulk_potentials_v;
    let length = geometry.gate_length_m;
    let built_in = real(model, "vbi")? - reference_bulk;
    let length_offset = length - real(model, "parl2")?;
    let scale = 2. * SILICON_PERMITTIVITY * built_in;
    let pocket_length = real(model, "lp")?;
    let pocket = if pocket_length == 0. {
        None
    } else {
        Some(Pocket {
            length: pocket_length,
            scale: scale * electro.depletion_width[1] / pocket_length.powi(2),
            coefficients: [
                binned(values, "scp1")?,
                binned(values, "scp2")?,
                binned(values, "scp3")?,
            ],
            background_charge: (2.
                * ELECTRON_CHARGE
                * channel.doping.channel_m3
                * SILICON_PERMITTIVITY)
                .sqrt(),
            background_potential,
            overlap: electro.pocket_overlap_v,
            body_correction: [real(model, "bs1")?, real(model, "bs2")?],
            drain_offset: real(model, "scp21")?,
            drain_coefficient: real(model, "scp22")?,
        })
    };
    let depletion_eta = if channel.depletion_mode.is_some() {
        Some(real(model, "depeta")?)
    } else {
        None
    };
    let sc2 = binned(values, "sc2")?;
    let sc4 = if depletion_eta.is_some() {
        sc2 * real(model, "sc4")?
    } else {
        binned(values, "sc4")?
    };
    Ok(HiSim2Threshold {
        bulk,
        reference_bulk,
        twice_charge: 2. * electro.charge_density[1],
        flatband: binned(values, "vfbc")?,
        nominal_oxide_inverse: real(model, "tox")?
            / positive(electro.oxide_permittivity, "oxide permittivity")?,
        short_scale: scale * electro.depletion_width[0]
            / positive(length_offset.powi(2), "short channel length")?,
        short_coefficients: [
            binned(values, "sc1")?,
            sc2,
            channel.transport.effective_sc3 / length,
            sc4,
        ],
        width_capacitance: binned(values, "wfc")? / geometry.effective_width_per_finger_m,
        width_offset: binned(values, "wvth0")? / (geometry.gate_width_per_finger_m * 1e6),
        geometry_offset: channel.transport.short_channel_threshold_v,
        pocket,
        depletion_eta,
        reciprocal: integer(model, "corecip")? != 0 && depletion_eta.is_none(),
    })
}
