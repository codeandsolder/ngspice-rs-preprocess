//! Bias-dependent oxide and symmetry electrostatics for `HiSIM2`.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2Electrostatics, HiSim2SymmetryAddition, HiSim2Temperature, instance::positive, real,
    temperature::binned,
};
use crate::{BoundParameters, ModelError, MosPolarity, differential::Jet};

const QME_SMOOTHING: f64 = 1e-4;
const QME_DENOMINATOR_FLOOR: f64 = 1e-50;
const QME_RELATIVE_CUTOFF: f64 = 1e-12;
const SYMMETRY_RADICAND_SMOOTHING: f64 = 1e-3;
const SYMMETRY_DRAIN_FLOOR: f64 = 0.1;
const SYMMETRY_DRAIN_SMOOTHING: f64 = 0.05;

/// Scalar value and derivatives with respect to normalized internal VBS, VDS, VGS.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2BiasDifferential {
    /// Physical value in the units of the containing field.
    pub value: f64,
    /// Partial derivatives in body, drain, gate order.
    pub gradient: [f64; 3],
}

impl From<Jet> for HiSim2BiasDifferential {
    fn from(value: Jet) -> Self {
        Self {
            value: value.value,
            gradient: value.gradient,
        }
    }
}

pub(super) const fn jet(field: HiSim2BiasDifferential) -> Jet {
    Jet {
        value: field.value,
        gradient: field.gradient,
    }
}

/// Select a local voltage Jacobian or an independent symmetry-voltage direction.
/// The latter reuses the same constitutive equations at fixed physical voltages.
#[derive(Clone, Copy)]
pub(super) enum BiasSeed {
    Voltage,
    Symmetry,
}

impl BiasSeed {
    pub(super) fn coordinate(self, value: f64, index: usize) -> Jet {
        match self {
            Self::Voltage => Jet::coordinate(value, index),
            Self::Symmetry => Jet::constant(value),
        }
    }

    pub(super) fn coordinates(self, bias: [f64; 3]) -> [Jet; 3] {
        std::array::from_fn(|i| self.coordinate(bias[i], i))
    }

    pub(super) fn shift(self, symmetry: HiSim2SymmetryAddition) -> Jet {
        match self {
            Self::Voltage => Jet {
                value: symmetry.voltage,
                gradient: [symmetry.body_slope, symmetry.drain_slope, 0.],
            },
            Self::Symmetry => Jet::coordinate(symmetry.voltage, 0),
        }
    }
}

/// Bias-dependent oxide and surface-potential coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2GatePoint {
    /// Saturation drain voltage used by the source symmetry weighting.
    pub symmetry_saturation_v: HiSim2BiasDifferential,
    /// Drain-dependent symmetry modification factor.
    pub symmetry_weight: HiSim2BiasDifferential,
    /// Whether the quantum correction is active at this bias.
    pub quantum_active: bool,
    /// Effective oxide thickness in meters.
    pub oxide_thickness_m: HiSim2BiasDifferential,
    /// Effective oxide capacitance per area in farads per square meter.
    pub oxide_capacitance_f_m2: HiSim2BiasDifferential,
    /// Inverse oxide capacitance per area.
    pub inverse_oxide_capacitance: HiSim2BiasDifferential,
    /// Poisson equation voltage coefficient, CNST0/COX.
    pub poisson_scale_v: HiSim2BiasDifferential,
    /// Square of the Poisson voltage coefficient.
    pub poisson_scale_squared: HiSim2BiasDifferential,
    /// Approximate lower surface potential used by the native evaluator.
    pub minimum_surface_potential_v: HiSim2BiasDifferential,
    /// Quantum-effect reference threshold.
    pub quantum_threshold_v: f64,
}

/// Frozen gate-electrostatics coefficients, independent of trial voltages.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2GateElectrostatics {
    nominal_thickness_m: f64,
    permittivity: f64,
    bulk_charge: f64,
    symmetry_charge_scale: f64,
    actual_bulk_potential: f64,
    flatband: f64,
    thermal_voltage: f64,
    negative_gate_limit: f64,
    quantum_threshold: f64,
    quantum: Option<Quantum>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Quantum {
    coefficients: [f64; 3],
    reciprocal_limit: f64,
}

pub(super) fn smooth_zero<const N: usize>(value: Jet<f64, N>, delta: f64) -> Jet<f64, N> {
    let root = value.value.hypot(2. * delta);
    // Rationalize the negative branch to avoid loss of the small positive
    // charge/voltage which is subsequently inverted by the source laws.
    let result = if value.value < 0. {
        2. * delta * delta / (root - value.value)
    } else {
        value.value.midpoint(root)
    };
    Jet {
        value: result,
        gradient: value.gradient.map(|d| d * result / root),
    }
}

fn smooth_lower(value: Jet, bound: f64, delta: f64) -> Jet {
    smooth_zero(value - bound - delta, (bound * delta).abs().sqrt()) + bound
}

pub(super) fn smooth_upper<const N: usize>(
    value: Jet<f64, N>,
    bound: f64,
    delta: f64,
) -> Jet<f64, N> {
    let complement = smooth_zero(-value + bound - delta, (bound * delta).abs().sqrt());
    -complement + bound
}

/// Source's polynomial unit upper bound, evaluated without cancellation at
/// zero drain bias and without fourth-power overflow at extreme drain bias.
fn symmetry_limit(value: Jet) -> Jet {
    let x = value.value;
    let (reciprocal, log_slope, _) = super::bias::declining_polynomial(x);
    let limited = if x <= 1. {
        x * x.mul_add(x.mul_add(x + 1., 1.), 1.) * reciprocal
    } else {
        1. - reciprocal
    };
    Jet {
        value: limited,
        gradient: value.gradient.map(|d| d * reciprocal * log_slope),
    }
}

impl HiSim2GateElectrostatics {
    fn symmetry(self, body: Jet, drain: Jet, gate: Jet) -> [Jet; 2] {
        let overdrive = gate - self.flatband;
        let radicand =
            (overdrive - self.thermal_voltage - body) * (2. / self.symmetry_charge_scale) + 1.;
        let root = smooth_zero(radicand, SYMMETRY_RADICAND_SMOOTHING).sqrt();
        let saturation =
            overdrive + (-root + 1.) * self.symmetry_charge_scale - self.actual_bulk_potential;
        let saturation = smooth_lower(saturation, SYMMETRY_DRAIN_FLOOR, SYMMETRY_DRAIN_SMOOTHING);
        let limited = symmetry_limit(drain / saturation);
        [saturation, limited * limited]
    }

    fn oxide(self, body: Jet, gate: Jet) -> (Jet, bool) {
        let Some(quantum) = self.quantum else {
            return (Jet::constant(self.nominal_thickness_m), false);
        };
        let [first, second, third] = quantum.coefficients;
        let argument = gate - body - self.quantum_threshold + second;
        let denominator = smooth_zero(argument, QME_SMOOTHING) + QME_DENOMINATOR_FLOOR;
        let reciprocal = Jet::constant(1.) / denominator;
        let correction =
            smooth_upper(reciprocal, quantum.reciprocal_limit, QME_SMOOTHING) * first + third;
        if correction.value < self.nominal_thickness_m * QME_RELATIVE_CUTOFF {
            (Jet::constant(self.nominal_thickness_m), false)
        } else {
            (correction + self.nominal_thickness_m, true)
        }
    }

    /// Evaluate at normalized internal biases in VBS, VDS, VGS order.
    ///
    /// The caller performs orientation and polarity normalization, body-bias
    /// confinement, and any series-resistance iteration before this stage.
    ///
    /// # Errors
    /// Nonfinite input, negative drain bias, or nonfinite constitutive output.
    pub fn evaluate(self, bias: [f64; 3]) -> Result<HiSim2GatePoint, ModelError> {
        self.evaluate_seeded(bias, BiasSeed::Voltage)
    }

    pub(super) fn evaluate_seeded(
        self,
        bias: [f64; 3],
        seed: BiasSeed,
    ) -> Result<HiSim2GatePoint, ModelError> {
        if bias[1] < 0. || !bias.into_iter().all(f64::is_finite) {
            return Err(ModelError::InvalidPhysicalParameter(
                "gate electrostatic bias",
            ));
        }
        let [body, drain, gate] = seed.coordinates(bias);
        let [saturation, weight] = self.symmetry(body, drain, gate);
        let (thickness, active) = self.oxide(body, gate);
        let inverse = thickness / self.permittivity;
        let capacitance = Jet::constant(self.permittivity) / thickness;
        let scale = inverse * self.bulk_charge;
        let squared = scale * scale;
        let minimum =
            (Jet::constant(self.negative_gate_limit) / scale).ln() * (2. * self.thermal_voltage);
        if ![
            saturation,
            weight,
            thickness,
            inverse,
            capacitance,
            scale,
            squared,
            minimum,
        ]
        .into_iter()
        .all(Jet::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("gate electrostatics"));
        }
        Ok(HiSim2GatePoint {
            symmetry_saturation_v: saturation.into(),
            symmetry_weight: weight.into(),
            quantum_active: active,
            oxide_thickness_m: thickness.into(),
            oxide_capacitance_f_m2: capacitance.into(),
            inverse_oxide_capacitance: inverse.into(),
            poisson_scale_v: scale.into(),
            poisson_scale_squared: squared.into(),
            minimum_surface_potential_v: minimum.into(),
            quantum_threshold_v: self.quantum_threshold,
        })
    }
}

pub(super) fn prepare_gate_electrostatics(
    model: &BoundParameters,
    values: &[Option<f64>],
    electrostatics: &HiSim2Electrostatics,
    temperature: &HiSim2Temperature,
    polarity: MosPolarity,
) -> Result<HiSim2GateElectrostatics, ModelError> {
    let nominal_thickness_m = positive(real(model, "tox")?, "oxide thickness")?;
    let permittivity = positive(electrostatics.oxide_permittivity, "oxide permittivity")?;
    let inverse = nominal_thickness_m / permittivity;
    let flatband = binned(values, "vfbc")?;
    let reference = electrostatics.bulk_potentials_v[1];
    let charge = electrostatics.charge_density[1];
    let quantum_threshold = (2. * charge * reference)
        .sqrt()
        .mul_add(inverse, reference + flatband);
    let coefficients = [
        real(model, "qme1")?,
        real(model, "qme2")?,
        real(model, "qme3")?,
    ];
    let quantum = if (coefficients[0] == 0. && coefficients[2] == 0.) || coefficients[1] == 0. {
        None
    } else {
        let limit =
            (2. * quantum_threshold.abs()).max(flatband - quantum_threshold + coefficients[1]);
        Some(Quantum {
            coefficients,
            reciprocal_limit: positive(limit, "quantum reciprocal limit")?.recip(),
        })
    };
    let gate_minimum = real(model, "vgsmin")?;
    let negative_gate_limit = positive(
        match polarity {
            MosPolarity::Nmos => -gate_minimum,
            MosPolarity::Pmos => gate_minimum,
        },
        "normalized negative gate limit",
    )?;
    Ok(HiSim2GateElectrostatics {
        nominal_thickness_m,
        permittivity,
        bulk_charge: electrostatics.bulk_charge[0],
        symmetry_charge_scale: positive(charge * inverse * inverse, "symmetry charge scale")?,
        actual_bulk_potential: electrostatics.bulk_potentials_v[0],
        flatband,
        thermal_voltage: temperature.thermal_voltage_v,
        negative_gate_limit,
        quantum_threshold,
        quantum,
    })
}

pub(super) fn compose<const N: usize, const M: usize>(
    value: f64,
    partials: [f64; N],
    inputs: [Jet<f64, M>; N],
) -> Jet<f64, M> {
    Jet {
        value,
        gradient: std::array::from_fn(|i| {
            partials
                .into_iter()
                .zip(inputs)
                .fold(0., |sum, (partial, input)| {
                    partial.mul_add(input.gradient[i], sum)
                })
        }),
    }
}
