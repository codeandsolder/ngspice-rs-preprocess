//! Native BSIM4 v4.5.0, v4.6.4 and v4.7.0 physical junction preparation.
//!
//! The conduction equations follow b4v5/b4v6/b4v7temp.c and ld.c.
//! Prepared geometry excludes the gate edge from the ordinary sidewall.
//! Source defaults and selector resets, terminal selection, limiting,
//! gmin, multiplicity and circuit topology belong to the caller.

use super::{
    MosDepletionComponent, MosDepletionShape, MosDepletionTemperatureCoefficients,
    MosJunctionBandgap, MosJunctionPoint, finite, nonnegative, positive,
};
use crate::ModelError;

const KBOQ: f64 = 8.617_087e-5;
const EXP_THRESHOLD: f64 = 34.;
const MIN_EXP: f64 = 1.713_908_431e-15;
const MAX_EXP: f64 = 5.834_617_425e14;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Bsim4JunctionRevision {
    V450,
    V464,
    V470,
}

impl Bsim4JunctionRevision {
    const fn zero_geometry_saturation(self) -> f64 {
        match self {
            Self::V450 => 1e-14,
            Self::V464 | Self::V470 => 0.,
        }
    }
}

/// Physical diode selector. The limits are current thresholds, not
/// voltage clamps; the consuming solver retains ownership of trial limiting.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Bsim4DiodeLaw {
    /// DIOMOD=0: exponential conduction with exponential breakdown.
    ExponentialBreakdown {
        breakdown_voltage_v: f64,
        breakdown_coefficient: f64,
    },
    /// DIOMOD=1: forward tangent and no breakdown.
    ForwardLimited { forward_limit_a: f64 },
    /// DIOMOD=2: distinct forward and reverse continuations.
    BidirectionalLimited {
        breakdown_voltage_v: f64,
        breakdown_coefficient: f64,
        forward_limit_a: f64,
        reverse_limit_a: f64,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Tangent {
    voltage: f64,
    current: f64,
    slope: f64,
}

impl Tangent {
    fn value(self, voltage: f64) -> f64 {
        self.slope.mul_add(voltage - self.voltage, self.current)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Breakdown {
    voltage: f64,
    coefficient: f64,
    equilibrium: f64,
}

impl Breakdown {
    fn prepare(voltage: f64, coefficient: f64, thermal: f64) -> Result<Self, ModelError> {
        let voltage = nonnegative(voltage, "BSIM4 breakdown voltage")?;
        let coefficient = nonnegative(coefficient, "BSIM4 breakdown coefficient")?;
        let ratio = voltage / thermal;
        let equilibrium = coefficient
            * if ratio > EXP_THRESHOLD {
                MIN_EXP
            } else {
                (-ratio).exp()
            };
        Ok(Self {
            voltage,
            coefficient,
            equilibrium: nonnegative(equilibrium, "BSIM4 equilibrium breakdown factor")?,
        })
    }

    /// The reference exponential floor applies to mode 2 only during load.
    /// For a small bias in the same unclipped region use expm1 to avoid
    /// subtracting almost equal reverse current terms.
    fn difference(self, voltage: f64, thermal: f64, limited: bool) -> (f64, f64) {
        if self.coefficient == 0. {
            return (0., 0.);
        }
        let argument = voltage / thermal;
        let reverse = (self.voltage + voltage) / thermal;
        if limited && reverse > EXP_THRESHOLD {
            let clipped = self.coefficient * MIN_EXP;
            return (self.equilibrium - clipped, 0.);
        }
        let value = self.coefficient * (-reverse).exp();
        let difference = if argument.abs() < 0.5 && self.voltage / thermal <= EXP_THRESHOLD {
            -self.equilibrium * (-argument).exp_m1()
        } else {
            self.equilibrium - value
        };
        (difference, value / thermal)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum DiodeBranch {
    Exponential(Breakdown),
    Forward(Tangent),
    Bidirectional {
        breakdown: Breakdown,
        forward: Tangent,
        reverse: Tangent,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Diode {
    saturation: f64,
    thermal: f64,
    branch: DiodeBranch,
}

/// Solve z² + (1 + B0 - Ijth/Is) z - Ijth/Is = 0 for z = exp(V/Nvt)-1.
/// This is the native limiting-current inversion, rationalized as in the
/// solver's physical diode limit. The current is retained exactly at the
/// continuation point, not reconstructed by subtracting two rounded terms.
fn forward_tangent(saturation: f64, thermal: f64, limit: f64, b0: f64) -> Tangent {
    let ratio = limit / saturation;
    let log = if ratio.is_infinite() {
        let reciprocal = saturation / limit;
        let x = b0.mul_add(saturation, -limit) / limit + reciprocal;
        let root = x.hypot(2. * reciprocal.sqrt());
        let scaled = if x >= 0. {
            reciprocal / root.midpoint(x)
        } else {
            root.midpoint(-x)
        };
        limit.ln() - saturation.ln() + scaled.ln()
    } else if b0 == 0. {
        ratio.ln_1p()
    } else {
        let x = 1. + (b0 - ratio);
        let root = x.hypot(2. * ratio.sqrt());
        let z = if x >= 0. {
            ratio / root.midpoint(x)
        } else {
            root.midpoint(-x)
        };
        z.ln_1p()
    };
    let difference = (-b0).mul_add(saturation, limit) + saturation;
    let cross = 2. * b0.sqrt() * saturation;
    Tangent {
        voltage: thermal * log,
        current: limit,
        slope: difference.hypot(cross) / thermal,
    }
}

fn reverse_tangent(
    saturation: f64,
    thermal: f64,
    breakdown: Breakdown,
    limit: f64,
) -> Result<Tangent, ModelError> {
    // All three reference revisions replace a sub-Is limit by 10 Is.
    // Exactly Is has no finite continuation in the reference equation.
    let current = if limit < saturation {
        10. * saturation
    } else {
        limit
    };
    let excess = positive(
        current - saturation,
        "BSIM4 reverse threshold above saturation",
    )?;
    let log = excess.ln() - saturation.ln() - breakdown.coefficient.ln();
    Ok(Tangent {
        voltage: (-thermal).mul_add(log, -breakdown.voltage),
        current,
        slope: -excess / thermal,
    })
}

impl Diode {
    fn prepare(
        saturation: f64,
        thermal: f64,
        law: Bsim4DiodeLaw,
    ) -> Result<Option<Self>, ModelError> {
        let saturation = nonnegative(saturation, "BSIM4 saturation current")?;
        let thermal = positive(thermal, "BSIM4 emission thermal voltage")?;
        if saturation == 0. {
            return Ok(None);
        }
        let branch = match law {
            Bsim4DiodeLaw::ExponentialBreakdown {
                breakdown_voltage_v,
                breakdown_coefficient,
            } => DiodeBranch::Exponential(Breakdown::prepare(
                breakdown_voltage_v,
                breakdown_coefficient,
                thermal,
            )?),
            Bsim4DiodeLaw::ForwardLimited { forward_limit_a } => {
                DiodeBranch::Forward(forward_tangent(
                    saturation,
                    thermal,
                    nonnegative(forward_limit_a, "BSIM4 forward current limit")?,
                    0.,
                ))
            }
            Bsim4DiodeLaw::BidirectionalLimited {
                breakdown_voltage_v,
                breakdown_coefficient,
                forward_limit_a,
                reverse_limit_a,
            } => {
                let breakdown = Breakdown::prepare(
                    breakdown_voltage_v,
                    positive(breakdown_coefficient, "BSIM4 mode-2 breakdown coefficient")?,
                    thermal,
                )?;
                let forward = forward_tangent(
                    saturation,
                    thermal,
                    nonnegative(forward_limit_a, "BSIM4 forward current limit")?,
                    breakdown.equilibrium,
                );
                let reverse = reverse_tangent(
                    saturation,
                    thermal,
                    breakdown,
                    nonnegative(reverse_limit_a, "BSIM4 reverse current limit")?,
                )?;
                DiodeBranch::Bidirectional {
                    breakdown,
                    forward,
                    reverse,
                }
            }
        };
        let diode = Self {
            saturation,
            thermal,
            branch,
        };
        // Validate prepared edge coefficients once, including extreme thresholds.
        for edge in match branch {
            DiodeBranch::Exponential(_) => [None, None],
            DiodeBranch::Forward(edge) => [Some(edge), None],
            DiodeBranch::Bidirectional {
                forward, reverse, ..
            } => [Some(forward), Some(reverse)],
        }
        .into_iter()
        .flatten()
        {
            finite(edge.voltage, "BSIM4 knee voltage")?;
            finite(edge.current, "BSIM4 knee current")?;
            finite(edge.slope, "BSIM4 knee slope")?;
        }
        Ok(Some(diode))
    }

    fn forward(self, voltage: f64, limited: bool) -> (f64, f64) {
        let argument = voltage / self.thermal;
        if limited && argument < -EXP_THRESHOLD {
            return (self.saturation * (MIN_EXP - 1.), 0.);
        }
        let exponential = argument.exp();
        let weighted = if exponential.is_finite() && exponential > 0. {
            self.saturation * exponential
        } else {
            (self.saturation.ln() + argument).exp()
        };
        let current = if argument.abs() < 0.5 {
            self.saturation * argument.exp_m1()
        } else {
            weighted - self.saturation
        };
        (current, weighted / self.thermal)
    }

    fn evaluate(self, voltage: f64) -> (f64, f64) {
        match self.branch {
            DiodeBranch::Exponential(breakdown) => self.central(voltage, breakdown, false),
            DiodeBranch::Forward(forward) => {
                if voltage > forward.voltage {
                    (forward.value(voltage), forward.slope)
                } else {
                    self.forward(voltage, true)
                }
            }
            DiodeBranch::Bidirectional {
                breakdown,
                forward,
                reverse,
            } => {
                if voltage < reverse.voltage {
                    let argument = voltage / self.thermal;
                    let (difference, derivative) = limited_forward(argument, self.thermal);
                    let edge = reverse.value(voltage);
                    (
                        difference * edge,
                        derivative.mul_add(edge, difference * reverse.slope),
                    )
                } else if voltage <= forward.voltage {
                    self.central(voltage, breakdown, true)
                } else {
                    (forward.value(voltage), forward.slope)
                }
            }
        }
    }

    fn central(self, voltage: f64, breakdown: Breakdown, limited: bool) -> (f64, f64) {
        let (current, slope) = self.forward(voltage, limited);
        let (difference, derivative) = breakdown.difference(voltage, self.thermal, limited);
        (
            self.saturation.mul_add(difference, current),
            self.saturation.mul_add(derivative, slope),
        )
    }
}

fn limited_forward(argument: f64, thermal: f64) -> (f64, f64) {
    if argument < -EXP_THRESHOLD {
        (MIN_EXP - 1., 0.)
    } else {
        (argument.exp_m1(), argument.exp() / thermal)
    }
}

/// Nominal trap-assisted tunnelling coefficient for one geometric contribution.
/// Bottom density is A/m², sidewall and gate-edge density are A/m.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4Tunneling {
    pub density: f64,
    pub emission_coefficient: f64,
    pub emission_temperature_coefficient: f64,
    pub saturation_temperature_exponent: f64,
    pub threshold_v: f64,
}

impl Default for Bsim4Tunneling {
    fn default() -> Self {
        Self {
            density: 0.,
            emission_coefficient: 20.,
            emission_temperature_coefficient: 0.,
            saturation_temperature_exponent: 0.02,
            threshold_v: 10.,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct PreparedTunneling {
    saturation: f64,
    thermal: f64,
    threshold: f64,
}

/// The native DEXP tail is affine above 34 and constant below -34.
fn limited_exp(argument: f64) -> (f64, f64) {
    if argument > EXP_THRESHOLD {
        (MAX_EXP * (1. + argument - EXP_THRESHOLD), MAX_EXP)
    } else if argument < -EXP_THRESHOLD {
        (MIN_EXP, 0.)
    } else {
        let value = argument.exp();
        (value, value)
    }
}

impl PreparedTunneling {
    fn evaluate(self, voltage: f64) -> (f64, f64) {
        if self.saturation == 0. {
            return (0., 0.);
        }
        let distance = self.threshold - voltage;
        let (argument, slope) = if distance < self.threshold * 1e-3 {
            (-voltage / self.thermal * 1e3, 1e3 / self.thermal)
        } else {
            let ratio = self.threshold / distance;
            (
                -voltage / self.thermal * ratio,
                ratio * (ratio / self.thermal),
            )
        };
        let (exponential, derivative) = limited_exp(argument);
        let difference = if argument.abs() < 0.5 {
            argument.exp_m1()
        } else {
            exponential - 1.
        };
        (
            -self.saturation * difference,
            self.saturation * derivative * slope,
        )
    }
}

/// Density and voltage law for one bottom, sidewall or gate-edge component.
/// The density unit follows the component's geometry: area or length.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4JunctionComponent {
    pub saturation_density: f64,
    pub capacitance_density: f64,
    pub depletion_shape: MosDepletionShape,
    pub depletion_temperature: MosDepletionTemperatureCoefficients,
    pub tunneling: Bsim4Tunneling,
}

/// Perimeter ownership is part of the selected physical geometry law.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Bsim4JunctionPerimeter {
    /// Native BSIM4: isolation-edge perimeter excludes the full gate edge.
    NativeSidewall(f64),
    /// Legacy Berkeley ACM: explicit total perimeter includes the gate edge.
    /// The electrically effective gate width bounds the gate-edge allocation.
    LegacyTotal {
        length_m: f64,
        effective_gate_width_m: f64,
    },
}

/// Effective geometry of an entire finger group, before parallel M.
/// The junction width per finger also determines the native JTWEFF correction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4JunctionGeometry {
    pub area_m2: f64,
    pub perimeter: Bsim4JunctionPerimeter,
    pub junction_width_per_finger_m: f64,
    pub fingers: f64,
}

impl Bsim4JunctionGeometry {
    /// Resolve separate isolation-edge and gate-edge lengths.
    ///
    /// # Errors
    /// Invalid or nonrepresentable junction geometry.
    pub fn sidewall_lengths(self) -> Result<super::MosSidewallLengths, ModelError> {
        let width = positive(self.junction_width_per_finger_m, "BSIM4 junction width")?;
        let fingers = positive(self.fingers, "BSIM4 finger count")?;
        let (sidewall_m, gate_edge_m) = match self.perimeter {
            Bsim4JunctionPerimeter::NativeSidewall(sidewall) => (
                nonnegative(sidewall, "BSIM4 effective junction perimeter")?,
                positive(width * fingers, "BSIM4 total gate-edge length")?,
            ),
            Bsim4JunctionPerimeter::LegacyTotal {
                length_m,
                effective_gate_width_m,
            } => {
                let perimeter = nonnegative(length_m, "BSIM4 legacy total perimeter")?;
                let gate = positive(effective_gate_width_m, "BSIM4 legacy effective gate width")?
                    .min(perimeter);
                (perimeter - gate, gate)
            }
        };
        Ok(super::MosSidewallLengths {
            sidewall_m,
            gate_edge_m,
        })
    }

    fn measures(self) -> Result<[f64; 3], ModelError> {
        let lengths = self.sidewall_lengths()?;
        Ok([
            nonnegative(self.area_m2, "BSIM4 effective junction area")?,
            lengths.sidewall_m,
            lengths.gate_edge_m,
        ])
    }

    /// The native zero-geometry test uses the isolation-edge perimeter;
    /// legacy geometry instead tests the supplied total perimeter.
    const fn has_diffusion(self) -> bool {
        self.area_m2 > 0.
            || match self.perimeter {
                Bsim4JunctionPerimeter::NativeSidewall(length_m)
                | Bsim4JunctionPerimeter::LegacyTotal { length_m, .. } => length_m > 0.,
            }
    }
}

/// One physical terminal's model coefficients.
///
/// The binder supplies the release-specific shared/source/drain defaults. In v4.5 the two terminals
/// share the tunnelling emission laws; v4.6.4 and v4.7 can differ.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4JunctionModel {
    pub revision: Bsim4JunctionRevision,
    pub law: Bsim4DiodeLaw,
    pub nominal_temperature_k: f64,
    pub bandgap: MosJunctionBandgap,
    pub emission_coefficient: f64,
    pub saturation_temperature_exponent: f64,
    /// Bottom, ordinary sidewall, gate-edge.
    pub components: [Bsim4JunctionComponent; 3],
    /// JTWEFF; unavailable in v4.5.0.
    pub tunneling_width_m: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreparedBsim4Junction {
    diode: Option<Diode>,
    depletion: [MosDepletionComponent; 3],
    tunneling: [PreparedTunneling; 3],
}

#[derive(Clone, Copy)]
struct Temperature {
    nominal_vt: f64,
    operating_vt: f64,
    delta: f64,
    ratio_delta: f64,
    saturation_log_scale: f64,
    tunneling_exponent: f64,
}

impl Temperature {
    fn prepare(model: &Bsim4JunctionModel, operating: f64) -> Result<Self, ModelError> {
        let nominal = positive(model.nominal_temperature_k, "BSIM4 nominal temperature")?;
        let operating = positive(operating, "BSIM4 operating temperature")?;
        let emission = positive(model.emission_coefficient, "BSIM4 junction emission")?;
        let exponent = finite(model.saturation_temperature_exponent, "BSIM4 junction XTI")?;
        let nominal_vt = KBOQ * nominal;
        let operating_vt = KBOQ * operating;
        let delta = operating - nominal;
        let ratio_delta = delta / nominal;
        if model.revision == Bsim4JunctionRevision::V450
            && model.bandgap != MosJunctionBandgap::SILICON
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 4.5.0 silicon bandgap",
            ));
        }
        let eg0 = model.bandgap.at(nominal)?;
        let eg = model.bandgap.at(operating)?;
        let saturation_log_scale =
            exponent.mul_add(ratio_delta.ln_1p(), eg0 / nominal_vt - eg / operating_vt) / emission;
        Ok(Self {
            nominal_vt,
            operating_vt,
            delta,
            ratio_delta,
            saturation_log_scale: finite(
                saturation_log_scale,
                "BSIM4 saturation temperature scale",
            )?,
            tunneling_exponent: finite(
                eg0 / operating_vt * ratio_delta,
                "BSIM4 tunneling temperature scale",
            )?,
        })
    }

    fn saturation(self, density: f64, extent: f64) -> Result<f64, ModelError> {
        let density = finite(density, "BSIM4 saturation density")?.max(0.);
        if density == 0. || extent == 0. {
            return Ok(0.);
        }
        let scale = self.saturation_log_scale.exp();
        let adjusted = if scale.is_finite() && scale > 0. {
            density * scale * extent
        } else {
            (density.ln() + extent.ln() + self.saturation_log_scale).exp()
        };
        nonnegative(adjusted, "BSIM4 saturation current contribution")
    }

    fn depletion(
        self,
        component: Bsim4JunctionComponent,
        extent: f64,
    ) -> Result<MosDepletionComponent, ModelError> {
        let capacitance = nonnegative(component.capacitance_density, "BSIM4 capacitance density")?;
        let correction = finite(
            component.depletion_temperature.capacitance_per_k,
            "BSIM4 capacitance temperature coefficient",
        )?
        .mul_add(self.delta, 1.)
        .max(0.);
        let potential = finite(
            component.depletion_shape.potential_v,
            "BSIM4 nominal depletion potential",
        )?
        .max(0.1);
        let potential = (-finite(
            component.depletion_temperature.potential_v_per_k,
            "BSIM4 potential temperature coefficient",
        )?)
        .mul_add(self.delta, potential)
        .max(0.01);
        MosDepletionComponent::new(
            capacitance * extent * correction,
            potential,
            component.depletion_shape.grading,
        )
    }

    fn tunneling(
        self,
        model: Bsim4Tunneling,
        extent: f64,
    ) -> Result<PreparedTunneling, ModelError> {
        let density = nonnegative(model.density, "BSIM4 tunneling density")?;
        let emission = positive(model.emission_coefficient, "BSIM4 tunneling emission")?;
        let factor = finite(
            model.emission_temperature_coefficient,
            "BSIM4 tunneling emission temperature coefficient",
        )?
        .mul_add(self.ratio_delta, 1.);
        let thermal = positive(
            self.nominal_vt * emission * factor,
            "BSIM4 tunneling thermal voltage",
        )?;
        let threshold = positive(model.threshold_v, "BSIM4 tunneling voltage threshold")?;
        let exponent = finite(
            model.saturation_temperature_exponent,
            "BSIM4 tunneling temperature exponent",
        )? * self.tunneling_exponent;
        let saturation = if density == 0. || extent == 0. {
            0.
        } else {
            density * extent * limited_exp(exponent).0
        };
        Ok(PreparedTunneling {
            saturation: nonnegative(saturation, "BSIM4 tunneling saturation")?,
            thermal,
            threshold,
        })
    }
}

impl Bsim4JunctionModel {
    /// Prepare one physical terminal at its own operating temperature.
    ///
    /// # Errors
    /// Invalid effective geometry, release-specific coefficient, temperature,
    /// or nonrepresentable physical current/storage coefficients.
    pub fn prepare(
        &self,
        geometry: Bsim4JunctionGeometry,
        operating_temperature_k: f64,
    ) -> Result<PreparedBsim4Junction, ModelError> {
        let measures = geometry.measures()?;
        let temperature = Temperature::prepare(self, operating_temperature_k)?;
        let width = finite(self.tunneling_width_m, "BSIM4 JTWEFF")?;
        let gate_tunneling_factor = if self.revision == Bsim4JunctionRevision::V450 {
            if width != 0. {
                return Err(ModelError::InvalidPhysicalParameter(
                    "BSIM4 4.5.0 does not support JTWEFF",
                ));
            }
            1.
        } else {
            1. + (width.max(0.) / geometry.junction_width_per_finger_m).sqrt()
        };
        let saturation = if !geometry.has_diffusion() {
            self.revision.zero_geometry_saturation()
        } else {
            self.components
                .iter()
                .zip(measures)
                .try_fold(0., |sum, (part, extent)| {
                    Ok::<_, ModelError>(
                        sum + temperature.saturation(part.saturation_density, extent)?,
                    )
                })?
        };
        let [bottom, sidewall, gate] = self.components;
        let [area, perimeter, edge] = measures;
        Ok(PreparedBsim4Junction {
            diode: Diode::prepare(
                saturation,
                temperature.operating_vt * self.emission_coefficient,
                self.law,
            )?,
            depletion: [
                temperature.depletion(bottom, area)?,
                temperature.depletion(sidewall, perimeter)?,
                temperature.depletion(gate, edge)?,
            ],
            tunneling: [
                temperature.tunneling(bottom.tunneling, area)?,
                temperature.tunneling(sidewall.tunneling, perimeter)?,
                temperature.tunneling(gate.tunneling, edge * gate_tunneling_factor)?,
            ],
        })
    }
}

impl PreparedBsim4Junction {
    /// Physical current and charge, with voltage derivatives. No artificial
    /// gmin, polarity or parallel multiplicity is applied.
    ///
    /// # Errors
    /// Nonfinite voltage or nonrepresentable output.
    pub fn evaluate(&self, voltage_v: f64) -> Result<MosJunctionPoint, ModelError> {
        finite(voltage_v, "BSIM4 junction voltage")?;
        let (mut current, mut conductance) = self
            .diode
            .map_or((0., 0.), |diode| diode.evaluate(voltage_v));
        for part in self.tunneling {
            let (i, g) = part.evaluate(voltage_v);
            current += i;
            conductance += g;
        }
        let mut charge = 0.;
        let mut capacitance = 0.;
        for part in self.depletion {
            let point = part.evaluate(voltage_v)?;
            charge += point.charge_c;
            capacitance += point.capacitance_f;
        }
        Ok(MosJunctionPoint {
            current_a: finite(current, "BSIM4 junction current")?,
            conductance_s: nonnegative(conductance, "BSIM4 junction conductance")?,
            charge_c: finite(charge, "BSIM4 junction charge")?,
            capacitance_f: nonnegative(capacitance, "BSIM4 junction capacitance")?,
        })
    }
}
