//! Native BSIM4 v4.5.0, v4.6.4 and v4.7.0 physical junction preparation.
//!
//! The conduction equations follow b4v5/b4v6/b4v7temp.c and ld.c.
//! Prepared geometry excludes the gate edge from the ordinary sidewall.
//! Source defaults and selector resets, terminal selection, limiting,
//! gmin, multiplicity and circuit topology belong to the caller.

use super::{
    MosDepletionComponent, MosDepletionShape, MosDepletionTemperatureCoefficients,
    MosJunctionBandgap, MosJunctionPoint, depletion_law, finite, finite_law, nonnegative,
    nonnegative_law, positive,
};
use crate::ModelError;
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

const KBOQ: f64 = 8.617_087e-5;
const EXP_THRESHOLD: f64 = 34.;
const MIN_EXP: f64 = 1.713_908_431e-15;
const MAX_EXP: f64 = 5.834_617_425e14;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Bsim4Revision {
    V450,
    V464,
    V470,
}

impl Bsim4Revision {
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
    fn value<S: Scalar>(self, voltage: S) -> S {
        voltage
            .offset(-self.voltage)
            .mul_add(S::constant(self.slope), S::constant(self.current))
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
    fn difference<S: Scalar>(
        self,
        voltage: S,
        thermal: f64,
        limited: bool,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> (S, S) {
        if self.coefficient == 0. {
            return (S::constant(0.), S::constant(0.));
        }
        let argument = voltage.scale(thermal.recip());
        let reverse = voltage.offset(self.voltage).scale(thermal.recip());
        if limited
            && guards.select(
                site,
                GuardPredicate::Greater,
                reverse,
                S::constant(EXP_THRESHOLD),
                true,
            )
        {
            let clipped = self.coefficient * MIN_EXP;
            return (S::constant(self.equilibrium - clipped), S::constant(0.));
        }
        let value = (-reverse).exp().scale(self.coefficient);
        let difference = if argument.value().abs() < 0.5 && self.voltage / thermal <= EXP_THRESHOLD
        {
            (-argument).exp_m1().scale(-self.equilibrium)
        } else {
            S::constant(self.equilibrium) - value
        };
        (difference, value.scale(thermal.recip()))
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

    fn forward<S: Scalar>(
        self,
        voltage: S,
        limited: bool,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> (S, S) {
        let argument = voltage.scale(self.thermal.recip());
        if limited
            && guards.select(
                site,
                GuardPredicate::Less,
                argument,
                S::constant(-EXP_THRESHOLD),
                true,
            )
        {
            return (
                S::constant(self.saturation * (MIN_EXP - 1.)),
                S::constant(0.),
            );
        }
        let exponential = argument.value().exp();
        let weighted = if exponential.is_finite() && exponential > 0. {
            self.saturation * exponential
        } else {
            (self.saturation.ln() + argument.value()).exp()
        };
        let weighted = argument.exp_with_value(weighted);
        let current = if argument.value().abs() < 0.5 {
            argument.exp_m1().scale(self.saturation)
        } else {
            weighted.offset(-self.saturation)
        };
        (current, weighted.scale(self.thermal.recip()))
    }

    fn evaluate<S: Scalar>(self, voltage: S, site: u16, guards: &mut GuardRecorder<'_>) -> (S, S) {
        match self.branch {
            DiodeBranch::Exponential(breakdown) => {
                self.central(voltage, breakdown, false, site, guards)
            }
            DiodeBranch::Forward(forward) => {
                if guards.select(
                    site + 1,
                    GuardPredicate::Greater,
                    voltage,
                    S::constant(forward.voltage),
                    true,
                ) {
                    (forward.value(voltage), S::constant(forward.slope))
                } else {
                    self.forward(voltage, true, site + 2, guards)
                }
            }
            DiodeBranch::Bidirectional {
                breakdown,
                forward,
                reverse,
            } => {
                if guards.select(
                    site,
                    GuardPredicate::Less,
                    voltage,
                    S::constant(reverse.voltage),
                    true,
                ) {
                    let argument = voltage.scale(self.thermal.recip());
                    let (difference, derivative) =
                        limited_forward(argument, self.thermal, site + 2, guards);
                    let edge = reverse.value(voltage);
                    (
                        difference * edge,
                        derivative.mul_add(edge, difference.scale(reverse.slope)),
                    )
                } else if guards.select(
                    site + 1,
                    GuardPredicate::Greater,
                    voltage,
                    S::constant(forward.voltage),
                    true,
                ) {
                    (forward.value(voltage), S::constant(forward.slope))
                } else {
                    self.central(voltage, breakdown, true, site, guards)
                }
            }
        }
    }

    fn central<S: Scalar>(
        self,
        voltage: S,
        breakdown: Breakdown,
        limited: bool,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> (S, S) {
        let (current, slope) = self.forward(voltage, limited, site + 2, guards);
        let (difference, derivative) =
            breakdown.difference(voltage, self.thermal, limited, site + 3, guards);
        (
            difference.mul_add(S::constant(self.saturation), current),
            derivative.mul_add(S::constant(self.saturation), slope),
        )
    }
}

fn limited_forward<S: Scalar>(
    argument: S,
    thermal: f64,
    site: u16,
    guards: &mut GuardRecorder<'_>,
) -> (S, S) {
    if guards.select(
        site,
        GuardPredicate::Less,
        argument,
        S::constant(-EXP_THRESHOLD),
        true,
    ) {
        (S::constant(MIN_EXP - 1.), S::constant(0.))
    } else {
        (argument.exp_m1(), argument.exp().scale(thermal.recip()))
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
fn limited_exp<S: Scalar>(argument: S, site: u16, guards: &mut GuardRecorder<'_>) -> (S, S) {
    if guards.select(
        site,
        GuardPredicate::Greater,
        argument,
        S::constant(EXP_THRESHOLD),
        true,
    ) {
        (
            argument.offset(1. - EXP_THRESHOLD).scale(MAX_EXP),
            S::constant(MAX_EXP),
        )
    } else if guards.select(
        site + 1,
        GuardPredicate::Less,
        argument,
        S::constant(-EXP_THRESHOLD),
        true,
    ) {
        (S::constant(MIN_EXP), S::constant(0.))
    } else {
        let value = argument.exp();
        (value, value)
    }
}

impl PreparedTunneling {
    fn evaluate<S: Scalar>(self, voltage: S, site: u16, guards: &mut GuardRecorder<'_>) -> (S, S) {
        if self.saturation == 0. {
            return (S::constant(0.), S::constant(0.));
        }
        let distance = S::constant(self.threshold) - voltage;
        let (argument, slope) = if guards.select(
            site,
            GuardPredicate::Less,
            distance,
            S::constant(self.threshold * 1e-3),
            true,
        ) {
            (
                voltage.scale(-1e3 / self.thermal),
                S::constant(1e3 / self.thermal),
            )
        } else {
            let ratio = S::constant(self.threshold) / distance;
            (
                voltage.scale(-self.thermal.recip()) * ratio,
                ratio * ratio.scale(self.thermal.recip()),
            )
        };
        let (exponential, derivative) = limited_exp(argument, site + 1, guards);
        let difference = if argument.value().abs() < 0.5 {
            argument.exp_m1()
        } else {
            exponential.offset(-1.)
        };
        (
            difference.scale(-self.saturation),
            (derivative * slope).scale(self.saturation),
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
    pub revision: Bsim4Revision,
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
        if model.revision == Bsim4Revision::V450 && model.bandgap != MosJunctionBandgap::SILICON {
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
            density * extent * limited_exp(exponent, 0, &mut GuardRecorder::disabled()).0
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
        let gate_tunneling_factor = if self.revision == Bsim4Revision::V450 {
            if width != 0. {
                return Err(ModelError::InvalidPhysicalParameter(
                    "BSIM4 4.5.0 does not support JTWEFF",
                ));
            }
            1.
        } else {
            1. + (width.max(0.) / geometry.junction_width_per_finger_m).sqrt()
        };
        let saturation = if geometry.has_diffusion() {
            self.components
                .iter()
                .zip(measures)
                .try_fold(0., |sum, (part, extent)| {
                    Ok::<_, ModelError>(
                        sum + temperature.saturation(part.saturation_density, extent)?,
                    )
                })?
        } else {
            self.revision.zero_geometry_saturation()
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
    /// # Errors
    /// Nonfinite voltage or nonrepresentable output.
    pub fn evaluate(&self, voltage_v: f64) -> Result<MosJunctionPoint, ModelError> {
        self.evaluate_law(voltage_v, 0, &mut GuardRecorder::disabled())
    }

    /// Evaluate the same physical law for a scalar or directional Taylor germ.
    /// Fourteen consecutive guard-site identifiers starting at `site`
    /// are reserved for this junction.
    /// # Errors
    /// Nonfinite voltage or nonrepresentable output.
    pub fn evaluate_law<S: Scalar>(
        &self,
        voltage_v: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<MosJunctionPoint<S>, ModelError> {
        finite_law(voltage_v, "BSIM4 junction voltage")?;
        let zero = S::constant(0.);
        let (mut current, mut conductance) = self.diode.map_or((zero, zero), |diode| {
            diode.evaluate(voltage_v, site, guards)
        });
        for (part, offset) in self.tunneling.into_iter().zip([5, 8, 11]) {
            let (i, g) = part.evaluate(voltage_v, site + offset, guards);
            current = current + i;
            conductance = conductance + g;
        }
        let charge = depletion_law(
            voltage_v,
            &self.depletion,
            super::MosDepletionPoint {
                charge_c: zero,
                capacitance_f: zero,
            },
            site + 4,
            guards,
        )?;
        Ok(MosJunctionPoint {
            current_a: finite_law(current, "BSIM4 junction current")?,
            conductance_s: nonnegative_law(conductance, "BSIM4 junction conductance")?,
            charge_c: charge.charge_c,
            capacitance_f: nonnegative_law(charge.capacitance_f, "BSIM4 junction capacitance")?,
        })
    }
}
