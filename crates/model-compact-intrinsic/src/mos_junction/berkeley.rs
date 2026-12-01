//! Prepared Berkeley BSIM3 junction conduction and depletion storage.
//!
//! The 3.2.4 and 3.3.0 source revisions use the exponential junction
//! and forward continuation at IJTH, but differ in their knee geometry. The
//! solver supplies limiting, regularizing conductance and polarity/multiplicity;
//! they are not physical parameters.

use super::{
    Bsim3JunctionTemperature, MosBottomMeasure, MosDepletionComponent, MosDepletionPoint,
    MosDepletionTemperatureCoefficients, MosDiffusionGeometry, MosDiffusionRule,
    MosJunctionDepletion, MosJunctionOccurrence, MosJunctionPoint, MosJunctionSaturation,
    MosSaturationFallback, MosSeriesResistanceRule, MosSidewallRule, depletion_law, finite_law,
    nonnegative, nonnegative_law, positive, prepare_mos_diffusion,
};
use crate::ModelError;
use model_kernel_api::taylor::{
    GuardPredicate, GuardRecorder,
    arithmetic::{Lift, Scalar},
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ForwardKnee<P = f64> {
    pub voltage_v: P,
    pub current_a: P,
    pub conductance_s: P,
}

// Use a weighted exponential rather than requiring the unweighted
// exponential to fit in f64. The same calculation seeds the continuation.
fn weighted_exponential(saturation: f64, exponent: f64) -> f64 {
    let exponential = exponent.exp();
    if exponential.is_finite() && exponential > 0. {
        saturation * exponential
    } else {
        (saturation.ln() + exponent).exp()
    }
}

fn exponential_current(saturation: f64, exponent: f64, weighted: f64) -> f64 {
    if exponent.abs() < 0.5 {
        saturation * exponent.exp_m1()
    } else {
        weighted - saturation
    }
}

/// Berkeley BSIM3 conduction with an optional forward-current knee.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim3BerkeleyJunction<P = f64> {
    saturation_current_a: P,
    emission_thermal_voltage_v: P,
    knee: Option<ForwardKnee<P>>,
}

impl<P: Scalar> Bsim3BerkeleyJunction<P> {
    /// Prepare a single-device current law. Zero IJTH disables the knee.
    /// A distinct reference saturation current reproduces the native 3.3
    /// explicit-geometry knee, including its non-tangent discontinuity.
    ///
    /// # Errors
    /// Invalid physical parameters or nonrepresentable knee coefficients.
    pub fn new(
        saturation_current_a: P,
        emission_thermal_voltage_v: P,
        limiting_current_a: P,
        reference_saturation_a: P,
    ) -> Result<Self, ModelError> {
        let saturation = nonnegative(saturation_current_a, "BSIM3 saturation current")?;
        let thermal = positive(emission_thermal_voltage_v, "BSIM3 emission thermal voltage")?;
        let limit = nonnegative(limiting_current_a, "BSIM3 forward limiting current")?;
        if saturation.value() > 0. && limit.value() == 0. && !limit.is_zero() {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM3 sensitivity crosses disabled forward knee",
            ));
        }
        let knee = if saturation.value() > 0. && limit.value() > 0. {
            let reference = positive(
                reference_saturation_a,
                "BSIM3 knee reference saturation current",
            )?;
            let ratio = limit / reference;
            let log = if ratio.is_finite() {
                ratio.ln_1p()
            } else {
                limit.ln() - reference.ln()
            };
            Some(ForwardKnee {
                voltage_v: nonnegative(thermal * log, "BSIM3 forward knee voltage")?,
                current_a: finite_law(
                    limit + (reference - saturation),
                    "BSIM3 forward knee current",
                )?,
                conductance_s: nonnegative(
                    (limit + reference) / thermal,
                    "BSIM3 forward knee conductance",
                )?,
            })
        } else {
            None
        };
        Ok(Self {
            saturation_current_a: saturation,
            emission_thermal_voltage_v: thermal,
            knee,
        })
    }

    /// Physical saturation current prior to parallel multiplicity.
    #[must_use = "the value describes the prepared junction"]
    pub const fn saturation_current_a(&self) -> P {
        self.saturation_current_a
    }

    /// Forward continuation coefficients, absent when limiting is disabled.
    #[must_use = "the option distinguishes the physical knee from an unlimited exponential"]
    pub const fn forward_knee(&self) -> Option<ForwardKnee<P>> {
        self.knee
    }

    fn conduction<S: Scalar + Lift<P>>(
        self,
        voltage_v: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> (S, S) {
        let saturation = S::lift(self.saturation_current_a);
        if saturation.is_zero() {
            return (S::constant(0.), S::constant(0.));
        }
        if let Some(knee) = self.knee
            && !guards.select(
                site,
                GuardPredicate::Less,
                voltage_v,
                S::lift(knee.voltage_v),
                true,
            )
        {
            return (
                S::lift(knee.conductance_s)
                    .mul_add(voltage_v - S::lift(knee.voltage_v), S::lift(knee.current_a)),
                S::lift(knee.conductance_s),
            );
        }
        let exponent = voltage_v / S::lift(self.emission_thermal_voltage_v);
        let constant = exponent.value();
        // Avoid unweighted overflow and reverse cancellation. Seed the
        // actual weighted exponential, rather than forming exp(germ) first.
        let scale = if saturation.value() == 0. {
            // A zero base with a nonzero admissible parameter germ still
            // has a diode derivative. Normalize by its largest coefficient.
            let series = saturation.into_series();
            (1..=series.order())
                .map(|n| series.coefficient(n).abs())
                .fold(0., f64::max)
        } else {
            saturation.value()
        };
        let weighted_value = weighted_exponential(scale, constant);
        let weighted = exponent.exp_with_value(weighted_value) * (saturation / S::constant(scale));
        let current = if constant.abs() < 0.5 {
            saturation * exponent.exp_m1()
        } else {
            weighted - saturation
        };
        (current, weighted / S::lift(self.emission_thermal_voltage_v))
    }

    fn evaluate_law<S: Scalar + Lift<P>>(
        self,
        voltage_v: S,
        depletion: &[MosDepletionComponent<P>],
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<MosJunctionPoint<S>, ModelError> {
        finite_law(voltage_v, "BSIM3 junction voltage")?;
        let (current, conductance) = self.conduction(voltage_v, site, guards);
        let stored = depletion_law(
            voltage_v,
            depletion,
            MosDepletionPoint {
                charge_c: S::constant(0.),
                capacitance_f: S::constant(0.),
            },
            site + 2,
            guards,
        )?;
        Ok(MosJunctionPoint {
            current_a: finite_law(current, "BSIM3 junction current")?,
            conductance_s: nonnegative_law(conductance, "BSIM3 junction conductance")?,
            charge_c: finite_law(stored.charge_c, "BSIM3 junction charge")?,
            capacitance_f: nonnegative_law(stored.capacitance_f, "BSIM3 junction capacitance")?,
        })
    }
}

impl Bsim3BerkeleyJunction {
    /// Prepare a fixed-voltage tangent continuation, as used by BSIM3 v3.1.
    /// Unlike the IJTH-controlled knee, this voltage is independent of geometry.
    ///
    /// # Errors
    /// Invalid saturation current, thermal voltage or nonrepresentable knee.
    pub fn with_voltage_knee(
        saturation_current_a: f64,
        emission_thermal_voltage_v: f64,
        knee_voltage_v: f64,
    ) -> Result<Self, ModelError> {
        let saturation = nonnegative(saturation_current_a, "BSIM3 saturation current")?;
        let thermal = positive(emission_thermal_voltage_v, "BSIM3 emission thermal voltage")?;
        let voltage = nonnegative(knee_voltage_v, "BSIM3 forward knee voltage")?;
        let knee = if saturation > 0. {
            let exponent = voltage / thermal;
            let weighted = weighted_exponential(saturation, exponent);
            Some(ForwardKnee {
                voltage_v: voltage,
                current_a: finite_law(
                    exponential_current(saturation, exponent, weighted),
                    "BSIM3 forward knee current",
                )?,
                conductance_s: nonnegative(weighted / thermal, "BSIM3 forward knee conductance")?,
            })
        } else {
            None
        };
        Ok(Self {
            saturation_current_a: saturation,
            emission_thermal_voltage_v: thermal,
            knee,
        })
    }

    /// Evaluate conduction and the supplied depletion contributions. No diffusion
    /// transit-time charge is part of the Berkeley BSIM3 junction model.
    ///
    /// # Errors
    /// Nonfinite voltage or nonrepresentable outputs.
    pub fn evaluate(
        self,
        voltage_v: f64,
        depletion: &[MosDepletionComponent],
    ) -> Result<MosJunctionPoint, ModelError> {
        self.evaluate_law(voltage_v, depletion, 0, &mut GuardRecorder::disabled())
    }
}

/// Geometry used to determine the forward-current continuation threshold.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Bsim3KneeReference {
    /// Use the actual saturation current after the selected geometry law.
    Resolved,
    /// Native 3.3 computes its knee from raw explicit areas/perimeters,
    /// without ACM generation/scaling, unlike its load-time current law.
    RawExplicit,
}

/// Independent physical geometry, sidewall and series-resistance rules.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Bsim3JunctionRules {
    pub diffusion: MosDiffusionRule,
    pub sidewall: MosSidewallRule,
    pub resistance: MosSeriesResistanceRule,
    pub knee_reference: Bsim3KneeReference,
}

/// Model-wide nominal coefficients, independent of occurrence geometry.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3JunctionModel {
    pub saturation: MosJunctionSaturation,
    pub depletion: MosJunctionDepletion,
    pub depletion_temperature: [MosDepletionTemperatureCoefficients; 3],
    pub nominal_temperature_k: f64,
    pub emission_coefficient: f64,
    pub saturation_temperature_exponent: f64,
    pub limiting_current_a: f64,
}

/// Immutable per-terminal physical coefficients, before polarity and multiplicity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PreparedBsim3Junction<P = f64> {
    conduction: Bsim3BerkeleyJunction<P>,
    depletion: [MosDepletionComponent<P>; 3],
    resistance_ohm: P,
}

/// Model-wide operating coefficients shared by every terminal and occurrence.
/// Geometry and series resistance remain occurrence-specific.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreparedBsim3JunctionModel {
    nominal_temperature_k: f64,
    operating_temperature_k: f64,
    emission_thermal_voltage_v: f64,
    saturation: MosJunctionSaturation,
    depletion: MosJunctionDepletion,
    limiting_current_a: f64,
}

impl Bsim3JunctionModel {
    /// Prepare one model temperature pass, independent of geometry.
    ///
    /// # Errors
    /// Invalid thermal coefficients or nonrepresentable corrections.
    pub fn at_temperature(
        self,
        operating_temperature_k: f64,
    ) -> Result<PreparedBsim3JunctionModel, ModelError> {
        let temperature = Bsim3JunctionTemperature::new(
            self.nominal_temperature_k,
            operating_temperature_k,
            self.emission_coefficient,
            self.saturation_temperature_exponent,
        )?;
        Ok(PreparedBsim3JunctionModel {
            nominal_temperature_k: self.nominal_temperature_k,
            operating_temperature_k,
            emission_thermal_voltage_v: temperature.emission_thermal_voltage(),
            saturation: temperature.saturation(self.saturation)?,
            depletion: temperature.depletion(self.depletion, self.depletion_temperature)?,
            limiting_current_a: nonnegative(
                self.limiting_current_a,
                "BSIM3 forward limiting current",
            )?,
        })
    }

    /// Bind one physical terminal at its operating temperature.
    ///
    /// # Errors
    /// Invalid geometry, temperature, density or physical coefficients.
    pub fn prepare(
        self,
        rules: Bsim3JunctionRules,
        occurrence: MosJunctionOccurrence,
    ) -> Result<PreparedBsim3Junction, ModelError> {
        self.at_temperature(occurrence.operating_temperature_k)?
            .prepare(rules, occurrence)
    }
}

/// Native Berkeley area calculation modes (devsup.c). The aliases 1/11
/// share the same law, but 3/13 have distinct depletion geometry.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum NativeBsim3Acm {
    WidthProduct,
    Isolated,
    Stacked,
    Mixed12 { calculate: bool },
    Mixed13,
}

impl NativeBsim3Acm {
    pub(crate) fn select(acm: i32, calcacm: i32) -> Result<Option<Self>, ModelError> {
        Ok(Some(match acm {
            0 => return Ok(None),
            1 | 11 => Self::WidthProduct,
            2 => Self::Isolated,
            3 => Self::Stacked,
            12 => Self::Mixed12 {
                calculate: calcacm == 1,
            },
            13 => Self::Mixed13,
            _ => {
                return Err(ModelError::InvalidSelector {
                    name: "acm".into(),
                    value: acm,
                });
            }
        }))
    }

    fn geometry(
        self,
        occurrence: MosJunctionOccurrence,
        depletion: bool,
    ) -> Result<MosDiffusionGeometry, ModelError> {
        let rule = match self {
            Self::WidthProduct => {
                let width = occurrence.dimensions.diffusion_width()?;
                return Ok(MosDiffusionGeometry {
                    bottom: MosBottomMeasure::AreaM2(nonnegative(
                        width * occurrence.dimensions.width_multiplier,
                        "ACM width-product area",
                    )?),
                    perimeter_m: width,
                });
            }
            Self::Isolated | Self::Mixed12 { calculate: true } => MosDiffusionRule::Isolated,
            Self::Mixed12 { calculate: false } => MosDiffusionRule::ExplicitPhysical,
            Self::Mixed13 if depletion => MosDiffusionRule::ExplicitLithographic,
            Self::Stacked | Self::Mixed13 => MosDiffusionRule::Stacked,
        };
        prepare_mos_diffusion(rule, occurrence.dimensions, occurrence.terminal)
    }

    fn depletion(
        self,
        coefficients: MosJunctionDepletion,
        occurrence: MosJunctionOccurrence,
    ) -> Result<[MosDepletionComponent; 3], ModelError> {
        let geometry = self.geometry(occurrence, true)?;
        let width = occurrence.dimensions.diffusion_width()?;
        let (coefficients, sidewall) = match self {
            Self::WidthProduct => (coefficients, MosSidewallRule::EntirePerimeter),
            Self::Stacked => (coefficients, MosSidewallRule::AdditionalGateEdge),
            Self::Isolated if geometry.perimeter_m <= width => (
                // ACM2 short perimeter puts CJSWG density into the
                // ordinary sidewall voltage law, not the gate-edge law.
                MosJunctionDepletion {
                    sidewall_f_per_m: coefficients.gate_edge_f_per_m,
                    ..coefficients
                },
                MosSidewallRule::EntirePerimeter,
            ),
            _ => (coefficients, MosSidewallRule::SplitPerimeter),
        };
        coefficients.prepare(geometry, sidewall, width)
    }

    const fn resistance(self) -> MosSeriesResistanceRule {
        match self {
            Self::WidthProduct => MosSeriesResistanceRule::WidthDependent,
            _ => MosSeriesResistanceRule::AutomaticSquares,
        }
    }
}

impl PreparedBsim3JunctionModel {
    /// Temperature-adjusted depletion coefficients shared by all occurrences.
    #[must_use = "these coefficients define the prepared junction storage law"]
    pub const fn depletion(self) -> MosJunctionDepletion {
        self.depletion
    }

    /// Native ACM has distinct saturation and depletion geometry.
    pub(crate) fn prepare_native_acm(
        self,
        mode: NativeBsim3Acm,
        occurrence: MosJunctionOccurrence,
    ) -> Result<PreparedBsim3Junction, ModelError> {
        if occurrence.operating_temperature_k.to_bits() != self.operating_temperature_k.to_bits() {
            return Err(ModelError::MismatchedPreparedContext);
        }
        let saturation = MosJunctionSaturation {
            fallback: MosSaturationFallback::ZeroCurrent(1e-14),
            ..self.saturation
        }
        .prepare(mode.geometry(occurrence, false)?)?;
        let conduction = Bsim3BerkeleyJunction::new(
            saturation,
            self.emission_thermal_voltage_v,
            self.limiting_current_a,
            saturation,
        )?;
        let depletion = mode.depletion(self.depletion, occurrence)?;
        let resistance =
            occurrence.prepare_resistance(mode.resistance(), self.nominal_temperature_k)?;
        PreparedBsim3Junction::from_coefficients(conduction, depletion, resistance)
    }

    /// Bind a physical terminal without repeating the model temperature pass.
    ///
    /// # Errors
    /// Mismatched temperature, invalid geometry or physical coefficients.
    pub fn prepare(
        self,
        rules: Bsim3JunctionRules,
        occurrence: MosJunctionOccurrence,
    ) -> Result<PreparedBsim3Junction, ModelError> {
        if occurrence.operating_temperature_k.to_bits() != self.operating_temperature_k.to_bits() {
            return Err(ModelError::MismatchedPreparedContext);
        }
        let geometry =
            prepare_mos_diffusion(rules.diffusion, occurrence.dimensions, occurrence.terminal)?;
        let saturation = self.saturation.prepare(geometry)?;
        let reference = if rules.knee_reference == Bsim3KneeReference::RawExplicit
            && self.limiting_current_a > 0.
        {
            let raw = prepare_mos_diffusion(
                MosDiffusionRule::ExplicitPhysical,
                occurrence.dimensions,
                occurrence.terminal,
            )?;
            MosJunctionSaturation {
                fallback: MosSaturationFallback::ZeroGeometry(1e-14),
                ..self.saturation
            }
            .prepare(raw)?
        } else {
            saturation
        };
        let depletion =
            self.depletion
                .prepare(geometry, rules.sidewall, occurrence.gate_width_m)?;
        let conduction = Bsim3BerkeleyJunction::new(
            saturation,
            self.emission_thermal_voltage_v,
            self.limiting_current_a,
            reference,
        )?;
        let resistance_ohm =
            occurrence.prepare_resistance(rules.resistance, self.nominal_temperature_k)?;
        PreparedBsim3Junction::from_coefficients(conduction, depletion, resistance_ohm)
    }
}

impl<P: Scalar> PreparedBsim3Junction<P> {
    /// Compose already temperature-adjusted physical junction coefficients.
    /// This also serves native models whose temperature pass owns diagnostics.
    ///
    /// # Errors
    /// Invalid terminal resistance.
    pub fn from_coefficients(
        conduction: Bsim3BerkeleyJunction<P>,
        depletion: [MosDepletionComponent<P>; 3],
        resistance_ohm: P,
    ) -> Result<Self, ModelError> {
        Ok(Self {
            conduction,
            depletion,
            resistance_ohm: nonnegative(resistance_ohm, "BSIM3 series resistance")?,
        })
    }

    /// Actual prepared current law, including its saturation and knee.
    #[must_use = "the returned law describes the prepared physical junction"]
    pub const fn conduction_law(&self) -> Bsim3BerkeleyJunction<P> {
        self.conduction
    }

    /// Single-device series resistance, to be divided by parallel multiplicity.
    #[must_use = "the solver uses the resistance to select and stamp series topology"]
    pub const fn resistance_ohm(&self) -> P {
        self.resistance_ohm
    }

    pub(crate) fn evaluate_law<S: Scalar + Lift<P>>(
        &self,
        voltage_v: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<MosJunctionPoint<S>, ModelError> {
        self.conduction
            .evaluate_law(voltage_v, &self.depletion, site, guards)
    }
}

impl PreparedBsim3Junction {
    /// Evaluate the bound junction at forward-positive voltage.
    ///
    /// # Errors
    /// Nonfinite bias or nonrepresentable physical output.
    pub fn evaluate(&self, voltage_v: f64) -> Result<MosJunctionPoint, ModelError> {
        self.evaluate_law(voltage_v, 0, &mut GuardRecorder::disabled())
    }
}
