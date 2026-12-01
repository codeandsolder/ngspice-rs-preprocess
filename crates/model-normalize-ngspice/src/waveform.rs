//! Resolved independent-source forcing for prepared circuits.
//!
//! A solver binds a declaration once per elaborated occurrence and
//! parameter candidate. This contract preserves exact sided discontinuities
//! without changing the compatibility semantics of native PULSE/PWL.

use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};
use serde::{Deserialize, Serialize};

mod qspice;
pub use qspice::{QspicePoint, QspiceWaveform};
mod ltspice;
mod ltspice_pwl;
mod native;
mod pwl_program;
pub use ltspice::{
    LtspiceExp, LtspicePoint, LtspicePulse, LtspicePwl, LtspicePwlSection, LtspiceRepeatCount,
    LtspiceSine, LtspiceWaveform,
};
pub use native::NativePwlReference;
pub use pwl_program::PwlProgram;

/// Scalar expressions use the emitted circuit's parameter grammar.
pub type Scalar = String;

/// Independent-source identity after hierarchy linkage and device-name normalization.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PreparedSource {
    pub artifact: String,
    pub scope: Vec<String>,
    pub source: String,
    pub kind: PreparedSourceKind,
}

/// Prepared electrical metadata. Constant-source controls require admission
/// but never introduce a time-domain forcing law or a clock.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "fields", rename_all = "kebab-case")]
pub enum PreparedSourceKind {
    Waveform(PreparedWaveform),
    ValidateVoltageControls(TriggerControl),
}

/// A time-dependent independent-source declaration.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PreparedWaveform {
    pub spec: WaveformSpec,
    /// Explicit source bias value, independent of transient time-zero forcing.
    pub dc_override: Option<Scalar>,
    /// Freeze at the startup value during source periodic operating point
    /// and its associated AC analysis.
    pub idle_in_pop: Scalar,
}

impl PreparedSource {
    /// Require a real waveform declaration, never validation-only controls.
    /// # Errors
    /// The source has no time-dependent forcing.
    pub fn waveform(&self) -> Result<&PreparedWaveform> {
        match &self.kind {
            PreparedSourceKind::Waveform(waveform) => Ok(waveform),
            PreparedSourceKind::ValidateVoltageControls(_) => {
                anyhow::bail!("source {} has no prepared waveform", self.source)
            }
        }
    }

    /// Resolve only actual time-dependent forcing in the occurrence.
    /// # Errors
    /// The declaration is validation-only or the waveform coefficients are invalid.
    pub fn resolve_waveform(
        &self,
        resolve: impl FnMut(&str) -> Result<f64>,
    ) -> Result<ResolvedWaveform> {
        self.waveform()?.resolve(resolve)
    }
}

/// Time-domain source specification, prior to occurrence parameter binding.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(tag = "shape", rename_all = "kebab-case")]
pub enum WaveformSpec {
    /// Occurrence-bound QSPICE positional source laws.
    Qspice(QspiceWaveform),
    /// Positional source forms with LTspice-specific parameter defaults.
    Ltspice(LtspiceWaveform),
    LtspiceTriggered {
        waveform: LtspiceWaveform,
        control: TriggerControl,
    },
    Pulse(PulseSpec),
    Saw {
        first: Scalar,
        last: Scalar,
        period: Period,
        delay: Scalar,
        hold_before_delay: Scalar,
    },
    PiecewiseLinear {
        segments: Scalar,
        points: Vec<SymbolicPoint>,
    },
    Sine {
        offset: Scalar,
        amplitude: Scalar,
        frequency: Scalar,
        delay: SineDelay,
        damping: Scalar,
        hold_before_delay: Scalar,
    },
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "value", rename_all = "kebab-case")]
pub enum Period {
    Seconds(Scalar),
    Frequency(Scalar),
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "value", rename_all = "kebab-case")]
pub enum SineDelay {
    Seconds(Scalar),
    Degrees(Scalar),
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
pub struct SymbolicPoint {
    pub time: Scalar,
    pub value: Scalar,
}

/// Both named PUL syntaxes normalize to this pulse specification. Missing
/// slopes/width use the documented PWLS defaults; explicit zero slopes
/// are permitted only by the raw SIMPLIS pulse grammar.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
pub struct PulseSpec {
    pub first: Scalar,
    pub second: Scalar,
    pub period: Period,
    pub delay: Scalar,
    pub hold_before_delay: Scalar,
    pub edges: PulseEdges,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "kebab-case")]
pub enum PulseEdges {
    Rectangular {
        duty: Scalar,
    },
    Trapezoidal {
        rise: Option<Scalar>,
        width: Option<Scalar>,
        fall: Option<Scalar>,
        positive_slopes: bool,
    },
}

/// External left and right limits at one unique, finite event time.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Knot {
    pub time: f64,
    pub left: f64,
    pub right: f64,
}

/// Periodic forcing timing.
///
/// One period begins at origin. The knots are strictly ordered in
/// [0, period); the first is at zero. Interpolate from the last right
/// ordinate to the first left ordinate at period. If hold is present,
/// origin is the actual positive delay and forcing before origin is hold.
/// Otherwise the cycle extends in both directions; origin is the nearest
/// signed cycle boundary to zero. A positive ungated origin preserves a
/// small delay which subtraction from the period would round away.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Repeat {
    pub origin: f64,
    pub period: f64,
    pub hold: Option<f64>,
    /// Optional exact termination of the repeating forcing.
    pub limit: Option<RepeatLimit>,
}

/// Once the absolute cutoff is reached the waveform holds this value.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct RepeatLimit {
    pub time: f64,
    pub value: f64,
}

/// Two independent exponential transitions. Delays are signed absolute
/// times, so a falling transition may precede a rising transition.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ExponentialForcing {
    pub initial: f64,
    pub pulsed: f64,
    pub rise_delay: f64,
    pub rise_tau: f64,
    pub fall_delay: f64,
    pub fall_tau: f64,
}

impl ExponentialForcing {
    fn startup(self) -> f64 {
        let transition = |delay: f64, tau: f64| {
            if delay >= 0. {
                0.
            } else if tau == 0. {
                1.
            } else {
                -(delay / tau).exp_m1()
            }
        };
        let rise = transition(self.rise_delay, self.rise_tau);
        let fall = transition(self.fall_delay, self.fall_tau);
        (self.pulsed - self.initial).mul_add(rise - fall, self.initial)
    }

    /// Native positional EXP is only equivalent when neither delay needs
    /// native timestep substitution and the rise precedes the fall.
    #[must_use = "non-equivalent EXP sources require typed waveform binding"]
    pub fn native_reference(self) -> Option<String> {
        (self.rise_delay > 0.
            && self.fall_delay >= self.rise_delay
            && self.rise_tau > 0.
            && self.fall_tau > 0.)
            .then(|| {
                format!(
                    "EXP({} {} {} {} {} {})",
                    self.initial,
                    self.pulsed,
                    self.rise_delay,
                    self.rise_tau,
                    self.fall_delay,
                    self.fall_tau
                )
            })
    }
}

/// Occurrence-bound exponential law whose missing coefficients depend on
/// the actual transient integration cap.
///
/// The producer selects the scale
/// and omission rules; the consumer supplies only the bound maximum step.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ExponentialDefaults {
    pub initial: f64,
    pub pulsed: f64,
    pub rise_delay: Option<f64>,
    pub rise_tau: Option<f64>,
    pub fall_delay: Option<f64>,
    pub fall_tau: Option<f64>,
    pub max_step_fraction: f64,
}

impl ExponentialDefaults {
    fn coefficients(self, delta: f64) -> Result<ExponentialForcing> {
        let rise_delay = self.rise_delay.unwrap_or(delta);
        let rise_tau = self.rise_tau.unwrap_or(delta);
        let fall_delay = self.fall_delay.unwrap_or(rise_delay + delta);
        let fall_tau = self.fall_tau.unwrap_or(delta);
        ensure!(
            [
                self.initial,
                self.pulsed,
                rise_delay,
                rise_tau,
                fall_delay,
                fall_tau
            ]
            .iter()
            .all(|value| value.is_finite())
                && rise_tau >= 0.
                && fall_tau >= 0.,
            "invalid analysis-dependent exponential coefficients"
        );
        ensure!(
            delta == 0. || self.fall_delay.is_some() || fall_delay > rise_delay,
            "default exponential fall delay is not representable"
        );
        Ok(ExponentialForcing {
            initial: self.initial,
            pulsed: self.pulsed,
            rise_delay,
            rise_tau,
            fall_delay,
            fall_tau,
        })
    }

    /// Bind the time-domain law to the actual transient maximum step.
    ///
    /// # Errors
    /// Invalid step, overflow, or unrepresentable transition timing.
    pub fn bind_transient(self, max_step: f64) -> Result<ExponentialForcing> {
        let delta = max_step * self.max_step_fraction;
        ensure!(
            max_step.is_finite() && max_step > 0. && delta.is_finite() && delta > 0.,
            "invalid exponential default timing scale"
        );
        let exp = self.coefficients(delta)?;
        ensure!(
            exp.rise_tau > 0. && exp.fall_tau > 0.,
            "nonpositive transient exponential time constant"
        );
        Ok(exp)
    }

    /// DC-only evaluation uses zero default timing. A zero time constant
    /// is an instantaneous transition strictly after its delay, not 0/0.
    ///
    /// # Errors
    /// Invalid exponential coefficients or nonfinite DC value.
    pub fn dc_value(self) -> Result<f64> {
        ensure!(
            self.max_step_fraction.is_finite() && self.max_step_fraction > 0.,
            "invalid exponential default timing scale"
        );
        let exp = self.coefficients(0.)?;
        let value = exp.startup();
        ensure!(value.is_finite(), "nonfinite exponential DC value");
        Ok(value)
    }
}

/// A trigger program after lexical runtime admission, with deferred static
/// substitutions. Runtime text belongs to the restricted LTspice trigger
/// namespace, never the ordinary user-defined behavioral macro namespace.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TriggerExpression {
    pub(crate) parts: Vec<TriggerPart>,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "fields", rename_all = "kebab-case")]
pub(crate) enum TriggerPart {
    Runtime(String),
    Substitute {
        static_expression: Option<String>,
        fallback: Option<Box<TriggerExpression>>,
    },
}

impl TriggerExpression {
    fn map_expressions(&mut self, map: &mut impl FnMut(&str) -> Result<String>) -> Result<()> {
        for part in &mut self.parts {
            if let TriggerPart::Substitute {
                static_expression,
                fallback,
            } = part
            {
                if let Some(expression) = static_expression {
                    *expression = map(expression)?;
                }
                if let Some(program) = fallback {
                    program.map_expressions(map)?;
                }
            }
        }
        Ok(())
    }

    fn render(
        &self,
        output: &mut String,
        budget: &WorkBudget,
        resolve_static: &mut impl FnMut(&str) -> Result<Option<f64>>,
    ) -> Result<()> {
        use std::fmt::Write as _;
        let _depth = budget.enter()?;
        ensure!(!self.parts.is_empty(), "empty trigger expression");
        for part in &self.parts {
            budget.charge(Resource::EvaluationSteps, 1)?;
            match part {
                TriggerPart::Runtime(text) => {
                    budget.charge(Resource::EmittedBytes, text.len())?;
                    output.push_str(text);
                }
                TriggerPart::Substitute {
                    static_expression,
                    fallback,
                } => {
                    let value = match static_expression {
                        Some(expression) => resolve_static(expression)?,
                        None => None,
                    };
                    if let Some(value) = value {
                        let value = crate::ltspice::substitute_parameter(value)?;
                        let start = output.len();
                        write!(output, "ltspice_runtime_value({value:e})")?;
                        budget.charge(Resource::EmittedBytes, output.len() - start)?;
                    } else {
                        let program = fallback.as_ref().context("LTspice trigger static substitution failed and no valid runtime alternative exists")?;
                        budget.charge(Resource::EmittedBytes, 2)?;
                        output.push('(');
                        program.render(output, budget, resolve_static)?;
                        output.push(')');
                    }
                }
            }
        }
        Ok(())
    }
}

/// Ordered runtime controls of an independently clocked forcing law, or
/// validation-only controls attached to an ordinary constant voltage source.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TriggerControl {
    first: TriggerExpression,
    following: Vec<TriggerExpression>,
}

impl TriggerControl {
    pub(crate) const fn new(first: TriggerExpression, following: Vec<TriggerExpression>) -> Self {
        Self { first, following }
    }

    /// Transform only static helper references during hierarchy specialization.
    /// # Errors
    /// An expression cannot be rewritten in the specialized occurrence.
    pub fn map_expressions(&mut self, mut map: impl FnMut(&str) -> Result<String>) -> Result<()> {
        self.first.map_expressions(&mut map)?;
        for expression in &mut self.following {
            expression.map_expressions(&mut map)?;
        }
        Ok(())
    }

    /// The expressions in source order, including superseded clauses.
    pub fn expressions(&self) -> impl Iterator<Item = &TriggerExpression> {
        std::iter::once(&self.first).chain(&self.following)
    }

    /// Substitute static groups and admit every clause in occurrence order.
    /// Static resolution returns None only for a failed scalar substitution;
    /// budget/cancellation failures must propagate. Runtime admission must
    /// use intrinsic-only trigger scope and validate all voltage-node reads.
    /// It must not evaluate the control or resolve current-device references
    /// in superseded clauses. Resolve current reads on the returned last law.
    /// # Errors
    /// Failed substitution without runtime fallback, or failed admission.
    pub fn bind<T>(
        &self,
        budget: &WorkBudget,
        mut resolve_static: impl FnMut(&str) -> Result<Option<f64>>,
        mut admit_runtime: impl FnMut(&str) -> Result<T>,
    ) -> Result<T> {
        let mut bind = |expression: &TriggerExpression| {
            let mut output = String::new();
            expression.render(&mut output, budget, &mut resolve_static)?;
            admit_runtime(&output)
        };
        let mut active = bind(&self.first)?;
        for expression in &self.following {
            active = bind(expression)?;
        }
        Ok(active)
    }

    /// An exact threshold comparison defines the trigger's Boolean value.
    pub const THRESHOLD: f64 = 0.5;

    /// Convert a runtime control value into its enabled state.
    ///
    /// # Errors
    /// The control value is not finite.
    pub fn enabled(value: f64) -> Result<bool> {
        ensure!(value.is_finite(), "nonfinite source trigger control");
        Ok(value > Self::THRESHOLD)
    }
}

/// Accepted state of a source's reset-and-restart clock.
///
/// Disabled sources hold their right-sided time-zero waveform value, and
/// have no time-dependent forcing events. A rising transition establishes a
/// new origin at the localized event time; a falling transition resets it.
/// A transition returns a new state, so rejected trials cannot mutate history.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub enum TriggerClock {
    #[default]
    Disabled,
    Running {
        origin: f64,
    },
}

impl TriggerClock {
    /// Apply a localized control observation without changing the prior state.
    ///
    /// # Errors
    /// Nonfinite input or time preceding the running clock's origin.
    pub fn transition(self, time: f64, control: f64) -> Result<Self> {
        self.local_time(time)?;
        Ok(if TriggerControl::enabled(control)? {
            match self {
                Self::Disabled => Self::Running { origin: time },
                Self::Running { .. } => self,
            }
        } else {
            Self::Disabled
        })
    }

    /// Return elapsed time, or no elapsed-time law while disabled.
    ///
    /// # Errors
    /// Nonfinite time or an invalid/unrepresentable running clock.
    pub fn local_time(self, time: f64) -> Result<Option<f64>> {
        ensure!(time.is_finite(), "nonfinite source trigger time");
        match self {
            Self::Disabled => Ok(None),
            Self::Running { origin } => {
                let elapsed = time - origin;
                ensure!(
                    elapsed.is_finite() && elapsed >= 0.,
                    "invalid source trigger elapsed time"
                );
                Ok(Some(elapsed))
            }
        }
    }
}

/// Dialect-neutral resolved source forcing.
///
/// Waveform coefficients are numeric; only a triggered law's separate
/// runtime control expression needs occurrence-specific electrical binding.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "kebab-case")]
pub enum Forcing {
    Exponential(ExponentialForcing),
    ExponentialDefaults(ExponentialDefaults),
    StructuredPwl(PwlProgram),
    Triggered {
        control: TriggerControl,
        waveform: Box<Self>,
    },
    PiecewiseLinear {
        knots: Vec<Knot>,
        repeat: Option<Repeat>,
    },
    Sine {
        offset: f64,
        amplitude: f64,
        frequency: f64,
        delay: f64,
        damping: f64,
        /// Phase in degrees, independent of the delay.
        phase: f64,
        hold_before_delay: bool,
        /// Optional elapsed-time cap; the sine holds its endpoint thereafter.
        /// A negative cap is meaningful for a signed-frequency source.
        stop_after: Option<f64>,
    },
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ResolvedWaveform {
    /// Operating-point bias, honoring an explicit source DC override.
    pub dc: f64,
    pub forcing: Forcing,
    pub idle_in_pop: bool,
}

fn scalar(expression: &str, resolve: &mut impl FnMut(&str) -> Result<f64>) -> Result<f64> {
    let value = resolve(expression).with_context(|| format!("waveform expression {expression}"))?;
    ensure!(
        value.is_finite(),
        "nonfinite waveform expression {expression}"
    );
    Ok(value)
}

fn flag(expression: &str, resolve: &mut impl FnMut(&str) -> Result<f64>) -> Result<bool> {
    Ok(scalar(expression, resolve)? != 0.)
}

impl Period {
    fn resolve(&self, resolve: &mut impl FnMut(&str) -> Result<f64>) -> Result<f64> {
        let period = match self {
            Self::Seconds(value) => scalar(value, resolve)?,
            Self::Frequency(value) => 1. / scalar(value, resolve)?,
        };
        ensure!(
            period.is_finite() && period > 0.,
            "waveform period must be finite and positive"
        );
        Ok(period)
    }
}

fn optional(
    expression: Option<&str>,
    default: f64,
    resolve: &mut impl FnMut(&str) -> Result<f64>,
) -> Result<f64> {
    expression.map_or(Ok(default), |text| scalar(text, resolve))
}

impl PulseEdges {
    fn resolve(
        &self,
        period: f64,
        resolve: &mut impl FnMut(&str) -> Result<f64>,
    ) -> Result<[f64; 3]> {
        match self {
            Self::Rectangular { duty } => {
                let duty = scalar(duty, resolve)?;
                ensure!(
                    duty > 0. && duty < 1.,
                    "rectangular pulse duty ratio must lie in (0,1)"
                );
                let width = period * duty;
                ensure!(
                    width > 0. && width < period,
                    "rectangular pulse width cannot be resolved in its period"
                );
                Ok([0., width, 0.])
            }
            Self::Trapezoidal {
                rise,
                width,
                fall,
                positive_slopes,
            } => {
                let rise = optional(rise.as_deref(), period / 1000., resolve)?;
                let fall = optional(fall.as_deref(), rise, resolve)?;
                let width = optional(width.as_deref(), (period - rise - fall) / 2., resolve)?;
                ensure!(
                    rise >= 0. && width >= 0. && fall >= 0.,
                    "negative pulse duration"
                );
                ensure!(
                    !positive_slopes || (rise > 0. && fall > 0.),
                    "pulse slopes must be positive"
                );
                Ok([rise, width, fall])
            }
        }
    }
}

/// Collapse coincident transitions in declaration order, retaining both
/// exterior limits. Intermediate zero-duration levels carry no area.
fn knots(points: impl IntoIterator<Item = (f64, f64)>) -> Result<Vec<Knot>> {
    let mut knots: Vec<Knot> = Vec::new();
    for (time, value) in points {
        ensure!(
            time.is_finite() && value.is_finite(),
            "nonfinite waveform point"
        );
        if let Some(last) = knots.last_mut() {
            ensure!(time >= last.time, "waveform times must be nondecreasing");
            if time <= last.time {
                last.right = value;
                continue;
            }
        }
        knots.push(Knot {
            time,
            left: value,
            right: value,
        });
    }
    ensure!(!knots.is_empty(), "waveform has no points");
    Ok(knots)
}

/// Move the final knot's incoming limit to the beginning of the cycle.
/// The end point is not an additional event in the repeating timeline.
fn cycle_knots(points: impl IntoIterator<Item = (f64, f64)>) -> Result<Vec<Knot>> {
    let mut result = knots(points)?;
    let end = result.pop().context("empty periodic waveform")?;
    let first = result
        .first_mut()
        .context("periodic waveform needs a nonzero interval")?;
    first.left = end.left;
    Ok(result)
}

fn repeat(period: f64, delay: f64, hold: bool, first: f64) -> Repeat {
    if hold && delay > 0. {
        Repeat {
            period,
            origin: delay,
            hold: Some(first),
            limit: None,
        }
    } else {
        let remainder = delay % period;
        let origin = if remainder.abs() > period * 0.5 {
            remainder.signum().mul_add(-period, remainder)
        } else {
            remainder
        };
        Repeat {
            period,
            origin: if origin == 0. { 0. } else { origin },
            hold: None,
            limit: None,
        }
    }
}

fn pulse_forcing(
    spec: &PulseSpec,
    resolve: &mut impl FnMut(&str) -> Result<f64>,
) -> Result<Forcing> {
    let period = spec.period.resolve(resolve)?;
    let first = scalar(&spec.first, resolve)?;
    let second = scalar(&spec.second, resolve)?;
    let delay = scalar(&spec.delay, resolve)?;
    let hold = flag(&spec.hold_before_delay, resolve)?;
    let [rise, width, fall] = spec.edges.resolve(period, resolve)?;
    let knots = pulse_knots(first, second, rise, width, fall, period)?;
    Ok(Forcing::PiecewiseLinear {
        knots,
        repeat: Some(repeat(period, delay, hold, first)),
    })
}

fn pulse_knots(
    first: f64,
    second: f64,
    rise: f64,
    width: f64,
    fall: f64,
    period: f64,
) -> Result<Vec<Knot>> {
    let high_end = rise + width;
    let end = high_end + fall;
    // At a full-period boundary two rounded additions can produce one
    // final ULP beyond the period. Never insert an artificial idle edge.
    ensure!(
        rise <= period && end.is_finite() && end <= period.next_up(),
        "pulse rise, width and fall exceed period"
    );
    let end = end.min(period);
    let high_end = high_end.min(period);
    ensure!(
        (width <= 0. || high_end > rise) && (fall <= 0. || end > high_end),
        "pulse duration is smaller than a representable interval"
    );
    Ok(if end == 0. {
        vec![Knot {
            time: 0.,
            left: first,
            right: first,
        }]
    } else {
        cycle_knots([
            (0., first),
            (rise, second),
            (high_end, second),
            (end, first),
            (period, first),
        ])?
    })
}

fn pwl_forcing(
    segments: &str,
    points: &[SymbolicPoint],
    resolve: &mut impl FnMut(&str) -> Result<f64>,
) -> Result<Forcing> {
    let count = scalar(segments, resolve)?;
    // Compare exact structural arity, not a truncating float->int cast.
    let declared = u32::try_from(points.len().saturating_sub(1)).context("too many PWL points")?;
    ensure!(
        declared > 0 && count.to_bits() == f64::from(declared).to_bits(),
        "PWL segment count does not match its point declarations"
    );
    let points = points
        .iter()
        .map(|point| {
            Ok((
                scalar(&point.time, resolve)?,
                scalar(&point.value, resolve)?,
            ))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(Forcing::PiecewiseLinear {
        knots: knots(points)?,
        repeat: None,
    })
}

impl WaveformSpec {
    /// Resolve the occurrence's symbolic time-domain law and check all
    /// physical domain constraints after parameter evaluation.
    ///
    /// # Errors
    /// Invalid timing, unresolved symbols, nonfinite coordinates, or
    /// an inconsistent structural point count.
    pub fn resolve(&self, mut resolve: impl FnMut(&str) -> Result<f64>) -> Result<Forcing> {
        match self {
            Self::Qspice(spec) => spec.forcing(&mut resolve),
            Self::Ltspice(spec) => spec.resolve(&mut resolve),
            Self::LtspiceTriggered { waveform, control } => Ok(Forcing::Triggered {
                control: control.clone(),
                waveform: Box::new(waveform.resolve(&mut resolve)?),
            }),
            Self::Pulse(spec) => pulse_forcing(spec, &mut resolve),
            Self::Saw {
                first,
                last,
                period,
                delay,
                hold_before_delay,
            } => {
                let period = period.resolve(&mut resolve)?;
                let first = scalar(first, &mut resolve)?;
                let last = scalar(last, &mut resolve)?;
                let delay = scalar(delay, &mut resolve)?;
                let hold = flag(hold_before_delay, &mut resolve)?;
                Ok(Forcing::PiecewiseLinear {
                    knots: vec![Knot {
                        time: 0.,
                        left: last,
                        right: first,
                    }],
                    repeat: Some(repeat(period, delay, hold, first)),
                })
            }
            Self::PiecewiseLinear { segments, points } => {
                pwl_forcing(segments, points, &mut resolve)
            }
            Self::Sine {
                offset,
                amplitude,
                frequency,
                delay,
                damping,
                hold_before_delay,
            } => {
                let frequency = scalar(frequency, &mut resolve)?;
                let amplitude = scalar(amplitude, &mut resolve)?;
                ensure!(
                    frequency > 0. && amplitude >= 0.,
                    "invalid sine frequency or amplitude"
                );
                let delay = match delay {
                    SineDelay::Seconds(text) => scalar(text, &mut resolve)?,
                    SineDelay::Degrees(text) => (scalar(text, &mut resolve)? / 360.) / frequency,
                };
                ensure!(delay.is_finite(), "sine delay overflows");
                Ok(Forcing::Sine {
                    offset: scalar(offset, &mut resolve)?,
                    amplitude,
                    frequency,
                    delay,
                    damping: scalar(damping, &mut resolve)?,
                    phase: 0.,
                    hold_before_delay: flag(hold_before_delay, &mut resolve)?,
                    stop_after: None,
                })
            }
        }
    }
}

// Startup is evaluated here, not by a transient evaluator in preprocessing.
fn affine(left: f64, right: f64, fraction: f64) -> f64 {
    left.mul_add(1. - fraction, right * fraction)
}

fn startup_pwl(knots: &[Knot], repeat: Option<Repeat>) -> Result<f64> {
    let first = knots.first().context("empty resolved waveform")?;
    let last = knots.last().context("empty resolved waveform")?;
    let (time, shift) = if let Some(cycle) = repeat {
        if let Some(limit) = cycle.limit
            && limit.time <= 0.
        {
            return Ok(limit.value);
        }
        if let Some(hold) = cycle.hold {
            return Ok(hold);
        }
        // Before a positive ungated origin, use the preceding cycle with
        // its endpoint at zero. Forming period-origin loses tiny delays.
        (
            -cycle.origin,
            if cycle.origin > 0. { -cycle.period } else { 0. },
        )
    } else {
        (0., 0.)
    };
    if time < first.time + shift {
        return Ok(first.left);
    }
    let upper = knots.partition_point(|knot| knot.time + shift <= time);
    let left = knots[upper - 1];
    let right = if let Some(right) = knots.get(upper) {
        *right
    } else if let Some(cycle) = repeat {
        Knot {
            time: cycle.period,
            left: first.left,
            right: first.right,
        }
    } else {
        return Ok(last.right);
    };
    let left_time = left.time + shift;
    let right_time = right.time + shift;
    let span = right_time - left_time;
    if shift < 0. {
        return Ok(affine(right.left, left.right, (right_time - time) / span));
    }
    let fraction = if span.is_finite() {
        (time - left_time) / span
    } else {
        left_time.mul_add(-0.5, time * 0.5) / left_time.mul_add(-0.5, right_time * 0.5)
    };
    Ok(affine(left.right, right.left, fraction))
}

impl Forcing {
    /// Right-sided time-zero forcing, with pre-delay hold applied.
    ///
    /// # Errors
    /// Invalid resolved knots or a nonfinite startup value.
    fn startup(&self) -> Result<f64> {
        let value = match self {
            Self::PiecewiseLinear { knots, repeat } => startup_pwl(knots, *repeat)?,
            Self::StructuredPwl(program) => program.value_at(0., true)?,
            Self::Triggered { waveform, .. } => waveform.startup()?,
            Self::Exponential(exponential) => exponential.startup(),
            Self::ExponentialDefaults(_) => {
                anyhow::bail!("exponential startup requires bound transient timing")
            }
            Self::Sine {
                offset,
                amplitude,
                frequency,
                delay,
                damping,
                phase,
                hold_before_delay,
                stop_after,
            } => {
                let elapsed = if *hold_before_delay && *delay >= 0. {
                    0.
                } else {
                    stop_after.map_or(-delay, |stop| (-delay).min(stop))
                };
                if *amplitude == 0. {
                    *offset
                } else {
                    let angle = (elapsed * frequency % 1.)
                        .mul_add(std::f64::consts::TAU, phase.to_radians());
                    (amplitude * (-damping * elapsed).exp()).mul_add(angle.sin(), *offset)
                }
            }
        };
        ensure!(value.is_finite(), "nonfinite waveform startup value");
        Ok(value)
    }
    fn dc_value(&self) -> Result<f64> {
        match self {
            Self::ExponentialDefaults(defaults) => defaults.dc_value(),
            Self::Triggered { waveform, .. } => waveform.dc_value(),
            _ => self.startup(),
        }
    }

    fn bind_transient(self, max_step: f64) -> Result<Self> {
        Ok(match self {
            Self::ExponentialDefaults(defaults) => {
                Self::Exponential(defaults.bind_transient(max_step)?)
            }
            Self::Triggered { control, waveform } => Self::Triggered {
                control,
                waveform: Box::new(waveform.bind_transient(max_step)?),
            },
            forcing => forcing,
        })
    }
}

impl ResolvedWaveform {
    /// Source-defined transient initial value, independent of DC override.
    ///
    /// # Errors
    /// The forcing needs analysis timing or has an invalid startup value.
    pub fn startup(&self) -> Result<f64> {
        self.forcing.startup()
    }

    /// Bind a deferred law without changing its independent DC bias.
    ///
    /// # Errors
    /// Invalid transient timing or forcing.
    pub fn bind_transient(mut self, max_step: f64) -> Result<Self> {
        self.forcing = self.forcing.bind_transient(max_step)?;
        self.startup()?;
        Ok(self)
    }
}

impl PreparedWaveform {
    /// Bind this declaration in the actual elaborated occurrence's scope.
    ///
    /// # Errors
    /// Invalid or unbound waveform expressions and timing.
    pub fn resolve(
        &self,
        mut resolve: impl FnMut(&str) -> Result<f64>,
    ) -> Result<ResolvedWaveform> {
        let forcing = self.spec.resolve(&mut resolve)?;
        let default_dc = forcing.dc_value()?;
        let dc = optional(self.dc_override.as_deref(), default_dc, &mut resolve)?;
        let idle_in_pop = flag(&self.idle_in_pop, &mut resolve)?;
        Ok(ResolvedWaveform {
            dc,
            forcing,
            idle_in_pop,
        })
    }
}

/// Verify that every source declaration binds exactly one emitted independent
/// source in its recorded artifact and lexical definition scope.
///
/// # Errors
/// Duplicate metadata, missing source, or ambiguous emitted source identity.
pub fn validate_artifact(
    declarations: &[PreparedSource],
    artifact: &str,
    bytes: &[u8],
    budget: &WorkBudget,
) -> Result<()> {
    use std::collections::BTreeMap;
    budget.charge(Resource::EvaluationSteps, declarations.len())?;
    let mut expected = BTreeMap::new();
    for declaration in declarations.iter().filter(|item| item.artifact == artifact) {
        budget.charge(Resource::GeneratedNodes, 1)?;
        charge_scope(&declaration.scope, declaration.source.len(), budget)?;
        let scope = declaration
            .scope
            .iter()
            .map(|name| name.to_ascii_lowercase())
            .collect::<Vec<_>>();
        ensure!(
            !matches!(
                declaration.kind,
                PreparedSourceKind::ValidateVoltageControls(_)
            ) || declaration
                .source
                .as_bytes()
                .first()
                .is_some_and(|byte| byte.eq_ignore_ascii_case(&b'V')),
            "validation-only trigger controls require a voltage source"
        );
        let key = (scope, declaration.source.to_ascii_lowercase());
        ensure!(
            expected.insert(key, false).is_none(),
            "duplicate waveform declaration {}",
            declaration.source
        );
    }
    if expected.is_empty() {
        return Ok(());
    }
    let mut scope = Vec::new();
    let mut control = false;
    budget.charge(Resource::ScannedBytes, bytes.len())?;
    for statement in crate::lexical::statements(bytes)? {
        budget.charge(Resource::Statements, 1)?;
        let text = std::str::from_utf8(&statement.text)?;
        let mut fields = text.split_ascii_whitespace();
        let Some(first) = fields.next() else { continue };
        if first.eq_ignore_ascii_case(".control") {
            control = true;
        } else if first.eq_ignore_ascii_case(".endc") {
            control = false;
        } else if !control && first.eq_ignore_ascii_case(".subckt") {
            budget.check_depth(scope.len().saturating_add(1))?;
            scope.push(
                fields
                    .next()
                    .context("missing emitted waveform scope")?
                    .to_ascii_lowercase(),
            );
        } else if !control && first.eq_ignore_ascii_case(".ends") {
            ensure!(scope.pop().is_some(), "unmatched emitted .ends");
        } else if !control
            && first
                .as_bytes()
                .first()
                .is_some_and(|byte| matches!(byte.to_ascii_uppercase(), b'V' | b'I'))
        {
            charge_scope(&scope, first.len(), budget)?;
            let key = (scope.clone(), first.to_ascii_lowercase());
            if let Some(seen) = expected.get_mut(&key) {
                ensure!(!*seen, "ambiguous waveform source {first} in {scope:?}");
                *seen = true;
            }
        }
    }
    for ((scope, source), seen) in expected {
        ensure!(
            seen,
            "missing emitted waveform source {source} in {scope:?} ({artifact})"
        );
    }
    Ok(())
}

pub(crate) fn charge_scope(scope: &[String], name_bytes: usize, budget: &WorkBudget) -> Result<()> {
    budget.charge(Resource::EmittedBytes, name_bytes)?;
    budget.charge(Resource::GeneratedNodes, scope.len())?;
    for part in scope {
        budget.charge(Resource::EmittedBytes, part.len())?;
    }
    Ok(())
}
