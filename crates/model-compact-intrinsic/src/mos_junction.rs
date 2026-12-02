//! MOS junction geometry, resistance preparation and constitutive primitives.
//!
//! The input lengths and explicit areas already include any source-level
//! unit/global scaling. Lithographic width scaling is applied here only
//! where the chosen physical geometry rule requires it. Outputs describe
//! one device, before parallel instance multiplicity. See HSPICE MOSFET
//! Models Manual X-2005.09, pp. 44–54 and 403–404, for the distinct
//! explicit, width-normalized and folded diffusion geometries.
//!
//! The constitutive primitives operate on prepared coefficients. They do not
//! select a complete model revision or resolve source-specific defaults.

use crate::ModelError;
use model_kernel_api::taylor::{
    GuardPredicate, GuardRecorder,
    arithmetic::{Lift, Scalar},
};

use std::cmp::Ordering;

mod berkeley;
mod bsim4;
mod bsim4_layout;
mod linear_reverse;
mod temperature;
pub use berkeley::NativeBsim3Acm;
pub use berkeley::{
    Bsim3BerkeleyJunction, Bsim3JunctionModel, Bsim3JunctionRules, Bsim3KneeReference, ForwardKnee,
    PreparedBsim3Junction, PreparedBsim3JunctionModel,
};
pub use bsim4::{
    Bsim4DiodeLaw, Bsim4JunctionComponent, Bsim4JunctionGeometry, Bsim4JunctionModel,
    Bsim4JunctionPerimeter, Bsim4Revision, Bsim4Tunneling, PreparedBsim4Junction,
};
pub use bsim4_layout::{
    Bsim4DiffusionOverrides, Bsim4NativeDiffusion, Bsim4NativeLayout, Bsim4PerimeterMode,
};
pub use linear_reverse::{
    MosDepletionThermalLaw, MosJunctionBandgap, MosLinearReverseGeometry, MosLinearReverseModel,
    MosLinearReverseTemperature, PreparedMosLinearReverseJunction, PreparedMosLinearReverseLaw,
};
pub use temperature::{
    Bsim3JunctionTemperature, MosDepletionTemperatureCoefficients, mos_resistance_at_temperature,
};

/// Dialect-neutral prepared physical junction for a BSIM4 terminal.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PreparedBsim4PhysicalJunction {
    Berkeley(PreparedBsim4Junction),
    LinearReverse(PreparedMosLinearReverseLaw),
}

impl PreparedBsim4PhysicalJunction {
    /// Evaluate physical current, storage, and their voltage derivatives.
    ///
    /// # Errors
    /// Invalid voltage or nonrepresentable physical output.
    pub fn evaluate(&self, voltage_v: f64) -> Result<MosJunctionPoint, ModelError> {
        self.evaluate_law(voltage_v, 0, &mut GuardRecorder::disabled())
    }

    /// Evaluate current and storage with a shared scalar or Taylor germ.
    /// Reserves fourteen consecutive guard identifiers from `site`.
    /// # Errors
    /// Nonfinite voltage or nonrepresentable physical output.
    pub fn evaluate_law<S: Scalar>(
        &self,
        voltage_v: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<MosJunctionPoint<S>, ModelError> {
        match self {
            Self::Berkeley(law) => law.evaluate_law(voltage_v, site, guards),
            Self::LinearReverse(law) => law.evaluate_law(voltage_v, site, guards),
        }
    }
}

/// Zero-bias area capacitance of a one-sided abrupt junction.
///
/// The default MOS depletion density is derived from the nominal substrate
/// concentration, permittivity and contact potential, not from a channel
/// width or an occurrence's diffusion area.
///
/// # Errors
/// Invalid physical inputs or a nonrepresentable capacitance density.
pub fn mos_abrupt_junction_area_capacitance(
    permittivity_f_per_m: f64,
    doping_per_m3: f64,
    contact_potential_v: f64,
) -> Result<f64, ModelError> {
    const ELEMENTARY_CHARGE_C: f64 = 1.602_176_634e-19;
    let permittivity = positive(permittivity_f_per_m, "MOS substrate permittivity")?;
    let doping = nonnegative(doping_per_m3, "MOS substrate doping")?;
    let potential = positive(contact_potential_v, "MOS junction contact potential")?;
    nonnegative(
        (0.5 * ELEMENTARY_CHARGE_C).sqrt()
            * permittivity.sqrt()
            * (doping.sqrt() / potential.sqrt()),
        "MOS abrupt junction area capacitance density",
    )
}

/// Geometry law for the bottom and sidewall junction measures.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum MosDiffusionRule {
    /// Explicit areas/perimeters are already physical; missing values are zero.
    ExplicitPhysical,
    /// Explicit areas/perimeters additionally scale with lithographic width.
    ExplicitLithographic,
    /// The bottom density is per unit width, not per square metre.
    WidthNormalized,
    /// Omitted geometry is calculated for an isolated two-sided contact.
    Isolated,
    /// The terminal may share a contact; the perimeter excludes the gate edge.
    Stacked,
}

/// Per-terminal instance inputs. `None` and `Some(0.)` are distinct.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct MosDiffusionTerminal {
    pub area_m2: Option<f64>,
    pub perimeter_m: Option<f64>,
    pub shared: bool,
}

/// Per-device physical dimensions, before the model's width multiplier.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MosDiffusionDimensions {
    pub width_m: f64,
    pub width_multiplier: f64,
    pub width_offset_m: f64,
    pub heavy_diffusion_m: f64,
}

/// Bottom junction density must use the corresponding dimensional unit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MosBottomMeasure<P = f64> {
    AreaM2(P),
    WidthM(P),
}

/// Prepared geometry for one drain or source. No multiplicity is folded in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MosDiffusionGeometry<P = f64> {
    pub bottom: MosBottomMeasure<P>,
    pub perimeter_m: P,
}

/// The relationship between the sidewall and gate-edge capacitance measures.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum MosSidewallRule {
    /// All perimeter contributes to the ordinary sidewall.
    EntirePerimeter,
    /// The gate edge occupies up to the supplied electrical gate width.
    SplitPerimeter,
    /// The perimeter excludes the gate edge; the full gate edge is additional.
    AdditionalGateEdge,
}

/// Separate length weights for independent sidewall and gate-edge densities.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MosSidewallLengths<P = f64> {
    pub sidewall_m: P,
    pub gate_edge_m: P,
}

fn nonnegative<P: Scalar>(value: P, name: &'static str) -> Result<P, ModelError> {
    if value.is_finite() && matches!(value.compare(0.), Some(Ordering::Equal | Ordering::Greater)) {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

fn positive<P: Scalar>(value: P, name: &'static str) -> Result<P, ModelError> {
    if value.is_finite() && value.value() > 0. {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

impl MosDiffusionDimensions {
    /// Effective diffusion width, distinct from the intrinsic channel width.
    ///
    /// # Errors
    /// Invalid dimensions or nonfinite/nonpositive resulting width.
    pub fn diffusion_width(self) -> Result<f64, ModelError> {
        positive(self.width_m, "drawn MOS diffusion width")?;
        positive(self.width_multiplier, "MOS diffusion width multiplier")?;
        positive(
            self.width_m
                .mul_add(self.width_multiplier, self.width_offset_m),
            "effective MOS diffusion width",
        )
    }

    fn heavy_length(self) -> Result<f64, ModelError> {
        nonnegative(self.heavy_diffusion_m, "heavy MOS diffusion length")?;
        nonnegative(
            self.heavy_diffusion_m * self.width_multiplier,
            "effective heavy MOS diffusion length",
        )
    }
}

/// Prepare one junction's geometry, preserving explicitly zero dimensions.
///
/// `Isolated` is also the geometry calculation used by BSIM3 Berkeley
/// junctions when the source explicitly selects automatic area calculation.
/// Its use does not select a particular current or charge law.
///
/// # Errors
/// Invalid geometry, multipliers or nonrepresentable results.
pub fn prepare_mos_diffusion(
    rule: MosDiffusionRule,
    dimensions: MosDiffusionDimensions,
    terminal: MosDiffusionTerminal,
) -> Result<MosDiffusionGeometry, ModelError> {
    if rule == MosDiffusionRule::WidthNormalized {
        let width = dimensions.diffusion_width()?;
        return Ok(MosDiffusionGeometry {
            bottom: MosBottomMeasure::WidthM(nonnegative(
                width * dimensions.width_multiplier,
                "MOS bottom width",
            )?),
            perimeter_m: width,
        });
    }
    let area = terminal
        .area_m2
        .map(|area| nonnegative(area, "MOS junction area"))
        .transpose()?;
    let perimeter = terminal
        .perimeter_m
        .map(|length| nonnegative(length, "MOS junction perimeter"))
        .transpose()?;
    if rule == MosDiffusionRule::ExplicitPhysical {
        return Ok(MosDiffusionGeometry {
            bottom: MosBottomMeasure::AreaM2(area.unwrap_or_default()),
            perimeter_m: perimeter.unwrap_or_default(),
        });
    }
    let multiplier = positive(
        dimensions.width_multiplier,
        "MOS diffusion width multiplier",
    )?;
    let (default_area, default_perimeter) = match rule {
        MosDiffusionRule::ExplicitLithographic => (0., 0.),
        MosDiffusionRule::Isolated | MosDiffusionRule::Stacked => {
            let width = dimensions.diffusion_width()?;
            let heavy = dimensions.heavy_length()?;
            match (rule, terminal.shared) {
                (MosDiffusionRule::Stacked, true) => (heavy * width, 2. * heavy),
                (MosDiffusionRule::Stacked, false) => {
                    (2. * heavy * width, 4.0f64.mul_add(heavy, width))
                }
                _ => (2. * heavy * width, 2.0f64.mul_add(width, 4. * heavy)),
            }
        }
        _ => {
            return Err(ModelError::InvalidPhysicalParameter(
                "MOS diffusion geometry rule",
            ));
        }
    };
    let area = area.map_or(default_area, |value| value * multiplier * multiplier);
    let perimeter = perimeter.map_or(default_perimeter, |value| value * multiplier);
    Ok(MosDiffusionGeometry {
        bottom: MosBottomMeasure::AreaM2(nonnegative(area, "effective MOS junction area")?),
        perimeter_m: nonnegative(perimeter, "effective MOS junction perimeter")?,
    })
}

impl<P: Scalar> MosDiffusionGeometry<P> {
    /// Resolve separate sidewall lengths using the gate width appropriate to
    /// the selected charge law (which can differ from the diffusion width).
    ///
    /// # Errors
    /// Invalid perimeter or gate width.
    pub fn sidewall_lengths(
        self,
        rule: MosSidewallRule,
        gate_width_m: P,
    ) -> Result<MosSidewallLengths<P>, ModelError> {
        let perimeter = nonnegative(self.perimeter_m, "MOS junction perimeter")?;
        let (sidewall, gate) = match rule {
            MosSidewallRule::EntirePerimeter => (perimeter, P::constant(0.)),
            MosSidewallRule::SplitPerimeter => {
                let width = nonnegative(gate_width_m, "MOS junction gate width")?;
                let gate = if width.compare_to(perimeter) == Some(Ordering::Greater) {
                    perimeter
                } else {
                    width
                };
                (perimeter - gate, gate)
            }
            MosSidewallRule::AdditionalGateEdge => (
                perimeter,
                nonnegative(gate_width_m, "MOS junction gate width")?,
            ),
        };
        Ok(MosSidewallLengths {
            sidewall_m: sidewall,
            gate_edge_m: gate,
        })
    }
}

/// Series-resistance law, independent of the diode geometry/current law.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum MosSeriesResistanceRule {
    /// Sheet resistance only (no direct or contact resistance).
    SheetOnly,
    /// Sheet squares, or the explicit terminal resistance if that term is zero.
    Explicit,
    /// Light diffusion plus the supplied/default number of squares.
    WidthDependent,
    /// Light diffusion plus explicit or automatically calculated heavy squares.
    AutomaticSquares,
    /// Direct resistance plus sheet squares (ASPEC with zero LDIF).
    DirectContact,
}

/// Resistance coefficients for one terminal, before parallel multiplicity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MosSeriesResistance {
    pub terminal_resistance: f64,
    pub sheet_resistance_ohm_per_square: f64,
    pub contact_resistance_ohm: f64,
    pub squares: Option<f64>,
    pub default_squares: f64,
    /// Total light diffusion path, including any lateral diffusion (LD + LDIF).
    pub light_path_m: f64,
}

impl MosSeriesResistance {
    /// Calculate the physical single-device series resistance in ohms.
    /// Apply a separate temperature law and divide by the number of parallel
    /// instances only at the consuming topology/preparation boundary.
    ///
    /// # Errors
    /// Invalid coefficients or nonrepresentable/nonphysical resistance.
    pub fn prepare(
        self,
        rule: MosSeriesResistanceRule,
        dimensions: MosDiffusionDimensions,
    ) -> Result<f64, ModelError> {
        let terminal = nonnegative(self.terminal_resistance, "MOS terminal resistance")?;
        let sheet = nonnegative(self.sheet_resistance_ohm_per_square, "MOS sheet resistance")?;
        let contact = nonnegative(self.contact_resistance_ohm, "MOS contact resistance")?;
        let explicit = self
            .squares
            .map(|value| nonnegative(value, "MOS terminal squares"))
            .transpose()?;
        let squares = || {
            nonnegative(
                explicit.unwrap_or(self.default_squares),
                "MOS terminal squares",
            )
        };
        let resistance = match rule {
            MosSeriesResistanceRule::SheetOnly => {
                return nonnegative(squares()? * sheet, "MOS sheet resistance");
            }
            MosSeriesResistanceRule::Explicit => {
                let sheet_term = squares()? * sheet;
                if sheet_term > 0. {
                    sheet_term
                } else {
                    terminal
                }
            }
            MosSeriesResistanceRule::DirectContact => squares()?.mul_add(sheet, terminal),
            MosSeriesResistanceRule::WidthDependent | MosSeriesResistanceRule::AutomaticSquares => {
                let width = dimensions.diffusion_width()?;
                let light = nonnegative(self.light_path_m, "light MOS diffusion length")?;
                let squares = match (rule, explicit) {
                    (MosSeriesResistanceRule::AutomaticSquares, None) => {
                        dimensions.heavy_length()? / width
                    }
                    _ => squares()?,
                };
                squares.mul_add(sheet, light / width * terminal)
            }
        };
        nonnegative(resistance + contact, "MOS series resistance")
    }
}

/// Occurrence-specific terminal parameters. Resistance squares and explicit
/// diffusion geometry retain their presence flags.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MosJunctionOccurrence {
    pub dimensions: MosDiffusionDimensions,
    pub terminal: MosDiffusionTerminal,
    /// Electrical width used for the sidewall/gate-edge split.
    pub gate_width_m: f64,
    pub series: MosSeriesResistance,
    /// Terminal-specific temperature coefficient of the entire series resistance.
    pub resistance_temperature_per_k: f64,
    pub operating_temperature_k: f64,
}

impl MosJunctionOccurrence {
    fn prepare_resistance(
        self,
        rule: MosSeriesResistanceRule,
        nominal_temperature_k: f64,
    ) -> Result<f64, ModelError> {
        mos_resistance_at_temperature(
            self.series.prepare(rule, self.dimensions)?,
            self.resistance_temperature_per_k,
            nominal_temperature_k,
            self.operating_temperature_k,
        )
    }
}

/// The physical constitutive law selected at preparation, independent of source syntax.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PreparedMosJunction {
    BerkeleyBsim3(PreparedBsim3Junction),
    LinearReverse(PreparedMosLinearReverseJunction),
}

impl PreparedMosJunction {
    /// Single-device series resistance before parallel multiplicity.
    #[must_use = "the solver uses the resistance for topology and stamping"]
    pub const fn resistance_ohm(&self) -> f64 {
        match self {
            Self::BerkeleyBsim3(junction) => junction.resistance_ohm(),
            Self::LinearReverse(junction) => junction.resistance_ohm(),
        }
    }

    /// Evaluate current and charge, with analytic voltage derivatives.
    ///
    /// # Errors
    /// Nonfinite voltage or nonrepresentable physical output.
    pub fn evaluate(&self, voltage_v: f64) -> Result<MosJunctionPoint, ModelError> {
        self.evaluate_law(voltage_v, 0, &mut GuardRecorder::disabled())
    }

    pub(crate) fn evaluate_law<S: Scalar>(
        &self,
        voltage_v: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<MosJunctionPoint<S>, ModelError> {
        match self {
            Self::BerkeleyBsim3(junction) => junction.evaluate_law(voltage_v, site, guards),
            Self::LinearReverse(junction) => junction.evaluate_law(voltage_v, site, guards),
        }
    }
}

/// One zero-bias capacitance contribution with a power-law depletion region
/// below zero bias and its tangent continuation above zero bias.
///
/// Geometry and temperature correction are applied before construction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MosDepletionComponent<P = f64> {
    capacitance_f: P,
    potential_v: P,
    grading: P,
}

/// Stored depletion charge and its voltage derivative, relative to zero bias.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MosDepletionPoint<S = f64> {
    pub charge_c: S,
    pub capacitance_f: S,
}

const fn finite(value: f64, name: &'static str) -> Result<f64, ModelError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

fn finite_law<S: Scalar>(value: S, name: &'static str) -> Result<S, ModelError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

fn nonnegative_law<S: Scalar>(value: S, name: &'static str) -> Result<S, ModelError> {
    if value.value() >= 0. {
        finite_law(value, name)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

/// The prepared depletion contributions share a single physical zero-bias
/// surface. Emit it once per terminal, not once for every geometric component.
pub fn depletion_law<S: Scalar + Lift<P>, P: Scalar>(
    voltage: S,
    components: &[MosDepletionComponent<P>],
    mut result: MosDepletionPoint<S>,
    site: u16,
    guards: &mut GuardRecorder<'_>,
) -> Result<MosDepletionPoint<S>, ModelError> {
    let reverse = guards.select(
        site,
        GuardPredicate::Less,
        voltage,
        S::constant(0.),
        components
            .iter()
            .any(|c| !c.capacitance_f.is_zero() && !c.grading.is_zero()),
    );
    for component in components {
        let point = component.evaluate_law(voltage, reverse)?;
        result.charge_c = result.charge_c + point.charge_c;
        result.capacitance_f = result.capacitance_f + point.capacitance_f;
    }
    Ok(result)
}

impl<P: Scalar> MosDepletionComponent<P> {
    /// Prepare a single bottom, sidewall, or gate-edge depletion contribution.
    ///
    /// # Errors
    /// Nonphysical capacitance, potential, or grading.
    pub fn new(capacitance_f: P, potential_v: P, grading: P) -> Result<Self, ModelError> {
        Ok(Self {
            capacitance_f: nonnegative(capacitance_f, "MOS depletion capacitance")?,
            potential_v: positive(potential_v, "MOS depletion potential")?,
            grading: nonnegative(grading, "MOS depletion grading")?,
        })
    }

    fn evaluate_law<S: Scalar + Lift<P>>(
        self,
        voltage_v: S,
        reverse: bool,
    ) -> Result<MosDepletionPoint<S>, ModelError> {
        let c0 = S::lift(self.capacitance_f);
        if c0.is_zero() {
            return Ok(MosDepletionPoint {
                charge_c: S::constant(0.),
                capacitance_f: S::constant(0.),
            });
        }
        let potential = S::lift(self.potential_v);
        let grading = S::lift(self.grading);
        let (charge, capacitance) = if reverse {
            let log = (-voltage_v / potential).ln_1p();
            let exponent = S::constant(1.) - grading;
            let scaled = log * exponent;
            let integral = if exponent.is_zero() || scaled.is_zero() {
                log
            } else if exponent.value() == 0. {
                log * scaled.exprel()
            } else {
                scaled.exp_m1() / exponent
            };
            (integral * (-c0 * potential), (log * -grading).exp() * c0)
        } else {
            let delta = (voltage_v / potential) * grading;
            (
                (voltage_v * c0) * S::constant(0.5).mul_add(delta, S::constant(1.)),
                delta.offset(1.) * c0,
            )
        };
        Ok(MosDepletionPoint {
            charge_c: finite_law(charge, "MOS depletion charge")?,
            capacitance_f: nonnegative_law(capacitance, "MOS depletion capacitance")?,
        })
    }
}

impl MosDepletionComponent {
    /// Integrate the depletion C-V law analytically. The logarithmic grading=1
    /// limit is continuous, including for nearly unity grading and tiny bias.
    ///
    /// # Errors
    /// Nonfinite voltage or nonrepresentable charge/capacitance.
    pub fn evaluate(self, voltage_v: f64) -> Result<MosDepletionPoint, ModelError> {
        finite(voltage_v, "MOS depletion voltage")?;
        self.evaluate_law(voltage_v, voltage_v < 0.)
    }
}

/// A junction with exponential forward conduction and two linear reverse
/// branches.
///
/// Unlike the Berkeley reverse diode, the reverse conductance is
/// numerically equal to the prepared saturation current, in siemens.
/// The consuming circuit supplies any artificial parallel conductance.
/// See HSPICE MOSFET Models Manual X-2005.09, pp. 55–58.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MosLinearReverseJunction {
    saturation_current_a: f64,
    emission_thermal_voltage_v: f64,
    reverse_transition_v: f64,
    deep_reverse_conductance_s: f64,
    transit_time_s: f64,
}

/// Junction current and total stored charge, with their voltage derivatives.
/// The voltage is forward-positive and all results are per device.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MosJunctionPoint<S = f64> {
    pub current_a: S,
    pub conductance_s: S,
    pub charge_c: S,
    pub capacitance_f: S,
}

impl MosLinearReverseJunction {
    /// Prepare the physical junction parameters after geometry/temperature.
    /// `emission_thermal_voltage_v` is the product of emission coefficient
    /// and thermal voltage; `reverse_slope_divisor` is the deep reverse divisor.
    ///
    /// # Errors
    /// Nonphysical coefficients or unrepresentable deep-reverse conductance.
    pub fn new(
        saturation_current_a: f64,
        emission_thermal_voltage_v: f64,
        reverse_transition_v: f64,
        reverse_slope_divisor: f64,
        transit_time_s: f64,
    ) -> Result<Self, ModelError> {
        let saturation_current_a =
            nonnegative(saturation_current_a, "MOS junction saturation current")?;
        let reverse_transition_v =
            -nonnegative(-reverse_transition_v, "MOS junction reverse transition")?;
        let divisor = positive(reverse_slope_divisor, "MOS junction reverse slope divisor")?;
        Ok(Self {
            saturation_current_a,
            emission_thermal_voltage_v: positive(
                emission_thermal_voltage_v,
                "MOS junction emission thermal voltage",
            )?,
            reverse_transition_v,
            deep_reverse_conductance_s: nonnegative(
                saturation_current_a / divisor,
                "MOS junction deep reverse conductance",
            )?,
            transit_time_s: nonnegative(transit_time_s, "MOS junction transit time")?,
        })
    }

    fn conduction<S: Scalar>(
        self,
        voltage_v: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> (S, S) {
        let saturation = self.saturation_current_a;
        if saturation == 0. {
            return (S::constant(0.), S::constant(0.));
        }
        // Both reverse boundaries use the more-positive law at a constant
        // equality; a nonconstant zero germ selects its actual right side.
        if guards.select(site, GuardPredicate::Less, voltage_v, S::constant(0.), true) {
            if guards.select(
                site + 1,
                GuardPredicate::Less,
                voltage_v,
                S::constant(self.reverse_transition_v),
                self.deep_reverse_conductance_s.to_bits() != saturation.to_bits()
                    && self.reverse_transition_v != 0.,
            ) {
                (
                    S::constant(self.deep_reverse_conductance_s).mul_add(
                        voltage_v.offset(-self.reverse_transition_v),
                        S::constant(saturation * self.reverse_transition_v),
                    ),
                    S::constant(self.deep_reverse_conductance_s),
                )
            } else {
                (voltage_v.scale(saturation), S::constant(saturation))
            }
        } else {
            let exponent = voltage_v / S::constant(self.emission_thermal_voltage_v);
            let exponential = exponent.value().exp_m1();
            let current = if exponential.is_finite() {
                saturation * exponential
            } else {
                (saturation.ln() + exponent.value()).exp() - saturation
            };
            // Weight the exponential before propagating coefficients. The
            // unweighted exponential can overflow even with finite current.
            let weighted = exponent.exp_with_value(current + saturation);
            (
                weighted.with_value(current),
                weighted / S::constant(self.emission_thermal_voltage_v),
            )
        }
    }

    /// Evaluate conduction, diffusion storage and each prepared depletion
    /// component. Derivatives at the two branch boundaries are taken from the
    /// more-positive branch, while current and charge themselves are continuous.
    /// No solver limiting, artificial conductance or instance multiplication.
    ///
    /// # Errors
    /// Nonfinite bias or nonrepresentable physical output.
    pub fn evaluate(
        self,
        voltage_v: f64,
        depletion: &[MosDepletionComponent],
    ) -> Result<MosJunctionPoint, ModelError> {
        self.evaluate_law(voltage_v, depletion, 0, &mut GuardRecorder::disabled())
    }

    fn evaluate_law<S: Scalar>(
        self,
        voltage_v: S,
        depletion: &[MosDepletionComponent],
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<MosJunctionPoint<S>, ModelError> {
        finite_law(voltage_v, "MOS junction voltage")?;
        let (current, conductance) = self.conduction(voltage_v, site, guards);
        let stored = depletion_law(
            voltage_v,
            depletion,
            MosDepletionPoint {
                charge_c: current.scale(self.transit_time_s),
                capacitance_f: conductance.scale(self.transit_time_s),
            },
            site + 2,
            guards,
        )?;
        Ok(MosJunctionPoint {
            current_a: finite_law(current, "MOS junction current")?,
            conductance_s: nonnegative_law(conductance, "MOS junction conductance")?,
            charge_c: finite_law(stored.charge_c, "MOS junction charge")?,
            capacitance_f: nonnegative_law(stored.capacitance_f, "MOS junction capacitance")?,
        })
    }
}

/// Bottom junction density in the dimensional unit selected by the geometry.
/// The quantity may be saturation current or zero-bias capacitance.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MosBottomDensity<P = f64> {
    PerSquareMetre(P),
    PerMetre(P),
}

impl<P: Scalar> MosBottomDensity<P> {
    /// Resolve a current/capacitance density to a single-device quantity.
    ///
    /// # Errors
    /// Incompatible dimensional units, negative values, or overflow.
    pub fn weight(self, extent: MosBottomMeasure<P>) -> Result<P, ModelError> {
        let ((Self::PerSquareMetre(density), MosBottomMeasure::AreaM2(extent))
        | (Self::PerMetre(density), MosBottomMeasure::WidthM(extent))) = (self, extent)
        else {
            return Err(ModelError::InvalidPhysicalParameter(
                "MOS bottom density units",
            ));
        };
        let density = nonnegative(density, "MOS bottom density")?;
        let extent = nonnegative(extent, "MOS bottom extent")?;
        nonnegative(density * extent, "MOS weighted bottom density")
    }
}

/// Explicit choice of the direct saturation-current law when density terms vanish.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MosSaturationFallback<P = f64> {
    None,
    /// Only missing/zero geometric measures invoke the direct current.
    ZeroGeometry(P),
    /// A zero weighted saturation current invokes the direct current, even with geometry.
    ZeroCurrent(P),
}

/// Per-device saturation current preparation, after temperature correction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MosJunctionSaturation<P = f64> {
    pub bottom: MosBottomDensity<P>,
    pub sidewall_a_per_m: P,
    pub fallback: MosSaturationFallback<P>,
}

impl<P: Scalar> MosJunctionSaturation<P> {
    /// Weight the bottom and sidewall densities and apply the explicitly
    /// selected direct-current rule. No multiplicity is applied here.
    ///
    /// # Errors
    /// Invalid geometry, units or nonrepresentable saturation current.
    pub fn prepare(self, geometry: MosDiffusionGeometry<P>) -> Result<P, ModelError> {
        let bottom = self.bottom.weight(geometry.bottom)?;
        let perimeter = nonnegative(geometry.perimeter_m, "MOS junction perimeter")?;
        let sidewall = nonnegative(self.sidewall_a_per_m, "MOS sidewall saturation density")?;
        let total = nonnegative(
            sidewall.mul_add(perimeter, bottom),
            "MOS junction saturation current",
        )?;
        let extent = match geometry.bottom {
            MosBottomMeasure::AreaM2(value) | MosBottomMeasure::WidthM(value) => value,
        };
        let direct = match self.fallback {
            MosSaturationFallback::ZeroGeometry(value)
                if extent.value() == 0.
                    && perimeter.value() == 0.
                    && !(extent.is_zero() && perimeter.is_zero())
                    && value.value().partial_cmp(&total.value()) != Some(Ordering::Equal) =>
            {
                return Err(ModelError::InvalidPhysicalParameter(
                    "MOS zero-geometry saturation discontinuity",
                ));
            }
            MosSaturationFallback::ZeroCurrent(value)
                if total.value() == 0. && !total.is_zero() && value.value() != 0. =>
            {
                return Err(ModelError::InvalidPhysicalParameter(
                    "MOS zero-current saturation discontinuity",
                ));
            }
            MosSaturationFallback::ZeroGeometry(value)
                if extent.is_zero() && perimeter.is_zero() =>
            {
                Some(value)
            }
            MosSaturationFallback::ZeroCurrent(value) if total.is_zero() => Some(value),
            _ => None,
        };
        direct.map_or(Ok(total), |value| {
            nonnegative(value, "MOS direct saturation current")
        })
    }
}

/// Voltage shape of a depletion contribution, at device temperature.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MosDepletionShape<P = f64> {
    pub potential_v: P,
    pub grading: P,
}

impl<P: Scalar> MosDepletionShape<P> {
    fn component(self, capacitance_f: P) -> Result<MosDepletionComponent<P>, ModelError> {
        MosDepletionComponent::new(capacitance_f, self.potential_v, self.grading)
    }
}

/// Zero-bias junction capacitance densities and their voltage dependence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MosJunctionDepletion<P = f64> {
    pub bottom: MosBottomDensity<P>,
    pub bottom_shape: MosDepletionShape<P>,
    pub sidewall_f_per_m: P,
    pub sidewall_shape: MosDepletionShape<P>,
    pub gate_edge_f_per_m: P,
    pub gate_edge_shape: MosDepletionShape<P>,
    pub fallback_f: P,
}

impl<P: Scalar> MosJunctionDepletion<P> {
    /// Convert density/geometry into three physical depletion contributions.
    /// A nonzero direct capacitance is a fallback only for zero geometric
    /// capacitance, and follows the bottom voltage law.
    ///
    /// # Errors
    /// Invalid density, geometry, voltage law or nonrepresentable capacitance.
    pub fn prepare(
        self,
        geometry: MosDiffusionGeometry<P>,
        sidewall: MosSidewallRule,
        gate_width_m: P,
    ) -> Result<[MosDepletionComponent<P>; 3], ModelError> {
        let lengths = geometry.sidewall_lengths(sidewall, gate_width_m)?;
        let bottom = self.bottom.weight(geometry.bottom)?;
        let side = nonnegative(self.sidewall_f_per_m, "MOS sidewall capacitance density")?
            * lengths.sidewall_m;
        let gate = nonnegative(self.gate_edge_f_per_m, "MOS gate-edge capacitance density")?
            * lengths.gate_edge_m;
        let total = nonnegative(bottom + side + gate, "MOS zero-bias junction capacitance")?;
        let bottom = if total.compare(0.) == Some(Ordering::Greater) {
            if total.value() == 0. && self.fallback_f.value() != 0. {
                return Err(ModelError::InvalidPhysicalParameter(
                    "MOS zero-capacitance fallback discontinuity",
                ));
            }
            bottom
        } else {
            nonnegative(self.fallback_f, "MOS fallback junction capacitance")?
        };
        Ok([
            self.bottom_shape.component(bottom)?,
            self.sidewall_shape.component(side)?,
            self.gate_edge_shape.component(gate)?,
        ])
    }
}

#[cfg(test)]
mod taylor_tests {
    use super::*;
    use model_kernel_api::taylor::{GuardTrace, MAX_ORDER, arithmetic::Series};

    type TestResult = Result<(), Box<dyn std::error::Error>>;

    fn sample(germ: &Series, time: f64) -> f64 {
        (0..=germ.order())
            .rev()
            .fold(0., |sum: f64, n| sum.mul_add(time, germ.coefficient(n)))
    }

    #[track_caller]
    fn close(actual: f64, expected: f64, scale: f64, context: &str) {
        let tolerance = 2e-11_f64.mul_add(
            actual.abs().max(expected.abs()),
            (64. * f64::EPSILON) * scale,
        ) + f64::MIN_POSITIVE;
        assert!(
            actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
            "{context}: {actual:.17e} != {expected:.17e}, tolerance {tolerance:.3e}"
        );
    }

    fn chain(value: &Series, slope: &Series, voltage: &Series, context: &str) {
        for (n, degree) in (1_u32..).take(MAX_ORDER).enumerate() {
            let mut sum = 0.;
            let mut scale = 0.;
            for (k, factor) in (1_u32..=degree).rev().enumerate() {
                let term =
                    slope.coefficient(k) * f64::from(factor) * voltage.coefficient(n - k + 1);
                sum += term;
                scale += term.abs();
            }
            close(
                f64::from(degree) * value.coefficient(n + 1),
                sum,
                scale,
                context,
            );
        }
    }

    fn witness(
        bias: f64,
        rate: f64,
        curvature: f64,
        series: impl Fn(Series, &mut GuardRecorder<'_>) -> Result<MosJunctionPoint<Series>, ModelError>,
        scalar: impl Fn(f64) -> Result<MosJunctionPoint, ModelError>,
    ) -> Result<GuardTrace, Box<dyn std::error::Error>> {
        let mut coefficients = [0.; MAX_ORDER + 1];
        coefficients[..3].copy_from_slice(&[bias, rate, curvature]);
        let voltage = Series::from_coefficients(coefficients)?;
        let mut trace = GuardTrace::default();
        let point = series(voltage, &mut GuardRecorder::new(&mut trace))?;
        let context = format!("bias={bias:.17e} rate={rate:.17e}");
        chain(
            &point.current_a,
            &point.conductance_s,
            &voltage,
            &format!("current {context}"),
        );
        chain(
            &point.charge_c,
            &point.capacitance_f,
            &voltage,
            &format!("charge {context}"),
        );
        // Sample strictly inside the right-hand branch, including knees where
        // the scalar equality convention need not be the same as the germ.
        for time in [1e-4, 1e-3] {
            let v = sample(&voltage, time);
            let actual = scalar(v)?;
            let scale = bias.abs().max((v - bias).abs()).max(1e-3);
            for (germ, expected, local_scale) in [
                (
                    point.current_a,
                    actual.current_a,
                    actual.conductance_s * scale,
                ),
                (
                    point.conductance_s,
                    actual.conductance_s,
                    actual.conductance_s,
                ),
                (
                    point.charge_c,
                    actual.charge_c,
                    actual.capacitance_f * scale,
                ),
                (
                    point.capacitance_f,
                    actual.capacitance_f,
                    actual.capacitance_f,
                ),
            ] {
                close(sample(&germ, time), expected, local_scale.abs(), &context);
            }
        }
        Ok(trace)
    }

    #[test]
    fn berkeley_prepared_junction_full_order_and_discontinuous_knee_germs() -> TestResult {
        let depletion = [
            MosDepletionComponent::new(1e-12, 0.8, 0.5)?,
            MosDepletionComponent::new(2e-12, 0.7, 1.)?,
            MosDepletionComponent::new(3e-13, 1.1, 1. + f64::EPSILON)?,
        ];
        for reference in [2e-12, 8e-12] {
            let law = Bsim3BerkeleyJunction::new(2e-12, 0.03, 1e-3, reference)?;
            let knee = law.forward_knee().ok_or("missing knee")?.voltage_v;
            let junction = PreparedMosJunction::BerkeleyBsim3(
                PreparedBsim3Junction::from_coefficients(law, depletion, 2.)?,
            );
            check_berkeley_knee_germs(
                &junction,
                knee,
                &[-1.5, -0.02, 0., 0.2, knee - 0.01, knee, knee + 0.01, 1.2],
            )?;
        }
        // Tiny saturation, exponential beyond binary64's unweighted range.
        let law = Bsim3BerkeleyJunction::new(1e-300, 0.04, 0., 1e-300)?;
        let junction = PreparedMosJunction::BerkeleyBsim3(
            PreparedBsim3Junction::from_coefficients(law, depletion, 0.)?,
        );
        let trace = witness(
            32.,
            0.04,
            0.,
            |v, g| junction.evaluate_law(v, 160, g),
            |v| junction.evaluate(v),
        )?;
        assert_eq!(
            trace.records().iter().map(|g| g.site).collect::<Vec<_>>(),
            [162]
        );
        Ok(())
    }

    fn check_berkeley_knee_germs(
        junction: &PreparedMosJunction,
        knee: f64,
        biases: &[f64],
    ) -> TestResult {
        for &bias in biases {
            for rate in [-0.04, 0.04] {
                let trace = witness(
                    bias,
                    rate,
                    0.005,
                    |v, g| junction.evaluate_law(v, 160, g),
                    |v| junction.evaluate(v),
                )?;
                let [forward, stored] = trace.records() else {
                    return Err("expected one knee and one depletion site".into());
                };
                assert_eq!((forward.site, stored.site), (160, 162));
                assert_eq!(
                    forward.selected,
                    bias < knee || ([knee].contains(&bias) && rate < 0.)
                );
                assert_eq!(stored.selected, bias < 0. || (bias == 0. && rate < 0.));
            }
        }
        Ok(())
    }

    #[test]
    fn berkeley_fixed_voltage_knee_full_order_and_sided_germs() -> TestResult {
        let depletion = [MosDepletionComponent::new(1e-12, 0.8, 0.5)?; 3];
        let knee = 0.5;
        let law = Bsim3BerkeleyJunction::with_voltage_knee(2e-12, 0.03, knee)?;
        let junction = PreparedMosJunction::BerkeleyBsim3(
            PreparedBsim3Junction::from_coefficients(law, depletion, 0.)?,
        );
        check_berkeley_knee_germs(
            &junction,
            knee,
            &[-1.5, 0., 0.2, knee - 0.01, knee, knee + 0.01, 1.2],
        )?;
        Ok(())
    }

    #[test]
    fn linear_reverse_full_order_and_exact_zero_joins() -> TestResult {
        let depletion = [
            MosDepletionComponent::new(1e-12, 0.8, 0.)?,
            MosDepletionComponent::new(2e-12, 0.7, 1. - f64::EPSILON)?,
            MosDepletionComponent::new(3e-13, 1.1, 1.5)?,
        ];
        for (saturation, transit) in [(2e-9, 4e-9), (0., 4e-9), (2e-9, 0.)] {
            let law = MosLinearReverseJunction::new(saturation, 0.05, -1., 4., transit)?;
            for bias in [-2., -1., -0.4, -0.01, 0., 0.05, 0.2] {
                for rate in [-0.03, 0.03] {
                    let trace = witness(
                        bias,
                        rate,
                        0.001,
                        |v, g| law.evaluate_law(v, &depletion, 164, g),
                        |v| law.evaluate(v, &depletion),
                    )?;
                    let reverse = bias < 0. || (bias == 0. && rate < 0.);
                    let expected: &[u16] = if saturation == 0. {
                        &[166]
                    } else if reverse {
                        &[164, 165, 166]
                    } else {
                        &[164, 166]
                    };
                    assert_eq!(
                        trace.records().iter().map(|g| g.site).collect::<Vec<_>>(),
                        expected
                    );
                    for guard in trace.records() {
                        assert_eq!(
                            guard.selected,
                            if guard.site == 165 {
                                bias < -1. || ([-1.].contains(&bias) && rate < 0.)
                            } else {
                                reverse
                            }
                        );
                    }
                }
            }
        }
        let tiny = MosLinearReverseJunction::new(1e-300, 0.04, -1., 4., 0.)?;
        witness(
            32.,
            0.04,
            0.,
            |v, g| tiny.evaluate_law(v, &depletion, 164, g),
            |v| tiny.evaluate(v, &depletion),
        )?;
        Ok(())
    }

    #[test]
    fn paired_prepared_junctions_have_disjoint_physical_guard_sites() -> TestResult {
        let depletion = [MosDepletionComponent::new(1e-12, 0.8, 0.5)?; 3];
        let law = Bsim3BerkeleyJunction::new(2e-12, 0.03, 1e-3, 2e-12)?;
        let junction = PreparedMosJunction::BerkeleyBsim3(
            PreparedBsim3Junction::from_coefficients(law, depletion, 0.)?,
        );
        let mut trace = GuardTrace::default();
        let mut guards = GuardRecorder::new(&mut trace);
        junction.evaluate_law(
            Series::from_coefficients([-0.1, 0.01, 0.])?,
            160,
            &mut guards,
        )?;
        junction.evaluate_law(
            Series::from_coefficients([0.2, -0.01, 0.])?,
            164,
            &mut guards,
        )?;
        assert_eq!(
            trace.records().iter().map(|g| g.site).collect::<Vec<_>>(),
            [160, 162, 164, 166]
        );
        Ok(())
    }
}

#[cfg(test)]
mod parameter_tests {
    use super::*;
    use model_kernel_api::taylor::arithmetic::Tangent;

    type TestResult = Result<(), Box<dyn std::error::Error>>;

    fn junction<P: Scalar>(parameters: [P; 10]) -> Result<PreparedBsim3Junction<P>, ModelError> {
        let [
            area,
            perimeter,
            width,
            js,
            jsw,
            cj,
            cjsw,
            grading,
            thermal,
            limit,
        ] = parameters;
        let geometry = MosDiffusionGeometry {
            bottom: MosBottomMeasure::AreaM2(area),
            perimeter_m: perimeter,
        };
        let saturation = MosJunctionSaturation {
            bottom: MosBottomDensity::PerSquareMetre(js),
            sidewall_a_per_m: jsw,
            fallback: MosSaturationFallback::ZeroGeometry(P::constant(1e-14)),
        }
        .prepare(geometry)?;
        let shape = MosDepletionShape {
            potential_v: P::constant(0.8),
            grading,
        };
        let depletion = MosJunctionDepletion {
            bottom: MosBottomDensity::PerSquareMetre(cj),
            bottom_shape: shape,
            sidewall_f_per_m: cjsw,
            sidewall_shape: shape,
            gate_edge_f_per_m: cjsw.scale(2.),
            gate_edge_shape: shape,
            fallback_f: P::constant(0.),
        }
        .prepare(geometry, MosSidewallRule::SplitPerimeter, width)?;
        let law = Bsim3BerkeleyJunction::new(saturation, thermal, limit, saturation)?;
        PreparedBsim3Junction::from_coefficients(law, depletion, P::constant(0.))
    }

    fn values<S: Scalar>(point: MosJunctionPoint<S>) -> [S; 4] {
        [
            point.current_a,
            point.conductance_s,
            point.charge_c,
            point.capacitance_f,
        ]
    }

    #[test]
    fn junction_parameter_germs_reconstruct_independent_cards() -> TestResult {
        let parameters = [
            2e-12, 8e-6, 3e-6, 1e-4, 2e-10, 0.001, 1e-10, 1., 0.026, 1e-4,
        ];
        let h = 2e-5;
        for index in 0..parameters.len() {
            let mut germ = parameters.map(Tangent::constant);
            germ[index] = Tangent::from_coefficients([parameters[index], parameters[index]])?;
            let physical = junction(germ)?;
            let mut plus = parameters;
            let mut minus = parameters;
            plus[index] *= 1. + h;
            minus[index] *= 1. - h;
            for voltage in [-1., -0.02, 0., 0.001, 0.5, 0.9] {
                let actual = values(physical.evaluate_law(
                    Tangent::constant(voltage),
                    0,
                    &mut GuardRecorder::disabled(),
                )?);
                let plus = values(junction(plus)?.evaluate(voltage)?);
                let minus = values(junction(minus)?.evaluate(voltage)?);
                let base = values(junction(parameters)?.evaluate(voltage)?);
                for (i, (((germ, base), plus), minus)) in actual
                    .into_iter()
                    .zip(base)
                    .zip(plus)
                    .zip(minus)
                    .enumerate()
                {
                    let actual = germ.coefficient(1);
                    let expected = (plus - minus) / (2. * h);
                    let scale = base.abs().max(plus.abs()).max(minus.abs());
                    assert!(
                        (germ.value() - base).abs() <= 16. * f64::EPSILON * scale,
                        "junction base {index} {i} {voltage}"
                    );
                    let tolerance = 2e-6_f64.mul_add(
                        actual.abs().max(expected.abs()),
                        64. * f64::EPSILON * scale / h,
                    );
                    assert!(
                        (actual - expected).abs() <= tolerance,
                        "{index} {i} {voltage}: {actual:.17e} != {expected:.17e} tol={tolerance:.3e}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn zero_saturation_and_capacitance_have_nonzero_parameter_derivatives() -> TestResult {
        let saturation = Tangent::from_coefficients([0., 1e-18])?;
        let thermal = Tangent::constant(0.026);
        let law =
            Bsim3BerkeleyJunction::new(saturation, thermal, Tangent::constant(1e-3), saturation)?;
        let component = MosDepletionComponent::new(
            Tangent::from_coefficients([0., 1e-12])?,
            Tangent::constant(0.8),
            Tangent::constant(1.),
        )?;
        let physical =
            PreparedBsim3Junction::from_coefficients(law, [component; 3], Tangent::constant(0.))?;
        let voltage = -0.2_f64;
        let result = physical.evaluate_law(
            Tangent::constant(voltage),
            0,
            &mut GuardRecorder::disabled(),
        )?;
        let expected = 1e-18 * (voltage / 0.026).exp_m1();
        assert!(
            (result.current_a.coefficient(1) - expected).abs()
                <= 4. * f64::EPSILON * expected.abs()
        );
        let expected = -3e-12 * 0.8 * (-voltage / 0.8).ln_1p();
        assert!(
            (result.charge_c.coefficient(1) - expected).abs() <= 4. * f64::EPSILON * expected.abs()
        );
        Ok(())
    }
}
