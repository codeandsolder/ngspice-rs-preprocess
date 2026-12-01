//! Explicit mixed-domain N/O source declarations and ordered physical states.
//!
//! `PSpice` A/D Reference Manual 9.0, pp. 324–330. A state ordinal is
//! independent of its logic label; receiver hysteresis depends on that order.

use super::digital_source::{Located, Location};
use crate::model_card::{ModelCard, ModelParameter};
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// Direction of the physical interface.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum InterfaceKind {
    /// N device: digital state controls two analog resistive branches.
    Driver,
    /// O device: differential voltage selects an ordered digital state.
    Receiver,
}

impl InterfaceKind {
    pub(super) const fn from_family(family: &str) -> Option<Self> {
        if family.eq_ignore_ascii_case("DINPUT") {
            Some(Self::Driver)
        } else if family.eq_ignore_ascii_case("DOUTPUT") {
            Some(Self::Receiver)
        } else {
            None
        }
    }
}

/// Digital-simulator state names, not source state ordinals.
#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum InterfaceState {
    /// Logic zero.
    Low,
    /// Logic one.
    High,
    /// Unknown logic.
    Unknown,
    /// Rising ambiguity.
    Rising,
    /// Falling ambiguity.
    Falling,
    /// Disconnected drive.
    HighImpedance,
}

impl InterfaceState {
    /// Parse a digital-simulator state name, optionally quoted.
    ///
    /// # Errors
    /// The state does not belong to the supported digital-simulator alphabet.
    pub fn parse(value: &str) -> Result<Self> {
        let value = value.trim();
        let value = value
            .strip_prefix('"')
            .and_then(|value| value.strip_suffix('"'))
            .unwrap_or(value);
        Ok(match value.to_ascii_uppercase().as_str() {
            "0" => Self::Low,
            "1" => Self::High,
            "X" => Self::Unknown,
            "R" => Self::Rising,
            "F" => Self::Falling,
            "Z" => Self::HighImpedance,
            _ => anyhow::bail!("unsupported digital-simulator interface state {value}"),
        })
    }
}

/// An ordered source interface declaration with unresolved fields.
#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct InterfaceModel {
    /// Source direction.
    pub kind: InterfaceKind,
    /// Original model name.
    pub name: String,
    /// Original fields, including duplicate assignments.
    pub fields: Vec<ModelParameter>,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum StateField {
    Name,
    Lower,
    Upper,
    Duration,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Field {
    State(u8, StateField),
    CapLow,
    CapHigh,
    LoadCap,
    LoadResistance,
    Gap,
    TimeStep,
    File,
}

impl Field {
    fn parse(kind: InterfaceKind, field: &str) -> Result<Self> {
        let field = field.to_ascii_uppercase();
        let common = match field.as_str() {
            "FILE" | "FORMAT" => Some(Self::File),
            "TIMESTEP" => Some(Self::TimeStep),
            "CLO" if kind == InterfaceKind::Driver => Some(Self::CapLow),
            "CHI" if kind == InterfaceKind::Driver => Some(Self::CapHigh),
            "CLOAD" if kind == InterfaceKind::Receiver => Some(Self::LoadCap),
            "RLOAD" if kind == InterfaceKind::Receiver => Some(Self::LoadResistance),
            "SXNAME" if kind == InterfaceKind::Receiver => Some(Self::Gap),
            "CHGONLY" | "TIMESCALE" if kind == InterfaceKind::Receiver => Some(Self::File),
            _ => None,
        };
        if let Some(common) = common {
            return Ok(common);
        }
        let state = field.strip_prefix('S').context("unknown interface field")?;
        let digits = state.bytes().take_while(u8::is_ascii_digit).count();
        let (ordinal, suffix) = state.split_at(digits);
        let ordinal = ordinal
            .parse::<u8>()
            .context("invalid interface state ordinal")?;
        ensure!(ordinal < 20, "interface state ordinal exceeds S19");
        let property = match (kind, suffix) {
            (_, "NAME") => StateField::Name,
            (InterfaceKind::Driver, "RLO") | (InterfaceKind::Receiver, "VLO") => StateField::Lower,
            (InterfaceKind::Driver, "RHI") | (InterfaceKind::Receiver, "VHI") => StateField::Upper,
            (InterfaceKind::Driver, "TSW") => StateField::Duration,
            _ => anyhow::bail!("invalid interface state field {field}"),
        };
        Ok(Self::State(ordinal, property))
    }
}

impl InterfaceModel {
    /// Recognize a DINPUT/DOUTPUT declaration without inventing state defaults.
    ///
    /// # Errors
    /// Unsupported or valueless interface fields.
    pub fn from_card(card: &ModelCard) -> Result<Option<Self>> {
        let Some(kind) = InterfaceKind::from_family(&card.family) else {
            return Ok(None);
        };
        for field in &card.parameters {
            Field::parse(kind, &field.name)
                .with_context(|| format!("interface model {} field {}", card.name, field.name))?;
            ensure!(
                field.expression.is_some(),
                "missing interface field value {}",
                field.name
            );
        }
        Ok(Some(Self {
            kind,
            name: card.name.clone(),
            fields: card.parameters.clone(),
        }))
    }
}

/// A declared N-device destination state.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct DriverState {
    /// State ordinal in the source model.
    pub ordinal: u8,
    /// Digital state label.
    pub state: InterfaceState,
    /// Resistance to low and high reference nodes, respectively (ohms).
    pub resistance: [f64; 2],
    /// Switching time to this state (seconds).
    pub duration: f64,
}

/// A declared O-device range. Duplicate logic labels and overlapping
/// voltage intervals intentionally retain separate identities.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct ReceiverRange {
    /// State ordinal in the source model.
    pub ordinal: u8,
    /// Digital state label.
    pub state: InterfaceState,
    /// Inclusive low/high differential-voltage limits.
    pub voltage: [f64; 2],
}

/// Numeric interface material, separate from electrical topology and runtime state.
#[derive(Clone, Debug, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum BoundInterface {
    /// Driver with independent branches, destination times and optional capacitors.
    Driver {
        /// Declared states only; absent states must not be synthesized.
        states: Vec<DriverState>,
        /// Fixed capacitance to the low/high reference nodes.
        capacitance: [f64; 2],
        /// Optional bias-point override, retaining the source state label.
        initial: Option<InterfaceState>,
    },
    /// Receiver with an ordered cyclic search, physical loading and sampling.
    Receiver {
        /// Declared ranges in ascending source ordinal order.
        ranges: Vec<ReceiverRange>,
        /// Explicit gap state; absent means the nearest range.
        gap: Option<InterfaceState>,
        /// Parallel analog input capacitance.
        capacitance: f64,
        /// Explicit input resistance; absent means reciprocal of effective GMIN.
        resistance: Option<f64>,
        /// Explicit source timestep; absent leaves the source default to execution binding.
        timestep: Option<f64>,
    },
}

type Effective<'a> = BTreeMap<Field, (&'a Location, &'a ModelParameter)>;

struct Binder<'a, F> {
    fields: Effective<'a>,
    resolve: F,
    budget: &'a WorkBudget,
}

impl<F: FnMut(&Location, &ModelParameter) -> Result<f64>> Binder<'_, F> {
    fn number(&mut self, field: Field) -> Result<Option<f64>> {
        let Some(&(location, source)) = self.fields.get(&field) else {
            return Ok(None);
        };
        self.budget.charge(Resource::EvaluationSteps, 1)?;
        let value = (self.resolve)(location, source)?;
        ensure!(
            value.is_finite(),
            "nonfinite interface field {}",
            source.name
        );
        Ok(Some(value))
    }

    fn nonnegative(&mut self, field: Field) -> Result<Option<f64>> {
        let value = self.number(field)?;
        ensure!(
            value.is_none_or(|value| value >= 0.),
            "negative interface field {field:?}"
        );
        Ok(value)
    }

    fn positive(&mut self, field: Field) -> Result<Option<f64>> {
        let value = self.number(field)?;
        ensure!(
            value.is_none_or(|value| value > 0.),
            "nonpositive interface field {field:?}"
        );
        Ok(value)
    }

    fn name(&self, field: Field) -> Result<Option<InterfaceState>> {
        self.fields
            .get(&field)
            .map(|(_, source)| {
                self.budget.charge(Resource::EvaluationSteps, 1)?;
                InterfaceState::parse(
                    source
                        .expression
                        .as_deref()
                        .context("missing interface state name")?,
                )
            })
            .transpose()
    }

    fn ordinals(&self) -> BTreeSet<u8> {
        self.fields
            .keys()
            .filter_map(|field| match field {
                Field::State(ordinal, _) => Some(*ordinal),
                _ => None,
            })
            .collect()
    }

    fn driver(&mut self, initial: Option<InterfaceState>) -> Result<BoundInterface> {
        let mut states = Vec::new();
        let mut labels = BTreeSet::new();
        for ordinal in self.ordinals() {
            let field = |property| Field::State(ordinal, property);
            let state = self
                .name(field(StateField::Name))?
                .context("missing driver state name")?;
            ensure!(
                labels.insert(state),
                "duplicate driver state label {state:?}"
            );
            let resistance = [
                self.positive(field(StateField::Lower))?
                    .context("missing driver RLO")?,
                self.positive(field(StateField::Upper))?
                    .context("missing driver RHI")?,
            ];
            let duration = self
                .positive(field(StateField::Duration))?
                .context("missing driver TSW")?;
            states.push(DriverState {
                ordinal,
                state,
                resistance,
                duration,
            });
        }
        ensure!(!states.is_empty(), "empty driver state table");
        ensure!(
            initial.is_none_or(|state| labels.contains(&state)),
            "unmodeled driver initial state"
        );
        Ok(BoundInterface::Driver {
            states,
            capacitance: [
                self.nonnegative(Field::CapLow)?.unwrap_or(0.),
                self.nonnegative(Field::CapHigh)?.unwrap_or(0.),
            ],
            initial,
        })
    }

    fn receiver(&mut self) -> Result<BoundInterface> {
        let mut ranges = Vec::new();
        for ordinal in self.ordinals() {
            let field = |property| Field::State(ordinal, property);
            let state = self
                .name(field(StateField::Name))?
                .context("missing receiver state name")?;
            let voltage = [
                self.number(field(StateField::Lower))?
                    .context("missing receiver VLO")?,
                self.number(field(StateField::Upper))?
                    .context("missing receiver VHI")?,
            ];
            ensure!(
                voltage[0] <= voltage[1],
                "reversed receiver range S{ordinal}"
            );
            ranges.push(ReceiverRange {
                ordinal,
                state,
                voltage,
            });
        }
        ensure!(!ranges.is_empty(), "empty receiver state table");
        Ok(BoundInterface::Receiver {
            ranges,
            gap: self.name(Field::Gap)?,
            capacitance: self.nonnegative(Field::LoadCap)?.unwrap_or(0.),
            resistance: self.positive(Field::LoadResistance)?,
            timestep: self.positive(Field::TimeStep)?,
        })
    }
}

/// Bind effective interface fields in their individual declaration scopes.
///
/// File-only fields are retained at capture but not interpreted for a
/// digital-simulator connection. Receiver ranges retain duplicate labels.
///
/// # Errors
/// Missing, malformed or unresolvable material, or exhausted work budget.
pub fn bind(
    layers: &[Located<InterfaceModel>],
    initial: Option<InterfaceState>,
    resolve: impl FnMut(&Location, &ModelParameter) -> Result<f64>,
    budget: &WorkBudget,
) -> Result<BoundInterface> {
    let kind = layers
        .first()
        .context("missing interface model")?
        .declaration
        .kind;
    let mut fields = Effective::new();
    for layer in layers {
        ensure!(
            layer.declaration.kind == kind,
            "interface model inheritance changes direction"
        );
        for source in &layer.declaration.fields {
            budget.charge(Resource::EvaluationSteps, 1)?;
            let field = Field::parse(kind, &source.name)?;
            if field != Field::File && !(kind == InterfaceKind::Driver && field == Field::TimeStep)
            {
                fields.insert(field, (&layer.location, source));
            }
        }
    }
    let mut binder = Binder {
        fields,
        resolve,
        budget,
    };
    match kind {
        InterfaceKind::Driver => binder.driver(initial),
        InterfaceKind::Receiver => {
            ensure!(
                initial.is_none(),
                "receiver does not accept a driver initial state"
            );
            binder.receiver()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model_card::{parse_model_card, parse_spice_constant};

    fn model(text: &str, scope: &[&str]) -> Result<Located<InterfaceModel>> {
        Ok(Located {
            location: Location {
                input_lines: 1..=1,
                scope: scope.iter().map(|name| (*name).to_owned()).collect(),
                linked: None,
            },
            declaration: InterfaceModel::from_card(&parse_model_card(text, 1, &[])?)?
                .context("missing interface model")?,
        })
    }

    fn scalar(_: &Location, field: &ModelParameter) -> Result<f64> {
        parse_spice_constant(field.expression.as_deref().context("missing value")?)
    }

    #[test]
    fn driver_layers_bind_only_effective_fields_in_their_own_scope() -> Result<()> {
        let layers = [
            model(
                ".model base DINPUT(S0NAME=\"0\" S0RLO={discarded} S0RHI=1k S0TSW={duration} S2NAME=\"X\" S2RLO=100 S2RHI=100 S2TSW=2n CLO=2p FILE=ignored)",
                &[],
            )?,
            model(
                ".model derived DINPUT(S0RLO={low} S1NAME=\"1\" S1RLO=1k S1RHI=10 S1TSW=3n CHI=3p)",
                &["cell"],
            )?,
        ];
        let result = bind(
            &layers,
            Some(InterfaceState::Low),
            |location, field| match field.expression.as_deref() {
                Some("{low}") => {
                    assert_eq!(location.scope, ["cell"]);
                    Ok(10.)
                }
                Some("{duration}") => {
                    assert_eq!(location.scope, [] as [String; 0]);
                    Ok(4e-9)
                }
                _ => scalar(location, field),
            },
            &WorkBudget::default(),
        )?;
        let BoundInterface::Driver {
            states,
            capacitance,
            initial,
        } = result
        else {
            anyhow::bail!("wrong interface kind");
        };
        assert_eq!(
            states.iter().map(|state| state.ordinal).collect::<Vec<_>>(),
            [0, 1, 2]
        );
        assert_eq!(states[0].state, InterfaceState::Low);
        assert_eq!(
            states[0].resistance.map(f64::to_bits),
            [10_f64.to_bits(), 1000_f64.to_bits()]
        );
        assert_eq!(states[0].duration.to_bits(), 4e-9_f64.to_bits());
        assert_eq!(
            capacitance.map(f64::to_bits),
            [2e-12_f64.to_bits(), 3e-12_f64.to_bits()]
        );
        assert_eq!(initial, Some(InterfaceState::Low));
        assert!(
            bind(
                &layers,
                Some(InterfaceState::Falling),
                |location, field| {
                    if field.expression.as_deref() == Some("{low}") {
                        Ok(10.)
                    } else if field.expression.as_deref() == Some("{duration}") {
                        Ok(4e-9)
                    } else {
                        scalar(location, field)
                    }
                },
                &WorkBudget::default()
            )
            .is_err()
        );
        Ok(())
    }

    #[test]
    fn receiver_preserves_cyclic_order_duplicate_labels_and_overlaps() -> Result<()> {
        let layers = [model(
            ".model r DOUTPUT(S3NAME=\"0\" S3VLO=-2 S3VHI=1.5 S0NAME=\"0\" S0VLO=-1 S0VHI=2 S1NAME=\"1\" S1VLO=1 S1VHI=7 SXNAME=\"X\" RLOAD=30k CLOAD=5p TIMESTEP=1n)",
            &[],
        )?];
        let result = bind(&layers, None, scalar, &WorkBudget::default())?;
        let BoundInterface::Receiver {
            ranges,
            gap,
            resistance,
            capacitance,
            timestep,
        } = result
        else {
            anyhow::bail!("wrong interface kind");
        };
        assert_eq!(
            ranges.iter().map(|range| range.ordinal).collect::<Vec<_>>(),
            [0, 1, 3]
        );
        assert_eq!(ranges[0].state, ranges[2].state);
        assert_eq!(
            ranges[0].voltage.map(f64::to_bits),
            [(-1_f64).to_bits(), 2_f64.to_bits()]
        );
        assert_eq!(
            ranges[1].voltage.map(f64::to_bits),
            [1_f64.to_bits(), 7_f64.to_bits()]
        );
        assert_eq!(gap, Some(InterfaceState::Unknown));
        assert_eq!(resistance.map(f64::to_bits), Some(30_000_f64.to_bits()));
        assert_eq!(capacitance.to_bits(), 5e-12_f64.to_bits());
        assert_eq!(timestep.map(f64::to_bits), Some(1e-9_f64.to_bits()));
        Ok(())
    }

    #[test]
    fn incomplete_states_do_not_receive_invented_defaults() -> Result<()> {
        let budget = WorkBudget::default();
        for text in [
            ".model n DINPUT(S0NAME=\"0\" S0RLO=10 S0TSW=2n)",
            ".model n DINPUT(S0NAME=\"0\" S0RLO=10 S0RHI=-1 S0TSW=2n)",
            ".model n DINPUT(S0NAME=\"0\" S0RLO=10 S0RHI=100 S0TSW=0)",
            ".model o DOUTPUT(S0NAME=\"0\" S0VLO=2 S0VHI=1)",
        ] {
            assert!(
                bind(&[model(text, &[])?], None, scalar, &budget).is_err(),
                "{text}"
            );
        }
        assert!(model(".model n DINPUT(S20NAME=\"0\")", &[]).is_err());
        assert!(model(".model o DOUTPUT(S0RLO=10)", &[]).is_err());
        Ok(())
    }
}
