//! Exact source-port current projections emitted with the electrical lowering.
//! Terminal ordinals refer to native card syntax, before node aliasing or
//! solver-specific device representation. All signs are currents into ports.

use anyhow::{Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

/// One electrical contribution entering a native card's lexical terminal.
#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NativeTerminal {
    /// Actual native declaration name, within the binding's emitted scope.
    pub card: String,
    /// Zero-based lexical terminal ordinal, not a node or matrix row index.
    pub ordinal: usize,
}

impl NativeTerminal {
    /// Address a physical terminal before occurrence elaboration.
    #[must_use = "the terminal identifies the oriented current contribution"]
    pub fn new(card: impl Into<String>, ordinal: usize) -> Self {
        Self {
            card: card.into(),
            ordinal,
        }
    }
}

/// Current into one source terminal. A sum of no contributions is an
/// electrical terminal with exactly zero current, not a digital terminal.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum PortCurrent {
    /// Sum all oriented electrical terminal contributions.
    Electrical {
        /// Native terminal contributions, all oriented into their cards.
        terms: Vec<NativeTerminal>,
    },
    /// A non-electrical port, without a physical current observable.
    NonElectrical,
}

impl PortCurrent {
    pub(crate) fn at(card: impl Into<String>, ordinal: usize) -> Self {
        Self::Electrical {
            terms: vec![NativeTerminal::new(card, ordinal)],
        }
    }

    pub(crate) const fn zero() -> Self {
        Self::Electrical { terms: Vec::new() }
    }
}

/// Source terminal contract. It never uses connected node identity as a
/// substitute for a port identity, even when two terminals share a node.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum TerminalCurrents {
    /// Native card preserving source port order. An existing series ammeter
    /// may replace the first electrical terminal without changing other ports.
    Direct {
        /// Native device or subcircuit instance in the emitted scope.
        card: String,
        /// Existing current-sense source replacing the first port.
        first_sensor: Option<String>,
    },
    /// Complete ordered projection for an electrically expanded device.
    Explicit {
        /// Source-ordered ports before occurrence elaboration.
        ports: Vec<PortCurrent>,
    },
    /// A coupling declaration without its own electrical terminals.
    NoPorts,
}

impl TerminalCurrents {
    pub(crate) fn direct(card: impl Into<String>) -> Self {
        Self::Direct {
            card: card.into(),
            first_sensor: None,
        }
    }

    pub(crate) fn pair(card: impl Into<String>) -> Self {
        let card = card.into();
        Self::Explicit {
            ports: vec![PortCurrent::at(card.clone(), 0), PortCurrent::at(card, 1)],
        }
    }

    pub(crate) fn pair_ends(positive: impl Into<String>, negative: impl Into<String>) -> Self {
        Self::Explicit {
            ports: vec![PortCurrent::at(positive, 0), PortCurrent::at(negative, 1)],
        }
    }

    pub(crate) fn with_ideal_controls(card: impl Into<String>, count: usize) -> Self {
        let mut result = Self::pair(card);
        if let Self::Explicit { ports } = &mut result {
            ports.extend(std::iter::repeat_n(PortCurrent::zero(), count));
        }
        result
    }

    pub(crate) fn replace_first(&mut self, sensor: &str) -> Result<()> {
        match self {
            Self::Direct { first_sensor, .. } => *first_sensor = Some(sensor.to_owned()),
            Self::Explicit { ports } => {
                let Some(first @ PortCurrent::Electrical { .. }) = ports.first_mut() else {
                    anyhow::bail!("series current sensor has no first electrical source port");
                };
                *first = PortCurrent::at(sensor, 0);
            }
            Self::NoPorts => anyhow::bail!("series current sensor on portless declaration"),
        }
        Ok(())
    }

    /// Check that all projected terminals belong to the actual emitted group.
    /// The consumer binds lexical ordinals to actual native terminal layouts.
    /// # Errors
    /// Missing, multiply counted or foreign electrical anchors, or work limit.
    pub fn validate(&self, cards: &[String], budget: &WorkBudget) -> Result<()> {
        let mut names = BTreeSet::new();
        for card in cards {
            budget.charge(Resource::ScannedBytes, card.len())?;
            budget.charge(Resource::GeneratedNodes, 1)?;
            names.insert(card.to_ascii_uppercase());
        }
        let check = |card: &str| -> Result<()> {
            budget.charge(Resource::ScannedBytes, card.len())?;
            budget.charge(Resource::EmittedBytes, card.len())?;
            ensure!(
                names.contains(&card.to_ascii_uppercase()),
                "terminal anchor {card} is outside its emitted electrical group"
            );
            Ok(())
        };
        match self {
            Self::Direct { card, first_sensor } => {
                check(card)?;
                ensure!(
                    cards.len() == 1 + usize::from(first_sensor.is_some()),
                    "direct source port contract includes unaccounted electrical cards"
                );
                if let Some(sensor) = first_sensor {
                    ensure!(
                        !sensor.eq_ignore_ascii_case(card),
                        "series sensor is the observed device itself"
                    );
                    check(sensor)?;
                }
            }
            Self::Explicit { ports } => {
                budget.charge(Resource::GeneratedNodes, ports.len())?;
                let mut seen = BTreeSet::new();
                for port in ports {
                    if let PortCurrent::Electrical { terms } = port {
                        for term in terms {
                            budget.charge(Resource::GeneratedNodes, 1)?;
                            check(&term.card)?;
                            ensure!(
                                seen.insert((term.card.to_ascii_uppercase(), term.ordinal)),
                                "duplicate terminal current contribution on {}",
                                term.card
                            );
                        }
                    }
                }
            }
            Self::NoPorts => {}
        }
        Ok(())
    }
}

/// Construct the port cut of an analog logic implementation: each output
/// resistor's second terminal enters the stage, each input resistor's first
/// terminal enters the input, and their complementary ends constitute return.
/// Internal state circuits have no contribution to the source port currents.
pub(crate) fn logic_ports(
    output_cards: impl IntoIterator<Item = String>,
    input_cards: impl IntoIterator<Item = String>,
    return_first: bool,
) -> TerminalCurrents {
    let mut outputs = Vec::new();
    let mut inputs = Vec::new();
    let mut returns = Vec::new();
    for card in output_cards {
        returns.push(NativeTerminal::new(card.clone(), 0));
        outputs.push(PortCurrent::at(card, 1));
    }
    for card in input_cards {
        returns.push(NativeTerminal::new(card.clone(), 1));
        inputs.push(PortCurrent::at(card, 0));
    }
    let ret = PortCurrent::Electrical { terms: returns };
    let ports = if return_first {
        std::iter::once(ret).chain(outputs).chain(inputs).collect()
    } else {
        outputs
            .into_iter()
            .chain(std::iter::once(ret))
            .chain(inputs)
            .collect()
    };
    TerminalCurrents::Explicit { ports }
}
