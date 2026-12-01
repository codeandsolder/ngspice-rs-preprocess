//! Event connectivity after actual analog incidence has been established.
//!
//! A physical analog node does not become an event bus. `PSpice` inserts a
//! separate receiver or driver per connected digital terminal, including
//! terminals with identical interface models. Only purely digital nets share
//! event identity.
use super::{Connection, Occurrence};
use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::pspice::digital_instance::{Gate, PinRole, Primitive, Sequential};
use model_preprocess_command::{Resource, WorkBudget};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(in crate::dialect::hspice) struct Terminal {
    pub occurrence: usize,
    pub pin: usize,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(in crate::dialect::hspice) struct Net(pub usize);

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(in crate::dialect::hspice) enum InterfaceDirection {
    Receive,
    Drive,
}

#[derive(Debug, Eq, PartialEq)]
pub(in crate::dialect::hspice) struct Interface {
    pub terminal: Terminal,
    pub event: Net,
    pub direction: InterfaceDirection,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(in crate::dialect::hspice) enum Operation {
    Gate {
        operation: Gate,
        group_width: Option<usize>,
        tristate: bool,
    },
    Sequential {
        operation: Sequential,
        complementary: bool,
    },
    Transport,
    Constant(bool),
}

#[derive(Debug, PartialEq)]
pub(in crate::dialect::hspice) struct Input {
    pub terminal: Terminal,
    pub net: Net,
    pub inverted: bool,
    pub capacitance: f64,
}

#[derive(Debug, PartialEq)]
pub(in crate::dialect::hspice) struct Lane {
    pub operation: Operation,
    pub inputs: Vec<Input>,
    pub output: Terminal,
    pub net: Net,
}

#[derive(Debug, Default)]
pub(in crate::dialect::hspice) struct Graph {
    /// A shared net has its original occurrence-aware connection; a split
    /// interface net has none. A write to an immutable constant instead uses
    /// an isolated sink, retaining its output lane and timing diagnostics.
    pub nets: Vec<Option<Connection>>,
    pub interfaces: Vec<Interface>,
    pub explicit: Vec<(Terminal, Net)>,
    pub lanes: Vec<Lane>,
}

const fn direction(role: PinRole) -> Option<InterfaceDirection> {
    match role {
        PinRole::Power
        | PinRole::Ground
        | PinRole::AnalogSignal
        | PinRole::AnalogReference
        | PinRole::AnalogHigh => None,
        PinRole::Output | PinRole::Q | PinRole::QBar => Some(InterfaceDirection::Drive),
        _ => Some(InterfaceDirection::Receive),
    }
}

impl Graph {
    fn net(&mut self, connection: Option<Connection>, budget: &WorkBudget) -> Result<Net> {
        budget.charge(Resource::GeneratedNodes, 1)?;
        let net = Net(self.nets.len());
        self.nets.push(connection);
        Ok(net)
    }

    pub(in crate::dialect::hspice) fn build(
        occurrences: &[Occurrence<'_>],
        analog: &BTreeSet<Connection>,
        budget: &WorkBudget,
    ) -> Result<Self> {
        let mut graph = Self::default();
        let mut shared = BTreeMap::<&Connection, Net>::new();
        for (index, occurrence) in occurrences.iter().enumerate() {
            let primitive = occurrence.device.declaration.instance.declaration.primitive;
            let explicit = matches!(primitive, Primitive::Interface { .. });
            let mut ports = BTreeMap::new();
            for (pin, bound) in occurrence.pins.iter().enumerate() {
                let Some(direction) = direction(bound.role) else {
                    continue;
                };
                let terminal = Terminal {
                    occurrence: index,
                    pin,
                };
                let net = if direction == InterfaceDirection::Drive
                    && matches!(bound.connection, Connection::Constant(_))
                {
                    graph.net(None, budget)?
                } else if analog.contains(&bound.connection) {
                    ensure!(
                        !explicit,
                        "explicit interface DGTLNET is also connected to an analog terminal"
                    );
                    ensure!(
                        matches!(bound.connection, Connection::Electrical(_)),
                        "reserved digital terminal connected to analog circuitry"
                    );
                    let net = graph.net(None, budget)?;
                    budget.charge(Resource::GeneratedNodes, 1)?;
                    graph.interfaces.push(Interface {
                        terminal,
                        event: net,
                        direction,
                    });
                    net
                } else if let Some(&net) = shared.get(&bound.connection) {
                    net
                } else {
                    budget.charge(Resource::EmittedBytes, bound.local.len())?;
                    let net = graph.net(Some(bound.connection.clone()), budget)?;
                    shared.insert(&bound.connection, net);
                    net
                };
                budget.charge(Resource::GeneratedNodes, 1)?;
                if explicit {
                    graph.explicit.push((terminal, net));
                    continue;
                }
                ensure!(
                    ports
                        .insert((bound.role, bound.ordinal), (terminal, net))
                        .is_none(),
                    "duplicate bound digital pin"
                );
            }
            if explicit {
                continue;
            }
            let mut builder = Lanes {
                ports,
                used_inputs: BTreeSet::new(),
                capacitance: occurrence.device.io.input_load,
                budget,
                graph: &mut graph,
            };
            builder.build(primitive)?;
        }
        Ok(graph)
    }
}

struct Lanes<'a> {
    ports: BTreeMap<(PinRole, usize), (Terminal, Net)>,
    used_inputs: BTreeSet<Terminal>,
    capacitance: f64,
    budget: &'a WorkBudget,
    graph: &'a mut Graph,
}

type Pin = (PinRole, usize);

impl Lanes<'_> {
    fn port(&self, pin: Pin) -> Result<(Terminal, Net)> {
        self.ports
            .get(&pin)
            .copied()
            .with_context(|| format!("missing bound digital port {pin:?}"))
    }

    fn lane(
        &mut self,
        operation: Operation,
        inputs: impl IntoIterator<Item = (Pin, bool)>,
        output: Pin,
    ) -> Result<()> {
        let mut bound = Vec::new();
        for (pin, inverted) in inputs {
            let (terminal, net) = self.port(pin)?;
            self.budget.charge(Resource::GeneratedNodes, 1)?;
            // A shared physical input contributes its load only once, even
            // when the native law uses it in several independent output lanes.
            let capacitance = if self.used_inputs.insert(terminal) {
                self.capacitance
            } else {
                0.
            };
            bound.push(Input {
                terminal,
                net,
                inverted,
                capacitance,
            });
        }
        let (output, net) = self.port(output)?;
        self.budget.charge(Resource::GeneratedNodes, 1)?;
        self.graph.lanes.push(Lane {
            operation,
            inputs: bound,
            output,
            net,
        });
        Ok(())
    }

    fn build(&mut self, primitive: Primitive) -> Result<()> {
        use PinRole as P;
        match primitive {
            Primitive::Logic {
                operation,
                width,
                groups,
                tristate,
            } => {
                let compound = matches!(
                    operation,
                    Gate::AndOr | Gate::AndNor | Gate::OrAnd | Gate::OrNand
                );
                let count = width
                    .checked_mul(groups)
                    .context("digital lane input count overflow")?;
                let lanes = if compound { 1 } else { groups };
                for lane in 0..lanes {
                    let range = if compound {
                        0..count
                    } else {
                        lane * width..(lane + 1) * width
                    };
                    let inputs = range
                        .map(|index| ((P::Input, index), false))
                        .chain(tristate.then_some(((P::Enable, 0), false)));
                    self.lane(
                        Operation::Gate {
                            operation,
                            group_width: compound.then_some(width),
                            tristate,
                        },
                        inputs,
                        (P::Output, lane),
                    )?;
                }
            }
            Primitive::Sequential { operation, lanes } => {
                for lane in 0..lanes {
                    self.sequential(operation, lane, false)?;
                    self.sequential(operation, lane, true)?;
                }
            }
            Primitive::DelayLine => self.lane(
                Operation::Transport,
                [((P::Input, 0), false)],
                (P::Output, 0),
            )?,
            Primitive::Interface { .. } => {
                anyhow::bail!("explicit electrical interface requires physical binding")
            }
            Primitive::Pull { high, lanes } => {
                for lane in 0..lanes {
                    self.lane(Operation::Constant(high), [], (P::Output, lane))?;
                }
            }
        }
        Ok(())
    }

    fn sequential(
        &mut self,
        operation: Sequential,
        lane: usize,
        complementary: bool,
    ) -> Result<()> {
        use PinRole as P;
        use Sequential as S;
        let (first, second, trigger, dual) = match operation {
            S::Dff => (P::D, None, P::Clock, false),
            S::Jkff => (P::J, Some(P::K), P::ClockBar, false),
            S::DffDualEdge => (P::D, None, P::Clock, true),
            S::JkffDualEdge => (P::J, Some(P::K), P::Clock, true),
            S::DLatch => (P::D, None, P::Gate, false),
            S::SrLatch => (P::S, Some(P::R), P::Gate, false),
        };
        let mut inputs = Vec::with_capacity(7);
        if let Some(second) = second {
            let roles = if complementary {
                [second, first]
            } else {
                [first, second]
            };
            inputs.extend(roles.map(|role| ((role, lane), false)));
        } else {
            inputs.push(((first, lane), complementary));
        }
        inputs.push(((trigger, 0), false));
        if dual {
            inputs.extend([
                ((P::PositiveEdgeEnable, 0), false),
                ((P::NegativeEdgeEnable, 0), false),
            ]);
        }
        let controls = if complementary {
            [P::ClearBar, P::PresetBar]
        } else {
            [P::PresetBar, P::ClearBar]
        };
        inputs.extend(controls.map(|role| ((role, 0), false)));
        self.lane(
            Operation::Sequential {
                operation,
                complementary,
            },
            inputs,
            (if complementary { P::QBar } else { P::Q }, lane),
        )
    }
}
