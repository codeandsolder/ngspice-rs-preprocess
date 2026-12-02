//! Defer numeric digital parameters until the same actual occurrence
//! parameter aliases as the analog model binder have been completed.
use super::{Scope, inner};
use anyhow::{Context, Result};
use model_normalize_ngspice::{
    parameter_scope::{ModelLibrary, topology::Node},
    pspice::{
        digital_instance::PinRole,
        digital_options::DigitalOptions,
        digital_source::{BoundDigital, DigitalDeclaration, Location},
        nodes::{NodeKind, NodeReference, analog_node_operands},
    },
};
use model_preprocess_command::{Resource, WorkBudget};
use model_preprocess_simplis::{
    lower_spice_expression,
    source_dialect::{DialectContext, SourceDialect},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

/// A digital constant is a source, not a spelling in the physical node
/// namespace. Disconnected terminals acquire a fresh identity at the
/// actual connection site. An ordinary electrical net retains the shared
/// hierarchy node identity used by the analog occurrence binder.
#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(in crate::dialect::hspice) enum Connection {
    Electrical(Node),
    Constant(Constant),
    Disconnected(usize),
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(in crate::dialect::hspice) enum Constant {
    Low,
    High,
    Unknown,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(in crate::dialect::hspice) struct BoundPin {
    pub role: PinRole,
    pub ordinal: usize,
    /// The terminal spelling in the specialized analog definition.
    pub local: String,
    /// Identity after actual-to-formal and implicit-global binding.
    pub connection: Connection,
    /// Original physical connection when a terminal-local interface is inserted.
    pub physical_interface: Option<Connection>,
}

#[derive(Default)]
struct Frame {
    ports: BTreeMap<String, Connection>,
    children: BTreeMap<String, usize>,
    parent: Option<(usize, String)>,
}

pub(super) struct Topology {
    frames: Vec<Frame>,
    active: Vec<usize>,
    probes: Vec<(usize, String)>,
    serial: usize,
    analog: BTreeSet<Connection>,
}

impl Default for Topology {
    fn default() -> Self {
        Self {
            frames: vec![Frame::default()],
            active: vec![0],
            probes: Vec::new(),
            serial: 0,
            analog: BTreeSet::new(),
        }
    }
}

impl Topology {
    fn fresh(&mut self, budget: &WorkBudget) -> Result<usize> {
        budget.charge(Resource::GeneratedNodes, 1)?;
        self.serial = self
            .serial
            .checked_add(1)
            .context("electrical occurrence identity overflow")?;
        Ok(self.serial)
    }

    fn current(&self) -> Result<usize> {
        self.active
            .last()
            .copied()
            .context("missing electrical occurrence frame")
    }

    fn named_at(&self, source: &ModelLibrary, frame: usize, name: &str) -> Connection {
        let name = name.to_ascii_lowercase();
        let name = if name == "gnd" { "0".to_owned() } else { name };
        if source.is_global_node(&name) || frame == 0 {
            Connection::Electrical(Node::Global(name))
        } else if let Some(connection) = self.frames[frame].ports.get(&name) {
            connection.clone()
        } else {
            Connection::Electrical(Node::Local { frame, name })
        }
    }

    fn named(&self, source: &ModelLibrary, name: &str) -> Result<Connection> {
        Ok(self.named_at(source, self.current()?, name))
    }

    fn probe(&self, source: &ModelLibrary, owner: usize, name: &str) -> Connection {
        // Explicit global names take priority over a path-like spelling.
        if source.is_global_node(name) {
            return self.named_at(source, owner, name);
        }
        let mut frame = owner;
        let mut remaining = name;
        while let Some((child, rest)) = remaining.split_once('.') {
            let Some(&next) = self.frames[frame].children.get(&child.to_ascii_lowercase()) else {
                break;
            };
            frame = next;
            remaining = rest;
        }
        self.named_at(source, frame, remaining)
    }

    pub(super) fn resolve(
        &mut self,
        source: &ModelLibrary,
        node: &NodeReference,
        budget: &WorkBudget,
    ) -> Result<Connection> {
        budget.charge(Resource::GeneratedNodes, 1)?;
        budget.charge(Resource::EmittedBytes, node.name.len())?;
        Ok(match node.kind {
            NodeKind::LogicLow => Connection::Constant(Constant::Low),
            NodeKind::LogicHigh => Connection::Constant(Constant::High),
            NodeKind::LogicUnknown => Connection::Constant(Constant::Unknown),
            NodeKind::NotConnected => Connection::Disconnected(self.fresh(budget)?),
            NodeKind::Global => {
                Connection::Electrical(Node::Global(node.name.to_ascii_lowercase()))
            }
            NodeKind::Named => self.named(source, &node.name)?,
        })
    }

    pub(super) fn root_alias(&mut self, alias: &str, name: &str) -> Result<()> {
        let frame = self.current()?;
        self.frames[frame].ports.insert(
            alias.to_ascii_lowercase(),
            Connection::Electrical(Node::Global(name.to_ascii_lowercase())),
        );
        Ok(())
    }

    pub(super) fn enter(
        &mut self,
        source: &ModelLibrary,
        formals: &[String],
        actuals: &[String],
        instance: &str,
        language: SourceDialect,
        budget: &WorkBudget,
    ) -> Result<()> {
        let actuals = actuals
            .iter()
            .map(|actual| {
                let node = if language == SourceDialect::Pspice {
                    NodeReference::parse(actual)?
                } else {
                    NodeReference {
                        name: actual.clone(),
                        kind: NodeKind::Named,
                    }
                };
                self.resolve(source, &node, budget)
            })
            .collect::<Result<Vec<_>>>()?;
        self.enter_bound(formals, actuals, instance, budget)
    }

    /// Enter a synthesized occurrence using actual identities rather than
    /// reinterpreting a flattened hierarchical spelling as a root node.
    pub(super) fn enter_bound(
        &mut self,
        formals: &[String],
        actuals: Vec<Connection>,
        instance: &str,
        budget: &WorkBudget,
    ) -> Result<()> {
        anyhow::ensure!(
            formals.len() == actuals.len(),
            "electrical port arity mismatch"
        );
        budget.charge(Resource::GeneratedNodes, 1)?;
        budget.charge(Resource::EmittedBytes, instance.len())?;
        let mut frame = Frame::default();
        for (formal, connection) in formals.iter().zip(actuals) {
            budget.charge(Resource::EmittedBytes, formal.len())?;
            anyhow::ensure!(
                frame
                    .ports
                    .insert(formal.to_ascii_lowercase(), connection)
                    .is_none(),
                "duplicate electrical formal {formal}"
            );
        }
        let parent = self.current()?;
        let id = self.frames.len();
        anyhow::ensure!(
            self.frames[parent]
                .children
                .insert(instance.to_ascii_lowercase(), id)
                .is_none(),
            "duplicate subcircuit occurrence {instance}"
        );
        frame.parent = Some((parent, instance.to_ascii_lowercase()));
        self.frames.push(frame);
        self.active.push(id);
        Ok(())
    }

    pub(super) fn leave(&mut self) -> Result<()> {
        anyhow::ensure!(
            self.active.len() > 1,
            "cannot leave root electrical occurrence"
        );
        self.active.pop();
        Ok(())
    }

    pub(super) fn observe_analog(
        &mut self,
        source: &ModelLibrary,
        text: &str,
        bjt_model_end: Option<usize>,
        budget: &WorkBudget,
    ) -> Result<()> {
        for row in text.lines() {
            budget.charge(Resource::ScannedBytes, row.len())?;
            let operands = analog_node_operands(row, bjt_model_end)?;
            for node in operands.terminals {
                budget.charge(Resource::GeneratedNodes, 1)?;
                budget.charge(Resource::EmittedBytes, node.len())?;
                self.analog.insert(self.named(source, node)?);
            }
            for node in operands.probes {
                budget.charge(Resource::GeneratedNodes, 1)?;
                budget.charge(Resource::EmittedBytes, node.len())?;
                self.probes.push((self.current()?, node.to_owned()));
            }
        }
        Ok(())
    }

    pub(super) fn resolve_probes(
        &mut self,
        source: &ModelLibrary,
        budget: &WorkBudget,
    ) -> Result<()> {
        for (frame, name) in std::mem::take(&mut self.probes) {
            budget.charge(Resource::EvaluationSteps, name.len())?;
            self.analog.insert(self.probe(source, frame, &name));
        }
        Ok(())
    }

    pub(super) const fn analog(&self) -> &BTreeSet<Connection> {
        &self.analog
    }

    pub(super) fn electrical_name(&self, node: &Node, budget: &WorkBudget) -> Result<String> {
        match node {
            Node::Global(name) => {
                budget.charge(Resource::EmittedBytes, name.len())?;
                Ok(name.clone())
            }
            Node::Local { frame, name } => {
                let mut components = vec![name.as_str()];
                let mut current = *frame;
                while let Some((parent, instance)) = &self.frames[current].parent {
                    budget.charge(Resource::GeneratedNodes, 1)?;
                    components.push(instance);
                    current = *parent;
                }
                components.reverse();
                for name in &components {
                    budget.charge(Resource::EmittedBytes, name.len().saturating_add(1))?;
                }
                Ok(components.join("."))
            }
            Node::DeviceThermal { .. } => {
                anyhow::bail!("thermal node cannot bind a source event terminal")
            }
        }
    }

    pub(super) fn pins(
        &mut self,
        source: &ModelLibrary,
        declaration: &DigitalDeclaration,
        budget: &WorkBudget,
    ) -> Result<Vec<BoundPin>> {
        declaration
            .instance
            .declaration
            .pins
            .iter()
            .map(|pin| {
                let connection = self.resolve(source, &pin.node, budget)?;
                let connection = if matches!(connection, Connection::Disconnected(_))
                    && pin.node.kind != NodeKind::NotConnected
                {
                    Connection::Disconnected(self.fresh(budget)?)
                } else {
                    connection
                };
                if pin.role.is_analog() {
                    anyhow::ensure!(
                        matches!(connection, Connection::Electrical(_)),
                        "non-electrical explicit analog interface terminal"
                    );
                    self.analog.insert(connection.clone());
                }
                Ok(BoundPin {
                    role: pin.role,
                    ordinal: pin.ordinal,
                    local: pin.node.name.clone(),
                    connection,
                    physical_interface: None,
                })
            })
            .collect()
    }
}

pub(super) mod emit;
pub(super) mod graph;

pub(super) fn effective_gmin(
    rows: &[(String, usize)],
    library: &ModelLibrary,
    swept: &BTreeSet<String>,
    budget: &WorkBudget,
) -> Result<f64> {
    let mut result = 1e-12;
    for (row, _) in rows.iter().skip(1) {
        let Some((command, fields)) = row.split_once(char::is_whitespace) else {
            continue;
        };
        if !matches!(
            command.to_ascii_uppercase().as_str(),
            ".OPTION" | ".OPTIONS" | ".OPT"
        ) {
            continue;
        }
        budget.charge(Resource::ScannedBytes, fields.len())?;
        for field in model_normalize_ngspice::model_card::parse_parameter_fields(fields, &[])? {
            if field.name.eq_ignore_ascii_case("GMIN") {
                result = library.evaluate_fixed_scalar(
                    0,
                    field.expression.as_deref().context("missing GMIN value")?,
                    swept,
                )?;
            }
        }
    }
    anyhow::ensure!(
        result.is_finite() && result > 0. && result.recip().is_finite(),
        "invalid interface GMIN"
    );
    Ok(result)
}

pub(super) type ScopeFrame = (usize, Arc<Scope>);

pub(super) struct Pending<'a> {
    pub declaration: &'a DigitalDeclaration,
    pub line: usize,
    pub path: Vec<String>,
    pub scopes: Vec<ScopeFrame>,
    pub pins: Vec<BoundPin>,
}

pub(in crate::dialect::hspice) struct Occurrence<'a> {
    pub path: Vec<String>,
    pub line: usize,
    pub device: BoundDigital<'a>,
    pub pins: Vec<BoundPin>,
    pub(super) scopes: Vec<ScopeFrame>,
}

pub(super) fn matches_scope(source: &ModelLibrary, mut scope: usize, location: &Location) -> bool {
    for component in location.scope.iter().rev() {
        let current = &source.scopes[scope];
        if !current
            .name
            .as_ref()
            .is_some_and(|name| name.eq_ignore_ascii_case(component))
        {
            return false;
        }
        let Some(parent) = current.parent else {
            return false;
        };
        scope = parent;
    }
    scope == 0
}

impl<'a> Pending<'a> {
    pub(super) fn bind(
        self,
        source: &ModelLibrary,
        library: &ModelLibrary,
        options: DigitalOptions,
        swept: &BTreeSet<String>,
        limit: usize,
        budget: &WorkBudget,
    ) -> Result<Occurrence<'a>> {
        let device = self.declaration.bind(
            options,
            |location, field| {
                let (_, scope) = self
                    .scopes
                    .iter()
                    .rev()
                    .find(|(scope, _)| matches_scope(source, *scope, location))
                    .with_context(|| {
                        format!(
                            "missing actual PSpice declaration scope {:?}",
                            location.scope
                        )
                    })?;
                let value = field
                    .expression
                    .as_deref()
                    .context("missing digital numeric value")?;
                budget.charge(Resource::ScannedBytes, value.len())?;
                let value = lower_spice_expression(
                    value,
                    DialectContext {
                        language: SourceDialect::Pspice,
                        separator: None,
                    },
                    limit,
                    budget,
                )?;
                let value = scope.expression(&value)?;
                library.evaluate_fixed_scalar(0, inner(&value), swept)
            },
            |_, field| {
                // Interface references remain names; their actual electrical
                // definition is resolved by the topology/interface binder.
                Ok(field
                    .expression
                    .as_deref()
                    .context("missing digital interface name")?
                    .to_owned())
            },
            budget,
        )?;
        Ok(Occurrence {
            path: self.path,
            line: self.line,
            device,
            pins: self.pins,
            scopes: self.scopes,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dialect::hspice::{hierarchy, lower_expansion, pspice};
    use crate::{ModelTarget, OriginLine};
    use model_normalize_ngspice::pspice::{
        digital_corners::SelectedTiming, digital_timing::TimingPath,
    };
    use model_preprocess_simplis::source_dialect::ScopedStatement;
    use std::path::PathBuf;

    fn lower(
        source: &str,
        budget: &WorkBudget,
        limit: usize,
    ) -> Result<crate::dialect::hspice::LoweredExpansion> {
        let context = DialectContext {
            language: SourceDialect::Pspice,
            separator: None,
        };
        let statements: Vec<_> = source
            .lines()
            .enumerate()
            .map(|(index, text)| ScopedStatement {
                source: "witness.cir".to_owned(),
                context,
                first_line: index + 1,
                last_line: index + 1,
                text: text.to_owned(),
            })
            .collect();
        let origins = statements
            .iter()
            .map(|statement| OriginLine {
                source: PathBuf::from(&statement.source),
                line: statement.first_line,
                last_line: statement.last_line,
                linked: None,
            })
            .collect();
        let lowered = lower_expansion(
            &statements,
            origins,
            ModelTarget::PreparedSolverV1,
            Vec::new(),
            limit,
            budget,
        )?;
        let lowered = pspice::project(lowered, limit, budget)?;
        Ok(lowered)
    }

    #[test]
    fn explicit_interfaces_keep_physical_branches_and_occurrence_local_event_nets() -> Result<()> {
        let source = r#"explicit interface witness
.model recv DOUTPUT(S0NAME="0" S0VLO=-1 S0VHI=1 S1NAME="1" S1VLO=2 S1VHI=6 SXNAME="X" RLOAD=10k CLOAD=2p TIMESTEP=1.5n)
.model drv DINPUT(S0NAME="0" S0RLO=10 S0RHI=1Meg S0TSW=1n S1NAME="1" S1RLO=1Meg S1RHI=10 S1TSW=2n S2NAME="X" S2RLO=100 S2RHI=100 S2TSW=3n CLO=4p CHI=5p)
.model io UIO(INLD=20p OUTLD=2p)
.model t UGATE(TPLHTY=10n TPHLTY=10n)
.subckt cell p lo hi out
O1 p lo recv DGTLNET=d io
U1 BUF hi lo d q t io
N1 out lo hi drv DGTLNET=q io
.ends
X1 a 0 vcc y cell
X2 b 0 vcc z cell
R1 y 0 1k
R2 z 0 1k
.end
"#;
        let budget = WorkBudget::default();
        let limit = 1 << 20;
        let lowered = lower(source, &budget, limit)?;
        let bound = hierarchy::bind(&lowered, None, limit, &budget)?;
        let text = std::str::from_utf8(&bound.bytes)?;
        assert_eq!(bound.digital.len(), 6);
        assert_eq!(bound.event_graph.interfaces, [] as [graph::Interface; 0]);
        assert_eq!(bound.event_graph.explicit.len(), 4);
        assert_eq!(text.matches("preprocess_logic_range(").count(), 2);
        assert_eq!(text.matches("preprocess_logic_conductance(").count(), 4);
        for (input, output, local) in [("a", "y", "x1"), ("b", "z", "x2")] {
            assert!(
                text.contains(&format!("%vd({input} 0) %d {local}.d")),
                "{text}"
            );
            assert!(
                text.contains(&format!("%d {local}.q %gd({output} 0)")),
                "{text}"
            );
            assert!(
                text.contains(&format!("%d {local}.q %gd({output} vcc)")),
                "{text}"
            );
        }
        assert_eq!(text.matches("input_capacitance=2e-11").count(), 2, "{text}");
        assert_eq!(text.matches("resistance_geometric=1").count(), 4);
        assert_eq!(
            text.matches("resistance_clock_frequency=1e10").count(),
            4,
            "{text}"
        );
        assert_eq!(
            text.matches("sample_frequency=1e10 sample_stride=1.5e1")
                .count(),
            2,
            "{text}"
        );
        Ok(())
    }

    #[test]
    fn unresolved_interfaces_never_pass_through_as_native_devices() {
        for declaration in [
            "N1 a 0 vcc missing DGTLNET=d io",
            "O1 a 0 missing DGTLNET=d io",
        ] {
            let source = format!("unresolved interface witness\n{declaration}\n.end\n");
            let result = lower(&source, &WorkBudget::default(), 1 << 20);
            assert!(result.is_err(), "{declaration}");
        }
    }

    #[test]
    fn actual_occurrences_bind_inherited_timing_in_declaration_scope() -> Result<()> {
        let source = "digital scope witness\n.param global_delay=10n\n.model base UGATE(TPLHTY={global_delay})\n.subckt cell in out PARAMS: local_delay=2n sink=50\n.model timing AKO:base UGATE(TPHLTY={local_delay})\n.model io UIO(DRVL={sink})\nU1 BUF $G_DPWR $G_DGND in out timing io\n.ends\nX1 a b cell PARAMS: local_delay=3n sink=25\nX2 c d cell PARAMS: local_delay=4n sink=100\n.end\n";
        let budget = WorkBudget::default();
        let limit = 1 << 20;
        let lowered = lower(source, &budget, limit)?;
        let bound = hierarchy::bind(&lowered, None, limit, &budget)?;
        assert_eq!(bound.digital.len(), 2);
        for (occurrence, (name, delay, rank)) in bound
            .digital
            .iter()
            .zip([("X1", 3e-9, 46), ("X2", 4e-9, 36)])
        {
            assert_eq!(occurrence.path, [name, "U1"]);
            let paths = occurrence
                .device
                .selected_timing()
                .collect::<Result<Vec<_>>>()?;
            for (path, value) in paths {
                let expected = match path {
                    TimingPath::Rise => 10e-9,
                    TimingPath::Fall => delay,
                    _ => continue,
                };
                let SelectedTiming::Point { value } = value else {
                    anyhow::bail!("expected a point corner");
                };
                assert!(
                    (value - expected).abs() < 1e-22,
                    "{path:?}: {value} != {expected}"
                );
            }
            assert_eq!(occurrence.device.strength.ranks[0], rank);
        }
        Ok(())
    }
    #[test]
    fn actual_connections_keep_root_locals_globals_and_constants_disjoint() -> Result<()> {
        use PinRole::{Ground, Input, Output, Power};
        let source = "digital connections witness
.model t UGATE(TPLHTY=1n TPHLTY=1n)
.model io UIO()
.subckt leaf y OPTIONAL: p=foo c=$D_HI n=$D_NC
U1 BUF $G_DPWR $G_DGND p y t io
U2 BUF $G_DPWR $G_DGND c $G_SHARED t io
U3 BUF $G_DPWR $G_DGND n n t io
.ends
.subckt middle y
Ulocal BUF $G_DPWR $G_DGND $D_LO foo t io
Xdefault y leaf
Xactual foo leafout leaf
Xoverride inner foo $D_LO $D_NC leaf
.ends
Uroot BUF $G_DPWR $G_DGND $D_HI foo t io
X1 a middle
X2 b middle
Xtop c leaf
.end
";
        let budget = WorkBudget::default();
        let limit = 1 << 20;
        let lowered = lower(source, &budget, limit)?;
        let bound = hierarchy::bind(&lowered, None, limit, &budget)?;
        let pin = |path: &[&str], role| -> Result<Connection> {
            let occurrence = bound
                .digital
                .iter()
                .find(|occurrence| {
                    occurrence
                        .path
                        .iter()
                        .map(String::as_str)
                        .eq(path.iter().copied())
                })
                .context("missing occurrence")?;
            Ok(occurrence
                .pins
                .iter()
                .find(|pin| pin.role == role)
                .context("missing pin")?
                .connection
                .clone())
        };
        let root = Connection::Electrical(Node::Global("foo".to_owned()));
        assert_eq!(pin(&["Uroot"], Output)?, root);
        for call in ["X1", "X2"] {
            let local = pin(&[call, "Ulocal"], Output)?;
            assert!(matches!(local, Connection::Electrical(Node::Local { .. })));
            assert_eq!(pin(&[call, "Xdefault", "U1"], Input)?, root);
            assert_eq!(pin(&[call, "Xoverride", "U1"], Input)?, local);
            assert_eq!(pin(&[call, "Xactual", "U1"], Output)?, local);
            assert_eq!(
                pin(&[call, "Xdefault", "U2"], Input)?,
                Connection::Constant(Constant::High)
            );
            assert_eq!(
                pin(&[call, "Xoverride", "U2"], Input)?,
                Connection::Constant(Constant::Low)
            );
            let input = pin(&[call, "Xdefault", "U3"], Input)?;
            let output = pin(&[call, "Xdefault", "U3"], Output)?;
            assert!(matches!(input, Connection::Disconnected(_)));
            assert!(matches!(output, Connection::Disconnected(_)));
            assert_ne!(
                input, output,
                "PSpice NC is disconnected separately at each leaf"
            );
        }
        assert_ne!(
            pin(&["X1", "Ulocal"], Output)?,
            pin(&["X2", "Ulocal"], Output)?
        );
        assert_eq!(pin(&["Xtop", "U1"], Input)?, root);
        let shared = pin(&["Xtop", "U2"], Output)?;
        assert!(matches!(shared, Connection::Electrical(Node::Global(_))));
        assert_eq!(pin(&["X1", "Xdefault", "U2"], Output)?, shared);
        assert_eq!(pin(&["X2", "Xoverride", "U2"], Output)?, shared);
        assert_eq!(pin(&["Xtop", "U1"], Power)?, pin(&["X1", "Ulocal"], Power)?);
        assert_eq!(
            pin(&["Xtop", "U1"], Ground)?,
            pin(&["X2", "Ulocal"], Ground)?
        );
        assert_ne!(pin(&["Xtop", "U1"], Power)?, pin(&["Xtop", "U1"], Ground)?);
        assert!(
            !String::from_utf8_lossy(&bound.bytes).contains("$D_"),
            "reserved node spelling escaped into native hierarchy"
        );
        Ok(())
    }
    #[test]
    fn mixed_domain_incidence_tracks_physical_occurrences_and_forward_probes() -> Result<()> {
        use PinRole::{Input, Output};
        let source = "digital incidence witness
.model t UGATE(TPLHTY=1n TPHLTY=1n)
.model io UIO()
.model np NPN(IS=1e-14)
.subckt cell in out
U1 BUF $G_DPWR $G_DGND in middle t io
U2 BUF $G_DPWR $G_DGND middle out t io
Q1 collector base 0 substrate np
U3 BUF $G_DPWR $G_DGND substrate np t io
U4 BUF $G_DPWR $G_DGND $D_HI probed t io
.ends
B1 observation 0 V={V(X1.probed)}
V1 a 0 1
X1 a b cell
X2 c d cell
R1 b 0 1k
.end
";
        let budget = WorkBudget::default();
        let limit = 1 << 20;
        let lowered = lower(source, &budget, limit)?;
        let bound = hierarchy::bind(&lowered, None, limit, &budget)?;
        let analog = |path: &[&str], role| -> Result<bool> {
            let (index, occurrence) = bound
                .digital
                .iter()
                .enumerate()
                .find(|(_, occurrence)| {
                    occurrence
                        .path
                        .iter()
                        .map(String::as_str)
                        .eq(path.iter().copied())
                })
                .context("missing occurrence")?;
            let pin = occurrence
                .pins
                .iter()
                .position(|pin| pin.role == role)
                .context("missing pin")?;
            Ok(bound.event_graph.interfaces.iter().any(|interface| {
                interface.terminal
                    == graph::Terminal {
                        occurrence: index,
                        pin,
                    }
            }))
        };
        assert!(analog(&["X1", "U1"], Input)?);
        assert!(!analog(&["X2", "U1"], Input)?);
        assert!(analog(&["X1", "U2"], Output)?);
        assert!(!analog(&["X2", "U2"], Output)?);
        for call in ["X1", "X2"] {
            assert!(!analog(&[call, "U1"], Output)?);
            assert!(analog(&[call, "U3"], Input)?);
            assert!(
                !analog(&[call, "U3"], Output)?,
                "model name misclassified as analog node"
            );
        }
        assert!(analog(&["X1", "U4"], Output)?);
        assert!(!analog(&["X2", "U4"], Output)?);
        let graph = &bound.event_graph;
        assert_eq!(graph.interfaces.len(), 5);
        assert_eq!(
            graph.nets.iter().filter(|net| net.is_none()).count(),
            graph.interfaces.len()
        );
        let interface_nets: BTreeSet<_> = graph
            .interfaces
            .iter()
            .map(|interface| interface.event)
            .collect();
        assert_eq!(interface_nets.len(), graph.interfaces.len());
        assert_eq!(
            graph
                .interfaces
                .iter()
                .filter(|interface| interface.direction == graph::InterfaceDirection::Drive)
                .count(),
            2
        );
        for interface in &graph.interfaces {
            let pin = &bound.digital[interface.terminal.occurrence].pins[interface.terminal.pin];
            assert!(matches!(pin.connection, Connection::Electrical(_)));
        }
        Ok(())
    }

    #[test]
    fn event_lanes_preserve_shared_physical_inputs_and_complementary_laws() -> Result<()> {
        use graph::Operation;
        use model_normalize_ngspice::pspice::digital_instance::{Gate, Sequential};
        let source = "digital lane witness
.model t UGATE(TPLHTY=1n TPHLTY=1n)
.model tri UTGATE(TPLHTY=1n TPHLTY=1n)
.model ff UEFF(TPCLKQLHTY=1n TPCLKQHLTY=1n)
.model io UIO(INLD=2p)
U1 AND3A(2,2) p g a b c d en y z tri io
U2 AO(2,2) p g a b c d o t io
U3 DFF(2) p g pre clr clk d0 d1 q0 q1 qb0 qb1 ff io
U4 JKFFDE(1) p g pre clr clk pos neg j k jq jqb ff io
U5 PULLUP(2) p g a b io
.end
";
        let budget = WorkBudget::default();
        let limit = 1 << 20;
        let lowered = lower(source, &budget, limit)?;
        let bound = hierarchy::bind(&lowered, None, limit, &budget)?;
        let graph = &bound.event_graph;
        assert_eq!(graph.lanes.len(), 11);
        assert_eq!(graph.interfaces, [] as [graph::Interface; 0]);
        let lanes = |occurrence| {
            graph
                .lanes
                .iter()
                .filter(move |lane| lane.output.occurrence == occurrence)
                .collect::<Vec<_>>()
        };
        let tri = lanes(0);
        assert_eq!(tri.len(), 2);
        assert_eq!(tri[0].inputs[2].net, tri[1].inputs[2].net);
        assert_eq!(tri[0].inputs[2].capacitance, 2e-12);
        assert_eq!(tri[1].inputs[2].capacitance, 0.);
        assert_eq!(
            tri[0].operation,
            Operation::Gate {
                operation: Gate::And,
                group_width: None,
                tristate: true
            }
        );
        let compound = lanes(1);
        assert_eq!(compound.len(), 1);
        assert_eq!(compound[0].inputs.len(), 4);
        assert_eq!(
            compound[0].operation,
            Operation::Gate {
                operation: Gate::AndOr,
                group_width: Some(2),
                tristate: false
            }
        );
        let d = lanes(2);
        assert_eq!(d.len(), 4);
        assert_eq!(d[0].inputs[0].net, d[1].inputs[0].net);
        assert!(!d[0].inputs[0].inverted);
        assert!(d[1].inputs[0].inverted);
        assert_eq!(d[0].inputs[2].net, d[1].inputs[3].net);
        assert_eq!(
            d[0].operation,
            Operation::Sequential {
                operation: Sequential::Dff,
                complementary: false
            }
        );
        assert_eq!(
            d[1].operation,
            Operation::Sequential {
                operation: Sequential::Dff,
                complementary: true
            }
        );
        assert_eq!(
            d.iter()
                .flat_map(|lane| &lane.inputs)
                .filter(|input| input.capacitance > 0.)
                .count(),
            5
        );
        let jk = lanes(3);
        assert_eq!(jk[0].inputs[0].net, jk[1].inputs[1].net);
        assert_eq!(jk[0].inputs[1].net, jk[1].inputs[0].net);
        assert_eq!(jk[0].inputs[3].net, jk[1].inputs[3].net);
        assert_eq!(jk[0].inputs[4].net, jk[1].inputs[4].net);
        assert_eq!(jk[0].inputs[5].net, jk[1].inputs[6].net);
        assert_eq!(lanes(4).len(), 2);
        assert!(
            lanes(4)
                .iter()
                .all(|lane| lane.operation == Operation::Constant(true) && lane.inputs.is_empty())
        );
        Ok(())
    }

    #[test]
    fn immutable_constants_have_sources_but_no_writable_bus() -> Result<()> {
        let source = "digital immutable witness
.model t UGATE(TPLHTY=1n TPHLTY=1n)
.model io UIO()
.subckt cell p y
U1 BUF $G_DPWR $G_DGND $D_LO p t io
U2 BUF $G_DPWR $G_DGND p y t io
.ends
X1 $D_HI q cell
U3 BUF $G_DPWR $G_DGND $D_HI r t io
.end
";
        let budget = WorkBudget::default();
        let limit = 1 << 20;
        let lowered = lower(source, &budget, limit)?;
        let bound = hierarchy::bind(&lowered, None, limit, &budget)?;
        let graph = &bound.event_graph;
        assert_eq!(graph.lanes.len(), 3);
        assert_ne!(graph.lanes[0].net, graph.lanes[1].inputs[0].net);
        assert_eq!(graph.lanes[1].inputs[0].net, graph.lanes[2].inputs[0].net);
        assert_eq!(graph.nets[graph.lanes[0].net.0], None);
        assert_eq!(
            graph.nets[graph.lanes[1].inputs[0].net.0],
            Some(Connection::Constant(Constant::High))
        );
        let text = std::str::from_utf8(&bound.bytes)?;
        assert_eq!(text.matches("preprocess_logic_constant(").count(), 2);
        assert_eq!(text.matches("preprocess_logic_event(").count(), 3);
        Ok(())
    }

    #[test]
    fn emitted_models_retain_selected_timing_and_complementary_initialization() -> Result<()> {
        use model_normalize_ngspice::model_card::parse_model_card;
        let source = "digital emission witness
.model t UEFF(TPCLKQLHMN=1n TPCLKQLHTY=2n TPCLKQLHMX=3n TPCLKQHLMN=4n TPCLKQHLTY=5n TPCLKQHLMX=6n TSUDCLKMN=1n TSUDCLKTY=2n TSUDCLKMX=3n THDCLKTY=-1n)
.model io UIO(INLD=2p OUTLD=3p DRVL=25 DRVH=100 TPWRT=2n)
U1 DFFDE(1) p g $D_HI $D_HI clk $D_HI $D_LO d q qb t io MNTYMXDLY=4
.end
";
        let budget = WorkBudget::default();
        let limit = 1 << 20;
        let lowered = lower(source, &budget, limit)?;
        let bound = hierarchy::bind(&lowered, None, limit, &budget)?;
        let text = std::str::from_utf8(&bound.bytes)?;
        let models = text
            .lines()
            .filter(|line| line.contains("preprocess_logic_event("))
            .collect::<Vec<_>>();
        assert_eq!(models.len(), 2);
        for (index, row) in models.iter().enumerate() {
            let card = parse_model_card(row, 1, &[])?;
            let field = |name: &str| -> Result<&str> {
                card.parameters
                    .iter()
                    .find(|field| field.name.eq_ignore_ascii_case(name))
                    .and_then(|field| field.expression.as_deref())
                    .with_context(|| format!("missing emitted {name}"))
            };
            let values = |name| -> Result<Vec<f64>> {
                field(name)?
                    .trim_matches(['[', ']'])
                    .split_ascii_whitespace()
                    .map(|value| Ok(value.parse()?))
                    .collect()
            };
            assert_eq!(field("operation")?, "19");
            assert_eq!(values("delay_windows")?, [1., 3., 4., 6.].map(|n| n * 1e-9));
            assert_eq!(values("timing_setup")?, [3e-9]);
            assert_eq!(values("timing_hold")?, [0.]);
            assert_eq!(values("edge_enable")?, [1., 1.]);
            assert_eq!(values("async_policy")?, [0., 0., 1., 2.]);
            assert_eq!(values("timing_violation")?, [2., 2., 2., 1., 2.]);
            assert_eq!(values("load_resistance")?, [25., 100., 250_000.]);
            assert_eq!(field("ic")?, "2");
            assert_eq!(values("inverted")?[0], if index == 0 { 0. } else { 1. });
            assert_eq!(field("delay_grid_frequency")?.parse::<f64>()?, 1e10);
            assert_eq!(field("pulse_reject")?.parse::<f64>()?, 2e-9);
        }
        assert!(text.contains("PSpice timing adjustment U1 THDCLKTY"));
        Ok(())
    }
}
