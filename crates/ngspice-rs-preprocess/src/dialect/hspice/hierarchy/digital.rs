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
        nodes::{NodeKind, NodeReference},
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
}

#[derive(Default)]
struct Frame {
    id: usize,
    ports: BTreeMap<String, Connection>,
}

pub(super) struct Topology {
    frames: Vec<Frame>,
    serial: usize,
}

impl Default for Topology {
    fn default() -> Self {
        Self {
            frames: vec![Frame::default()],
            serial: 0,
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

    fn named(&self, source: &ModelLibrary, name: &str) -> Result<Connection> {
        let frame = self
            .frames
            .last()
            .context("missing electrical occurrence frame")?;
        let name = name.to_ascii_lowercase();
        let name = if name == "gnd" { "0".to_owned() } else { name };
        Ok(if source.is_global_node(&name) || frame.id == 0 {
            Connection::Electrical(Node::Global(name))
        } else if let Some(connection) = frame.ports.get(&name) {
            connection.clone()
        } else {
            Connection::Electrical(Node::Local {
                frame: frame.id,
                name,
            })
        })
    }

    fn resolve(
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
        self.frames
            .last_mut()
            .context("missing root-terminal frame")?
            .ports
            .insert(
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
        language: SourceDialect,
        budget: &WorkBudget,
    ) -> Result<()> {
        anyhow::ensure!(
            formals.len() == actuals.len(),
            "electrical port arity mismatch"
        );
        let mut frame = Frame {
            id: self.fresh(budget)?,
            ports: BTreeMap::new(),
        };
        for (formal, actual) in formals.iter().zip(actuals) {
            let node = if language == SourceDialect::Pspice {
                NodeReference::parse(actual)?
            } else {
                NodeReference {
                    name: actual.clone(),
                    kind: NodeKind::Named,
                }
            };
            let connection = self.resolve(source, &node, budget)?;
            budget.charge(Resource::EmittedBytes, formal.len())?;
            anyhow::ensure!(
                frame
                    .ports
                    .insert(formal.to_ascii_lowercase(), connection)
                    .is_none(),
                "duplicate electrical formal {formal}"
            );
        }
        self.frames.push(frame);
        Ok(())
    }

    pub(super) fn leave(&mut self) -> Result<()> {
        anyhow::ensure!(
            self.frames.len() > 1,
            "cannot leave root electrical occurrence"
        );
        self.frames.pop();
        Ok(())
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
                Ok(BoundPin {
                    role: pin.role,
                    ordinal: pin.ordinal,
                    local: pin.node.name.clone(),
                    connection,
                })
            })
            .collect()
    }
}

pub(super) type ScopeFrame = (usize, Arc<Scope>);

pub(super) struct Pending<'a> {
    pub declaration: &'a DigitalDeclaration,
    pub path: Vec<String>,
    pub scopes: Vec<ScopeFrame>,
    pub pins: Vec<BoundPin>,
}

pub(in crate::dialect::hspice) struct Occurrence<'a> {
    pub path: Vec<String>,
    pub device: BoundDigital<'a>,
    pub pins: Vec<BoundPin>,
}

fn matches_scope(source: &ModelLibrary, mut scope: usize, location: &Location) -> bool {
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
            device,
            pins: self.pins,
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
        use PinRole::{Ground, Input, Output, Power};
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
}
