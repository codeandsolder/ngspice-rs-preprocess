//! Elaborate the actual selected mixed-domain subcircuits through the ordinary
//! occurrence binder. Automatic interfaces are physical subcircuit calls,
//! not substitutes for the electrical behavior of their definitions.
use super::{
    Binder, Call, ModelLibrary, Parameter, Parameters, Rows, Scope, analysis_plan,
    bound_model_library,
    digital::{
        self, Connection, Occurrence,
        graph::{Graph, Interface, InterfaceDirection},
    },
};
use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::{
    parameter_scope::topology::Node,
    pspice::{digital_instance::PinRole, digital_io::InterfaceReference, nodes::NodeReference},
};
use model_preprocess_command::Resource;
use std::{collections::BTreeSet, sync::Arc};

#[derive(Clone, Copy)]
struct Selected {
    interface: usize,
    supply: usize,
}

/// The definition and actual lexical parent identify a power-supply call.
/// Arc identity is used only for membership, never for emission ordering.
type SupplyKey = (usize, *const Scope);

impl Binder<'_, '_> {
    fn selected_scope(
        &self,
        occurrence: &Occurrence<'_>,
        reference: &InterfaceReference,
    ) -> Result<Option<usize>> {
        let owner = if let Some(location) = &reference.declaration {
            occurrence
                .scopes
                .iter()
                .rev()
                .find(|(scope, _)| digital::matches_scope(self.source, *scope, location))
                .context("inactive PSpice interface declaration scope")?
                .0
        } else {
            0
        };
        Ok(self.index.resolve(self.source, owner, &reference.name))
    }

    fn selected_interface(
        &self,
        occurrence: &Occurrence<'_>,
        direction: InterfaceDirection,
    ) -> Result<Option<Selected>> {
        let io = &occurrence.device.io;
        let reference = match direction {
            InterfaceDirection::Receive => &io.analog_to_digital,
            InterfaceDirection::Drive => &io.digital_to_analog,
        };
        let Some(interface) = self.selected_scope(occurrence, reference)? else {
            return Ok(None);
        };
        let Some(supply) = self.selected_scope(occurrence, &io.power_supply)? else {
            return Ok(None);
        };
        Ok(Some(Selected { interface, supply }))
    }

    fn supply_key(&self, occurrence: &Occurrence<'_>, scope: usize) -> Result<SupplyKey> {
        let parent = self.source.scopes[scope]
            .parent
            .context("interface supply without lexical parent")?;
        let (_, names) = occurrence
            .scopes
            .iter()
            .rev()
            .find(|(id, _)| *id == parent)
            .context("inactive PSpice supply declaration scope")?;
        Ok((scope, Arc::as_ptr(names)))
    }

    fn physical_name(&self, connection: &Connection) -> Result<String> {
        let Connection::Electrical(node) = connection else {
            anyhow::bail!("automatic interface requires an electrical terminal");
        };
        self.digital_topology.electrical_name(node, self.budget)
    }

    fn generated_call(
        &mut self,
        scope: usize,
        ports: Vec<Connection>,
        actuals: Parameters,
        root: &Scope,
    ) -> Result<String> {
        let instance = format!("x{}", self.fresh('i')?);
        let provided = ports
            .iter()
            .map(|connection| self.physical_name(connection))
            .collect::<Result<Vec<_>>>()?;
        let node_tokens = provided
            .iter()
            .map(|name| (name.as_str(), name.len()))
            .collect::<Vec<_>>();
        let mut actual_nodes = self.call_nodes(scope, &node_tokens)?;
        let mut connections = ports;
        // Optional formal defaults follow the same binding policy as source X
        // calls. The provided terminals retain their original typed identities.
        for name in actual_nodes.iter_mut().skip(connections.len()) {
            let reference = NodeReference::parse(name)?;
            let connection = self
                .digital_topology
                .resolve(self.source, &reference, self.budget)?;
            if !matches!(connection, Connection::Electrical(_)) {
                *name = self.fresh('n')?;
            }
            connections.push(connection);
        }
        self.digital_topology.enter_bound(
            &self.source.scopes[scope].ports,
            connections,
            &instance,
            self.budget,
        )?;
        self.instantiate_call(
            Call {
                scope,
                instance,
                actual_nodes,
                actuals,
                multiplier: None,
            },
            root,
            root,
        )
    }

    fn bind_interface_call(
        &mut self,
        occurrence: &mut Occurrence<'_>,
        request: &Interface,
        selected: Selected,
        root: &Scope,
        supplies: &mut BTreeSet<SupplyKey>,
        generated: &mut BTreeSet<Connection>,
    ) -> Result<Rows> {
        let io = &occurrence.device.io;
        let physical = occurrence.pins[request.terminal.pin].connection.clone();
        ensure!(
            !generated.contains(&physical),
            "automatic interface's event terminal is connected to analog circuitry"
        );
        let event = Connection::Electrical(Node::Global(self.fresh('e')?));
        let rail = |role| {
            occurrence
                .pins
                .iter()
                .find(|pin| pin.role == role)
                .map(|pin| pin.connection.clone())
                .context("automatic interface missing supply terminal")
        };
        let [power, ground] = [rail(PinRole::Power)?, rail(PinRole::Ground)?];
        let (ports, arguments) = match request.direction {
            InterfaceDirection::Receive => (
                vec![physical.clone(), event.clone(), power, ground],
                vec![("CAPACITANCE", io.input_load)],
            ),
            InterfaceDirection::Drive => (
                vec![event.clone(), physical.clone(), power, ground],
                vec![
                    ("DRVH", io.drive_high),
                    ("DRVL", io.drive_low),
                    ("CAPACITANCE", io.output_load),
                ],
            ),
        };
        let actuals = arguments
            .into_iter()
            .map(|(name, value)| {
                (
                    name.to_owned(),
                    Parameter {
                        value: format!("{value:e}"),
                        line: occurrence.line,
                        actual: true,
                    },
                )
            })
            .collect();
        let key = self.supply_key(occurrence, selected.supply)?;
        let mut rows = Vec::new();
        if supplies.insert(key) {
            let text = self.generated_call(
                selected.supply,
                vec![Connection::Electrical(Node::Global("0".to_owned()))],
                Parameters::new(),
                root,
            )?;
            rows.push(self.account(text, occurrence.line)?);
        }
        let text = self.generated_call(selected.interface, ports, actuals, root)?;
        rows.push(self.account(text, occurrence.line)?);
        generated.insert(event.clone());
        let pin = &mut occurrence.pins[request.terminal.pin];
        pin.physical_interface = Some(physical);
        pin.connection = event;
        Ok(rows)
    }
}

impl<'d> Binder<'_, 'd> {
    /// Resolve interfaces in batches because the inserted definitions may have
    /// their own nested devices, model parameters and analog incidence.
    pub(super) fn bind_automatic_interfaces(
        &mut self,
        digital: &mut Vec<Occurrence<'d>>,
        root: &Scope,
        plan: Option<&analysis_plan::AnalysisPlan>,
        swept: &BTreeSet<String>,
        result: &mut Rows,
        library: &mut ModelLibrary,
    ) -> Result<Graph> {
        let mut supplies = BTreeSet::new();
        let mut generated = BTreeSet::new();
        loop {
            self.digital_topology
                .resolve_probes(self.source, self.budget)?;
            let graph = Graph::build(digital, self.digital_topology.analog(), self.budget)?;
            if self.target != super::ModelTarget::PreparedSolverV1 || graph.interfaces.is_empty() {
                return Ok(graph);
            }
            let mut rows = Vec::new();
            for request in &graph.interfaces {
                let occurrence = &mut digital[request.terminal.occurrence];
                let Some(selected) = self.selected_interface(occurrence, request.direction)? else {
                    continue;
                };
                self.budget.charge(
                    Resource::GeneratedNodes,
                    occurrence.scopes.len().saturating_mul(2),
                )?;
                // The synthesized call is emitted at the root, but any local
                // model definitions must use the original actual lexical frames.
                let previous_scopes =
                    std::mem::replace(&mut self.digital_scopes, occurrence.scopes.clone());
                let previous_frames = std::mem::replace(
                    &mut self.model_frames,
                    self.digital_model_frames[request.terminal.occurrence].clone(),
                );
                let previous_active = std::mem::replace(
                    &mut self.active,
                    occurrence
                        .scopes
                        .iter()
                        .skip(1)
                        .map(|(scope, _)| *scope)
                        .collect(),
                );
                rows.extend(self.bind_interface_call(
                    occurrence,
                    request,
                    selected,
                    root,
                    &mut supplies,
                    &mut generated,
                )?);
                self.active = previous_active;
                self.model_frames = previous_frames;
                self.digital_scopes = previous_scopes;
            }
            if rows.is_empty() {
                // Missing selected definitions remain explicit unresolved
                // interfaces; the public prepared target rejects this graph.
                return Ok(graph);
            }
            self.parameters.append(&mut rows);
            self.parameters.append(&mut self.emitted_definitions);
            let end = result
                .iter()
                .position(|(row, _)| analysis_plan::command(row) == ".END")
                .unwrap_or(result.len());
            result.splice(end..end, self.parameters.drain(..));
            *library = bound_model_library(result, self.budget)?;
            digital.extend(self.bind_digital(plan, root, library, swept)?);
            ensure!(
                digital.len() == self.digital_model_frames.len(),
                "digital occurrence context mismatch"
            );
        }
    }
}
