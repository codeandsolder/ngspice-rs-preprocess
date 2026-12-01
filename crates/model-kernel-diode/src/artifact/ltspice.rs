//! Conservative bulk and sidewall topology for the shared prepared-model ABI.

use std::sync::Arc;

use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Error, Kernel,
    Point, Result,
    derivative::{Builder, Patterns, SmallSlots},
    noise::Sink,
    residual::{Incidence, Layout},
    trial::TrialCapabilities,
};

use super::{BoundBranch, domain, noise_branch, parameter};
use crate::ltspice_semiconductor::{Instance, PreparedBranch, PreparedInstance, SourceModel};

mod recovery;

/// Prepared family for the exact `LTspice` semiconductor law, including active recovery.
pub const FAMILY: &str = "ltspice_semiconductor_diode";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BranchTopology {
    Absent,
    Shared,
    Series,
}

impl BranchTopology {
    const fn new(branch: Option<&PreparedBranch>) -> Self {
        match branch {
            None => Self::Absent,
            Some(branch) if branch.resistance() != 0. => Self::Series,
            Some(_) => Self::Shared,
        }
    }

    const fn has_series(self) -> bool {
        matches!(self, Self::Series)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Topology {
    bulk: BranchTopology,
    sidewall: BranchTopology,
    recovery: bool,
}

impl Topology {
    const fn new(instance: &PreparedInstance) -> Self {
        Self {
            bulk: BranchTopology::new(instance.bulk.as_ref()),
            sidewall: BranchTopology::new(instance.sidewall.as_ref()),
            recovery: instance.recovery.is_some(),
        }
    }

    const fn bulk_node(self) -> usize {
        if self.bulk.has_series() { 2 } else { 0 }
    }

    const fn side_node(self) -> usize {
        if self.sidewall.has_series() {
            if self.bulk.has_series() { 3 } else { 2 }
        } else {
            self.bulk_node()
        }
    }

    const fn state_node(self) -> usize {
        if self.sidewall.has_series() { 4 } else { 3 }
    }

    const fn width(self) -> usize {
        2 + self.bulk.has_series() as usize
            + self.sidewall.has_series() as usize
            + self.recovery as usize
    }
    fn terms(self) -> Vec<Incidence> {
        let mut terms = Vec::new();
        if self.recovery {
            let core = self.bulk_node();
            let state = self.state_node();
            terms.push(Incidence::Owned { row: core });
            terms.push(Incidence::Owned { row: core });
            if self.sidewall == BranchTopology::Shared {
                terms.push(Incidence::Owned { row: core });
            }
            terms.extend([
                Incidence::Owned { row: state },
                Incidence::Owned { row: state },
                Incidence::branch(0, 1),
                Incidence::branch(0, 1),
            ]);
            if self.sidewall.has_series() {
                terms.extend([
                    Incidence::branch(self.side_node(), 1),
                    Incidence::branch(0, self.side_node()),
                ]);
            }
        } else {
            for (branch, node) in [
                (self.bulk, self.bulk_node()),
                (self.sidewall, self.side_node()),
            ] {
                if branch != BranchTopology::Absent {
                    terms.push(Incidence::branch(node, 1));
                    if branch.has_series() {
                        terms.push(Incidence::branch(0, node));
                    }
                }
            }
        }
        terms
    }

    fn patterns(self) -> Result<Patterns> {
        let mut g = Builder::new(self.width())?;
        let mut c = Builder::new(self.width())?;
        if self.recovery {
            let core = self.bulk_node();
            let state = self.state_node();
            g.row(core, [0, 1, core])?;
            g.row(state, [core, state])?;
            g.branch(0, 1, [core, state])?;
            c.row(core, [0, 1, core])?;
            c.insert(state, state)?;
        }
        for (branch, node, side) in [
            (self.bulk, self.bulk_node(), false),
            (self.sidewall, self.side_node(), true),
        ] {
            if branch == BranchTopology::Absent || (self.recovery && !(side && branch.has_series()))
            {
                continue;
            }
            g.branch(node, 1, [node, 1])?;
            c.branch(node, 1, [node, 1])?;
            if branch.has_series() {
                g.branch(0, node, [0, node])?;
            }
        }
        Ok(Patterns {
            conductance: g.finish(),
            capacitance: c.finish(),
            admittance: None,
        })
    }
}

const MAX_ROWS: usize = 5;

#[derive(Clone, Copy, Debug)]
struct JunctionSlots {
    current: BoundBranch,
    storage: BoundBranch,
    series: Option<BoundBranch>,
}

impl JunctionSlots {
    fn bind(layout: &Layout, node: usize, series: bool) -> Result<Self> {
        Ok(Self {
            current: BoundBranch::bind(layout.conductance(), node, 1)?,
            storage: BoundBranch::bind(layout.capacitance(), node, 1)?,
            series: if series {
                Some(BoundBranch::bind(layout.conductance(), 0, node)?)
            } else {
                None
            },
        })
    }
}

#[derive(Debug)]
struct Slots {
    conductance: SmallSlots<MAX_ROWS>,
    capacitance: SmallSlots<MAX_ROWS>,
    junctions: [Option<JunctionSlots>; 2],
}

impl Slots {
    fn bind(topology: Topology, layout: &Layout) -> Result<Self> {
        let mut junctions = [None; 2];
        for (index, (branch, node)) in [
            (topology.bulk, topology.bulk_node()),
            (topology.sidewall, topology.side_node()),
        ]
        .into_iter()
        .enumerate()
        {
            if branch != BranchTopology::Absent
                && (!topology.recovery || (index == 1 && branch.has_series()))
            {
                junctions[index] = Some(JunctionSlots::bind(layout, node, branch.has_series())?);
            }
        }
        Ok(Self {
            conductance: SmallSlots::bind(layout.conductance())?,
            capacitance: SmallSlots::bind(layout.capacitance())?,
            junctions,
        })
    }
}

/// Immutable topology and resolved source model.
#[derive(Debug)]
pub struct SemiconductorKernel {
    model: SourceModel,
    topology: Topology,
    absolute_temperature: bool,
    slots: Slots,
}

/// Construct an artifact for the reference instance's topology and temperature
/// policy. The semantic fingerprint is supplied by the source binder.
///
/// # Errors
/// Invalid model, instance, series conductance or fingerprint.
pub fn artifact(
    model: &SourceModel,
    reference: Instance,
    absolute_temperature: bool,
    fingerprint: [u8; 16],
) -> Result<Arc<Artifact<SemiconductorKernel>>> {
    let prepared = model.bind(reference).map_err(domain)?;
    let topology = Topology::new(&prepared);
    check_resistance(&prepared)?;
    let equation = |name: &str, binding| Equation {
        name: name.into(),
        kind: EquationKind::Electrical,
        binding,
    };
    let mut equations = vec![
        equation("anode", Binding::Terminal),
        equation("cathode", Binding::Terminal),
    ];
    if topology.bulk.has_series() {
        equations.push(if topology.recovery {
            Equation {
                name: "recovery_core_current".into(),
                kind: EquationKind::Internal,
                binding: Binding::Hidden,
            }
        } else {
            equation("bulk_anode", Binding::Hidden)
        });
    }
    if topology.sidewall.has_series() {
        equations.push(equation("sidewall_anode", Binding::Hidden));
    }
    if topology.recovery {
        equations.push(Equation {
            name: "recovery_filtered_current".into(),
            kind: EquationKind::Internal,
            binding: Binding::Hidden,
        });
    }
    let mut parameters = [
        ("area", reference.area),
        ("perimeter", reference.perimeter.unwrap_or(0.)),
        ("multiplier", reference.multiplier),
        ("series", reference.series),
        ("gmin", reference.gmin),
    ]
    .map(|(name, value)| parameter(name, value))
    .to_vec();
    if absolute_temperature {
        parameters.push(parameter("absolute_temperature", reference.temperature));
    }
    let terms = topology.terms();
    let residual = Layout::new(&equations, terms, topology.patterns()?)?;
    let slots = Slots::bind(topology, &residual)?;
    Artifact::new(
        Descriptor {
            family: FAMILY.into(),
            fingerprint,
            abi: ABI_VERSION,
            taylor: model_kernel_api::taylor::TaylorCapability::Unavailable,
            residual,
            equations,
            parameters,
            charge: Capability::Computed,
            noise: Capability::Computed,
            trial: TrialCapabilities::ENGINE,
        },
        SemiconductorKernel {
            model: *model,
            topology,
            absolute_temperature,
            slots,
        },
    )
}

fn check_resistance(instance: &PreparedInstance) -> Result<()> {
    for junction in [instance.bulk.as_ref(), instance.sidewall.as_ref()]
        .into_iter()
        .flatten()
    {
        let r = junction.resistance();
        if r != 0. && !r.recip().is_finite() {
            return Err(Error::Domain("nonrepresentable series conductance".into()));
        }
    }
    Ok(())
}

impl SemiconductorKernel {
    const fn junctions<'a>(
        &self,
        instance: &'a PreparedInstance,
    ) -> [(Option<&'a PreparedBranch>, usize, bool); 2] {
        [
            (instance.bulk.as_ref(), self.topology.bulk_node(), false),
            (instance.sidewall.as_ref(), self.topology.side_node(), true),
        ]
    }
}

impl Kernel for SemiconductorKernel {
    type Prepared = PreparedInstance;

    fn prepare(
        &self,
        values: &[f64],
        context: model_kernel_api::TemperatureContext,
    ) -> Result<Self::Prepared> {
        let ambient_kelvin = context.ambient_kelvin();
        let (base, temperature) = match (self.absolute_temperature, values) {
            (false, [area, perimeter, multiplier, series, gmin]) => (
                [*area, *perimeter, *multiplier, *series, *gmin],
                ambient_kelvin,
            ),
            (true, [area, perimeter, multiplier, series, gmin, temp]) => {
                ([*area, *perimeter, *multiplier, *series, *gmin], *temp)
            }
            _ => return Err(Error::Shape("LTspice diode parameter count")),
        };
        let [area, perimeter, multiplier, series, gmin] = base;
        let prepared = self
            .model
            .bind(Instance {
                temperature,
                area,
                perimeter: Some(perimeter),
                multiplier,
                series,
                gmin,
            })
            .map_err(domain)?;
        if Topology::new(&prepared) != self.topology {
            return Err(Error::Unsupported(
                "LTspice diode topology requires new artifact",
            ));
        }
        check_resistance(&prepared)?;
        Ok(prepared)
    }

    fn evaluate(
        &self,
        instance: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<()> {
        let width = self.topology.width();
        if coordinates.len() != width
            || out.current.len() != width
            || out.charge.len() != width
            || out.conductance.len() != self.slots.conductance.slots()
            || out.capacitance.len() != self.slots.capacitance.slots()
        {
            return Err(Error::Shape("LTspice diode point"));
        }
        out.current.fill(0.);
        out.charge.fill(0.);
        out.conductance.fill(0.);
        out.capacitance.fill(0.);
        out.residual.electrical();
        let mut term = 0;
        if let Some(recovery) = instance.recovery {
            term = recovery::evaluate(
                self.topology,
                &self.slots,
                instance,
                recovery,
                coordinates,
                out,
            )?;
            if self.topology.sidewall.has_series() {
                let branch = instance
                    .sidewall
                    .as_ref()
                    .ok_or(Error::Shape("recovery sidewall"))?;
                evaluate_junction(
                    branch,
                    self.slots.junctions[1].ok_or(Error::Shape("recovery sidewall slots"))?,
                    self.topology.side_node(),
                    coordinates,
                    out,
                    &mut term,
                )?;
            }
        } else {
            for ((junction, node, _), slots) in self
                .junctions(instance)
                .into_iter()
                .zip(self.slots.junctions)
            {
                if let Some(junction) = junction {
                    evaluate_junction(
                        junction,
                        slots.ok_or(Error::Shape("diode junction slots"))?,
                        node,
                        coordinates,
                        out,
                        &mut term,
                    )?;
                }
            }
        }
        Ok(())
    }

    fn evaluate_noise(
        &self,
        instance: &Self::Prepared,
        coordinates: &[f64],
        frequency: f64,
        sink: &mut dyn Sink,
    ) -> Result<()> {
        if coordinates.len() != self.topology.width() {
            return Err(Error::Shape("LTspice diode noise coordinates"));
        }
        if instance.bulk.is_none() && instance.sidewall.is_none() {
            return noise_branch(sink, "bulk_shot", 0, 1, 0.);
        }
        if instance.recovery.is_some() {
            recovery::noise(self.topology, instance, coordinates, frequency, sink)?;
            if self.topology.sidewall.has_series() {
                let junction = instance
                    .sidewall
                    .as_ref()
                    .ok_or(Error::Shape("recovery sidewall"))?;
                junction_noise(
                    instance,
                    junction,
                    self.topology.side_node(),
                    true,
                    coordinates,
                    frequency,
                    sink,
                )?;
            }
        } else {
            for (junction, node, sidewall) in self.junctions(instance) {
                if let Some(junction) = junction {
                    junction_noise(
                        instance,
                        junction,
                        node,
                        sidewall,
                        coordinates,
                        frequency,
                        sink,
                    )?;
                }
            }
        }
        Ok(())
    }
}

fn evaluate_junction(
    junction: &PreparedBranch,
    slots: JunctionSlots,
    node: usize,
    coordinates: &[f64],
    out: &mut Point<'_>,
    term: &mut usize,
) -> Result<()> {
    let value = junction
        .evaluate(coordinates[node] - coordinates[1])
        .map_err(domain)?
        .total;
    out.residual.set(*term, value.current)?;
    *term += 1;
    slots.current.stamp(
        out.current,
        out.conductance,
        value.current,
        value.conductance,
    );
    slots
        .storage
        .stamp(out.charge, out.capacitance, value.charge, value.capacitance);
    if let Some(series) = slots.series {
        let g = junction.resistance().recip();
        let current = (coordinates[0] - coordinates[node]) * g;
        out.residual.set(*term, current)?;
        *term += 1;
        series.stamp(out.current, out.conductance, current, g);
    }
    Ok(())
}

const fn noise_names(sidewall: bool) -> [&'static str; 3] {
    if sidewall {
        ["sidewall_shot", "sidewall_flicker", "sidewall_series"]
    } else {
        ["bulk_shot", "bulk_flicker", "bulk_series"]
    }
}

fn junction_noise(
    instance: &PreparedInstance,
    junction: &PreparedBranch,
    node: usize,
    sidewall: bool,
    coordinates: &[f64],
    frequency: f64,
    sink: &mut dyn Sink,
) -> Result<()> {
    let value = junction
        .evaluate(coordinates[node] - coordinates[1])
        .map_err(domain)?;
    let [shot, flicker] = instance
        .branch_noise(value, sidewall, frequency)
        .map_err(domain)?;
    let names = noise_names(sidewall);
    noise_branch(sink, names[0], node, 1, shot)?;
    noise_branch(sink, names[1], node, 1, flicker)?;
    if junction.resistance() != 0. {
        noise_branch(
            sink,
            names[2],
            0,
            node,
            junction.series_thermal().map_err(domain)?,
        )?;
    }
    Ok(())
}
