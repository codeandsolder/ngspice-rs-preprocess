//! Filtered-current recovery is an implicit current-coordinate DAE. Its core
//! is a controlled equation rather than an electrical KCL participant.
use super::{Slots, Topology, domain, noise_names};
use crate::ltspice_semiconductor::{PreparedBranch, PreparedInstance, Recovery};
use model_kernel_api::{
    Error, Point, Result,
    noise::{Injection, Sink, Source},
};

struct Core<'a> {
    bulk: &'a PreparedBranch,
    sidewall: Option<&'a PreparedBranch>,
    voltage: f64,
    current: f64,
    row: usize,
}

impl<'a> Core<'a> {
    fn new(
        topology: Topology,
        instance: &'a PreparedInstance,
        coordinates: &[f64],
    ) -> Result<Self> {
        let bulk = instance
            .bulk
            .as_ref()
            .ok_or(Error::Shape("missing recovery core"))?;
        let row = topology.bulk_node();
        let current = coordinates[row];
        // Using r as the unknown avoids cancellation and enormous algebraic
        // conductance in the micro-ohm series-resistance limit.
        let voltage = (-bulk.resistance()).mul_add(current, coordinates[0] - coordinates[1]);
        let sidewall = if topology.sidewall.has_series() {
            None
        } else {
            instance.sidewall.as_ref()
        };
        Ok(Self {
            bulk,
            sidewall,
            voltage,
            current,
            row,
        })
    }

    const fn junctions(&self) -> [(Option<&'a PreparedBranch>, bool); 2] {
        [(Some(self.bulk), false), (self.sidewall, true)]
    }
}

/// The core residual is r-I(v), storage -Q(v), where v=Va-Vc-Rr.
/// The second equation is z-r, storage tau*z. The electrical current
/// r+(z-r)/A is conservative independently of the two controlled rows.
pub(super) fn evaluate(
    topology: Topology,
    slots: &Slots,
    instance: &PreparedInstance,
    recovery: Recovery,
    coordinates: &[f64],
    out: &mut Point<'_>,
) -> Result<usize> {
    let core = Core::new(topology, instance, coordinates)?;
    let state = topology.state_node();
    let filtered = coordinates[state];
    let mut term = 0;
    out.residual.set(term, core.current)?;
    term += 1;
    let mut current = 0.;
    let mut charge = 0.;
    let mut conductance = 0.;
    let mut capacitance = 0.;
    for (branch, _) in core.junctions() {
        let Some(branch) = branch else { continue };
        let value = branch.evaluate(core.voltage).map_err(domain)?.total;
        out.residual.set(term, -value.current)?;
        term += 1;
        current += value.current;
        charge += value.charge;
        conductance += value.conductance;
        capacitance += value.capacitance;
    }
    let row = core.row;
    let r = core.current;
    let resistance = core.bulk.resistance();
    out.current[row] = r - current;
    out.charge[row] = -charge;
    out.conductance[slots.conductance.index(row, 0)?] = -conductance;
    out.conductance[slots.conductance.index(row, 1)?] = conductance;
    out.conductance[slots.conductance.index(row, row)?] = resistance.mul_add(conductance, 1.);
    out.capacitance[slots.capacitance.index(row, 0)?] = -capacitance;
    out.capacitance[slots.capacitance.index(row, 1)?] = capacitance;
    out.capacitance[slots.capacitance.index(row, row)?] = resistance * capacitance;
    out.current[state] = filtered - r;
    out.charge[state] = recovery.time_constant * filtered;
    out.conductance[slots.conductance.index(state, row)?] = -1.;
    out.conductance[slots.conductance.index(state, state)?] = 1.;
    out.capacitance[slots.capacitance.index(state, state)?] = recovery.time_constant;
    let terminal = recovery.inverse_area.mul_add(filtered - r, r);
    out.current[0] = terminal;
    out.current[1] = -terminal;
    let direct = 1. - recovery.inverse_area;
    out.conductance[slots.conductance.index(0, row)?] = direct;
    out.conductance[slots.conductance.index(1, row)?] = -direct;
    out.conductance[slots.conductance.index(0, state)?] = recovery.inverse_area;
    out.conductance[slots.conductance.index(1, state)?] = -recovery.inverse_area;
    // The correction is a physical filtered-minus-core current, not two
    // independent currents scaled by inverse area. At DC it vanishes even
    // for a very small area; splitting it would inflate the KCL tolerance.
    for value in [filtered, -r, r, recovery.inverse_area * (filtered - r)] {
        out.residual.set(term, value)?;
        term += 1;
    }
    Ok(term)
}

const fn injection(row: usize, re: f64) -> Injection {
    Injection { row, re, im: 0. }
}

pub(super) fn noise(
    topology: Topology,
    instance: &PreparedInstance,
    coordinates: &[f64],
    frequency: f64,
    sink: &mut dyn Sink,
) -> Result<()> {
    let core = Core::new(topology, instance, coordinates)?;
    for (branch, sidewall) in core.junctions() {
        let Some(branch) = branch else { continue };
        let value = branch.evaluate(core.voltage).map_err(domain)?;
        let [shot, flicker] = instance
            .branch_noise(value, sidewall, frequency)
            .map_err(domain)?;
        let names = noise_names(sidewall);
        for (name, density) in [(names[0], shot), (names[1], flicker)] {
            sink.push(Source {
                name,
                density,
                injections: &[injection(core.row, -1.)],
            })?;
        }
    }
    // The series Norton source directly drives the external electrical
    // port AND the controlled core equation. The latter is sign-reversed
    // relative to the voltage-coordinate KCL, yielding 1-hD, not h(1-D).
    sink.push(Source {
        name: "bulk_series",
        density: core.bulk.series_thermal().map_err(domain)?,
        injections: &[injection(0, 1.), injection(1, -1.), injection(core.row, 1.)],
    })
}
