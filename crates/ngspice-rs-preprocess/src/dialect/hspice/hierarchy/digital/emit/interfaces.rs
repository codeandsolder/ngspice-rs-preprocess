//! Realize explicit source interfaces as physical analog branches and
//! terminal-local event connections. No ideal rail approximation is used.

use super::{Emission, Occurrence, Topology, vector};
use crate::dialect::hspice::hierarchy::digital::Connection;
use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::pspice::{
    digital_instance::PinRole,
    digital_interface::{BoundInterface, DriverState, InterfaceState, ReceiverRange},
};
use std::fmt::Write as _;

const fn code(state: InterfaceState) -> usize {
    match state {
        InterfaceState::Low => 0,
        InterfaceState::High => 1,
        InterfaceState::Unknown => 2,
        InterfaceState::Rising => 3,
        InterfaceState::Falling => 4,
        InterfaceState::HighImpedance => 5,
    }
}

fn analog_name(
    occurrence: &Occurrence<'_>,
    role: PinRole,
    topology: &Topology,
    emission: &Emission<'_>,
) -> Result<String> {
    let pin = occurrence
        .pins
        .iter()
        .find(|pin| pin.role == role)
        .context("missing physical interface terminal")?;
    let Connection::Electrical(node) = &pin.connection else {
        anyhow::bail!("non-electrical physical interface terminal");
    };
    topology.electrical_name(node, emission.budget)
}

fn capacitor(
    emission: &mut Emission<'_>,
    line: usize,
    name: &str,
    a: &str,
    b: &str,
    value: f64,
) -> Result<()> {
    if value > 0. && a != b {
        emission.row(line, |row| {
            write!(row, "c{name} {a} {b} {value:e}")?;
            Ok(())
        })?;
    }
    Ok(())
}

struct Driver<'a> {
    states: &'a [DriverState],
    capacitance: [f64; 2],
    initial: Option<InterfaceState>,
}

impl Driver<'_> {
    fn emit(
        &self,
        emission: &mut Emission<'_>,
        occurrence: &Occurrence<'_>,
        topology: &Topology,
        event: &str,
        prefix: &str,
    ) -> Result<()> {
        let signal = analog_name(occurrence, PinRole::AnalogSignal, topology, emission)?;
        let references = [
            analog_name(occurrence, PinRole::AnalogReference, topology, emission)?,
            analog_name(occurrence, PinRole::AnalogHigh, topology, emission)?,
        ];
        let mut durations = [0.; 6];
        for state in self.states {
            durations[code(state.state)] = state.duration;
        }
        for (branch, reference) in references.iter().enumerate() {
            let name = format!("{prefix}b{branch}");
            let model = format!("{name}m");
            emission.row(occurrence.line, |row| {
                write!(row, "a{name} %d {event} %gd({signal} {reference}) {model}")?;
                Ok(())
            })?;
            emission.row(occurrence.line, |row| {
                write!(row, ".model {model} preprocess_logic_conductance(")?;
                let mut entries = Vec::new();
                for state in self.states {
                    let conductance = state.resistance[branch].recip();
                    ensure!(
                        conductance.is_finite() && conductance > 0.,
                        "unrepresentable interface branch conductance"
                    );
                    entries.extend([format!("{}", code(state.state)), format!("{conductance:e}")]);
                }
                vector(row, "conductance_by_state", entries)?;
                vector(row, "resistance_duration", durations)?;
                write!(
                    row,
                    " resistance_geometric=1 resistance_clock_frequency={:e}",
                    occurrence.device.options.frequency
                )?;
                if branch == 0 {
                    write!(
                        row,
                        " input_capacitance={:e}",
                        occurrence.device.io.input_load
                    )?;
                }
                if let Some(initial) = self.initial {
                    write!(row, " initial_state={}", code(initial))?;
                }
                row.write_char(')')?;
                Ok(())
            })?;
            capacitor(
                emission,
                occurrence.line,
                &name,
                &signal,
                reference,
                self.capacitance[branch],
            )?;
        }
        Ok(())
    }
}

struct Receiver<'a> {
    ranges: &'a [ReceiverRange],
    gap: Option<InterfaceState>,
    capacitance: f64,
    resistance: Option<f64>,
    timestep: Option<f64>,
}

const fn drive(state: InterfaceState, ranks: [u8; 3]) -> (usize, u8) {
    match state {
        InterfaceState::Low => (0, ranks[0]),
        InterfaceState::High => (1, ranks[1]),
        InterfaceState::Unknown => (2, ranks[2]),
        InterfaceState::Rising => (3, ranks[2]),
        InterfaceState::Falling => (4, ranks[2]),
        InterfaceState::HighImpedance => (2, 0),
    }
}

fn sample_stride(clock: f64, timestep: Option<f64>) -> Result<f64> {
    // The consumer projects integer base ticks onto binary64 time.
    // At 2^52 adjacent tick coordinates are no longer guaranteed distinct.
    const TICK_LIMIT: f64 = 4_503_599_627_370_496.;
    let ticks = timestep.map_or(1., |step| (step * clock).round_ties_even().max(1.));
    ensure!(
        (1. ..TICK_LIMIT).contains(&ticks) && (ticks / clock).is_finite(),
        "unrepresentable receiver observation lattice"
    );
    Ok(ticks)
}

impl Receiver<'_> {
    fn emit(
        &self,
        emission: &mut Emission<'_>,
        occurrence: &Occurrence<'_>,
        topology: &Topology,
        event: &str,
        prefix: &str,
        gmin: f64,
    ) -> Result<()> {
        let signal = analog_name(occurrence, PinRole::AnalogSignal, topology, emission)?;
        let reference = analog_name(occurrence, PinRole::AnalogReference, topology, emission)?;
        let model = format!("{prefix}m");
        let ranks = occurrence.device.strength.ranks;
        emission.row(occurrence.line, |row| {
            write!(
                row,
                "a{prefix} %vd({signal} {reference}) %d {event} {model}"
            )?;
            Ok(())
        })?;
        emission.row(occurrence.line, |row| {
            write!(row, ".model {model} preprocess_logic_range(")?;
            let mut entries = Vec::new();
            for range in self.ranges {
                let (logic, rank) = drive(range.state, ranks);
                entries.extend([
                    format!("{:e}", range.voltage[0]),
                    format!("{:e}", range.voltage[1]),
                    logic.to_string(),
                    rank.to_string(),
                ]);
            }
            vector(row, "ranges", entries)?;
            if let Some(gap) = self.gap {
                let (logic, rank) = drive(gap, ranks);
                vector(row, "gap_drive", [logic.to_string(), rank.to_string()])?;
            } else {
                row.write_str(" gap_policy=1")?;
            }
            write!(
                row,
                " sample_frequency={:e} sample_stride={:e} override_margin={} zero_rank_competes=1 output_capacitance={:e})",
                occurrence.device.options.frequency,
                sample_stride(occurrence.device.options.frequency, self.timestep)?,
                occurrence.device.strength.margin,
                occurrence.device.io.output_load
            )?;
            Ok(())
        })?;
        if signal != reference {
            let resistance = self.resistance.unwrap_or_else(|| gmin.recip());
            ensure!(
                resistance.is_finite() && resistance > 0.,
                "invalid receiver load resistance"
            );
            emission.row(occurrence.line, |row| {
                write!(row, "r{prefix} {signal} {reference} {resistance:e}")?;
                Ok(())
            })?;
        }
        capacitor(
            emission,
            occurrence.line,
            prefix,
            &signal,
            &reference,
            self.capacitance,
        )
    }
}

pub(super) fn emit(
    emission: &mut Emission<'_>,
    occurrence: &Occurrence<'_>,
    topology: &Topology,
    event: &str,
    prefix: &str,
    gmin: f64,
) -> Result<()> {
    match occurrence
        .device
        .interface
        .as_ref()
        .context("missing bound explicit interface")?
    {
        BoundInterface::Driver {
            states,
            capacitance,
            initial,
        } => Driver {
            states,
            capacitance: *capacitance,
            initial: *initial,
        }
        .emit(emission, occurrence, topology, event, prefix),
        BoundInterface::Receiver {
            ranges,
            gap,
            capacitance,
            resistance,
            timestep,
        } => Receiver {
            ranges,
            gap: *gap,
            capacitance: *capacitance,
            resistance: *resistance,
            timestep: *timestep,
        }
        .emit(emission, occurrence, topology, event, prefix, gmin),
    }
}
