//! Native event-model source contract for occurrence-bound digital lanes.
//! Electrical interface requests retain their independently bound terminal
//! identities; this module never substitutes an ideal analog interface.
use super::{
    Connection, Constant, Occurrence, Topology,
    graph::{Graph, Lane, Operation},
};
use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::pspice::{
    digital_corners::SelectedTiming,
    digital_instance::{Gate, Sequential},
    digital_io::PulseRejection,
    digital_options::InitialState,
    digital_source::BoundDigital,
    digital_timing::TimingPath,
};
use model_preprocess_command::{Resource, WorkBudget};
use model_translate_simplis::LogicOperation;
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::{self, Write as _},
};

mod interfaces;

type Rows = Vec<(String, usize)>;

// Limit each row while formatting it, rather than materializing an arbitrarily
// large repeated pin vector and checking the output limit afterwards.
struct RowBuffer {
    text: String,
    limit: usize,
}

impl fmt::Write for RowBuffer {
    fn write_str(&mut self, text: &str) -> fmt::Result {
        if text.len() > self.limit.saturating_sub(self.text.len()) {
            return Err(fmt::Error);
        }
        self.text.push_str(text);
        Ok(())
    }
}

struct Emission<'a> {
    rows: Rows,
    bytes: usize,
    limit: usize,
    budget: &'a WorkBudget,
}

impl Emission<'_> {
    fn row(&mut self, line: usize, emit: impl FnOnce(&mut RowBuffer) -> Result<()>) -> Result<()> {
        self.budget.charge(Resource::GeneratedNodes, 1)?;
        let remaining = self
            .limit
            .saturating_sub(self.bytes)
            .min(self.budget.remaining(Resource::EmittedBytes)?);
        ensure!(
            remaining > 0,
            "PSpice digital emission byte budget exceeded"
        );
        let mut row = RowBuffer {
            text: String::new(),
            limit: remaining - 1,
        };
        emit(&mut row).context("PSpice digital row emission failed within output byte budget")?;
        let length = row.text.len() + 1;
        self.budget.charge(Resource::EmittedBytes, length)?;
        self.bytes += length;
        self.rows.push((row.text, line));
        Ok(())
    }
}

const fn gate(operation: Gate) -> LogicOperation {
    match operation {
        Gate::Buffer => LogicOperation::Buffer,
        Gate::Inverter => LogicOperation::Inverter,
        Gate::And => LogicOperation::And,
        Gate::Nand => LogicOperation::Nand,
        Gate::Or => LogicOperation::Or,
        Gate::Nor => LogicOperation::Nor,
        Gate::Xor => LogicOperation::Xor,
        Gate::Xnor => LogicOperation::Xnor,
        Gate::AndOr => LogicOperation::AndOr,
        Gate::AndNor => LogicOperation::AndNor,
        Gate::OrAnd => LogicOperation::OrAnd,
        Gate::OrNand => LogicOperation::OrNand,
    }
}

const fn sequential(operation: Sequential) -> LogicOperation {
    match operation {
        Sequential::Dff => LogicOperation::ClockedDRising,
        Sequential::Jkff => LogicOperation::ClockedJkFalling,
        Sequential::DffDualEdge => LogicOperation::ClockedDBoth,
        Sequential::JkffDualEdge => LogicOperation::ClockedJkBoth,
        Sequential::DLatch => LogicOperation::LatchHigh,
        Sequential::SrLatch => LogicOperation::SrLatchHigh,
    }
}

fn vector<T: std::fmt::Display>(
    out: &mut RowBuffer,
    name: &str,
    values: impl IntoIterator<Item = T>,
) -> Result<()> {
    write!(out, " {name}=[")?;
    for value in values {
        write!(out, " {value}")?;
    }
    out.write_str(" ]")?;
    Ok(())
}

struct Timing {
    paths: BTreeMap<TimingPath, SelectedTiming>,
    frequency: f64,
    compensation: Option<[f64; 2]>,
}

impl Timing {
    fn new(device: &BoundDigital<'_>, automatic: bool) -> Result<Self> {
        Ok(Self {
            paths: device.selected_timing().collect::<Result<_>>()?,
            frequency: device.options.frequency,
            compensation: automatic.then_some([device.io.switching_rise, device.io.switching_fall]),
        })
    }

    fn path(&self, path: TimingPath) -> Result<SelectedTiming> {
        self.paths
            .get(&path)
            .copied()
            .with_context(|| format!("missing PSpice timing path {path:?}"))
    }

    fn ticks(&self, seconds: f64) -> Result<f64> {
        ensure!(
            seconds >= 0. && seconds.is_finite(),
            "invalid PSpice timing duration"
        );
        let value = (seconds * self.frequency).round_ties_even() / self.frequency;
        ensure!(value.is_finite(), "PSpice digital timing grid overflow");
        Ok(value)
    }

    fn check(&self, path: TimingPath) -> Result<f64> {
        // Worst-case constraint checks use the maximum selected requirement,
        // while propagation retains both endpoints. Quantize once at binding.
        self.ticks(match self.path(path)? {
            SelectedTiming::Point { value } => value,
            SelectedTiming::Window { maximum, .. } => maximum,
        })
    }

    fn compensated(&self, path: TimingPath, index: usize) -> Result<SelectedTiming> {
        use TimingPath as P;
        let value = self.path(path)?;
        let Some([rise, fall]) = self.compensation else {
            return Ok(value);
        };
        // PSpice subtracts the output transition's threshold compensation,
        // including both transitions into and out of the high-impedance
        // state. A transport path has one nominal delay but two directional
        // compensation values, in the native rise/fall order.
        let correction = match path {
            P::Rise
            | P::ClockRise
            | P::PresetClearRise
            | P::DataRise
            | P::GateRise
            | P::LowToZ
            | P::ZToHigh => rise,
            P::Fall
            | P::ClockFall
            | P::PresetClearFall
            | P::DataFall
            | P::GateFall
            | P::HighToZ
            | P::ZToLow => fall,
            P::Transport if index == 0 => rise,
            P::Transport if index == 1 => fall,
            P::Transport => anyhow::bail!("invalid directional transport path index {index}"),
            _ => 0.,
        };
        let correction = (correction * self.frequency).round_ties_even();
        ensure!(
            correction.is_finite(),
            "PSpice switching compensation grid overflow"
        );
        let adjust = |duration: f64| -> Result<f64> {
            let nominal = (duration * self.frequency).round_ties_even();
            ensure!(nominal.is_finite(), "PSpice propagation grid overflow");
            Ok((nominal - correction).max(0.) / self.frequency)
        };
        Ok(match value {
            SelectedTiming::Point { value } => SelectedTiming::Point {
                value: adjust(value)?,
            },
            SelectedTiming::Window { minimum, maximum } => SelectedTiming::Window {
                minimum: adjust(minimum)?,
                maximum: adjust(maximum)?,
            },
        })
    }

    fn propagation(&self, out: &mut RowBuffer, name: &str, paths: &[TimingPath]) -> Result<()> {
        let values = paths
            .iter()
            .enumerate()
            .map(|(index, &path)| self.compensated(path, index))
            .collect::<Result<Vec<_>>>()?;
        let bounded = values
            .iter()
            .any(|value| matches!(value, SelectedTiming::Window { .. }));
        let mut endpoints = Vec::with_capacity(values.len().saturating_mul(2));
        for value in values {
            match value {
                SelectedTiming::Point { value } => {
                    endpoints.push(value);
                    if bounded {
                        endpoints.push(value);
                    }
                }
                SelectedTiming::Window { minimum, maximum } => endpoints.extend([minimum, maximum]),
            }
        }
        // The solver applies loading and grid rounding in the actual event
        // topology, so preserve raw selected nominal path durations here.
        let key = if bounded {
            if name == "delay_paths" {
                "delay_windows".to_owned()
            } else {
                format!("{name}_windows")
            }
        } else {
            name.to_owned()
        };
        vector(out, &key, endpoints)
    }

    fn sequential(&self, out: &mut RowBuffer, operation: Sequential) -> Result<()> {
        use TimingPath as P;
        let latch = matches!(operation, Sequential::DLatch | Sequential::SrLatch);
        let dual = matches!(
            operation,
            Sequential::DffDualEdge | Sequential::JkffDualEdge
        );
        let count = if matches!(
            operation,
            Sequential::Jkff | Sequential::JkffDualEdge | Sequential::SrLatch
        ) {
            2
        } else {
            1
        };
        let (primary, setup, hold, recovery) = if latch {
            (
                [P::DataRise, P::DataFall],
                P::DataGateSetup,
                P::DataGateHold,
                P::PresetClearGateSetup,
            )
        } else {
            (
                [P::ClockRise, P::ClockFall],
                P::DataClockSetup,
                P::DataClockHold,
                P::PresetClearClockSetup,
            )
        };
        self.propagation(out, "delay_paths", &primary)?;
        if latch {
            self.propagation(out, "delay_gate", &[P::GateRise, P::GateFall])?;
        }
        for name in ["delay_preset", "delay_clear"] {
            self.propagation(out, name, &[P::PresetClearRise, P::PresetClearFall])?;
        }
        vector(
            out,
            "timing_setup",
            std::iter::repeat_n(self.check(setup)?, count),
        )?;
        vector(
            out,
            "timing_hold",
            std::iter::repeat_n(self.check(hold)?, count),
        )?;
        vector(
            out,
            "timing_clock_min",
            if latch {
                [0., self.check(P::GateHighWidth)?]
            } else {
                [
                    self.check(P::ClockLowWidth)?,
                    self.check(P::ClockHighWidth)?,
                ]
            },
        )?;
        vector(
            out,
            "timing_async_min",
            [self.check(P::PresetClearLowWidth)?; 2],
        )?;
        vector(out, "timing_recovery", [self.check(recovery)?; 2])?;
        out.write_str(" async_policy=[0 0 1 2] timing_violation=[2 2 2 1 2]")?;
        if dual {
            out.write_str(" edge_enable=[1 1]")?;
            vector(
                out,
                "timing_enable_setup",
                [self.check(P::EnableClockSetup)?; 2],
            )?;
            vector(
                out,
                "timing_enable_hold",
                [self.check(P::EnableClockHold)?; 2],
            )?;
        }
        Ok(())
    }
}

fn electrical(out: &mut RowBuffer, device: &BoundDigital<'_>, automatic: bool) -> Result<()> {
    vector(out, "strength_paths", device.strength.ranks)?;
    write!(
        out,
        " override_margin={} zero_rank_competes=1 output_capacitance={:e}",
        device.strength.margin,
        if automatic { 0. } else { device.io.output_load }
    )?;
    Ok(())
}

fn model(out: &mut RowBuffer, lane: &Lane, occurrence: &Occurrence<'_>, name: &str) -> Result<()> {
    use TimingPath as P;
    let device = &occurrence.device;
    let automatic = occurrence.pins[lane.output.pin]
        .physical_interface
        .is_some();
    if let Operation::Constant(high) = lane.operation {
        write!(
            out,
            ".model {name} preprocess_logic_constant(ic={}",
            u8::from(high)
        )?;
        electrical(out, device, automatic)?;
        out.write_char(')')?;
        return Ok(());
    }
    let timing = Timing::new(device, automatic)?;
    write!(out, ".model {name} preprocess_logic_event(")?;
    let operation = match lane.operation {
        Operation::Gate { operation, .. } => gate(operation),
        Operation::Sequential { operation, .. } => sequential(operation),
        Operation::Transport => LogicOperation::Buffer,
        Operation::Constant(_) => anyhow::bail!("constant lane passed to timed model encoder"),
    };
    write!(
        out,
        "operation={} delay_grid_frequency={:e}",
        operation as u8, timing.frequency
    )?;
    electrical(out, device, automatic)?;
    vector(
        out,
        "input_capacitance",
        lane.inputs.iter().map(|input| input.capacitance),
    )?;
    vector(
        out,
        "inverted",
        lane.inputs.iter().map(|input| u8::from(input.inverted)),
    )?;
    vector(
        out,
        "load_resistance",
        [device.io.drive_low, device.io.drive_high, device.io.drive_z],
    )?;
    match lane.operation {
        Operation::Gate {
            group_width,
            tristate,
            ..
        } => {
            if let Some(width) = group_width {
                write!(out, " group_width={width}")?;
            }
            if tristate {
                out.write_str(" gate_enable=1")?;
            }
            let paths: &[_] = if tristate {
                &[
                    P::Rise,
                    P::Fall,
                    P::LowToZ,
                    P::HighToZ,
                    P::ZToLow,
                    P::ZToHigh,
                ]
            } else {
                &[P::Rise, P::Fall]
            };
            timing.propagation(out, "delay_paths", paths)?;
        }
        Operation::Sequential {
            operation,
            complementary,
        } => {
            let initial = match device
                .initialization
                .context("missing sequential initialization")?
            {
                InitialState::Clear => u8::from(complementary),
                InitialState::Set => u8::from(!complementary),
                InitialState::Unknown => 2,
            };
            write!(out, " ic={initial}")?;
            timing.sequential(out, operation)?;
        }
        Operation::Transport => timing.propagation(out, "delay_paths", &[P::Transport; 2])?,
        Operation::Constant(_) => anyhow::bail!("constant lane passed to timed model encoder"),
    }
    if lane.operation == Operation::Transport {
        out.write_str(" inertial=0")?;
    } else {
        match device.io.pulse_rejection {
            PulseRejection::PropagationDelay => out.write_str(" inertial=1")?,
            PulseRejection::Explicit { seconds } => {
                write!(out, " pulse_reject={:e}", timing.ticks(seconds)?)?;
            }
        }
    }
    out.write_char(')')?;
    Ok(())
}

pub(in crate::dialect::hspice::hierarchy) fn rows(
    graph: &Graph,
    occurrences: &[Occurrence<'_>],
    topology: &Topology,
    prefix: &str,
    budget: &WorkBudget,
    limit: usize,
    gmin: f64,
) -> Result<(Rows, usize)> {
    let Some(first) = occurrences.first() else {
        return Ok((Vec::new(), 0));
    };
    let mut names = Vec::with_capacity(graph.nets.len());
    let mut used = BTreeSet::new();
    for (index, net) in graph.nets.iter().enumerate() {
        let name = match net {
            Some(Connection::Electrical(node)) => topology.electrical_name(node, budget)?,
            _ => format!("{prefix}e{index}"),
        };
        ensure!(
            used.insert(name.clone()),
            "colliding native event node name {name}"
        );
        budget.charge(Resource::GeneratedNodes, 1)?;
        names.push(name);
    }
    let mut emission = Emission {
        rows: Vec::new(),
        bytes: 0,
        limit,
        budget,
    };
    for (index, net) in graph.nets.iter().enumerate() {
        let Some(Connection::Constant(constant)) = net else {
            continue;
        };
        let initial = match constant {
            Constant::Low => 0,
            Constant::High => 1,
            Constant::Unknown => 2,
        };
        let name = format!("{prefix}cm{index}");
        emission.row(first.line, |row| {
            write!(row, "a{prefix}c{index} %d {} {name}", names[index])?;
            Ok(())
        })?;
        emission.row(first.line, |row| {
            write!(row, ".model {name} preprocess_logic_constant(ic={initial} strength_paths=[63 63 63] override_margin={} zero_rank_competes=1)", first.device.strength.margin)?;
            Ok(())
        })?;
    }
    for (index, lane) in graph.lanes.iter().enumerate() {
        let occurrence = &occurrences[lane.output.occurrence];
        let name = format!("{prefix}um{index}");
        emission.row(occurrence.line, |row| {
            write!(row, "a{prefix}u{index}")?;
            if !lane.inputs.is_empty() {
                row.write_str(" %d[")?;
                for input in &lane.inputs {
                    write!(row, " {}", names[input.net.0])?;
                }
                row.write_str(" ]")?;
            }
            write!(row, " %d {} {name}", names[lane.net.0])?;
            Ok(())
        })?;
        emission.row(occurrence.line, |row| model(row, lane, occurrence, &name))?;
    }
    for (index, &(terminal, net)) in graph.explicit.iter().enumerate() {
        let occurrence = &occurrences[terminal.occurrence];
        interfaces::emit(
            &mut emission,
            occurrence,
            topology,
            &names[net.0],
            &format!("{prefix}io{index}"),
            gmin,
        )?;
    }
    for occurrence in occurrences {
        for adjustment in &occurrence.device.timing.adjustments {
            emission.row(occurrence.line, |row| {
                row.write_str("* PSpice timing adjustment ")?;
                for (index, component) in occurrence.path.iter().enumerate() {
                    if index != 0 {
                        row.write_char('.')?;
                    }
                    row.write_str(component)?;
                }
                write!(
                    row,
                    " {} {:e} -> {:e}",
                    adjustment.field.name, adjustment.requested, adjustment.effective
                )?;
                Ok(())
            })?;
        }
    }
    Ok((emission.rows, emission.bytes))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn emission_enforces_cumulative_bytes_before_retaining_rows() -> Result<()> {
        let budget = WorkBudget::default();
        let mut emission = Emission {
            rows: Vec::new(),
            bytes: 0,
            limit: 6,
            budget: &budget,
        };
        emission.row(1, |row| {
            row.write_str("ab")?;
            Ok(())
        })?;
        assert!(
            emission
                .row(2, |row| {
                    row.write_str("abc")?;
                    Ok(())
                })
                .is_err()
        );
        assert_eq!(emission.rows.len(), 1);
        assert_eq!(emission.bytes, 3);
        emission.row(3, |row| {
            row.write_str("cd")?;
            Ok(())
        })?;
        assert_eq!(emission.bytes, 6);
        assert!(emission.row(4, |_| Ok(())).is_err());
        Ok(())
    }
}
