//! Complete STAG electrothermal device on the native F/Q contract.
//! The occurrence artifact freezes batch-dependent activation and topology.

use std::sync::Arc;

use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Error, Kernel,
    Point, Prepared, Result, TemperatureContext,
    derivative::{Builder, Patterns, SmallSlots},
    noise::{Injection, Sink, Source},
    residual::{AbsoluteTolerance, Incidence, Layout as ResidualLayout},
    taylor::TaylorCapability,
    trial::TrialCapabilities,
};

use super::{
    BOLTZMANN, PreparedSoi3Channel, PreparedSoi3JunctionInstance, PreparedSoi3Model,
    Soi3ChannelBias, Soi3ChannelDifferential, Soi3ChannelPoint, Soi3CircuitDefaults,
    Soi3JunctionBias, Soi3JunctionDifferential, Soi3JunctionPoint, Soi3OverlapCapacitances,
    integer, polarity_sign, prepare_soi3_channel, prepare_soi3_junction_batch, real,
};
use crate::BoundParameters;

// Six terminals, two series nodes, four additional ladder nodes.
const MAX_ROWS: usize = 12;

const DRAIN: usize = 0;
const FRONT: usize = 1;
const SOURCE: usize = 2;
const BACK: usize = 3;
const BODY: usize = 4;
const THERMAL: usize = 5;

fn domain(error: &crate::ModelError) -> Error {
    Error::Domain(error.to_string())
}

#[derive(Clone, Copy, Debug)]
struct Layout {
    drain: usize,
    source: usize,
    thermal: [usize; 5],
    stages: usize,
    constraint: Option<usize>,
    width: usize,
}

impl Layout {
    fn new(instance: &PreparedSoi3JunctionInstance) -> (Self, Vec<Equation>) {
        let p = instance.instance();
        let mut equations = Vec::new();
        let mut add = |name: &str, kind, binding| {
            let index = equations.len();
            equations.push(Equation {
                name: name.into(),
                kind,
                binding,
            });
            index
        };
        for name in ["drain", "front_gate", "source", "back_gate", "body"] {
            add(name, EquationKind::Electrical, Binding::Terminal);
        }
        add("thermal", EquationKind::Thermal, Binding::Terminal);
        let drain = if p.drain().prime_node {
            add("drain_prime", EquationKind::Electrical, Binding::Hidden)
        } else {
            DRAIN
        };
        let source = if p.source().prime_node {
            add("source_prime", EquationKind::Electrical, Binding::Hidden)
        } else {
            SOURCE
        };
        let stages = p.thermal_nodes();
        let mut thermal = [THERMAL; 5];
        for (row, name) in thermal
            .iter_mut()
            .skip(1)
            .take(stages.saturating_sub(1))
            .zip(["thermal_1", "thermal_2", "thermal_3", "thermal_4"])
        {
            *row = add(name, EquationKind::Thermal, Binding::Hidden);
        }
        let constraint =
            (stages == 0).then(|| add("thermal_branch", EquationKind::Internal, Binding::Hidden));
        let width = equations.len();
        (
            Self {
                drain,
                source,
                thermal,
                stages,
                constraint,
                width,
            },
            equations,
        )
    }

    fn patterns(self) -> Result<Patterns> {
        let mut g = Builder::new(self.width)?;
        let mut c = Builder::new(self.width)?;
        let d = self.drain;
        let s = self.source;
        let controls = [FRONT, d, s, BODY, THERMAL];
        // Channel and impact currents, including bipolar transport and
        // junction currents, are supported on D/S/B, never either gate.
        for row in [d, s, BODY, THERMAL] {
            g.row(row, controls)?;
        }
        // Intrinsic charge and junction storage share these controls.
        for row in [FRONT, d, s, BODY] {
            c.row(row, controls)?;
        }
        for gate in [FRONT, BACK] {
            for node in [d, s, BODY] {
                c.branch(gate, node, [gate, node])?;
            }
        }
        for (outer, inner) in [(DRAIN, d), (SOURCE, s)] {
            g.branch(outer, inner, [outer, inner])?;
        }
        if let Some(branch) = self.constraint {
            g.insert(THERMAL, branch)?;
            g.insert(branch, THERMAL)?;
        } else {
            let thermal = &self.thermal[..self.stages];
            for pair in thermal.windows(2) {
                for builder in [&mut g, &mut c] {
                    builder.branch(pair[0], pair[1], pair.iter().copied())?;
                }
            }
            let last = thermal[self.stages - 1];
            g.insert(last, last)?;
            c.insert(last, last)?;
        }
        Ok(Patterns {
            conductance: g.finish(),
            capacitance: c.finish(),
            admittance: None,
        })
    }

    fn residual(self, equations: &[Equation]) -> Result<ResidualLayout> {
        let d = self.drain;
        let s = self.source;
        let mut terms = vec![
            Incidence::branch(d, s),
            Incidence::branch(d, BODY),
            Incidence::branch(s, BODY),
            Incidence::branch(BODY, s),
            Incidence::branch(d, BODY),
            Incidence::branch(BODY, d),
            Incidence::branch(s, BODY),
        ];
        for (external, prime) in [(DRAIN, d), (SOURCE, s)] {
            if external != prime {
                terms.push(Incidence::branch(external, prime));
            }
        }
        terms.push(Incidence::Owned { row: THERMAL });
        if let Some(branch) = self.constraint {
            terms.extend([
                Incidence::Owned { row: THERMAL },
                Incidence::Owned { row: branch },
            ]);
        } else {
            let thermal = &self.thermal[..self.stages];
            for pair in thermal.windows(2) {
                terms.push(Incidence::branch(pair[0], pair[1]));
            }
            terms.push(Incidence::Owned {
                row: thermal[self.stages - 1],
            });
        }
        ResidualLayout::new(equations, terms, self.patterns()?)
    }
}

#[derive(Clone, Copy, Debug)]
struct NoiseLaw {
    level: i32,
    coefficient: f64,
    exponent: f64,
    length: f64,
    width: f64,
    oxide: f64,
}

#[derive(Debug)]
struct Device {
    channel: PreparedSoi3Channel,
    junction: PreparedSoi3JunctionInstance,
    layout: Layout,
    conductance: SmallSlots<MAX_ROWS>,
    capacitance: SmallSlots<MAX_ROWS>,
    sign: f64,
    multiplier: f64,
    ambient: f64,
    gmin: f64,
    noise: NoiseLaw,
}

/// Kernel for a frozen SOI3 occurrence. Build complete model batches with
/// [`soi3_artifacts`] so shared activation defaults are resolved only once.
#[derive(Debug)]
pub struct Soi3DeviceKernel {
    device: Arc<Device>,
}

/// Prepared device data tied to its exact occurrence artifact.
#[derive(Debug)]
pub struct Soi3DeviceInstance {
    device: Arc<Device>,
    temperature: TemperatureContext,
}

/// One compiled occurrence and its validated reference candidate.
pub type Soi3Artifact = (Arc<Artifact<Soi3DeviceKernel>>, Prepared<Soi3DeviceKernel>);

#[derive(Clone, Copy)]
struct Bias {
    gate: f64,
    drain: f64,
    source: f64,
    rise: f64,
    thermal_slope: f64,
}

struct Evaluation {
    bias: Bias,
    channel: Soi3ChannelPoint,
    source: Soi3JunctionPoint,
    drain: Soi3JunctionPoint,
}

impl Device {
    fn bias(&self, x: &[f64], temperature: TemperatureContext) -> Result<Bias> {
        if x.len() != self.layout.width || !x.iter().all(|v| v.is_finite()) {
            return Err(Error::Shape("SOI3 device coordinates"));
        }
        if self.layout.thermal[..self.layout.stages.max(1)]
            .iter()
            .any(|&i| {
                let absolute = temperature.reference_kelvin + x[i];
                !absolute.is_finite() || absolute <= 0.0
            })
        {
            return Err(Error::Domain(
                "nonpositive SOI3 absolute temperature".into(),
            ));
        }
        let raw_rise = x[THERMAL] - temperature.ambient_rise;
        let active = self.layout.stages != 0 && raw_rise >= 0.0;
        Ok(Bias {
            gate: self.sign * (x[FRONT] - x[BODY]),
            drain: self.sign * (x[self.layout.drain] - x[BODY]),
            source: self.sign * (x[self.layout.source] - x[BODY]),
            rise: if active { raw_rise } else { 0.0 },
            thermal_slope: f64::from(active),
        })
    }

    fn evaluate(&self, x: &[f64], temperature: TemperatureContext) -> Result<Evaluation> {
        let bias = self.bias(x, temperature)?;
        let channel = self
            .channel
            .evaluate(Soi3ChannelBias {
                front_gate: bias.gate,
                drain: bias.drain,
                source: bias.source,
                temperature_rise: bias.rise,
            })
            .map_err(|error| domain(&error))?;
        let junction_bias = |v| Soi3JunctionBias {
            voltage: -v,
            temperature_rise: bias.rise,
            gmin: self.gmin,
        };
        let source = self
            .junction
            .source_junction(junction_bias(bias.source))
            .map_err(|error| domain(&error))?;
        let drain = self
            .junction
            .drain_junction(junction_bias(bias.drain))
            .map_err(|error| domain(&error))?;
        Ok(Evaluation {
            bias,
            channel,
            source,
            drain,
        })
    }
}

/// A differential row writer, used for both F and Q. Branches conserve by
/// construction; all electrical voltage differences have an explicit return.
struct Rows<'a> {
    values: &'a mut [f64],
    jacobian: &'a mut [f64],
    slots: &'a SmallSlots<MAX_ROWS>,
    residual: Option<std::slice::IterMut<'a, f64>>,
}

impl Rows<'_> {
    fn add(&mut self, row: usize, value: f64, partials: &[(usize, f64)], scale: f64) -> Result<()> {
        self.values[row] = value.mul_add(scale, self.values[row]);
        for &(col, derivative) in partials {
            let index = self.slots.index(row, col)?;
            self.jacobian[index] = derivative.mul_add(scale, self.jacobian[index]);
        }
        Ok(())
    }

    fn record(&mut self, value: f64) -> Result<()> {
        if let Some(terms) = &mut self.residual {
            *terms.next().ok_or(Error::Shape("SOI3 residual terms"))? = value;
        }
        Ok(())
    }

    fn owned(
        &mut self,
        row: usize,
        value: f64,
        partials: &[(usize, f64)],
        scale: f64,
    ) -> Result<()> {
        self.record(value * scale)?;
        self.add(row, value, partials, scale)
    }

    fn branch(
        &mut self,
        ends: [usize; 2],
        value: f64,
        partials: &[(usize, f64)],
        scale: f64,
    ) -> Result<()> {
        self.record(value * scale)?;
        self.add(ends[0], value, partials, scale)?;
        self.add(ends[1], value, partials, -scale)
    }

    fn linear(&mut self, ends: [usize; 2], x: &[f64], coefficient: f64) -> Result<()> {
        if ends[0] != ends[1] {
            self.branch(
                ends,
                x[ends[0]] - x[ends[1]],
                &[(ends[0], 1.0), (ends[1], -1.0)],
                coefficient,
            )?;
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
struct Stamp {
    layout: Layout,
    sign: f64,
    m: f64,
    thermal_slope: f64,
}

impl Stamp {
    fn channel_partials(self, p: Soi3ChannelDifferential) -> [(usize, f64); 5] {
        let [gate, drain, source, thermal] = p.gradient;
        [
            (FRONT, self.sign * gate),
            (self.layout.drain, self.sign * drain),
            (self.layout.source, self.sign * source),
            (BODY, -self.sign * (gate + drain + source)),
            (THERMAL, thermal * self.thermal_slope),
        ]
    }

    fn channel_branch(
        self,
        rows: &mut Rows<'_>,
        ends: [usize; 2],
        p: Soi3ChannelDifferential,
    ) -> Result<()> {
        rows.branch(ends, p.value, &self.channel_partials(p), self.sign * self.m)
    }

    fn channel_row(
        self,
        rows: &mut Rows<'_>,
        row: usize,
        p: Soi3ChannelDifferential,
        scale: f64,
    ) -> Result<()> {
        rows.owned(row, p.value, &self.channel_partials(p), scale * self.m)
    }

    fn junction(
        self,
        rows: &mut Rows<'_>,
        ends: [usize; 2],
        controlled: usize,
        p: Soi3JunctionDifferential,
    ) -> Result<()> {
        rows.branch(
            ends,
            p.value,
            &[
                (BODY, self.sign * p.voltage),
                (controlled, -self.sign * p.voltage),
                (THERMAL, self.thermal_slope * p.temperature),
            ],
            self.sign * self.m,
        )
    }
}

fn stamp_overlap(
    rows: &mut Rows<'_>,
    layout: Layout,
    overlap: Soi3OverlapCapacitances,
    x: &[f64],
    m: f64,
) -> Result<()> {
    for (gate, caps) in [(FRONT, overlap.front), (BACK, overlap.back)] {
        for (node, cap) in [layout.source, layout.drain, BODY].into_iter().zip(caps) {
            rows.linear([gate, node], x, m * cap)?;
        }
    }
    Ok(())
}

impl Device {
    fn stamp_electrical(
        &self,
        eval: &Evaluation,
        coordinates: &[f64],
        current: &mut Rows<'_>,
        storage: &mut Rows<'_>,
    ) -> Result<()> {
        let instance = self.junction.instance();
        let drain = self.layout.drain;
        let source = self.layout.source;
        let stamp = Stamp {
            layout: self.layout,
            sign: self.sign,
            m: self.multiplier,
            thermal_slope: eval.bias.thermal_slope,
        };
        let channel = &eval.channel;
        stamp.channel_branch(current, [drain, source], channel.current)?;
        stamp.channel_branch(current, [drain, BODY], channel.drain_impact)?;
        stamp.channel_branch(current, [source, BODY], channel.source_impact)?;
        for (node, opposite, junction) in
            [(source, drain, &eval.source), (drain, source, &eval.drain)]
        {
            stamp.junction(current, [BODY, node], node, junction.diode)?;
            stamp.junction(current, [opposite, BODY], node, junction.bipolar)?;
            stamp.junction(storage, [BODY, node], node, junction.depletion)?;
            stamp.junction(storage, [BODY, node], node, junction.bipolar_storage)?;
        }
        // Use the body as the explicit return, rather than independently summing
        // four rounded charges into a potentially nonconserving residual.
        for (row, charge) in [
            (FRONT, channel.charge.front_gate),
            (drain, channel.charge.drain),
            (source, channel.charge.source),
        ] {
            stamp.channel_branch(storage, [row, BODY], charge)?;
        }
        stamp_overlap(
            storage,
            self.layout,
            instance.overlap(),
            coordinates,
            self.multiplier,
        )?;
        current.linear(
            [DRAIN, drain],
            coordinates,
            self.multiplier * instance.drain().conductance_s,
        )?;
        current.linear(
            [SOURCE, source],
            coordinates,
            self.multiplier * instance.source().conductance_s,
        )?;
        Ok(())
    }

    fn stamp_thermal(
        &self,
        eval: &Evaluation,
        x: &[f64],
        ambient_rise: f64,
        f: &mut Rows<'_>,
        q: &mut Rows<'_>,
    ) -> Result<()> {
        let stamp = Stamp {
            layout: self.layout,
            sign: self.sign,
            m: self.multiplier,
            thermal_slope: eval.bias.thermal_slope,
        };
        stamp.channel_row(f, THERMAL, eval.channel.heat, -1.0)?;
        if let Some(branch) = self.layout.constraint {
            f.owned(THERMAL, x[branch], &[(branch, 1.0)], self.multiplier)?;
            // The physical constraint is temperature rise, not the
            // difference of two independent absolute-temperature sources.
            f.owned(
                branch,
                x[THERMAL] - ambient_rise,
                &[(THERMAL, 1.0)],
                self.multiplier,
            )?;
        } else {
            let thermal = &self.layout.thermal[..self.layout.stages];
            let stages = self.junction.instance().thermal_stages();
            for (i, &row) in thermal.iter().enumerate() {
                let stage = stages[i];
                let conductance = self.multiplier / stage.resistance;
                let capacitance = self.multiplier * stage.capacitance;
                if let Some(&next) = thermal.get(i + 1) {
                    f.linear([row, next], x, conductance)?;
                    q.linear([row, next], x, capacitance)?;
                } else {
                    let rise = x[row] - ambient_rise;
                    f.owned(row, rise, &[(row, 1.0)], conductance)?;
                    q.add(row, rise, &[(row, 1.0)], capacitance)?;
                }
            }
        }
        Ok(())
    }

    fn noise_density(&self, eval: &Evaluation, coordinates: &[f64], frequency: f64) -> [f64; 4] {
        let instance = self.junction.instance();
        let multiplier = self.multiplier;
        let thermal_factor = 4.0 * BOLTZMANN * (self.ambient + eval.bias.rise);
        let overlap = instance.overlap();
        let charge = &eval.channel.charge;
        let gate_charge = |i: usize, node: usize| {
            (overlap.back[i] * self.sign).mul_add(
                coordinates[BACK] - coordinates[node],
                overlap.front[i] * self.sign * (coordinates[FRONT] - coordinates[node]),
            )
        };
        let channel_charge = charge.drain.value + charge.source.value
            - gate_charge(0, self.layout.source)
            - gate_charge(1, self.layout.drain);
        let id = eval.channel.current.value - eval.drain.diode.value
            + eval.channel.drain_impact.value
            + eval.source.bipolar.value;
        let law = self.noise;
        let area = law.oxide * law.width * law.length * multiplier;
        let flicker = match law.level {
            2 => {
                law.coefficient * (eval.channel.current.gradient[0] * multiplier).powi(2)
                    / (area * frequency.max(1e-38).powf(law.exponent))
            }
            1 => {
                law.coefficient * (id * multiplier).abs().max(1e-38).powf(law.exponent)
                    / (frequency * area)
            }
            _ => {
                law.coefficient * id.abs().max(1e-38).powf(law.exponent)
                    / (frequency * law.length * law.length * law.oxide)
            }
        };
        [
            thermal_factor * instance.drain().conductance_s * multiplier,
            thermal_factor * instance.source().conductance_s * multiplier,
            thermal_factor * eval.channel.mobility.value * multiplier * channel_charge.abs()
                / (law.length * law.length),
            flicker,
        ]
    }
}

impl Kernel for Soi3DeviceKernel {
    type Prepared = Soi3DeviceInstance;

    fn prepare(&self, values: &[f64], temperature: TemperatureContext) -> Result<Self::Prepared> {
        if !values.is_empty()
            || temperature.ambient_kelvin().to_bits() != self.device.ambient.to_bits()
        {
            return Err(Error::Unsupported(
                "SOI3 model batch must be rebuilt for parameter or ambient changes",
            ));
        }
        Ok(Soi3DeviceInstance {
            device: Arc::clone(&self.device),
            temperature,
        })
    }

    fn evaluate(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<()> {
        let d = &prepared.device;
        let n = d.layout.width;
        if out.current.len() != n
            || out.charge.len() != n
            || out.conductance.len() != d.conductance.slots()
            || out.capacitance.len() != d.capacitance.slots()
        {
            return Err(Error::Shape("SOI3 device output"));
        }
        let eval = d.evaluate(coordinates, prepared.temperature)?;
        out.current.fill(0.0);
        out.conductance.fill(0.0);
        out.charge.fill(0.0);
        out.capacitance.fill(0.0);
        out.residual.electrical();
        for row in d.layout.thermal[..d.layout.stages.max(1)]
            .iter()
            .copied()
            .chain(d.layout.constraint)
        {
            out.residual.tolerances[row] = AbsoluteTolerance::Physical { floor: 0. };
        }
        let mut f = Rows {
            values: out.current,
            jacobian: out.conductance,
            slots: &d.conductance,
            residual: Some(out.residual.values.iter_mut()),
        };
        let mut q = Rows {
            values: out.charge,
            jacobian: out.capacitance,
            slots: &d.capacitance,
            residual: None,
        };
        d.stamp_electrical(&eval, coordinates, &mut f, &mut q)?;
        d.stamp_thermal(
            &eval,
            coordinates,
            prepared.temperature.ambient_rise,
            &mut f,
            &mut q,
        )?;
        if f.residual.is_some_and(|mut terms| terms.next().is_some()) {
            return Err(Error::Shape("SOI3 residual terms"));
        }
        Ok(())
    }

    fn evaluate_noise(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        frequency: f64,
        sink: &mut dyn Sink,
    ) -> Result<()> {
        let d = &prepared.device;
        let eval = d.evaluate(coordinates, prepared.temperature)?;
        let densities = d.noise_density(&eval, coordinates, frequency);
        for ((name, ends), density) in [
            ("rd", [DRAIN, d.layout.drain]),
            ("rs", [SOURCE, d.layout.source]),
            ("id", [d.layout.drain, d.layout.source]),
            ("1overf", [d.layout.drain, d.layout.source]),
        ]
        .into_iter()
        .zip(densities)
        {
            if ends[0] == ends[1] {
                continue;
            }
            let injections = [
                Injection {
                    row: ends[0],
                    re: 1.0,
                    im: 0.0,
                },
                Injection {
                    row: ends[1],
                    re: -1.0,
                    im: 0.0,
                },
            ];
            sink.push(Source {
                name,
                density,
                injections: &injections,
            })?;
        }
        Ok(())
    }
}

/// Compile an entire model's ordered occurrence batch into native artifacts.
///
/// Each tuple contains the raw instance and its caller-provided content
/// fingerprint. All numerical and topology inputs are frozen; rebuild the
/// whole batch if the ambient or model/instance parameters change.
///
/// Electrical terminals follow deck order D/GF/S/GB/B. Thermal coordinates
/// are rises above the shared reference, in kelvin. A
/// disabled thermal ladder uses an explicit hidden heat-flow constraint.
///
/// # Errors
/// Invalid setup, model, fingerprint or topology, or nonfinite circuit inputs.
pub fn soi3_artifacts(
    model: &PreparedSoi3Model,
    native_order: &[(&BoundParameters, [u8; 16])],
    circuit: Soi3CircuitDefaults,
    gmin: f64,
) -> Result<Vec<Soi3Artifact>> {
    if !gmin.is_finite()
        || gmin < 0.0
        || !circuit.temperature_kelvin.is_finite()
        || circuit.temperature_kelvin <= 0.0
    {
        return Err(Error::Domain("invalid SOI3 circuit defaults".into()));
    }
    let prepared =
        prepare_soi3_junction_batch(model, native_order.iter().map(|(raw, _)| *raw), circuit)
            .map_err(|error| domain(&error))?;
    prepared
        .into_iter()
        .zip(native_order)
        .map(|(junction, (_, fingerprint))| {
            let p = junction.instance();
            let card = model.parameters();
            let (layout, equations) = Layout::new(&junction);
            let residual = layout.residual(&equations)?;
            let device = Arc::new(Device {
                channel: prepare_soi3_channel(model, p).map_err(|error| domain(&error))?,
                noise: NoiseLaw {
                    level: integer(card, "nlev").map_err(|error| domain(&error))?,
                    coefficient: real(card, "kf").map_err(|error| domain(&error))?,
                    exponent: real(card, "af").map_err(|error| domain(&error))?,
                    length: p.effective_length(),
                    width: real(p.parameters(), "w").map_err(|error| domain(&error))?,
                    oxide: model.electrostatics().front_oxide,
                },
                multiplier: real(p.parameters(), "m").map_err(|error| domain(&error))?,
                junction,
                layout,
                conductance: SmallSlots::bind(residual.conductance())?,
                capacitance: SmallSlots::bind(residual.capacitance())?,
                sign: polarity_sign(model.polarity()),
                ambient: circuit.temperature_kelvin,
                gmin,
            });
            let temperature = TemperatureContext::uniform(circuit.temperature_kelvin);
            Artifact::new_seeded(
                Descriptor {
                    family: "soi3".into(),
                    fingerprint: *fingerprint,
                    abi: ABI_VERSION,
                    equations,
                    residual,
                    parameters: Vec::new(),
                    charge: Capability::Computed,
                    noise: Capability::Computed,
                    trial: TrialCapabilities::ENGINE,
                    taylor: TaylorCapability::Unavailable,
                },
                Soi3DeviceKernel {
                    device: Arc::clone(&device),
                },
                Soi3DeviceInstance {
                    device,
                    temperature,
                },
                temperature,
            )
        })
        .collect()
}
