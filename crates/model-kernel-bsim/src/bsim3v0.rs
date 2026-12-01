//! Native BSIM3 v3.0 prepared-kernel binding. The physical law lives in
//! model-compact-intrinsic; this layer only binds coordinates and candidates.
use super::{
    Layout, SeriesNodes, domain,
    noise::emit,
    structure::{DynamicSlots, bsim3_patterns},
    taylor::{complete_terminal_storage, stamp_taylor_output},
};
use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity, ParameterScope, ParameterValue,
    bsim3v0::{
        Bsim3V0Bias, Bsim3V0InstanceSetup, Bsim3V0ModelSetup, Bsim3V0TerminalSample, NoiseDensities,
    },
};
use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Error, Kernel,
    ObservedKernel, ObservedNoiseKernel, Parameter, Point, Prepared, Result,
    ac::{AcKernel, AcPoint},
    noise::Sink,
    residual::{AbsoluteTolerance, Incidence, Layout as ResidualLayout},
    taylor::{
        GuardRecorder, MAX_ORDER, TaylorCapability, TaylorInput, TaylorPoint,
        arithmetic::{Scalar, Series},
    },
    trial::TrialCapabilities,
};
use std::sync::Arc;

const MAX_WIDTH: usize = 7;

#[derive(Debug)]
pub struct Bsim3V0Kernel {
    model: Bsim3V0ModelSetup,
    template: Vec<(String, ParameterValue)>,
    real_names: Vec<&'static str>,
    layout: Layout,
    nqs: bool,
    slots: DynamicSlots,
}

#[derive(Debug)]
pub struct Bsim3V0Prepared {
    physical: Bsim3V0InstanceSetup,
    gmin: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3V0Metadata {
    pub intrinsic_rows: [usize; 4],
    pub polarity: i8,
    pub multiplier: f64,
    pub vth0: f64,
    pub vcrit: f64,
    pub deficit_row: Option<usize>,
    pub initial_voltages: [f64; 3],
    pub initial_given: [bool; 3],
    pub off: bool,
}

pub type Compiled = (Arc<Artifact<Bsim3V0Kernel>>, Prepared<Bsim3V0Kernel>);

/// Bind the ordered source assignments only after resolving the first literal
/// VERSION token. VERSION is not a v3.0 physical parameter.
/// # Errors
/// Wrong source revision or invalid model parameters.
pub fn source_model(
    level: i32,
    polarity: MosPolarity,
    nominal_kelvin: f64,
    assignments: &[(&str, ParameterValue)],
) -> Result<Bsim3V0ModelSetup> {
    let first = assignments
        .iter()
        .find(|(name, _)| name.eq_ignore_ascii_case("version"))
        .map(|(_, value)| match value {
            ParameterValue::Text(version) => Ok(version.as_str()),
            _ => Err(Error::Domain(
                "BSIM3 source VERSION must be literal text".into(),
            )),
        })
        .transpose()?;
    if ModelVariant::from_level_version(level, first).map_err(|error| domain(&error))?
        != ModelVariant::Bsim3V0
    {
        return Err(Error::Unsupported("source is not native BSIM3 v3.0"));
    }
    Bsim3V0ModelSetup::prepare(
        assignments
            .iter()
            .filter(|(name, _)| !name.eq_ignore_ascii_case("version"))
            .cloned(),
        polarity,
        nominal_kelvin,
    )
    .map_err(|error| domain(&error))
}

fn layout_for(physical: &Bsim3V0InstanceSetup) -> Layout {
    Layout::new(SeriesNodes {
        drain: physical.drain.series_conductance > 0.,
        source: physical.source.series_conductance > 0.,
    })
}

fn check_gmin(gmin: f64) -> Result<()> {
    if !gmin.is_finite() || gmin < 0. {
        return Err(Error::Domain("BSIM3v0 gmin".into()));
    }
    Ok(())
}

/// Compile an immutable model/ordered occurrence into a prepared artifact.
/// Structural selectors and omitted defaults remain outside numeric slots.
/// # Errors
/// Invalid physical inputs or invalid artifact descriptor.
pub fn artifact(
    model: &Bsim3V0ModelSetup,
    template: &[(&str, ParameterValue)],
    temperature: f64,
    gmin: f64,
    fingerprint: [u8; 16],
) -> Result<Compiled> {
    check_gmin(gmin)?;
    let physical = model
        .prepare_instance(template.iter().cloned(), temperature)
        .map_err(|error| domain(&error))?;
    let bound = BoundParameters::bind(
        ModelVariant::Bsim3V0,
        ParameterScope::Instance,
        template.iter().cloned(),
    )
    .map_err(|error| domain(&error))?;
    let layout = layout_for(&physical);
    let nqs = physical.nqs_enabled();
    let mut parameters = Vec::new();
    let mut real_names = Vec::new();
    for spec in ModelVariant::Bsim3V0.parameters(ParameterScope::Instance) {
        if let Some(ParameterValue::Real(value)) = bound.get_slot(spec.slot) {
            real_names.push(spec.name);
            parameters.push(Parameter {
                name: spec.name.into(),
                default: *value,
                changes_topology: false,
            });
        }
    }
    parameters.push(Parameter {
        name: "gmin".into(),
        default: gmin,
        changes_topology: false,
    });
    let mut equations = layout.equations();
    if nqs {
        equations.push(Equation {
            name: "charge_deficit".into(),
            kind: EquationKind::Internal,
            binding: Binding::Hidden,
        });
    }
    let mut terms = vec![
        Incidence::branch(layout.drain, layout.source),
        Incidence::branch(layout.drain, 3),
        Incidence::branch(layout.source, 3),
        Incidence::branch(3, layout.drain),
        Incidence::branch(3, layout.source),
    ];
    if nqs {
        terms.extend([
            Incidence::Owned { row: layout.width },
            Incidence::branch(layout.drain, 1),
            Incidence::branch(layout.source, 1),
        ]);
    }
    layout.append_series(&mut terms);
    terms.extend([
        Incidence::branch(3, layout.drain),
        Incidence::branch(3, layout.source),
    ]);
    let residual =
        ResidualLayout::new(&equations, terms, bsim3_patterns(layout, nqs, true, false)?)?;
    let slots = DynamicSlots::bind(&residual)?;
    let descriptor = Descriptor {
        family: "bsim3v0".into(),
        fingerprint,
        abi: ABI_VERSION,
        residual,
        equations,
        parameters,
        taylor: TaylorCapability::Computed {
            max_order: MAX_ORDER,
        },
        charge: Capability::Computed,
        noise: Capability::Computed,
        trial: TrialCapabilities::ENGINE,
    };
    Artifact::new_seeded(
        descriptor,
        Bsim3V0Kernel {
            model: model.clone(),
            template: template
                .iter()
                .map(|(name, value)| ((*name).to_owned(), value.clone()))
                .collect(),
            real_names,
            layout,
            nqs,
            slots,
        },
        Bsim3V0Prepared { physical, gmin },
        model_kernel_api::TemperatureContext::uniform(temperature),
    )
}

// The largest admitted G pattern is the augmented intrinsic 5x5
// without the bulk-to-state derivative, plus three slots per series
// resistor. C has an intrinsic 4x4 and one five-entry state row.
const MAX_G: usize = 5 * 5 - 1 + 2 * 3;
const MAX_C: usize = 4 * 4 + 5;

struct LocalPoint<'a> {
    current: &'a mut [f64],
    charge: &'a mut [f64],
    conductance: &'a mut [f64],
    capacitance: &'a mut [f64],
}

impl LocalPoint<'_> {
    fn scatter<const N: usize>(
        &mut self,
        slots: &DynamicSlots,
        rows: [usize; N],
        current: [f64; N],
        charge: [f64; N],
        conductance: [[f64; N]; N],
        capacitance: [[f64; N]; N],
    ) -> Result<()> {
        slots
            .conductance
            .scatter(self.current, self.conductance, rows, current, conductance)?;
        slots
            .capacitance
            .scatter(self.charge, self.capacitance, rows, charge, capacitance)
    }
}
impl Bsim3V0Kernel {
    const fn deficit_row(&self) -> Option<usize> {
        if self.nqs {
            Some(self.layout.width)
        } else {
            None
        }
    }
    const fn rows(&self) -> [usize; 4] {
        [self.layout.drain, 1, self.layout.source, 3]
    }
    const fn width(&self) -> usize {
        self.layout.width + self.nqs as usize
    }

    fn assemble(
        &self,
        prepared: &Bsim3V0Prepared,
        coordinates: &[f64],
        guards: &mut GuardRecorder<'_>,
        point: &mut LocalPoint<'_>,
    ) -> Result<Bsim3V0TerminalSample> {
        let width = self.width();
        if coordinates.len() != width {
            return Err(Error::Shape("BSIM3v0 coordinates"));
        }
        point.current.fill(0.);
        point.charge.fill(0.);
        point.conductance.fill(0.);
        point.capacitance.fill(0.);
        let rows = self.rows();
        let voltage = rows.map(|row| coordinates[row]);
        let physical = &prepared.physical;
        let sample = if let Some(deficit) = self.deficit_row() {
            let (augmented, sample) = physical
                .nqs_sample(voltage, coordinates[deficit], guards)
                .map_err(|error| domain(&error))?;
            let [d, g, s, b] = rows;
            point.scatter(
                &self.slots,
                [d, g, s, b, deficit],
                augmented.current,
                augmented.charge,
                augmented.conductance,
                augmented.capacitance,
            )?;
            sample
        } else {
            let sample = physical
                .terminal_sample(voltage, guards)
                .map_err(|error| domain(&error))?;
            let storage = sample
                .terminal
                .storage
                .as_ref()
                .ok_or(Error::Unsupported("BSIM3v0 storage"))?;
            point.scatter(
                &self.slots,
                rows,
                sample.terminal.current,
                storage.charge,
                sample.terminal.conductance,
                storage.capacitance,
            )?;
            sample
        };
        let m = physical.multiplier;
        for (a, b, g) in [
            (0, rows[0], physical.drain.series_conductance),
            (2, rows[2], physical.source.series_conductance),
            (3, rows[0], prepared.gmin),
            (3, rows[2], prepared.gmin),
        ] {
            let g = m * g;
            if a != b && g != 0. {
                self.slots.conductance.branch(
                    point.current,
                    point.conductance,
                    a,
                    b,
                    (coordinates[a] - coordinates[b]) * g,
                    g,
                )?;
            }
        }
        complete_terminal_storage(
            &self.slots.capacitance,
            point.charge,
            point.capacitance,
            rows,
        )?;
        Ok(sample)
    }
}

impl Kernel for Bsim3V0Kernel {
    type Prepared = Bsim3V0Prepared;
    fn prepare(
        &self,
        values: &[f64],
        context: model_kernel_api::TemperatureContext,
    ) -> Result<Self::Prepared> {
        let ambient_kelvin = context.ambient_kelvin();
        let Some((&gmin, values)) = values.split_last() else {
            return Err(Error::Shape("BSIM3v0 parameters"));
        };
        if values.len() != self.real_names.len() {
            return Err(Error::Shape("BSIM3v0 parameters"));
        }
        check_gmin(gmin)?;
        let original = self
            .template
            .iter()
            .map(|(name, value)| (name.as_str(), value.clone()));
        let replacements = self
            .real_names
            .iter()
            .copied()
            .zip(values.iter().copied())
            .map(|(name, value)| (name, ParameterValue::Real(value)));
        let physical = self
            .model
            .prepare_instance(original.chain(replacements), ambient_kelvin)
            .map_err(|error| domain(&error))?;
        if layout_for(&physical) != self.layout || physical.nqs_enabled() != self.nqs {
            return Err(Error::Unsupported(
                "BSIM3v0 structural edit requires new artifact",
            ));
        }
        Ok(Bsim3V0Prepared { physical, gmin })
    }
    fn evaluate(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<()> {
        self.evaluate_observed(prepared, coordinates, out)
            .map(|_| ())
    }

    fn evaluate_taylor(
        &self,
        prepared: &Self::Prepared,
        input: TaylorInput<'_>,
        out: &mut TaylorPoint<'_>,
    ) -> Result<()> {
        let width = self.width();
        let [drain, gate, source, bulk] = self.rows();
        let deficit = self.deficit_row();
        let rows = [drain, gate, source, bulk, deficit.unwrap_or(0)];
        let rows = &rows[..4 + usize::from(deficit.is_some())];
        let voltage = [
            input.coordinate(width, drain)?,
            input.coordinate(width, gate)?,
            input.coordinate(width, source)?,
            input.coordinate(width, bulk)?,
        ];
        let vectors = width * (input.order + 1);
        if out.current.len() != vectors
            || out.charge.len() != vectors
            || out.conductance.len() != self.slots.conductance.len() * (input.order + 1)
            || out.capacitance.len() != self.slots.capacitance.len() * (input.order + 1)
        {
            return Err(Error::Shape("BSIM3v0 Taylor point"));
        }
        let mut guards = GuardRecorder::new(out.guards);
        let physical = if let Some(deficit) = deficit {
            prepared
                .physical
                .nqs_taylor(&voltage, &input.coordinate(width, deficit)?, &mut guards)
                .map_err(|error| domain(&error))?
        } else {
            let terminal = prepared
                .physical
                .terminal_taylor(&voltage, &mut guards)
                .map_err(|error| domain(&error))?;
            let storage = terminal
                .storage
                .ok_or(Error::Unsupported("BSIM3v0 storage"))?;
            let pad =
                |v: [Series; 4]| std::array::from_fn(|i| v.get(i).copied().unwrap_or_default());
            let pad_matrix = |v: [[Series; 4]; 4]| {
                std::array::from_fn(|i| v.get(i).copied().map_or_else(Default::default, pad))
            };
            model_compact_intrinsic::bsim3v0::NqsPoint {
                current: pad(terminal.current),
                charge: pad(storage.charge),
                conductance: pad_matrix(terminal.conductance),
                capacitance: pad_matrix(storage.capacitance),
            }
        };
        let m = prepared.physical.multiplier;
        let series_branch = |a, b, conductance| -> Result<(usize, usize, Series, f64)> {
            let g = m * conductance;
            Ok((
                a,
                b,
                (input.coordinate(width, a)? - input.coordinate(width, b)?).scale(g),
                g,
            ))
        };
        let branches = [
            series_branch(0, drain, prepared.physical.drain.series_conductance)?,
            series_branch(2, source, prepared.physical.source.series_conductance)?,
            series_branch(3, drain, prepared.gmin)?,
            series_branch(3, source, prepared.gmin)?,
        ];
        stamp_taylor_output(
            &self.slots,
            out,
            rows,
            width,
            input.order,
            &physical,
            &branches,
        )?;
        for degree in 0..=input.order {
            let stride = self.slots.capacitance.len();
            complete_terminal_storage(
                &self.slots.capacitance,
                &mut out.charge[degree * width..(degree + 1) * width],
                &mut out.capacitance[degree * stride..(degree + 1) * stride],
                self.rows(),
            )?;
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
        let noise = self.noise_observations(prepared, coordinates)?;
        let thermal = 4. * 1.380_648_52e-23 * prepared.physical.temperature;
        let [a, b, c] = noise.flicker_factors;
        for (name, density, from, to) in [
            (
                "rd",
                thermal * noise.drain_conductance,
                0,
                self.layout.drain,
            ),
            (
                "rs",
                thermal * noise.source_conductance,
                2,
                self.layout.source,
            ),
            (
                "id",
                thermal * noise.channel,
                self.layout.drain,
                self.layout.source,
            ),
            (
                "1overf",
                noise.flicker_numerator / (frequency.powf(noise.flicker_exponent) * a * b * c),
                self.layout.drain,
                self.layout.source,
            ),
        ] {
            emit(sink, name, density, from, to)?;
        }
        Ok(())
    }
}
impl ObservedKernel for Bsim3V0Kernel {
    type Metadata = Bsim3V0Metadata;
    type Observations = Bsim3V0TerminalSample;
    fn metadata(&self, prepared: &Self::Prepared) -> Self::Metadata {
        let physical = &prepared.physical;
        let mut initial_given = [false; 3];
        for (name, value) in &self.template {
            if name.eq_ignore_ascii_case("ic")
                && let ParameterValue::RealVector(vector) = value
            {
                initial_given[..vector.len()].fill(true);
            }
        }
        Bsim3V0Metadata {
            intrinsic_rows: self.rows(),
            polarity: if physical.polarity == MosPolarity::Nmos {
                1
            } else {
                -1
            },
            multiplier: physical.multiplier,
            vth0: physical.threshold_parameter(),
            vcrit: physical.vcrit,
            deficit_row: self.deficit_row(),
            initial_voltages: physical.initial_voltages,
            initial_given,
            off: physical.off,
        }
    }
    fn evaluate_observed(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<Self::Observations> {
        let sample = self.assemble(
            prepared,
            coordinates,
            &mut GuardRecorder::disabled(),
            &mut LocalPoint {
                current: out.current,
                charge: out.charge,
                conductance: out.conductance,
                capacitance: out.capacitance,
            },
        )?;
        out.residual.electrical();
        let physical = &prepared.physical;
        let sign_m = physical.multiplier
            * if physical.polarity == MosPolarity::Nmos {
                1.
            } else {
                -1.
            };
        let substrate = sign_m * sample.channel.isub;
        for (index, value) in [
            sign_m * sample.channel.ids,
            if sample.channel.reverse {
                substrate
            } else {
                0.
            },
            if sample.channel.reverse {
                0.
            } else {
                substrate
            },
            sign_m * sample.junctions.drain.current_a,
            sign_m * sample.junctions.source.current_a,
        ]
        .into_iter()
        .enumerate()
        {
            out.residual.set(index, value)?;
        }
        let mut term = 5;
        if let Some(deficit) = self.deficit_row() {
            let rate = out.current[deficit];
            let [drain, source] = if sample.channel.reverse {
                [0.6, 0.4]
            } else {
                [0.4, 0.6]
            };
            out.residual.tolerances[deficit] = AbsoluteTolerance::KCL;
            for value in [rate, drain * rate, source * rate] {
                out.residual.set(term, value)?;
                term += 1;
            }
        }
        let rows = self.rows();
        for (a, b, g) in [
            (0, rows[0], physical.drain.series_conductance),
            (2, rows[2], physical.source.series_conductance),
            (3, rows[0], prepared.gmin),
            (3, rows[2], prepared.gmin),
        ] {
            if a != b {
                out.residual.set(
                    term,
                    (coordinates[a] - coordinates[b]) * (physical.multiplier * g),
                )?;
                term += 1;
            }
        }
        Ok(sample)
    }
}
impl ObservedNoiseKernel for Bsim3V0Kernel {
    type NoiseObservations = NoiseDensities;
    fn noise_observations(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
    ) -> Result<NoiseDensities> {
        let [d, g, s, b] = self.rows().map(|row| coordinates[row]);
        let sign = if prepared.physical.polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        prepared
            .physical
            .noise_densities(Bsim3V0Bias {
                vds: sign * (d - s),
                vgs: sign * (g - s),
                vbs: sign * (b - s),
            })
            .map_err(|error| domain(&error))
    }
}
impl AcKernel for Bsim3V0Kernel {
    fn ac_capability(&self) -> Capability {
        Capability::Computed
    }
    fn evaluate_ac(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        omega: f64,
        out: &mut AcPoint<'_>,
    ) -> Result<()> {
        let width = self.width();
        let mut equilibrium = [0.; MAX_WIDTH];
        equilibrium[..width].copy_from_slice(coordinates);
        if let Some(row) = self.deficit_row() {
            equilibrium[row] = 0.;
        }
        let mut current = [0.; MAX_WIDTH];
        let mut charge = [0.; MAX_WIDTH];
        let mut conductance = [0.; MAX_G];
        let mut capacitance = [0.; MAX_C];
        let g = &mut conductance[..self.slots.conductance.len()];
        let c = &mut capacitance[..self.slots.capacitance.len()];
        self.assemble(
            prepared,
            &equilibrium[..width],
            &mut GuardRecorder::disabled(),
            &mut LocalPoint {
                current: &mut current[..width],
                charge: &mut charge[..width],
                conductance: g,
                capacitance: c,
            },
        )?;
        let ac = self.slots.ac()?;
        for row in 0..width {
            for (col, slot) in ac.row(row) {
                out.real[slot] = self.slots.conductance.get(g, row, col);
                out.imaginary[slot] = omega * self.slots.capacitance.get(c, row, col);
            }
        }
        Ok(())
    }
}
