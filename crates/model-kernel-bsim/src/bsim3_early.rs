//! Shared early BSIM3 prepared-kernel binding. The physical law lives in
//! model-compact-intrinsic; this layer only binds coordinates and candidates.
use super::{
    Layout, SeriesNodes, domain,
    noise::emit,
    taylor::{TaylorArrays, TaylorFields, complete_terminal_storage, stamp_taylor_output},
};
use model_compact_intrinsic::{
    BoundParameters, ModelVariant, ParameterScope, ParameterValue,
    bsim3v0::{NoiseDensities, NqsPoint, TerminalPoint},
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

type TerminalEvaluator<P, S, E> =
    fn(&P, [f64; 4], &mut GuardRecorder<'_>) -> std::result::Result<S, E>;
type NqsEvaluator<P, S, E> =
    fn(&P, [f64; 4], f64, &mut GuardRecorder<'_>) -> std::result::Result<(NqsPoint, S), E>;
type TerminalGerm<P, E> =
    fn(&P, &[Series; 4], &mut GuardRecorder<'_>) -> std::result::Result<TerminalPoint<Series>, E>;
type NqsGerm<P, E> = fn(
    &P,
    &[Series; 4],
    &Series,
    &mut GuardRecorder<'_>,
) -> std::result::Result<NqsPoint<Series>, E>;

/// Monomorphized native evaluators; the common adapter owns error conversion
/// and borrows large Taylor outputs directly for stamping.
pub struct EarlyLaw<P, S, E> {
    pub terminal: TerminalEvaluator<P, S, E>,
    pub nqs: NqsEvaluator<P, S, E>,
    pub terminal_taylor: TerminalGerm<P, E>,
    pub nqs_taylor: NqsGerm<P, E>,
}

/// A release-specific physical adapter. The artifact owns only binding,
/// local equation layout and numerical scattering, never compact-model laws.
pub trait EarlyModel: Clone + std::fmt::Debug + Send + Sync + 'static {
    const VARIANT: ModelVariant;
    const FAMILY: &'static str;
    type Physical: std::fmt::Debug + Send + Sync + 'static;
    type Sample;
    type NativeError: std::fmt::Display;
    const LAW: EarlyLaw<Self::Physical, Self::Sample, Self::NativeError>;
    /// Prepare a fresh occurrence from its ordered setters.
    /// # Errors
    /// Invalid source binding or physical preparation.
    fn prepare_occurrence<'a>(
        &self,
        source: impl IntoIterator<Item = (&'a str, ParameterValue)>,
        temperature: f64,
    ) -> Result<Self::Physical>;
    fn physical_metadata(physical: &Self::Physical) -> IntrinsicMetadata;
    fn nqs_enabled(physical: &Self::Physical) -> bool;
    /// Evaluate the observed physical terminal law.
    /// # Errors
    /// Invalid bias or unsupported constitutive mode.
    fn terminal_sample(
        physical: &Self::Physical,
        voltage: [f64; 4],
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Self::Sample> {
        (Self::LAW.terminal)(physical, voltage, guards).map_err(|e| Error::Domain(e.to_string()))
    }
    fn terminal(sample: &Self::Sample) -> &TerminalPoint;
    /// The five oriented static D->S, D->B, S->B, B->D, B->S
    /// normalized currents and the channel orientation, from the same
    /// constitutive evaluation used to assemble F.
    fn static_components(sample: &Self::Sample) -> ([f64; 5], bool);

    /// Evaluate the augmented physical deficit equation and observations.
    /// # Errors
    /// Invalid bias, state or unsupported constitutive mode.
    fn nqs_sample(
        physical: &Self::Physical,
        voltage: [f64; 4],
        deficit: f64,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<(NqsPoint, Self::Sample)> {
        (Self::LAW.nqs)(physical, voltage, deficit, guards)
            .map_err(|e| Error::Domain(e.to_string()))
    }
    /// Evaluate the exact quasi-static germ.
    /// # Errors
    /// Invalid or unrepresentable physical law.
    fn terminal_taylor(
        physical: &Self::Physical,
        voltage: &[Series; 4],
        guards: &mut GuardRecorder<'_>,
        write: impl FnOnce(&TerminalPoint<Series>) -> Result<()>,
    ) -> Result<()> {
        let point = (Self::LAW.terminal_taylor)(physical, voltage, guards)
            .map_err(|e| Error::Domain(e.to_string()))?;
        write(&point)
    }
    /// Evaluate the exact augmented deficit germ and borrow its result.
    /// # Errors
    /// Invalid or unrepresentable physical law.
    fn nqs_taylor(
        physical: &Self::Physical,
        voltage: &[Series; 4],
        deficit: &Series,
        guards: &mut GuardRecorder<'_>,
        write: impl FnOnce(&NqsPoint<Series>) -> Result<()>,
    ) -> Result<()> {
        let point = (Self::LAW.nqs_taylor)(physical, voltage, deficit, guards)
            .map_err(|e| Error::Domain(e.to_string()))?;
        write(&point)
    }
    /// Evaluate source-level spectral coefficients.
    /// # Errors
    /// Invalid operating point or source density.
    fn noise(physical: &Self::Physical, voltage: [f64; 4]) -> Result<NoiseDensities>;
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntrinsicMetadata {
    pub polarity: i8,
    pub multiplier: f64,
    pub vth0: f64,
    pub vcrit: f64,
    pub series: [f64; 2],
}

#[derive(Debug)]
pub struct EarlyKernel<M: EarlyModel> {
    model: M,
    template: Vec<(String, ParameterValue)>,
    real_names: Vec<&'static str>,
    layout: Layout,
    nqs: bool,
    initial: InitialConditions,
}

#[derive(Debug)]
pub struct EarlyPrepared<M: EarlyModel> {
    physical: M::Physical,
    metadata: IntrinsicMetadata,
    ambient: f64,
    gmin: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EarlyMetadata {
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

#[derive(Clone, Copy, Debug, Default)]
struct InitialConditions {
    values: [Option<f64>; 3],
    off: bool,
}

impl InitialConditions {
    fn bind(template: &[(&str, ParameterValue)]) -> Result<Self> {
        let mut result = Self::default();
        for (name, value) in template {
            if name.eq_ignore_ascii_case("ic") {
                let ParameterValue::RealVector(vector) = value else {
                    return Err(Error::Domain("BSIM3 IC requires a real vector".into()));
                };
                if !(1..=3).contains(&vector.len()) {
                    return Err(Error::Domain("BSIM3 IC requires 1–3 voltages".into()));
                }
                for (slot, value) in result.values.iter_mut().zip(vector) {
                    *slot = Some(*value);
                }
            } else if name.eq_ignore_ascii_case("off") {
                let ParameterValue::Flag(off) = value else {
                    return Err(Error::Domain("BSIM3 OFF requires a flag".into()));
                };
                result.off = *off;
            }
        }
        Ok(result)
    }
}

pub type Compiled<M> = (Arc<Artifact<EarlyKernel<M>>>, Prepared<EarlyKernel<M>>);

fn layout_for(metadata: IntrinsicMetadata) -> Layout {
    Layout::new(SeriesNodes {
        drain: metadata.series[0] > 0.,
        source: metadata.series[1] > 0.,
    })
}

fn check_gmin(gmin: f64) -> Result<()> {
    if !gmin.is_finite() || gmin < 0. {
        return Err(Error::Domain("early BSIM3 gmin".into()));
    }
    Ok(())
}

/// Compile an immutable model/ordered occurrence into a prepared artifact.
/// Structural selectors and omitted defaults remain outside numeric slots.
/// # Errors
/// Invalid physical inputs or invalid artifact descriptor.
pub fn artifact<M: EarlyModel>(
    model: &M,
    template: &[(&str, ParameterValue)],
    temperature: f64,
    gmin: f64,
    fingerprint: [u8; 16],
) -> Result<Compiled<M>> {
    check_gmin(gmin)?;
    let physical = model.prepare_occurrence(template.iter().cloned(), temperature)?;
    let metadata = M::physical_metadata(&physical);
    let initial = InitialConditions::bind(template)?;
    let bound = BoundParameters::bind(
        M::VARIANT,
        ParameterScope::Instance,
        template.iter().cloned(),
    )
    .map_err(|error| domain(&error))?;
    let layout = layout_for(metadata);
    let nqs = M::nqs_enabled(&physical);
    let mut parameters = Vec::new();
    let mut real_names = Vec::new();
    for spec in M::VARIANT.parameters(ParameterScope::Instance) {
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
    let residual = residual_layout(layout, nqs, &equations)?;
    let descriptor = Descriptor {
        family: M::FAMILY.into(),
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
        EarlyKernel {
            model: model.clone(),
            template: template
                .iter()
                .map(|(name, value)| ((*name).to_owned(), value.clone()))
                .collect(),
            real_names,
            layout,
            nqs,
            initial,
        },
        EarlyPrepared {
            physical,
            metadata,
            ambient: temperature,
            gmin,
        },
        model_kernel_api::TemperatureContext::uniform(temperature),
    )
}

fn residual_layout(layout: Layout, nqs: bool, equations: &[Equation]) -> Result<ResidualLayout> {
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
    ResidualLayout::new(equations, terms)
}

// Scalar-only fixed-capacity assembly avoids heap allocation.
struct LocalPoint {
    current: [f64; MAX_WIDTH],
    charge: [f64; MAX_WIDTH],
    conductance: [f64; MAX_WIDTH * MAX_WIDTH],
    capacitance: [f64; MAX_WIDTH * MAX_WIDTH],
    width: usize,
}
impl LocalPoint {
    const fn new(width: usize) -> Self {
        let zero = 0.;
        Self {
            current: [zero; MAX_WIDTH],
            charge: [zero; MAX_WIDTH],
            conductance: [zero; MAX_WIDTH * MAX_WIDTH],
            capacitance: [zero; MAX_WIDTH * MAX_WIDTH],
            width,
        }
    }

    fn scatter<const N: usize>(
        &mut self,
        rows: [usize; N],
        current: [f64; N],
        charge: [f64; N],
        conductance: [[f64; N]; N],
        capacitance: [[f64; N]; N],
    ) {
        for (i, row) in rows.into_iter().enumerate() {
            self.current[row] = current[i];
            self.charge[row] = charge[i];
            for (j, column) in rows.into_iter().enumerate() {
                self.conductance[row * self.width + column] = conductance[i][j];
                self.capacitance[row * self.width + column] = capacitance[i][j];
            }
        }
    }

    fn branch(&mut self, coordinates: &[f64], a: usize, b: usize, g: f64) {
        if a == b || g == 0. {
            return;
        }
        let derivative = g;
        let value = (coordinates[a] - coordinates[b]) * g;
        self.current[a] += value;
        self.current[b] -= value;
        for (row, column, delta) in [
            (a, a, derivative),
            (b, b, derivative),
            (a, b, -derivative),
            (b, a, -derivative),
        ] {
            let index = row * self.width + column;
            self.conductance[index] += delta;
        }
    }
}

impl<M: EarlyModel> EarlyKernel<M> {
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

    fn write_residual(
        &self,
        prepared: &EarlyPrepared<M>,
        coordinates: &[f64],
        point: &LocalPoint,
        sample: &M::Sample,
        out: &mut Point<'_>,
    ) -> Result<()> {
        out.residual.electrical();
        let metadata = prepared.metadata;
        let sign_m = f64::from(metadata.polarity) * metadata.multiplier;
        let (components, reverse) = M::static_components(sample);
        for (index, value) in components.into_iter().enumerate() {
            out.residual.set(index, sign_m * value)?;
        }
        let mut term = components.len();
        if let Some(deficit) = self.deficit_row() {
            let rate = point.current[deficit];
            let [drain, source] = if reverse { [0.6, 0.4] } else { [0.4, 0.6] };
            out.residual.tolerances[deficit] = AbsoluteTolerance::KCL;
            for value in [rate, drain * rate, source * rate] {
                out.residual.set(term, value)?;
                term += 1;
            }
        }
        let rows = self.rows();
        for (a, b, g) in [
            (0, rows[0], metadata.series[0]),
            (2, rows[2], metadata.series[1]),
            (3, rows[0], prepared.gmin),
            (3, rows[2], prepared.gmin),
        ] {
            if a != b {
                out.residual.set(
                    term,
                    (coordinates[a] - coordinates[b]) * (metadata.multiplier * g),
                )?;
                term += 1;
            }
        }
        Ok(())
    }

    fn assemble(
        &self,
        prepared: &EarlyPrepared<M>,
        coordinates: &[f64],
        guards: &mut GuardRecorder<'_>,
    ) -> Result<(LocalPoint, M::Sample)> {
        let width = self.width();
        if coordinates.len() != width {
            return Err(Error::Shape("early BSIM3 coordinates"));
        }
        let mut point = LocalPoint::new(width);
        let rows = self.rows();
        let voltage = rows.map(|row| coordinates[row]);
        let physical = &prepared.physical;
        let sample = if let Some(deficit) = self.deficit_row() {
            let (augmented, sample) =
                M::nqs_sample(physical, voltage, coordinates[deficit], guards)?;
            let [d, g, s, b] = rows;
            point.scatter(
                [d, g, s, b, deficit],
                augmented.current,
                augmented.charge,
                augmented.conductance,
                augmented.capacitance,
            );
            sample
        } else {
            let sample = M::terminal_sample(physical, voltage, guards)?;
            let terminal = M::terminal(&sample);
            let storage = terminal
                .storage
                .as_ref()
                .ok_or(Error::Unsupported("early BSIM3 storage"))?;
            point.scatter(
                rows,
                terminal.current,
                storage.charge,
                terminal.conductance,
                storage.capacitance,
            );
            sample
        };
        let m = prepared.metadata.multiplier;
        for (a, b, g) in [
            (0, rows[0], prepared.metadata.series[0]),
            (2, rows[2], prepared.metadata.series[1]),
            (3, rows[0], prepared.gmin),
            (3, rows[2], prepared.gmin),
        ] {
            point.branch(coordinates, a, b, m * g);
        }
        complete_terminal_storage(
            &mut point.charge[..width],
            &mut point.capacitance[..width * width],
            rows,
        );
        Ok((point, sample))
    }
}

impl<M: EarlyModel> Kernel for EarlyKernel<M> {
    type Prepared = EarlyPrepared<M>;
    fn prepare(
        &self,
        values: &[f64],
        context: model_kernel_api::TemperatureContext,
    ) -> Result<Self::Prepared> {
        let ambient_kelvin = context.ambient_kelvin();
        let Some((&gmin, values)) = values.split_last() else {
            return Err(Error::Shape("early BSIM3 parameters"));
        };
        if values.len() != self.real_names.len() {
            return Err(Error::Shape("early BSIM3 parameters"));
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
            .prepare_occurrence(original.chain(replacements), ambient_kelvin)?;
        let metadata = M::physical_metadata(&physical);
        if layout_for(metadata) != self.layout || M::nqs_enabled(&physical) != self.nqs {
            return Err(Error::Unsupported(
                "early BSIM3 structural edit requires new artifact",
            ));
        }
        Ok(EarlyPrepared {
            physical,
            metadata,
            ambient: ambient_kelvin,
            gmin,
        })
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
        let matrices = vectors * width;
        if out.current.len() != vectors
            || out.charge.len() != vectors
            || out.conductance.len() != matrices
            || out.capacitance.len() != matrices
        {
            return Err(Error::Shape("early BSIM3 Taylor point"));
        }
        let m = prepared.metadata.multiplier;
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
            series_branch(0, drain, prepared.metadata.series[0])?,
            series_branch(2, source, prepared.metadata.series[1])?,
            series_branch(3, drain, prepared.gmin)?,
            series_branch(3, source, prepared.gmin)?,
        ];
        let mut arrays = TaylorArrays {
            current: out.current,
            charge: out.charge,
            conductance: out.conductance,
            capacitance: out.capacitance,
        };
        let mut guards = GuardRecorder::new(out.guards);
        if let Some(deficit) = deficit {
            M::nqs_taylor(
                &prepared.physical,
                &voltage,
                &input.coordinate(width, deficit)?,
                &mut guards,
                |point| {
                    stamp_taylor_output(
                        &mut arrays,
                        rows,
                        width,
                        input.order,
                        &TaylorFields::from(point),
                        &branches,
                    );
                    Ok(())
                },
            )?;
        } else {
            M::terminal_taylor(&prepared.physical, &voltage, &mut guards, |point| {
                let storage = point
                    .storage
                    .as_ref()
                    .ok_or(Error::Unsupported("early BSIM3 storage"))?;
                stamp_taylor_output(
                    &mut arrays,
                    rows,
                    width,
                    input.order,
                    &TaylorFields {
                        current: &point.current,
                        charge: &storage.charge,
                        conductance: &point.conductance,
                        capacitance: &storage.capacitance,
                    },
                    &branches,
                );
                Ok(())
            })?;
        }
        for degree in 0..=input.order {
            let square = width * width;
            complete_terminal_storage(
                &mut arrays.charge[degree * width..(degree + 1) * width],
                &mut arrays.capacitance[degree * square..(degree + 1) * square],
                self.rows(),
            );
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
        let thermal = 4. * 1.380_648_52e-23 * prepared.ambient;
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
impl<M: EarlyModel> ObservedKernel for EarlyKernel<M> {
    type Metadata = EarlyMetadata;
    type Observations = M::Sample;
    fn metadata(&self, prepared: &Self::Prepared) -> Self::Metadata {
        let p = prepared.metadata;
        EarlyMetadata {
            intrinsic_rows: self.rows(),
            polarity: p.polarity,
            multiplier: p.multiplier,
            vth0: p.vth0,
            vcrit: p.vcrit,
            deficit_row: self.deficit_row(),
            initial_voltages: self.initial.values.map(Option::unwrap_or_default),
            initial_given: self.initial.values.map(|v| v.is_some()),
            off: self.initial.off,
        }
    }

    fn evaluate_observed(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<Self::Observations> {
        let (point, sample) =
            self.assemble(prepared, coordinates, &mut GuardRecorder::disabled())?;
        let width = self.width();
        self.write_residual(prepared, coordinates, &point, &sample, out)?;
        out.current.copy_from_slice(&point.current[..width]);
        out.charge.copy_from_slice(&point.charge[..width]);
        out.conductance
            .copy_from_slice(&point.conductance[..width * width]);
        out.capacitance
            .copy_from_slice(&point.capacitance[..width * width]);
        Ok(sample)
    }
}
impl<M: EarlyModel> ObservedNoiseKernel for EarlyKernel<M> {
    type NoiseObservations = NoiseDensities;
    fn noise_observations(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
    ) -> Result<NoiseDensities> {
        M::noise(&prepared.physical, self.rows().map(|row| coordinates[row]))
    }
}
impl<M: EarlyModel> AcKernel for EarlyKernel<M> {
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
        let (point, _) = self.assemble(
            prepared,
            &equilibrium[..width],
            &mut GuardRecorder::disabled(),
        )?;
        let square = width * width;
        out.real.copy_from_slice(&point.conductance[..square]);
        for (value, capacitance) in out.imaginary.iter_mut().zip(&point.capacitance[..square]) {
            *value = omega * capacitance;
        }
        Ok(())
    }
}
