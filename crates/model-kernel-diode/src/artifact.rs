//! Conservative nodal producer for the shared prepared-model ABI.
//!
//! The measured intrinsic junction remains the single physical implementation.
//! Series resistance determines topology at artifact construction; a candidate
//! changing that topology requires a fresh descriptor and circuit binding.

/// Prepared Fowler–Nordheim source family.
pub mod fowler_nordheim;

use std::sync::Arc;

use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Error, Kernel,
    Parameter, Point, Result,
    derivative::{Pattern, Patterns},
    noise::{Injection, Sink, Source},
    residual::{Incidence, Layout},
    taylor::{
        MAX_ORDER, TaylorCapability, TaylorInput, TaylorPoint,
        arithmetic::{Scalar, Series},
    },
    trial::{Convergence, ConvergenceInput, TrialCapabilities, TrialPolicy},
};

use super::{Instance, ModelError, PreparedInstance, PreparedModel};

/// Topology-specific `SIMetrix` level-1 diode kernel.
#[derive(Debug)]
pub struct DiodeKernel {
    model: PreparedModel,
    series: bool,
    absolute_temperature: bool,
    static_junction: BoundBranch,
    charge_junction: BoundBranch,
    series_branch: Option<BoundBranch>,
    g_slots: usize,
    c_slots: usize,
}

fn domain(error: ModelError) -> Error {
    match error {
        ModelError::Invalid(name) => Error::Domain(name.into()),
        ModelError::Unsupported(name) => Error::Unsupported(name),
    }
}

/// Create an artifact for the topology and temperature-policy shape of a
/// reference instance.
///
/// Its numeric geometry, gmin and temperature overrides
/// become candidate slots. The caller supplies the semantic fingerprint,
/// including the model, series-node presence and temperature-policy shape.
///
/// # Errors
/// Invalid instance or fingerprint, or an unrepresentable series conductance.
pub fn artifact(
    model: PreparedModel,
    reference: Instance,
    fingerprint: [u8; 16],
) -> Result<Arc<Artifact<DiodeKernel>>> {
    let initial = model.bind(reference).map_err(domain)?;
    let series = initial.series_resistance() != 0.;
    let absolute_temperature = reference.absolute_temperature.is_some();
    let equation = |name: &str, binding| Equation {
        name: name.into(),
        kind: EquationKind::Electrical,
        binding,
    };
    let mut equations = vec![
        equation("anode", Binding::Terminal),
        equation("cathode", Binding::Terminal),
    ];
    if series {
        equations.push(equation("anode_prime", Binding::Hidden));
        series_conductance(&initial)?;
    }
    let mut parameters = [
        ("area", reference.area),
        ("multiplier", reference.multiplier),
        ("gmin", reference.gmin),
        ("relative_temperature", reference.relative_temperature),
    ]
    .map(|(name, default)| parameter(name, default))
    .to_vec();
    if let Some(temperature) = reference.absolute_temperature {
        parameters.push(parameter("absolute_temperature", temperature));
    }
    let intrinsic = if series { 2 } else { 0 };
    let mut terms = vec![Incidence::branch(intrinsic, 1)];
    if series {
        terms.push(Incidence::branch(0, intrinsic));
    }
    let junction = branch_coordinates(intrinsic, 1);
    let series_coordinates = series.then_some(branch_coordinates(0, intrinsic));
    let conductance = Pattern::sparse(
        equations.len(),
        junction
            .into_iter()
            .chain(series_coordinates.into_iter().flatten()),
    )?;
    let capacitance = Pattern::sparse(equations.len(), junction)?;
    let static_junction = BoundBranch::bind(&conductance, intrinsic, 1)?;
    let charge_junction = BoundBranch::bind(&capacitance, intrinsic, 1)?;
    let series_branch = series
        .then(|| BoundBranch::bind(&conductance, 0, intrinsic))
        .transpose()?;
    let g_slots = conductance.slots();
    let c_slots = capacitance.slots();
    let residual = Layout::new(
        &equations,
        terms,
        Patterns {
            conductance,
            capacitance,
            admittance: None,
        },
    )?;
    Artifact::new(
        Descriptor {
            family: super::MODEL_FAMILY.into(),
            fingerprint,
            abi: ABI_VERSION,
            taylor: TaylorCapability::Computed {
                max_order: MAX_ORDER,
            },
            residual,
            equations,
            parameters,
            charge: Capability::Computed,
            noise: Capability::Computed,
            trial: TrialCapabilities {
                initialization: TrialPolicy::Kernel,
                limiting: TrialPolicy::Kernel,
                convergence: TrialPolicy::Kernel,
            },
        },
        DiodeKernel {
            model,
            series,
            absolute_temperature,
            static_junction,
            charge_junction,
            series_branch,
            g_slots,
            c_slots,
        },
    )
}

fn parameter(name: &str, default: f64) -> Parameter {
    Parameter {
        name: name.into(),
        default,
        changes_topology: false,
    }
}

fn series_conductance(instance: &PreparedInstance) -> Result<f64> {
    let conductance = instance.series_resistance().recip();
    if conductance.is_finite() {
        Ok(conductance)
    } else {
        Err(Error::Domain(
            "nonrepresentable diode series conductance".into(),
        ))
    }
}

impl DiodeKernel {
    const fn junction_anode(&self) -> usize {
        if self.series { 2 } else { 0 }
    }

    fn junction_voltage(&self, coordinates: &[f64]) -> Result<f64> {
        match (self.series, coordinates) {
            (false, [anode, cathode]) => Ok(anode - cathode),
            (true, [_, cathode, intrinsic]) => Ok(intrinsic - cathode),
            _ => Err(Error::Shape("diode coordinate count")),
        }
    }

    fn set_junction_voltage(&self, coordinates: &mut [f64], voltage: f64) -> Result<()> {
        self.junction_voltage(coordinates)?;
        let intrinsic = self.junction_anode();
        let potential = coordinates[1] + voltage;
        if !potential.is_finite() {
            return Err(Error::Domain(
                "nonrepresentable diode trial potential".into(),
            ));
        }
        coordinates[intrinsic] = potential;
        Ok(())
    }
}

// One oriented conservative two-terminal contribution. Sparse producers
// resolve its slots at topology binding, never at numerical evaluation.
const fn branch_coordinates(positive: usize, negative: usize) -> [(usize, usize); 4] {
    [
        (positive, positive),
        (positive, negative),
        (negative, positive),
        (negative, negative),
    ]
}

#[derive(Clone, Copy, Debug)]
struct BoundBranch {
    positive: usize,
    negative: usize,
    slots: [usize; 4],
}

impl BoundBranch {
    fn bind(pattern: &Pattern, positive: usize, negative: usize) -> Result<Self> {
        let mut slots = [0; 4];
        for (slot, (row, column)) in slots.iter_mut().zip(branch_coordinates(positive, negative)) {
            *slot = pattern
                .slot(row, column)
                .ok_or(Error::Shape("diode branch pattern"))?;
        }
        Ok(Self {
            positive,
            negative,
            slots,
        })
    }

    fn stamp(self, residual: &mut [f64], jacobian: &mut [f64], value: f64, derivative: f64) {
        residual[self.positive] += value;
        residual[self.negative] -= value;
        let [pp, pn, np, nn] = self.slots;
        jacobian[pp] += derivative;
        jacobian[pn] -= derivative;
        jacobian[np] -= derivative;
        jacobian[nn] += derivative;
    }
}

fn branch(
    residual: &mut [f64],
    jacobian: &mut [f64],
    positive: usize,
    negative: usize,
    value: f64,
    derivative: f64,
) {
    let width = residual.len();
    BoundBranch {
        positive,
        negative,
        slots: branch_coordinates(positive, negative).map(|(row, column)| row * width + column),
    }
    .stamp(residual, jacobian, value, derivative);
}

fn noise_branch(
    sink: &mut dyn Sink,
    name: &str,
    positive: usize,
    negative: usize,
    density: f64,
) -> Result<()> {
    sink.push(Source {
        name,
        density,
        injections: &[
            Injection {
                row: positive,
                re: 1.,
                im: 0.,
            },
            Injection {
                row: negative,
                re: -1.,
                im: 0.,
            },
        ],
    })
}

impl Kernel for DiodeKernel {
    type Prepared = PreparedInstance;

    fn prepare(
        &self,
        values: &[f64],
        context: model_kernel_api::TemperatureContext,
    ) -> Result<Self::Prepared> {
        let ambient_kelvin = context.ambient_kelvin();
        let (base, absolute_temperature) = match (self.absolute_temperature, values) {
            (false, [area, multiplier, gmin, relative]) => {
                ([*area, *multiplier, *gmin, *relative], None)
            }
            (true, [area, multiplier, gmin, relative, absolute]) => {
                ([*area, *multiplier, *gmin, *relative], Some(*absolute))
            }
            _ => return Err(Error::Shape("diode parameter count")),
        };
        let [area, multiplier, gmin, relative_temperature] = base;
        let instance = self
            .model
            .bind(Instance {
                analysis_temperature: ambient_kelvin,
                absolute_temperature,
                relative_temperature,
                area,
                multiplier,
                gmin,
            })
            .map_err(domain)?;
        if (instance.series_resistance() != 0.) != self.series {
            return Err(Error::Unsupported(
                "diode series topology requires new artifact",
            ));
        }
        if self.series {
            series_conductance(&instance)?;
        }
        Ok(instance)
    }

    fn evaluate(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<()> {
        let voltage = self.junction_voltage(coordinates)?;
        let width = coordinates.len();
        if out.current.len() != width
            || out.charge.len() != width
            || out.conductance.len() != self.g_slots
            || out.capacitance.len() != self.c_slots
        {
            return Err(Error::Shape("diode point"));
        }
        let evaluation = prepared.evaluate(voltage).map_err(domain)?;
        out.current.fill(0.);
        out.charge.fill(0.);
        out.conductance.fill(0.);
        out.capacitance.fill(0.);
        let intrinsic = self.junction_anode();
        out.residual.electrical();
        out.residual.set(0, evaluation.current)?;
        self.static_junction.stamp(
            out.current,
            out.conductance,
            evaluation.current,
            evaluation.conductance,
        );
        self.charge_junction.stamp(
            out.charge,
            out.capacitance,
            evaluation.charge,
            evaluation.capacitance,
        );
        if let Some(branch) = self.series_branch {
            let conductance = series_conductance(prepared)?;
            let current = (coordinates[0] - coordinates[intrinsic]) * conductance;
            out.residual.set(1, current)?;
            branch.stamp(out.current, out.conductance, current, conductance);
        }
        Ok(())
    }

    fn evaluate_taylor(
        &self,
        prepared: &Self::Prepared,
        input: TaylorInput<'_>,
        out: &mut TaylorPoint<'_>,
    ) -> Result<()> {
        let width = if self.series { 3 } else { 2 };
        let intrinsic = self.junction_anode();
        let voltage = input.coordinate(width, intrinsic)? - input.coordinate(width, 1)?;
        let evaluation = prepared
            .evaluate_physical(
                voltage,
                &mut model_kernel_api::taylor::GuardRecorder::new(out.guards),
            )
            .map_err(domain)?;
        let series = if let Some(branch) = self.series_branch {
            let conductance = series_conductance(prepared)?;
            Some((
                branch,
                (input.coordinate(width, 0)? - input.coordinate(width, intrinsic)?)
                    .scale(conductance),
                Series::constant(conductance),
            ))
        } else {
            None
        };
        // Direct trait callers receive the same checked dimensions as the
        // artifact interface. There is no partially indexed output on failure.
        let rows = width * (input.order + 1);
        if out.current.len() != rows
            || out.charge.len() != rows
            || out.conductance.len() != self.g_slots * (input.order + 1)
            || out.capacitance.len() != self.c_slots * (input.order + 1)
        {
            return Err(Error::Shape("diode Taylor point"));
        }
        out.current.fill(0.);
        out.charge.fill(0.);
        out.conductance.fill(0.);
        out.capacitance.fill(0.);
        for degree in 0..=input.order {
            let row = degree * width;
            let g_offset = degree * self.g_slots;
            let c_offset = degree * self.c_slots;
            let residual = &mut out.current[row..row + width];
            let jacobian = &mut out.conductance[g_offset..g_offset + self.g_slots];
            self.static_junction.stamp(
                residual,
                jacobian,
                evaluation.current.coefficient(degree),
                evaluation.conductance.coefficient(degree),
            );
            if let Some((branch, current, conductance)) = &series {
                branch.stamp(
                    residual,
                    jacobian,
                    current.coefficient(degree),
                    conductance.coefficient(degree),
                );
            }
            self.charge_junction.stamp(
                &mut out.charge[row..row + width],
                &mut out.capacitance[c_offset..c_offset + self.c_slots],
                evaluation.charge.coefficient(degree),
                evaluation.capacitance.coefficient(degree),
            );
        }
        Ok(())
    }

    fn initialize_trial(&self, prepared: &Self::Prepared, coordinates: &mut [f64]) -> Result<()> {
        self.set_junction_voltage(coordinates, prepared.initial_junction_voltage())
    }

    fn limit_trial(
        &self,
        prepared: &Self::Prepared,
        reference: model_kernel_api::trial::TrialReference<'_>,
        coordinates: &mut [f64],
    ) -> Result<()> {
        let raw = self.junction_voltage(coordinates)?;
        let previous = self.junction_voltage(reference.coordinates())?;
        let limited = prepared
            .limit_junction_voltage(raw, previous)
            .map_err(domain)?;
        if limited.to_bits() != raw.to_bits() {
            self.set_junction_voltage(coordinates, limited)?;
        }
        Ok(())
    }

    fn trial_convergence(
        &self,
        _prepared: &Self::Prepared,
        input: ConvergenceInput<'_>,
    ) -> Result<Convergence> {
        // The cathode row contains only the negative intrinsic junction
        // current even when the anode has a separate series resistor.
        let old_voltage = self.junction_voltage(input.previous.coordinates)?;
        let new_voltage = self.junction_voltage(input.candidate.coordinates)?;
        let old_current = *input
            .previous
            .residual
            .get(1)
            .ok_or(Error::Shape("diode convergence residual"))?;
        let new_current = *input
            .candidate
            .residual
            .get(1)
            .ok_or(Error::Shape("diode convergence residual"))?;
        let derivative = *input
            .previous
            .jacobian
            .get(self.static_junction.slots[2])
            .ok_or(Error::Shape("diode convergence Jacobian"))?;
        let predicted = derivative.mul_add(new_voltage - old_voltage, old_current);
        input.compare_residual(1, predicted, new_current)
    }

    fn evaluate_noise(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        frequency: f64,
        sink: &mut dyn Sink,
    ) -> Result<()> {
        let voltage = self.junction_voltage(coordinates)?;
        let evaluation = prepared.evaluate(voltage).map_err(domain)?;
        let densities = prepared
            .noise_density(evaluation.current, frequency)
            .map_err(domain)?;
        let intrinsic = self.junction_anode();
        noise_branch(sink, "shot", intrinsic, 1, densities.shot)?;
        noise_branch(sink, "flicker", intrinsic, 1, densities.flicker)?;
        if self.series {
            noise_branch(sink, "series", 0, intrinsic, densities.series_thermal)?;
        }
        Ok(())
    }
}

/// Conservative LTspice semiconductor diode artifact.
pub mod ltspice;
