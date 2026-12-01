//! Ordered HiSIM-HV candidates and the generalized-equation artifact boundary.
use super::{
    HISIM_HV_MAX_COORDINATES, HiSimHvDevicePoint, HiSimHvNode as Node, HiSimHvOptionalTerminal,
    HiSimHvTopology, PreparedHiSimHvDevice, PreparedHiSimHvInstance, PreparedHiSimHvModel,
    device::ThermalState, instance_real_at, prepare_hisim_hv_device, prepare_hisim_hv_instances,
    prepare_hisim_hv_topology, topology::local_slot,
};
use crate::{
    BoundParameters, ModelError, ModelVariant, ParameterScope, ParameterSpec, ParameterValue,
};
use model_kernel_api::residual::{AbsoluteTolerance, Incidence, Layout as ResidualLayout};
use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Error, Kernel,
    Parameter, Point, Result, TemperatureContext, noise,
};
use std::sync::Arc;

fn domain(error: &ModelError) -> Error {
    Error::Domain(error.to_string())
}

/// One source occurrence in native traversal order. Geometry is already in SI.
#[derive(Clone, Debug)]
pub struct HiSimHvInstanceInput {
    pub parameters: BoundParameters,
    pub fifth: HiSimHvOptionalTerminal,
    pub sixth: HiSimHvOptionalTerminal,
}

#[derive(Debug)]
struct Slot {
    index: usize,
    spec: ParameterSpec,
    default: f64,
}

impl Slot {
    fn new(
        index: usize,
        spec: ParameterSpec,
        raw: &BoundParameters,
        resolved: &BoundParameters,
    ) -> Option<Self> {
        let value = raw
            .get_slot(spec.slot)
            .or_else(|| resolved.get_slot(spec.slot))?;
        let default = match value {
            ParameterValue::Real(v) => *v,
            ParameterValue::Integer(v) => f64::from(*v),
            ParameterValue::Flag(v) => f64::from(u8::from(*v)),
            _ => return None,
        };
        Some(Self {
            index,
            spec,
            default,
        })
    }

    fn parameter(&self) -> Parameter {
        Parameter {
            name: format!("i{}_{}", self.index, self.spec.name),
            default: self.default,
            // Geometry and selectors can be structural conditionally. Compare
            // actual resolved topology for every occurrence after preparation.
            changes_topology: false,
        }
    }

    fn apply(&self, value: f64, inputs: &mut [HiSimHvInstanceInput]) -> Result<()> {
        if self.default.to_bits() == value.to_bits() {
            return Ok(());
        }
        let value = match self.spec.kind {
            crate::ParameterType::Real => ParameterValue::Real(value),
            crate::ParameterType::Integer => {
                if value.fract() != 0. || value < f64::from(i32::MIN) || value > f64::from(i32::MAX)
                {
                    return Err(Error::Domain("HiSIM-HV integer parameter".into()));
                }
                #[expect(
                    clippy::cast_possible_truncation,
                    reason = "integrality and range checked above"
                )]
                let exact = value as i32;
                ParameterValue::Integer(exact)
            }
            crate::ParameterType::Flag => {
                if value.to_bits() == 0_f64.to_bits() {
                    ParameterValue::Flag(false)
                } else if value.to_bits() == 1_f64.to_bits() {
                    ParameterValue::Flag(true)
                } else {
                    return Err(Error::Domain("HiSIM-HV flag parameter".into()));
                }
            }
            _ => return Err(Error::Schema("HiSIM-HV nonnumeric slot")),
        };
        inputs[self.index]
            .parameters
            .assign(self.spec.name, value)
            .map_err(|error| domain(&error))
    }
}

fn setup(
    model: &PreparedHiSimHvModel,
    inputs: &[HiSimHvInstanceInput],
) -> Result<Vec<PreparedHiSimHvInstance>> {
    let parameters = inputs
        .iter()
        .map(|input| input.parameters.clone())
        .collect::<Vec<_>>();
    prepare_hisim_hv_instances(model, &parameters).map_err(|error| domain(&error))
}

fn topologies(
    model: &PreparedHiSimHvModel,
    inputs: &[HiSimHvInstanceInput],
    instances: &[PreparedHiSimHvInstance],
) -> Result<Vec<HiSimHvTopology>> {
    inputs
        .iter()
        .zip(instances)
        .map(|(input, instance)| {
            prepare_hisim_hv_topology(model, instance, input.fifth, input.sixth)
                .map_err(|error| domain(&error))
        })
        .collect()
}

/// Immutable shared model and its ordered occurrences.
///
/// A candidate carries all occurrences' numeric instance slots, preserving
/// native shared RD setup dependencies even when another occurrence changes.
#[derive(Debug)]
pub struct HiSimHvGroup {
    model: Arc<PreparedHiSimHvModel>,
    inputs: Vec<HiSimHvInstanceInput>,
    slots: Vec<Slot>,
    reference: Vec<PreparedHiSimHvInstance>,
    topologies: Vec<HiSimHvTopology>,
}

impl HiSimHvGroup {
    /// Bind one complete model group.
    /// # Errors
    /// Empty group or invalid model/instance inputs.
    pub fn new(
        model: Arc<PreparedHiSimHvModel>,
        inputs: Vec<HiSimHvInstanceInput>,
    ) -> Result<Arc<Self>> {
        if inputs.is_empty() {
            return Err(Error::Shape("empty HiSIM-HV model group"));
        }
        let reference = setup(&model, &inputs)?;
        let topologies = topologies(&model, &inputs, &reference)?;
        let mut slots = Vec::new();
        for (index, (input, resolved)) in inputs.iter().zip(&reference).enumerate() {
            let mut seen = std::collections::HashSet::new();
            for &spec in model.variant().parameters(ParameterScope::Instance) {
                if seen.insert(spec.slot)
                    && let Some(slot) =
                        Slot::new(index, spec, &input.parameters, resolved.parameters())
                {
                    slots.push(slot);
                }
            }
        }
        Ok(Arc::new(Self {
            model,
            inputs,
            slots,
            reference,
            topologies,
        }))
    }

    /// Candidate vector in descriptor order, with common solver gmin last.
    #[must_use = "defaults define the numeric candidate vector"]
    pub fn defaults(&self, gmin: f64) -> Vec<f64> {
        self.slots
            .iter()
            .map(|slot| slot.default)
            .chain([gmin])
            .collect()
    }

    fn candidate(&self, values: &[f64]) -> Result<Vec<PreparedHiSimHvInstance>> {
        if values.len() != self.slots.len() {
            return Err(Error::Shape("HiSIM-HV group slot count"));
        }
        let mut inputs = self.inputs.clone();
        for (slot, &value) in self.slots.iter().zip(values) {
            slot.apply(value, &mut inputs)?;
        }
        let instances = setup(&self.model, &inputs)?;
        if topologies(&self.model, &inputs, &instances)? != self.topologies {
            return Err(Error::Unsupported(
                "HiSIM-HV candidate changes group topology",
            ));
        }
        Ok(instances)
    }

    fn device(
        &self,
        index: usize,
        instance: PreparedHiSimHvInstance,
    ) -> Result<PreparedHiSimHvDevice> {
        let input = self
            .inputs
            .get(index)
            .ok_or(Error::Shape("HiSIM-HV group index"))?;
        prepare_hisim_hv_device(Arc::clone(&self.model), instance, input.fifth, input.sixth)
            .map_err(|error| domain(&error))
    }

    /// Create an artifact for one occurrence. Thermal coordinates are rises above the shared
    /// thermal reference, electrical coordinates are volts, and NQS states are coulombs.
    ///
    /// The caller's fingerprint identifies the model, ordered group and selected topology.
    /// # Errors
    /// Invalid index, gmin, identity, or physical preparation.
    pub fn artifact(
        self: &Arc<Self>,
        index: usize,
        gmin: f64,
        fingerprint: [u8; 16],
    ) -> Result<Arc<Artifact<HiSimHvKernel>>> {
        validate_gmin(gmin)?;
        let instance = self
            .reference
            .get(index)
            .ok_or(Error::Shape("HiSIM-HV group index"))?;
        let device = self.device(index, instance.clone())?;
        let topology = device.topology();
        let equations = device
            .nodes()
            .iter()
            .map(|&node| equation(node, topology))
            .collect::<Result<Vec<_>>>()?;
        let mut parameters = self.slots.iter().map(Slot::parameter).collect::<Vec<_>>();
        parameters.push(Parameter {
            name: "gmin".into(),
            default: gmin,
            changes_topology: false,
        });
        let forward = device.physical_incidence(false);
        let mut terms = forward.clone();
        let reverse = device
            .physical_incidence(true)
            .into_iter()
            .enumerate()
            .map(|(i, incidence)| {
                if forward.get(i) == Some(&incidence) {
                    MappedTerm {
                        incidence,
                        slot: i,
                        sign: 1.,
                    }
                } else if let Incidence::Branch { positive, negative } = incidence
                    && forward.get(i) == Some(&Incidence::branch(negative, positive))
                {
                    MappedTerm {
                        incidence,
                        slot: i,
                        sign: -1.,
                    }
                } else {
                    let slot = terms.len();
                    terms.push(incidence);
                    MappedTerm {
                        incidence,
                        slot,
                        sign: 1.,
                    }
                }
            })
            .collect::<Vec<_>>();
        let gmin_start = terms.len();
        for (body, terminal) in [
            (topology.drain_body, Node::External(0)),
            (topology.source_body, Node::External(2)),
        ] {
            let index = |node| {
                device
                    .nodes()
                    .iter()
                    .position(|&n| n == node)
                    .ok_or(Error::Schema("HiSIM-HV missing gmin node"))
            };
            if body != terminal {
                terms.push(Incidence::branch(index(body)?, index(terminal)?));
            }
        }
        let residual = ResidualLayout::new(&equations, terms)?;
        Artifact::new(
            Descriptor {
                family: match self.model.variant() {
                    ModelVariant::HiSimHv1 => "hisim_hv1".into(),
                    ModelVariant::HiSimHv2 => "hisim_hv2".into(),
                    _ => return Err(Error::Schema("HiSIM-HV model variant")),
                },
                fingerprint,
                abi: ABI_VERSION,
                residual,
                equations,
                parameters,
                charge: Capability::Computed,
                noise: Capability::Computed,
                trial: model_kernel_api::trial::TrialCapabilities::ENGINE,
                taylor: model_kernel_api::taylor::TaylorCapability::Unavailable,
            },
            HiSimHvKernel {
                group: Arc::clone(self),
                index,
                forward,
                reverse,
                gmin_start,
            },
        )
    }
}

fn equation(node: Node, t: HiSimHvTopology) -> Result<Equation> {
    let (name, kind, binding) = match node {
        Node::External(i) => {
            let name = match i {
                0 => "d",
                1 => "g",
                2 => "s",
                3 => "b",
                4 | 5 if t.substrate == Some(node) => "substrate",
                4 | 5 => "temperature",
                _ => return Err(Error::Schema("HiSIM-HV external node")),
            };
            let kind = if i >= 4 && t.substrate != Some(node) {
                EquationKind::Thermal
            } else {
                EquationKind::Electrical
            };
            (name, kind, Binding::Terminal)
        }
        Node::Ground => return Err(Error::Schema("HiSIM-HV independent ground row")),
        Node::DrainPrime => ("dp", EquationKind::Electrical, Binding::Hidden),
        Node::SourcePrime => ("sp", EquationKind::Electrical, Binding::Hidden),
        Node::GatePrime => ("gp", EquationKind::Electrical, Binding::Hidden),
        Node::BodyPrime => ("bp", EquationKind::Electrical, Binding::Hidden),
        Node::DrainBody => ("db", EquationKind::Electrical, Binding::Hidden),
        Node::SourceBody => ("sb", EquationKind::Electrical, Binding::Hidden),
        Node::Temperature => ("temperature", EquationKind::Thermal, Binding::Hidden),
        Node::InversionCharge => ("qi", EquationKind::Internal, Binding::Hidden),
        Node::BulkCharge => ("qb", EquationKind::Internal, Binding::Hidden),
    };
    Ok(Equation {
        name: name.into(),
        kind,
        binding,
    })
}

fn validate_gmin(gmin: f64) -> Result<()> {
    if !gmin.is_finite() || gmin < 0. {
        Err(Error::Domain("HiSIM-HV gmin".into()))
    } else {
        Ok(())
    }
}

#[derive(Debug)]
struct MappedTerm {
    incidence: Incidence,
    slot: usize,
    sign: f64,
}

/// Generalized-equation kernel for one selected HiSIM-HV occurrence.
#[derive(Debug)]
pub struct HiSimHvKernel {
    group: Arc<HiSimHvGroup>,
    index: usize,
    forward: Vec<Incidence>,
    reverse: Vec<MappedTerm>,
    gmin_start: usize,
}

/// Candidate-local physical and thermal preparation.
#[derive(Debug)]
pub struct HiSimHvPrepared {
    device: PreparedHiSimHvDevice,
    temperature: TemperatureContext,
    fixed: Option<ThermalState>,
    gmin: f64,
}

impl HiSimHvPrepared {
    fn index(&self, node: Node) -> Result<usize> {
        self.device
            .nodes()
            .iter()
            .position(|&n| n == node)
            .ok_or(Error::Schema("HiSIM-HV missing node"))
    }

    fn trial(&self, coordinates: &[f64], frequency: Option<f64>) -> Result<HiSimHvDevicePoint> {
        let mut local = [0.; HISIM_HV_MAX_COORDINATES];
        let n = self.device.nodes().len();
        if coordinates.len() != n {
            return Err(Error::Shape("HiSIM-HV coordinate count"));
        }
        local[..n].copy_from_slice(coordinates);
        if let Some(node) = self.device.topology().temperature {
            let i = self.index(node)?;
            local[i] -= self.temperature.ambient_rise;
        }
        self.device
            .evaluate_trial(
                &local[..n],
                self.temperature.ambient_kelvin(),
                frequency,
                self.fixed.as_ref(),
            )
            .map_err(|error| domain(&error))
    }

    fn stamp_gmin(&self, coordinates: &[f64], out: &mut Point<'_>, mut term: usize) -> Result<()> {
        let t = self.device.topology();
        let n = coordinates.len();
        for (body, terminal) in [
            (t.drain_body, Node::External(0)),
            (t.source_body, Node::External(2)),
        ] {
            if body == terminal {
                continue;
            }
            let i = self.index(body)?;
            let j = self.index(terminal)?;
            let current = self.gmin * (coordinates[i] - coordinates[j]);
            out.residual.set(term, current)?;
            term += 1;
            out.current[i] += current;
            out.current[j] -= current;
            out.conductance[i * n + i] += self.gmin;
            out.conductance[j * n + j] += self.gmin;
            out.conductance[i * n + j] -= self.gmin;
            out.conductance[j * n + i] -= self.gmin;
        }
        Ok(())
    }

    fn noise_pair(
        &self,
        sink: &mut dyn noise::Sink,
        name: &str,
        density: f64,
        first: Node,
        second: Node,
    ) -> Result<()> {
        if first == second || density == 0. {
            return Ok(());
        }
        let injections = [
            noise::Injection {
                row: self.index(first)?,
                re: 1.,
                im: 0.,
            },
            noise::Injection {
                row: self.index(second)?,
                re: -1.,
                im: 0.,
            },
        ];
        sink.push(noise::Source {
            name,
            density,
            injections: &injections,
        })
    }
}

impl Kernel for HiSimHvKernel {
    type Prepared = HiSimHvPrepared;

    fn prepare(&self, values: &[f64], temperature: TemperatureContext) -> Result<Self::Prepared> {
        let (&gmin, values) = values
            .split_last()
            .ok_or(Error::Shape("HiSIM-HV gmin slot"))?;
        validate_gmin(gmin)?;
        let instance = self
            .group
            .candidate(values)?
            .into_iter()
            .nth(self.index)
            .ok_or(Error::Shape("HiSIM-HV selected candidate"))?;
        // HV1 adds circuit gmin to each normalized junction before Mfactor;
        // HV2's native junction law has no corresponding gmin addition.
        let gmin = if instance.variant() == ModelVariant::HiSimHv1 {
            gmin * instance_real_at(
                &instance,
                local_slot(&instance, "m").map_err(|error| domain(&error))?,
            )
            .map_err(|error| domain(&error))?
        } else {
            0.
        };
        validate_gmin(gmin)?;
        let device = self.group.device(self.index, instance)?;
        let fixed = device
            .prepare_ambient(temperature.ambient_kelvin())
            .map_err(|error| domain(&error))?;
        Ok(HiSimHvPrepared {
            device,
            temperature,
            fixed,
            gmin,
        })
    }

    fn evaluate(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<()> {
        let point = prepared.trial(coordinates, None)?;
        let n = coordinates.len();
        for (i, row) in point.rows().iter().enumerate() {
            out.current[i] = row.residual.value;
            out.charge[i] = row.storage.value;
            out.conductance[i * n..(i + 1) * n].copy_from_slice(&row.residual.gradient[..n]);
            out.capacitance[i * n..(i + 1) * n].copy_from_slice(&row.storage.gradient[..n]);
        }
        out.residual.electrical();
        let topology = prepared.device.topology();
        for (row, &node) in prepared.device.nodes().iter().enumerate() {
            if node == Node::Temperature
                || matches!(node, Node::External(4 | 5)) && topology.substrate != Some(node)
            {
                out.residual.tolerances[row] = AbsoluteTolerance::Physical { floor: 0. };
            }
        }
        out.residual.values.fill(0.);
        let terms = point.contributions.terms();
        if point.reversed {
            if terms.len() != self.reverse.len() {
                return Err(Error::Schema("HiSIM-HV residual contribution count"));
            }
            for (mapping, &(actual, value)) in self.reverse.iter().zip(terms) {
                if mapping.incidence != actual {
                    return Err(Error::Schema("HiSIM-HV reverse contribution order"));
                }
                out.residual.set(mapping.slot, mapping.sign * value)?;
            }
        } else {
            if terms.len() != self.forward.len() {
                return Err(Error::Schema("HiSIM-HV residual contribution count"));
            }
            for (i, (&expected, &(actual, value))) in self.forward.iter().zip(terms).enumerate() {
                if expected != actual {
                    return Err(Error::Schema("HiSIM-HV forward contribution order"));
                }
                out.residual.set(i, value)?;
            }
        }
        prepared.stamp_gmin(coordinates, out, self.gmin_start)
    }

    fn evaluate_noise(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        frequency: f64,
        sink: &mut dyn noise::Sink,
    ) -> Result<()> {
        let point = prepared.trial(coordinates, Some(frequency))?;
        let t = prepared.device.topology();
        let channel = point
            .channel_noise
            .ok_or(Error::Schema("HiSIM-HV missing noise"))?;
        for (name, density, first, second) in [
            (
                "rd",
                point.series_noise_a2_per_hz[0],
                t.drain_prime,
                Node::External(0),
            ),
            (
                "rs",
                point.series_noise_a2_per_hz[1],
                t.source_prime,
                Node::External(2),
            ),
            ("id", channel.thermal, t.drain_prime, t.source_prime),
            ("flicker", channel.flicker, t.drain_prime, t.source_prime),
            ("ign", channel.induced_gate, t.drain_prime, t.source_prime),
        ] {
            prepared.noise_pair(sink, name, density, first, second)?;
        }
        Ok(())
    }
}
