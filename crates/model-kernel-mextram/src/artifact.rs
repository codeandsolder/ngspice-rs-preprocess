//! Shared physical equation ABI: no simulator-specific node IDs or history.

use std::sync::Arc;

use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Error, Kernel,
    Parameter, Point, Result,
    derivative::SmallSlots,
    noise::Sink,
    residual::AbsoluteTolerance,
    taylor::{
        TaylorCapability,
        arithmetic::{Scalar, Series},
    },
    trial::{
        TrialCapabilities, TrialPolicy, TrialReference,
        limiting::{ExponentialLimit, limit_temperature, restrict_step},
    },
};

use crate::{Device, Layout, MAX_ROWS, Model, Node, Polarity, ThermalMode};

/// Source-independent occurrence topology and default parameters.
#[derive(Clone, Copy, Debug)]
pub struct Occurrence {
    pub substrate: bool,
    pub thermal: ThermalMode,
    pub multiplicity: f64,
    pub gmin: f64,
    pub temperature: OperatingTemperature,
}

impl Default for Occurrence {
    fn default() -> Self {
        Self {
            substrate: false,
            thermal: ThermalMode::Isothermal,
            multiplicity: 1.,
            gmin: 1e-13,
            temperature: OperatingTemperature::Ambient,
        }
    }
}

/// Source-resolved operating ambient before the physical DTA correction.
#[derive(Clone, Copy, Debug, Default)]
pub enum OperatingTemperature {
    #[default]
    Ambient,
    AbsoluteKelvin(f64),
    RelativeKelvin(f64),
}

impl OperatingTemperature {
    /// Resolve the ambient according to the immutable occurrence policy.
    ///
    /// # Errors
    /// Nonpositive or nonfinite ambient or resolved temperature.
    pub fn resolve(
        self,
        mut temperature: model_kernel_api::TemperatureContext,
    ) -> Result<model_kernel_api::TemperatureContext> {
        let ambient = temperature.ambient_kelvin();
        temperature.ambient_rise = match self {
            Self::Ambient => temperature.ambient_rise,
            Self::AbsoluteKelvin(value) => value - temperature.reference_kelvin,
            Self::RelativeKelvin(offset) => temperature.ambient_rise + offset,
        };
        let local = temperature.ambient_kelvin();
        if !ambient.is_finite() || ambient <= 0. || !local.is_finite() || local <= 0. {
            return Err(Error::Domain("invalid 504.12.1 operating ambient".into()));
        }
        Ok(temperature)
    }
}

/// Compiled physical kernel, with a fixed topology and model.
#[derive(Debug)]
pub struct DeviceKernel {
    model: Model,
    occurrence: Occurrence,
    conductance: SmallSlots<MAX_ROWS>,
    capacitance: SmallSlots<MAX_ROWS>,
}

/// Construct a complete MEXTRAM 504.12.1 device artifact.
///
/// # Errors
/// Invalid physical model, topology or default parameters.
pub fn artifact(
    model: &Model,
    occurrence: Occurrence,
    fingerprint: [u8; 16],
) -> Result<Arc<Artifact<DeviceKernel>>> {
    let layout = Layout::new(model, occurrence.substrate, occurrence.thermal)?;
    let equations = (0..layout.count())
        .map(|index| {
            let node = layout
                .row(index)
                .ok_or(Error::Shape("504.12.1 layout row"))?;
            Ok(Equation {
                name: node.name().into(),
                kind: if node == Node::Thermal {
                    EquationKind::Thermal
                } else {
                    EquationKind::Electrical
                },
                binding: if index < layout.terminal_count() {
                    Binding::Terminal
                } else {
                    Binding::Hidden
                },
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let residual = layout.residual(&equations)?;
    let kernel = DeviceKernel {
        model: *model,
        occurrence,
        conductance: SmallSlots::bind(residual.conductance())?,
        capacitance: SmallSlots::bind(residual.capacitance())?,
    };
    kernel.prepare(
        &[occurrence.multiplicity, occurrence.gmin],
        model_kernel_api::TemperatureContext::uniform(model.temperature.tref + 273.15),
    )?;

    let parameters = [
        ("multiplicity", occurrence.multiplicity),
        ("gmin", occurrence.gmin),
    ]
    .into_iter()
    .map(|(name, default)| Parameter {
        name: name.into(),
        default,
        changes_topology: false,
    })
    .collect();
    Artifact::new(
        Descriptor {
            abi: ABI_VERSION,
            family: "mextram50412p1".into(),
            fingerprint,
            residual,
            equations,
            parameters,
            charge: Capability::Computed,
            noise: Capability::Computed,
            trial: TrialCapabilities {
                initialization: TrialPolicy::Kernel,
                limiting: TrialPolicy::Kernel,
                ..TrialCapabilities::ENGINE
            },
            taylor: TaylorCapability::Unavailable,
        },
        kernel,
    )
}

fn check_shape(device: &Device, coordinates: &[f64]) -> Result<()> {
    if coordinates.len() != device.layout().count()
        || !coordinates.iter().all(|value| value.is_finite())
    {
        Err(Error::Shape("504.12.1 trial coordinates"))
    } else {
        Ok(())
    }
}

fn linearize(
    kernel: &DeviceKernel,
    device: &Device,
    coordinates: &[f64],
    out: &mut Point<'_>,
) -> Result<()> {
    check_shape(device, coordinates)?;
    let width = coordinates.len();
    if out.current.len() != width
        || out.charge.len() != width
        || out.conductance.len() != kernel.conductance.slots()
        || out.capacitance.len() != kernel.capacitance.slots()
    {
        return Err(Error::Shape("504.12.1 point"));
    }
    let point = device.evaluate(coordinates)?;
    out.residual.electrical();
    if let Some(row) = device.layout().node(Node::Thermal) {
        out.residual.tolerances[row] = AbsoluteTolerance::Physical { floor: 0. };
    }
    if out.residual.values.len() != point.static_terms().len() {
        return Err(Error::Shape("504.12.1 static components"));
    }
    out.residual.values.copy_from_slice(point.static_terms());
    out.current.copy_from_slice(point.current());
    out.charge.copy_from_slice(point.charge());
    let mut germ = [Series::constant(0.); MAX_ROWS];
    for column in 0..width {
        for (index, value) in coordinates.iter().enumerate() {
            germ[index] =
                Series::from_coefficients([*value, f64::from(u8::from(index == column))])?;
        }
        let tangent = device.evaluate(&germ[..width])?;
        for row in 0..width {
            for (pattern, values, derivative) in [
                (
                    &kernel.conductance,
                    &mut *out.conductance,
                    tangent.current()[row].coefficient(1),
                ),
                (
                    &kernel.capacitance,
                    &mut *out.capacitance,
                    tangent.charge()[row].coefficient(1),
                ),
            ] {
                if let Some(slot) = pattern.slot(row, column) {
                    values[slot] = derivative;
                } else if derivative != 0. {
                    return Err(Error::Schema("undeclared MEXTRAM derivative"));
                }
            }
        }
    }
    Ok(())
}

use Node::{B, B1, B2, C1, C2, C3, C4, E1, S};

fn limit(device: &Device, previous: &[f64], coordinates: &mut [f64]) -> Result<()> {
    check_shape(device, previous)?;
    check_shape(device, coordinates)?;
    let layout = device.layout();
    let prepared = device.prepared();
    let thermal = layout.node(Node::Thermal);
    let temperature = if let Some(row) = thermal {
        let old = previous[row];
        let origin = device.reference_kelvin();
        let old_absolute = origin + old;
        if old_absolute <= 0. {
            return Err(Error::Domain("invalid 504.12.1 thermal reference".into()));
        }
        let proposed = limit_temperature(coordinates[row], old, 10.);
        coordinates[row] = proposed.max(old.mul_add(0.5, -origin * 0.5));
        // Use the colder state to limit forward exponential slopes.
        origin + old.min(coordinates[row])
    } else {
        prepared.ambient()
    };
    let scaled = prepared.at_temperature(temperature)?;
    let sign = if prepared.model().polarity == Polarity::Npn {
        1.
    } else {
        -1.
    };
    let transport = scaled.transport;
    let logarithm = transport
        .is
        .max(transport.ibf)
        .max(transport.ibr)
        .max(scaled.substrate.iss)
        .max(scaled.substrate.icss)
        .max(f64::MIN_POSITIVE)
        .ln();
    let mut fraction = 1.;
    let inverse_scale = scaled.vt.recip()
        / prepared
            .model()
            .base
            .mlf
            .min(prepared.model().charge.mtau)
            .min(1.);
    let exponential = ExponentialLimit::new(logarithm, inverse_scale);
    let spreading =
        ExponentialLimit::new((scaled.vt / scaled.resistance.rbv).ln(), scaled.vt.recip());
    for (positive, negative, limiter) in [
        (B2, E1, exponential),
        (B1, E1, exponential),
        (B2, C1, exponential),
        (B2, C2, exponential),
        (B1, C4, exponential),
        (B, C3, exponential),
        (S, C1, exponential),
        (S, C4, exponential),
        (S, C3, exponential),
        (B1, B2, spreading),
    ] {
        if let (Some(p), Some(n), Some(limiter)) =
            (layout.node(positive), layout.node(negative), limiter)
        {
            let old = sign * (previous[p] - previous[n]);
            let raw = sign * (coordinates[p] - coordinates[n]);
            fraction = restrict_step(fraction, raw, old, limiter.limit(raw, old));
        }
    }
    // Preserve all shared voltage differences by restricting one common
    // electrical step. The thermal row is independent of this step.
    if fraction < 1. {
        for (index, value) in coordinates.iter_mut().enumerate() {
            if Some(index) != thermal {
                *value = value.mul_add(fraction, previous[index] * (1. - fraction));
            }
        }
    }
    Ok(())
}

impl Kernel for DeviceKernel {
    type Prepared = Device;

    fn prepare(
        &self,
        values: &[f64],
        temperature: model_kernel_api::TemperatureContext,
    ) -> Result<Device> {
        let &[multiplicity, gmin] = values else {
            return Err(Error::Shape("504.12.1 occurrence parameters"));
        };
        Device::new(
            &self.model,
            self.occurrence.temperature.resolve(temperature)?,
            multiplicity,
            self.occurrence.substrate,
            self.occurrence.thermal,
            gmin,
        )
    }

    fn evaluate(&self, device: &Device, coordinates: &[f64], out: &mut Point<'_>) -> Result<()> {
        linearize(self, device, coordinates, out)
    }

    fn initialize_trial(&self, device: &Device, coordinates: &mut [f64]) -> Result<()> {
        check_shape(device, coordinates)?;
        if let Some(row) = device.layout().node(Node::Thermal) {
            coordinates[row] = device.ambient_rise();
        }
        Ok(())
    }

    fn limit_trial(
        &self,
        device: &Device,
        reference: TrialReference<'_>,
        coordinates: &mut [f64],
    ) -> Result<()> {
        limit(device, reference.coordinates(), coordinates)
    }

    fn evaluate_noise(
        &self,
        device: &Device,
        coordinates: &[f64],
        frequency: f64,
        sink: &mut dyn Sink,
    ) -> Result<()> {
        device.noise(coordinates, frequency, sink)
    }
}
