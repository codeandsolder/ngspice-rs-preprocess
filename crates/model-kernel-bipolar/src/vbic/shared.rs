//! Prepared native VBIC producer for the shared physical-model ABI.

use super::{
    binding,
    device::{self, Structure},
};
use crate::Temperature;
use model_kernel_api::{
    ABI_VERSION, Artifact, Capability, Descriptor, Error, Kernel, Parameter, Point, Result,
    noise::Sink,
    residual::{AbsoluteTolerance, Output},
};
use sha2::{Digest, Sha256};
use std::sync::Arc;

#[derive(Debug)]
pub struct VbicKernel {
    model: binding::Model,
    structure: Arc<Structure>,
    temperature_override: bool,
}

fn domain(error: impl std::fmt::Display) -> Error {
    Error::Domain(error.to_string())
}

/// Create one stable physical artifact for the resolved nominal model.
/// # Errors
/// Invalid parameters or descriptor.
pub fn artifact(
    model: &binding::Model,
    ambient: Temperature,
    reference: binding::Instance,
) -> Result<Arc<Artifact<VbicKernel>>> {
    let prepared = device::Prepared::new(
        model,
        reference,
        model_kernel_api::TemperatureContext::uniform(ambient.kelvin()),
    )?;
    let structure = prepared.structure();
    let mut parameters = vec![
        ("area", reference.area()),
        ("multiplicity", reference.multiplicity()),
        ("dt_kelvin", reference.delta_kelvin()),
    ];
    if let Some(t) = reference.temperature_celsius() {
        parameters.push(("temp_celsius", t));
    }
    let mut hash = Sha256::new();
    hash.update(b"model-kernel-bipolar/vbic/shared-abi\0");
    hash.update(ABI_VERSION.to_le_bytes());
    hash.update(model.digest());
    hash.update([u8::from(reference.temperature_celsius().is_some())]);
    for (_, value) in &parameters {
        hash.update(value.to_bits().to_le_bytes());
    }
    let mut fingerprint = [0; 16];
    fingerprint.copy_from_slice(&hash.finalize()[..16]);
    let equations = structure.equations()?;
    let residual = structure.residual.clone();
    Artifact::new(
        Descriptor {
            family: "vbic".into(),
            fingerprint,
            abi: ABI_VERSION,
            taylor: model_kernel_api::taylor::TaylorCapability::Unavailable,
            equations,
            residual,
            parameters: parameters
                .into_iter()
                .map(|(name, default)| Parameter {
                    name: name.into(),
                    default,
                    changes_topology: false,
                })
                .collect(),
            charge: Capability::Computed,
            noise: Capability::Computed,
            trial: model_kernel_api::trial::TrialCapabilities::ENGINE,
        },
        VbicKernel {
            model: *model,
            structure,
            temperature_override: reference.temperature_celsius().is_some(),
        },
    )
}

impl Kernel for VbicKernel {
    type Prepared = device::Prepared;
    fn prepare(
        &self,
        values: &[f64],
        temperature: model_kernel_api::TemperatureContext,
    ) -> Result<Self::Prepared> {
        let (area, m, delta, temp) = match (self.temperature_override, values) {
            (false, [a, m, d]) => (*a, *m, *d, None),
            (true, [a, m, d, t]) => (*a, *m, *d, Some(*t)),
            _ => return Err(Error::Shape("VBIC parameters")),
        };
        let instance = binding::Instance::new(area, m, temp, delta).map_err(domain)?;
        device::Prepared::with_structure(
            &self.model,
            instance,
            temperature,
            Arc::clone(&self.structure),
        )
    }
    fn evaluate(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<()> {
        prepared.evaluate(coordinates, out)?;
        Ok(())
    }
    fn evaluate_noise(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        frequency: f64,
        sink: &mut dyn Sink,
    ) -> Result<()> {
        // Fixed-size stack storage for all possible electrical, phase and thermal rows.
        let n = self.structure.layout.count();
        let mut current = [0.; 14];
        let mut charge = [0.; 14];
        let mut conductance = [0.; 196];
        let mut capacitance = [0.; 196];
        let mut residual = [0.; device::MAX_RESIDUAL_TERMS];
        let mut tolerances = [AbsoluteTolerance::KCL; 14];
        let mut point = Point {
            current: &mut current[..n],
            charge: &mut charge[..n],
            conductance: &mut conductance[..self.structure.residual.conductance().slots()],
            capacitance: &mut capacitance[..self.structure.residual.capacitance().slots()],
            residual: Output {
                values: &mut residual[..self.structure.residual.terms().len()],
                tolerances: &mut tolerances[..n],
            },
        };
        let op = prepared.evaluate(coordinates, &mut point)?;
        let spectrum = prepared.noise(op, frequency).map_err(domain)?;
        device::inject_noise(self.structure.layout, spectrum, sink)
    }
}
