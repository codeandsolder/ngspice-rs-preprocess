//! Conservative two-terminal producer for the prepared-model ABI.
//!
//! The physical law is shared with direct typed evaluation. No circuit
//! coordinates, accepted/trial history or integration coefficients are stored.

use std::sync::Arc;

use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Error, Kernel,
    Point, Result,
    noise::Sink,
    residual::{Incidence, Layout},
    trial::{TrialCapabilities, TrialPolicy, TrialReference},
};

use super::{branch, domain, noise_branch, parameter};
use crate::fowler_nordheim::{Instance, Model, PreparedInstance};

/// Physical family identity after occurrence-specific source dispatch.
pub const FAMILY: &str = "ltspice_fowler_nordheim";

/// Immutable model and four numeric occurrence slots. L and W are the
/// resolved dimensions (zero is distinct from an absent source override).
#[derive(Debug)]
pub struct FowlerNordheimKernel {
    model: Model,
}

/// Create the two-terminal artifact for one resolved model.
///
/// Slot order is L, W, M, N. The caller supplies the semantic model
/// fingerprint and may prepare multiple instances with different slot values.
/// The model defaults are exposed in the descriptor; the source binder
/// applies instance overrides before preparation.
///
/// # Errors
/// Invalid model coefficients or artifact fingerprint.
pub fn artifact(
    model: Model,
    fingerprint: [u8; 16],
) -> Result<Arc<Artifact<FowlerNordheimKernel>>> {
    // Validate the model itself, not a hypothetical default occurrence.
    // The actual instance may override either dimension or multiplicity.
    model.validate().map_err(domain)?;
    let equations: Vec<_> = ["anode", "cathode"]
        .into_iter()
        .map(|name| Equation {
            name: name.into(),
            kind: EquationKind::Electrical,
            binding: Binding::Terminal,
        })
        .collect();
    let residual = Layout::dense(&equations, vec![Incidence::branch(0, 1)], false)?;
    Artifact::new(
        Descriptor {
            family: FAMILY.into(),
            fingerprint,
            abi: ABI_VERSION,
            taylor: model_kernel_api::taylor::TaylorCapability::Unavailable,
            residual,
            equations,
            parameters: [
                ("l", model.length),
                ("w", model.width),
                ("m", 1.),
                ("n", 1.),
            ]
            .into_iter()
            .map(|(name, default)| parameter(name, default))
            .collect(),
            charge: Capability::Computed,
            noise: Capability::Computed,
            trial: TrialCapabilities {
                initialization: TrialPolicy::Kernel,
                limiting: TrialPolicy::Kernel,
                convergence: TrialPolicy::Engine,
            },
        },
        FowlerNordheimKernel { model },
    )
}

fn voltage(coordinates: &[f64]) -> Result<f64> {
    let [anode, cathode] = coordinates else {
        return Err(Error::Shape("F-N diode coordinates"));
    };
    Ok(anode - cathode)
}

fn set_trial_voltage(coordinates: &mut [f64], voltage: f64) -> Result<()> {
    let [anode, cathode] = coordinates else {
        return Err(Error::Shape("F-N diode coordinates"));
    };
    let trial = *cathode + voltage;
    if trial.is_finite() && (trial - *cathode).to_bits() == voltage.to_bits() {
        *anode = trial;
    } else {
        // Only the voltage difference enters this two-terminal law.
        *anode = voltage;
        *cathode = 0.;
    }
    Ok(())
}

impl Kernel for FowlerNordheimKernel {
    type Prepared = PreparedInstance;

    fn prepare(
        &self,
        values: &[f64],
        _temperature: model_kernel_api::TemperatureContext,
    ) -> Result<Self::Prepared> {
        let [length, width, multiplier, series] = values else {
            return Err(Error::Shape("F-N diode parameter count"));
        };
        self.model
            .bind(Instance {
                length: Some(*length),
                width: Some(*width),
                multiplier: *multiplier,
                series: *series,
            })
            .map_err(domain)
    }

    fn evaluate(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<()> {
        let value = prepared.evaluate(voltage(coordinates)?).map_err(domain)?;
        if out.current.len() != 2
            || out.charge.len() != 2
            || out.conductance.len() != 4
            || out.capacitance.len() != 4
        {
            return Err(Error::Shape("F-N diode point"));
        }
        // Every element is overwritten so raw Kernel calls and Artifact
        // calls have the same behavior on reused workspaces.
        out.residual.electrical();
        out.residual.set(0, value.current)?;
        out.current.fill(0.);
        out.charge.fill(0.);
        out.conductance.fill(0.);
        out.capacitance.fill(0.);
        branch(
            out.current,
            out.conductance,
            0,
            1,
            value.current,
            value.conductance,
        );
        branch(
            out.charge,
            out.capacitance,
            0,
            1,
            value.charge,
            value.capacitance,
        );
        Ok(())
    }

    fn initialize_trial(&self, prepared: &Self::Prepared, coordinates: &mut [f64]) -> Result<()> {
        let raw = voltage(coordinates)?;
        let trial = prepared.initial_trial_voltage(raw);
        if trial.to_bits() != raw.to_bits() {
            set_trial_voltage(coordinates, trial)?;
        }
        Ok(())
    }

    fn limit_trial(
        &self,
        prepared: &Self::Prepared,
        reference: TrialReference<'_>,
        coordinates: &mut [f64],
    ) -> Result<()> {
        let raw = voltage(coordinates)?;
        let previous = voltage(reference.coordinates())?;
        let trial = prepared.limit_trial_voltage(raw, previous);
        if trial.to_bits() != raw.to_bits() {
            set_trial_voltage(coordinates, trial)?;
        }
        Ok(())
    }

    fn evaluate_noise(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        _frequency: f64,
        sink: &mut dyn Sink,
    ) -> Result<()> {
        let value = prepared.evaluate(voltage(coordinates)?).map_err(domain)?;
        let density = prepared.shot_noise(value.current).map_err(domain)?;
        noise_branch(sink, "shot", 0, 1, density)
    }
}
