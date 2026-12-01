//! Assemble qualified native BSIM4 physical components without assigning
//! solver rows. Model-wide EOT resolution is shared across occurrences;
//! intrinsic, overlap and junction terminals retain independent identities.

use crate::{
    Bsim4Bias, Bsim4ChargePoint, Bsim4InstanceDefaults, Bsim4IntrinsicPoint, Bsim4ModelDefaults,
    Bsim4OverlapPoint, Bsim4Revision, Bsim4TerminalCurrents, ModelError, MosJunctionPoint,
    MosPolarity, PreparedBsim4Intrinsic, PreparedBsim4NativeJunctions,
};
use model_kernel_api::taylor::{GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

// Intrinsic family sites occupy 0..=75; leave a separate, fixed namespace
// for the fourteen sites of each junction.
const DRAIN_JUNCTION_SITE: u16 = 128;
const SOURCE_JUNCTION_SITE: u16 = DRAIN_JUNCTION_SITE + 14;

/// Polarity-normalized physical voltages for all constituent laws.
/// Intrinsic and overlap voltages are relative to the original source
/// prime. The two junction voltages use their local bulk contacts, so
/// gate/body resistance topology need not alias these coordinates.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4NativeBias<S> {
    pub intrinsic: Bsim4Bias<S>,
    pub overlap: Bsim4Bias<S>,
    /// Bulk-to-drain and bulk-to-source voltages.
    pub junction: [S; 2],
}

impl<S: Scalar> Bsim4NativeBias<S> {
    /// Bind the ordinary topology without separate gate/body contacts.
    #[must_use = "the returned voltages select the physical component coordinates"]
    pub fn collapsed(bias: Bsim4Bias<S>) -> Self {
        Self {
            intrinsic: bias,
            overlap: bias,
            junction: [bias.bulk - bias.drain, bias.bulk],
        }
    }
}

/// Physical current and storage observations, in normalized coordinates,
/// retaining individual branch identities before parallel multiplicity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4NativeComponents<S> {
    pub intrinsic: Bsim4IntrinsicPoint<S>,
    pub overlap: Bsim4OverlapPoint<S>,
    /// Drain and source junction current/charge enter their bulk contact.
    pub junctions: [MosJunctionPoint<S>; 2],
}

/// Quasi-static intrinsic-terminal current and charge, after overlap and
/// junction assembly but before physical series branches and multiplicity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4QuasistaticTerminals<S> {
    pub currents: Bsim4TerminalCurrents<S>,
    pub charges: Bsim4ChargePoint<S>,
}

/// Immutable occurrence metadata for circuit topology and startup binding.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4NativeOccurrenceMetadata {
    pub revision: Bsim4Revision,
    pub polarity: MosPolarity,
    pub multiplier: f64,
    pub temperature_k: f64,
    pub threshold_v: f64,
    pub initial_voltages: [Option<f64>; 3],
    pub off: bool,
    pub gate_resistance: bool,
    pub body_resistance: bool,
    pub transient_nqs: bool,
    pub ac_nqs: bool,
    pub bias_dependent_series: bool,
}

/// Prepared exact native BSIM4 physical occurrence, independent of solver
/// matrix numbering, integration method and accepted history.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedBsim4NativeOccurrence {
    intrinsic: PreparedBsim4Intrinsic,
    junctions: PreparedBsim4NativeJunctions,
    metadata: Bsim4NativeOccurrenceMetadata,
}

impl Bsim4ModelDefaults {
    /// Prepare a model's complete physical components in native occurrence
    /// traversal order. The shared model-wide oxide is resolved once.
    ///
    /// # Errors
    /// Invalid/mixed occurrence group, unsupported material or physical
    /// coefficient, or nonrepresentable junction or channel preparation.
    pub fn prepare_native_occurrences(
        &self,
        occurrences: &[Bsim4InstanceDefaults<'_>],
        temperature_k: f64,
    ) -> Result<Vec<PreparedBsim4NativeOccurrence>> {
        let group = self.prepare_native_model(occurrences, temperature_k)?;
        occurrences
            .iter()
            .zip(&group.channels)
            .map(|(instance, native)| {
                let metadata = Bsim4NativeOccurrenceMetadata {
                    revision: self.revision(),
                    polarity: self.polarity(),
                    multiplier: instance.required("m")?,
                    temperature_k,
                    threshold_v: native.local.threshold_v,
                    initial_voltages: instance.initial_conditions(),
                    off: instance.required("off")? != 0.,
                    gate_resistance: instance.required("rgatemod")? != 0.,
                    body_resistance: instance.required("rbodymod")? != 0.,
                    transient_nqs: instance.required("trnqsmod")? != 0.,
                    ac_nqs: instance.required("acnqsmod")? != 0.,
                    bias_dependent_series: self.required("rdsmod")? != 0.,
                };
                let intrinsic = PreparedBsim4Intrinsic::new(self, native, group.physical_oxide)?;
                let junctions = instance.prepare_native_junctions_at_width(
                    native
                        .size
                        .transport
                        .binned
                        .size
                        .junction_width_per_finger_m,
                    temperature_k,
                )?;
                Ok(PreparedBsim4NativeOccurrence {
                    intrinsic,
                    junctions,
                    metadata,
                })
            })
            .collect()
    }
}

impl PreparedBsim4NativeOccurrence {
    /// Native startup, polarity, topology selectors and temperature.
    #[must_use = "the metadata determines circuit-side physical binding"]
    pub const fn metadata(&self) -> Bsim4NativeOccurrenceMetadata {
        self.metadata
    }

    /// Intrinsic law and its frequency-dependent noise preparation.
    #[must_use = "the intrinsic law retains the qualified channel and noise coefficients"]
    pub const fn intrinsic(&self) -> &PreparedBsim4Intrinsic {
        &self.intrinsic
    }

    /// Prepared diffusion geometry, sheet resistance and junctions.
    #[must_use = "the diffusion geometry determines physical terminal assembly"]
    pub const fn junctions(&self) -> &PreparedBsim4NativeJunctions {
        &self.junctions
    }

    /// Evaluate each physical law at its own coordinates, recording the
    /// actual constitutive guards. No topology-dependent stamping is done.
    ///
    /// # Errors
    /// Nonrepresentable physical current, storage or voltage germ.
    pub fn evaluate<S: Scalar>(
        &self,
        bias: Bsim4NativeBias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4NativeComponents<S>> {
        Ok(Bsim4NativeComponents {
            intrinsic: self.intrinsic.evaluate(bias.intrinsic, guards)?,
            overlap: self.intrinsic.overlap().evaluate(bias.overlap)?,
            junctions: [
                self.junctions.junctions[0].evaluate_law(
                    bias.junction[0],
                    DRAIN_JUNCTION_SITE,
                    guards,
                )?,
                self.junctions.junctions[1].evaluate_law(
                    bias.junction[1],
                    SOURCE_JUNCTION_SITE,
                    guards,
                )?,
            ],
        })
    }

    /// Assemble the original four intrinsic terminals with ordinary gate
    /// and bulk connectivity and quasi-static charge. Distinct body/gate
    /// networks and NQS must be assembled by their respective topology laws.
    /// Series elements remain outside the intrinsic terminals.
    ///
    /// # Errors
    /// Unsupported collapsed topology, invalid gmin, or nonfinite output.
    pub fn quasistatic_terminals<S: Scalar>(
        &self,
        bias: Bsim4Bias<S>,
        gmin: f64,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4QuasistaticTerminals<S>> {
        let topology = self.metadata;
        if topology.gate_resistance
            || topology.body_resistance
            || topology.transient_nqs
            || topology.ac_nqs
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 collapsed quasi-static topology",
            ));
        }
        if !gmin.is_finite() || gmin < 0. {
            return Err(ModelError::InvalidPhysicalParameter("BSIM4 gmin"));
        }
        let components = self.evaluate(Bsim4NativeBias::collapsed(bias), guards)?;
        let [drain, source] = components.junctions;
        let intrinsic = components.intrinsic;
        let overlap = components.overlap;
        // gmin is a physical circuit regularization term, separate from the
        // physical junction law and its noise. Currents enter local bulk.
        let ibd = (bias.bulk - bias.drain).scale(gmin) + drain.current_a;
        let ibs = bias.bulk.scale(gmin) + source.current_a;
        let result = Bsim4QuasistaticTerminals {
            currents: Bsim4TerminalCurrents {
                gate: intrinsic.currents.gate,
                drain: intrinsic.currents.drain - ibd,
                source: intrinsic.currents.source - ibs,
                bulk: intrinsic.currents.bulk + ibd + ibs,
            },
            charges: Bsim4ChargePoint {
                gate: intrinsic.charges.gate
                    + overlap.drain.charge_c
                    + overlap.source.charge_c
                    + overlap.bulk.charge_c,
                drain: intrinsic.charges.drain - overlap.drain.charge_c - drain.charge_c,
                source: intrinsic.charges.source - overlap.source.charge_c - source.charge_c,
                bulk: intrinsic.charges.bulk - overlap.bulk.charge_c
                    + drain.charge_c
                    + source.charge_c,
            },
        };
        let i = result.currents;
        let q = result.charges;
        if ![
            i.gate, i.drain, i.source, i.bulk, q.gate, q.drain, q.source, q.bulk,
        ]
        .into_iter()
        .all(Scalar::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("BSIM4 terminal germ"));
        }
        Ok(result)
    }
}
