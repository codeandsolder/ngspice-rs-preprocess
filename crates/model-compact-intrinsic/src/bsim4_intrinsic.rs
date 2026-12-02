//! One native intrinsic evaluation: electrostatics, transport and saturation
//! are evaluated once, then shared by all downstream constitutive laws.

use crate::{
    Bsim4Bias, Bsim4ChargePoint, Bsim4CurrentPoint, Bsim4DependentLaw, Bsim4GateCurrentPoint,
    Bsim4GidlPoint, Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4NativeChannel,
    Bsim4PhysicalOxide, ModelError, PreparedBsim4Noise, PreparedBsim4Overlap,
    PreparedBsim4Saturation, bsim4_charge::ChargeLaw, bsim4_current::CurrentLaw,
    bsim4_gate_current::GateLaw, bsim4_gidl::Edges,
};
use model_kernel_api::taylor::{GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

/// Currents entering the original gate, drain, source and bulk terminals,
/// in polarity-normalized coordinates. Finger count is included, not M.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4TerminalCurrents<S> {
    pub gate: S,
    pub drain: S,
    pub source: S,
    pub bulk: S,
}

/// Combined intrinsic conduction and storage, before junctions, overlap,
/// series elements, topology-dependent NQS and multiplicity. Intermediates
/// retain the native noise and small-signal quantities.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4IntrinsicPoint<S> {
    pub channel: Bsim4CurrentPoint<S>,
    pub gate_tunneling: Bsim4GateCurrentPoint<S>,
    pub edge_leakage: Bsim4GidlPoint<S>,
    pub currents: Bsim4TerminalCurrents<S>,
    pub charges: Bsim4ChargePoint<S>,
}

/// Prepared intrinsic device with a single shared bias/transport/saturation
/// path. The overlap law remains separate because its gate-side node may
/// differ from the intrinsic gate in RGATEMOD=3.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedBsim4Intrinsic {
    saturation: PreparedBsim4Saturation,
    current: CurrentLaw,
    gate: GateLaw,
    leakage: Edges,
    charge: ChargeLaw,
    overlap: PreparedBsim4Overlap,
    noise: PreparedBsim4Noise,
}

impl Bsim4ModelDefaults {
    /// Prepare all exact native intrinsic occurrences in native model
    /// traversal order, resolving the shared physical oxide only once.
    /// # Errors
    /// Mixed/empty groups, invalid coefficients or nonrepresentable preparation.
    pub fn prepare_native_intrinsic(
        &self,
        occurrences: &[Bsim4InstanceDefaults<'_>],
        temperature_k: f64,
    ) -> Result<Vec<PreparedBsim4Intrinsic>> {
        let group = self.prepare_native_model(occurrences, temperature_k)?;
        group
            .channels
            .iter()
            .map(|native| PreparedBsim4Intrinsic::new(self, native, group.physical_oxide))
            .collect()
    }
}

impl PreparedBsim4Intrinsic {
    pub(crate) fn new(
        model: &Bsim4ModelDefaults,
        native: &Bsim4NativeChannel,
        oxide: Bsim4PhysicalOxide,
    ) -> Result<Self> {
        Ok(Self {
            saturation: PreparedBsim4Saturation::new(model, native)?,
            current: CurrentLaw::new(model, native, oxide)?,
            gate: GateLaw::new(model, native)?,
            leakage: Edges::new(model, native)?,
            charge: ChargeLaw::new(model, native, oxide)?,
            overlap: PreparedBsim4Overlap::new(model, &native.size)?,
            noise: PreparedBsim4Noise::new(model, native)?,
        })
    }

    /// Frequency-independent model noise preparation.
    #[must_use = "noise preparation is required for spectral evaluation"]
    pub const fn noise(&self) -> &PreparedBsim4Noise {
        &self.noise
    }

    /// Independent overlap storage law for the original gate or midgate.
    #[must_use = "overlap storage requires separate topology-aware assembly"]
    pub const fn overlap(&self) -> &PreparedBsim4Overlap {
        &self.overlap
    }

    /// Evaluate the complete intrinsic germ exactly once per stage. Voltages
    /// and currents use original-source-referenced, polarity-normalized
    /// coordinates. The consuming topology applies polarity and multiplicity.
    /// # Errors
    /// Invalid or nonrepresentable constitutive germ.
    pub fn evaluate<S: Scalar>(
        &self,
        bias: Bsim4Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4IntrinsicPoint<S>> {
        let saturation = self.saturation.evaluate(bias, guards)?;
        let channel = self.current.evaluate(saturation, guards)?;
        let gate_tunneling = self.gate.evaluate_law(bias, saturation, guards)?;
        let edge_leakage = self
            .leakage
            .evaluate_law(bias, saturation.transport.bias, guards)?;
        let charges = self.charge.evaluate(bias, saturation.transport, guards)?;
        let currents =
            Bsim4TerminalCurrents::assemble(&channel, &gate_tunneling, &edge_leakage, true)?;
        Ok(Bsim4IntrinsicPoint {
            channel,
            gate_tunneling,
            edge_leakage,
            currents,
            charges,
        })
    }
}

impl<S: Scalar> Bsim4TerminalCurrents<S> {
    pub(crate) fn assemble(
        channel: &Bsim4CurrentPoint<S>,
        gate: &Bsim4GateCurrentPoint<S>,
        edge: &Bsim4GidlPoint<S>,
        include_channel: bool,
    ) -> Result<Self> {
        let gate_drain = gate.gate_to_drain_channel_a + gate.gate_to_drain_edge_a;
        let gate_source = gate.gate_to_source_channel_a + gate.gate_to_source_edge_a;
        let gate_bulk = gate.gate_to_bulk_accumulation_a + gate.gate_to_bulk_inversion_a;
        let zero = S::constant(0.);
        let (drain_channel, drain_impact, source_impact) =
            if channel.saturation.transport.bias.reverse {
                (-channel.drain_current_a, zero, channel.substrate_current_a)
            } else {
                (channel.drain_current_a, channel.substrate_current_a, zero)
            };
        let drain_channel = if include_channel { drain_channel } else { zero };
        // Accumulate each terminal from the incident physical branches, not
        // a residual of large currents that might lose small leakage terms.
        let drain_bulk = drain_impact + edge.drain_to_bulk_a;
        let source_bulk = source_impact + edge.source_to_bulk_a;
        let result = Self {
            gate: gate_drain + gate_source + gate_bulk,
            drain: drain_channel + drain_bulk - gate_drain,
            source: -drain_channel + source_bulk - gate_source,
            bulk: -(drain_bulk + source_bulk + gate_bulk),
        };
        if ![result.gate, result.drain, result.source, result.bulk]
            .into_iter()
            .all(Scalar::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "intrinsic terminal current germ",
            ));
        }
        Ok(result)
    }
}
