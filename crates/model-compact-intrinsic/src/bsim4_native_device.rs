//! Assemble qualified native BSIM4 physical components without assigning
//! solver rows. Model-wide EOT resolution is shared across occurrences;
//! intrinsic, overlap and junction terminals retain independent identities.

use crate::{
    Bsim4Bias, Bsim4ChannelModifierResets, Bsim4ChargePoint, Bsim4EffectiveSize,
    Bsim4InstanceDefaults, Bsim4IntrinsicPoint, Bsim4ModelDefaults, Bsim4NativeBodyNetwork,
    Bsim4NativeChannel, Bsim4OverlapPoint, Bsim4PhysicalOxide, Bsim4PreparedGeometry,
    Bsim4PrimaryCoefficients, Bsim4Revision, Bsim4TerminalCurrents, ModelError, MosJunctionPoint,
    MosPolarity, PreparedBsim4Intrinsic, PreparedBsim4NativeGate, PreparedBsim4NativeNqs,
    PreparedBsim4NativeSeries, PreparedBsim4PhysicalJunction, PreparedBsim4PhysicalOccurrence,
};
use model_kernel_api::taylor::{GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

// Intrinsic family sites occupy 0..=75; leave a separate, fixed namespace
// for the fourteen sites of each junction.
const DRAIN_JUNCTION_SITE: u16 = 128;
const SOURCE_JUNCTION_SITE: u16 = DRAIN_JUNCTION_SITE + 14;

/// Polarity-normalized physical voltages for all constituent laws.
///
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

/// Native external-to-prime connection for one drain or source terminal.
/// A prime's base resistance is per finger group, before M, and can feed
/// either a fixed or a bias-dependent physical series law.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Bsim4NativeSeriesConnection {
    Aliased,
    Prime {
        resistance_ohm: f64,
        /// Native temperature-stage reset when setup required a prime but
        /// the nominal physical resistance was zero.
        reset: bool,
    },
}

/// Native gate resistance topology, preserving all RGATEMOD selectors.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bsim4NativeGate {
    Direct,
    Electrode,
    Distributed,
    Midgate,
}

/// Native bulk resistance topology, preserving all RBODYMOD selectors.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bsim4NativeBody {
    Direct,
    Fixed,
    Geometry,
}

/// External source/drain series-resistance law.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bsim4NativeSeriesLaw {
    Ohmic,
    BiasDependent,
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
    pub gate: Bsim4NativeGate,
    pub body: Bsim4NativeBody,
    pub transient_nqs: bool,
    pub ac_nqs: bool,
    pub series_law: Bsim4NativeSeriesLaw,
    pub series: [Bsim4NativeSeriesConnection; 2],
    /// Source-selected modifier resets, absent for native occurrence policy.
    pub modifier_resets: Option<Bsim4PhysicalModifierResets>,
}

/// Diagnostics of the physical occurrence modifier policy.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Bsim4PhysicalModifierResets {
    pub channel: Bsim4ChannelModifierResets,
    pub contact: [bool; 2],
}

/// Prepared exact native BSIM4 physical occurrence, independent of solver
/// matrix numbering, integration method and accepted history.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedBsim4NativeOccurrence {
    intrinsic: PreparedBsim4Intrinsic,
    physical_oxide: Bsim4PhysicalOxide,
    geometry: Bsim4PreparedGeometry,
    junctions: [PreparedBsim4PhysicalJunction; 2],
    metadata: Bsim4NativeOccurrenceMetadata,
    series: PreparedBsim4NativeSeries,
    gate: PreparedBsim4NativeGate,
    body: Option<Bsim4NativeBodyNetwork>,
    nqs: Option<PreparedBsim4NativeNqs>,
}

struct Extrinsics {
    geometry: Bsim4PreparedGeometry,
    junctions: [PreparedBsim4PhysicalJunction; 2],
    series: [Bsim4NativeSeriesConnection; 2],
    modifier_resets: Option<Bsim4PhysicalModifierResets>,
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
        noise_analysis: bool,
    ) -> Result<Vec<PreparedBsim4NativeOccurrence>> {
        let group = self.prepare_native_model(occurrences, temperature_k)?;
        occurrences
            .iter()
            .zip(&group.channels)
            .map(|(instance, native)| {
                let junctions = instance.prepare_native_junctions_at_width(
                    native
                        .size
                        .transport
                        .binned
                        .size
                        .junction_width_per_finger_m,
                    temperature_k,
                )?;
                let series = instance.native_series_connections(
                    junctions.diffusion.nominal_resistance_ohm,
                    noise_analysis,
                )?;
                PreparedBsim4NativeOccurrence::assemble(
                    instance,
                    native,
                    group.physical_oxide,
                    &Extrinsics {
                        geometry: Bsim4PreparedGeometry::Native(junctions.diffusion),
                        junctions: junctions
                            .junctions
                            .map(PreparedBsim4PhysicalJunction::Berkeley),
                        series,
                        modifier_resets: None,
                    },
                )
            })
            .collect()
    }

    /// Compose exact channel and source-selected physical occurrence laws.
    ///
    /// Every policy is evaluated against its own effective size and primaries.
    /// The ordered group shares the final extracted physical oxide; all
    /// junctions and series topology are selected before stamping.
    ///
    /// # Errors
    /// Mixed/empty groups, inconsistent temperature cardinality, invalid
    /// physical inputs or errors returned by the occurrence policy.
    pub fn prepare_composed_occurrences<E: From<ModelError>>(
        &self,
        occurrences: &[Bsim4InstanceDefaults<'_>],
        temperatures_k: &[f64],
        mut policy: impl FnMut(
            usize,
            Bsim4EffectiveSize,
            Bsim4PrimaryCoefficients,
        ) -> std::result::Result<PreparedBsim4PhysicalOccurrence, E>,
    ) -> std::result::Result<Vec<PreparedBsim4NativeOccurrence>, E> {
        if occurrences.len() != temperatures_k.len() {
            return Err(
                ModelError::InvalidPhysicalParameter("BSIM4 occurrence temperatures").into(),
            );
        }
        let mut channels = Vec::with_capacity(occurrences.len());
        let mut physical = Vec::with_capacity(occurrences.len());
        for (index, (instance, &temperature)) in occurrences.iter().zip(temperatures_k).enumerate()
        {
            if !std::ptr::eq(instance.model(), self) {
                return Err(ModelError::InvalidPhysicalParameter("mixed BSIM4 model group").into());
            }
            let (channel, occurrence) = instance
                .prepare_composed_channel(temperature, |size, primary| {
                    policy(index, size, primary)
                })?;
            channels.push(channel);
            physical.push(occurrence);
        }
        let group = self.complete_native_model(channels)?;
        occurrences
            .iter()
            .zip(&group.channels)
            .zip(physical)
            .map(|((instance, native), physical)| {
                let series =
                    composed_series_connections(self, native, physical.series.resistance_ohm)?;
                PreparedBsim4NativeOccurrence::assemble(
                    instance,
                    native,
                    group.physical_oxide,
                    &Extrinsics {
                        geometry: physical.geometry,
                        junctions: physical.junctions,
                        series,
                        modifier_resets: Some(Bsim4PhysicalModifierResets {
                            channel: physical.channel.resets,
                            contact: physical.series.reset_contact,
                        }),
                    },
                )
                .map_err(E::from)
            })
            .collect()
    }
}

fn composed_series_connections(
    model: &Bsim4ModelDefaults,
    native: &Bsim4NativeChannel,
    resistances: [f64; 2],
) -> Result<[Bsim4NativeSeriesConnection; 2]> {
    let bias_dependent = matches!(model.required("rdsmod")?, 1.);
    let connection = |i: usize| {
        let resistance_ohm = resistances[i];
        if !resistance_ohm.is_finite() || resistance_ohm < 0. {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 composed series resistance",
            ));
        }
        let dependent = bias_dependent
            && native.size.transport.resistance.external[i]
                .iter()
                .any(|&value| value > 0.);
        // Unlike native setup's historical numerical reset, a physical zero
        // does not acquire a fictitious resistor. RDSMOD may still need a
        // prime for its independent, nonzero bias-dependent resistance.
        if resistance_ohm == 0. && !dependent {
            return Ok(Bsim4NativeSeriesConnection::Aliased);
        }
        Ok(Bsim4NativeSeriesConnection::Prime {
            resistance_ohm,
            reset: false,
        })
    };
    Ok([connection(0)?, connection(1)?])
}

impl Bsim4InstanceDefaults<'_> {
    /// Resolve exact native setup prime-node selection and the temperature-
    /// stage base conductance, retaining omitted versus explicit squares.
    /// The caller supplies the analysis-wide noise-presence bit.
    ///
    /// # Errors
    /// Invalid physical layout or nonrepresentable base conductance.
    pub(crate) fn native_series_connections(
        &self,
        nominal_resistances: [f64; 2],
        noise_analysis: bool,
    ) -> Result<[Bsim4NativeSeriesConnection; 2]> {
        let model = self.model();
        let thermal_noise = model.required("tnoimod")?;
        let forced = model.required("rdsmod")? != 0.
            || (noise_analysis
                && if model.revision() == Bsim4Revision::V470 {
                    matches!(thermal_noise, 1.)
                } else {
                    thermal_noise != 0.
                });
        let squares = self.diffusion_overrides().map(|field| field.squares);
        let mut prime = [forced; 2];
        if !forced && model.required("sheetresistance")? > 0. {
            // Setup tests the drawn W and NF*M, not the later binned
            // effective width. Explicit zero suppresses automatic geometry.
            let automatic = self.required("rgeomod")? != 0.;
            let drawn = if automatic && squares.iter().any(Option::is_none) {
                self.native_layout(
                    self.required("w")?,
                    self.required("nf")? * self.required("m")?,
                )?
                .nominal_resistances(squares)?
            } else {
                [0.; 2]
            };
            for i in 0..2 {
                prime[i] = squares[i].map_or(drawn[i] > 0., |value| value > 0.);
            }
        }
        let connection = |i: usize| -> Result<_> {
            let resistance = nominal_resistances[i];
            if !resistance.is_finite() || resistance < 0. {
                return Err(ModelError::InvalidPhysicalParameter(
                    "BSIM4 nominal series resistance",
                ));
            }
            if !prime[i] {
                return Ok(Bsim4NativeSeriesConnection::Aliased);
            }
            let reset = resistance == 0.;
            let resistance_ohm = if reset { 1e-3 } else { resistance };
            if !resistance_ohm.recip().is_finite() {
                return Err(ModelError::InvalidPhysicalParameter(
                    "BSIM4 series conductance",
                ));
            }
            Ok(Bsim4NativeSeriesConnection::Prime {
                resistance_ohm,
                reset,
            })
        };
        Ok([connection(0)?, connection(1)?])
    }
}

impl PreparedBsim4NativeOccurrence {
    fn assemble(
        instance: &Bsim4InstanceDefaults<'_>,
        native: &Bsim4NativeChannel,
        physical_oxide: Bsim4PhysicalOxide,
        extrinsics: &Extrinsics,
    ) -> Result<Self> {
        let model = instance.model();
        let metadata = Bsim4NativeOccurrenceMetadata {
            revision: model.revision(),
            polarity: model.polarity(),
            multiplier: instance.required("m")?,
            temperature_k: native.size.transport.temperature_k,
            threshold_v: native.local.threshold_v,
            initial_voltages: instance.initial_conditions(),
            off: instance.required("off")? != 0.,
            gate: match instance.required("rgatemod")? {
                0. => Bsim4NativeGate::Direct,
                1. => Bsim4NativeGate::Electrode,
                2. => Bsim4NativeGate::Distributed,
                3. => Bsim4NativeGate::Midgate,
                _ => return Err(ModelError::InvalidPhysicalParameter("RGATEMOD")),
            },
            body: match instance.required("rbodymod")? {
                0. => Bsim4NativeBody::Direct,
                1. => Bsim4NativeBody::Fixed,
                2. => Bsim4NativeBody::Geometry,
                _ => return Err(ModelError::InvalidPhysicalParameter("RBODYMOD")),
            },
            transient_nqs: instance.required("trnqsmod")? != 0.,
            ac_nqs: instance.required("acnqsmod")? != 0.,
            series_law: match model.required("rdsmod")? {
                0. => Bsim4NativeSeriesLaw::Ohmic,
                1. => Bsim4NativeSeriesLaw::BiasDependent,
                _ => return Err(ModelError::InvalidPhysicalParameter("RDSMOD")),
            },
            series: extrinsics.series,
            modifier_resets: extrinsics.modifier_resets,
        };
        let intrinsic = PreparedBsim4Intrinsic::new(model, native, physical_oxide)?;
        let series = PreparedBsim4NativeSeries::new(native, metadata.series_law, metadata.series)?;
        let gate = PreparedBsim4NativeGate::prepare(
            instance,
            native,
            metadata.gate,
            metadata.transient_nqs || metadata.ac_nqs,
        )?;
        let body = Bsim4NativeBodyNetwork::prepare(
            instance,
            metadata.body,
            native.size.transport.binned.size,
        )?;
        let nqs = PreparedBsim4NativeNqs::prepare(
            model,
            native,
            metadata.transient_nqs,
            metadata.ac_nqs,
        )?;
        Ok(Self {
            intrinsic,
            physical_oxide,
            geometry: extrinsics.geometry,
            junctions: extrinsics.junctions,
            metadata,
            series,
            gate,
            body,
            nqs,
        })
    }

    /// Native startup, polarity, topology selectors and temperature.
    #[must_use = "the metadata determines circuit-side physical binding"]
    pub const fn metadata(&self) -> Bsim4NativeOccurrenceMetadata {
        self.metadata
    }

    /// Final model-wide physical oxide, shared by every ordered occurrence.
    #[must_use = "the oxide identifies model-wide coupling during candidate preparation"]
    pub const fn physical_oxide(&self) -> Bsim4PhysicalOxide {
        self.physical_oxide
    }

    /// Intrinsic law and its frequency-dependent noise preparation.
    #[must_use = "the intrinsic law retains the qualified channel and noise coefficients"]
    pub const fn intrinsic(&self) -> &PreparedBsim4Intrinsic {
        &self.intrinsic
    }

    /// Exact occurrence-selected physical diffusion measures.
    #[must_use = "the diffusion geometry identifies the prepared junction policy"]
    pub const fn geometry(&self) -> Bsim4PreparedGeometry {
        self.geometry
    }

    /// Prepared drain/source physical junction laws.
    #[must_use = "the physical junctions determine terminal current and charge"]
    pub const fn junctions(&self) -> &[PreparedBsim4PhysicalJunction; 2] {
        &self.junctions
    }

    /// Prepared external drain/source series law.
    #[must_use = "series currents require the actual external-to-prime voltage drops"]
    pub const fn series(&self) -> &PreparedBsim4NativeSeries {
        &self.series
    }

    /// Prepared native electrode and distributed gate branches.
    #[must_use = "the gate network determines physical gate current and relaxation"]
    pub const fn gate(&self) -> &PreparedBsim4NativeGate {
        &self.gate
    }

    /// Native body branches; absent only for direct bulk connectivity.
    #[must_use = "the body network determines the local junction contact connectivity"]
    pub const fn body(&self) -> Option<&Bsim4NativeBodyNetwork> {
        self.body.as_ref()
    }

    /// Optional native channel charge-relaxation law.
    #[must_use = "NQS analysis requires the prepared physical state equation"]
    pub const fn nqs(&self) -> Option<&PreparedBsim4NativeNqs> {
        self.nqs.as_ref()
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
                self.junctions[0].evaluate_law(bias.junction[0], DRAIN_JUNCTION_SITE, guards)?,
                self.junctions[1].evaluate_law(bias.junction[1], SOURCE_JUNCTION_SITE, guards)?,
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
        if topology.gate != Bsim4NativeGate::Direct
            || topology.body != Bsim4NativeBody::Direct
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
