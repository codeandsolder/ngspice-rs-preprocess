//! Physical HiSIM-HV residual and charge assembly, independent of solver history.
use super::{
    HiSimHvChannelNoise, HiSimHvChannelTerminalCharges, HiSimHvChargeNetwork, HiSimHvDrainBias,
    HiSimHvDrainCurrent, HiSimHvDrainOverlap, HiSimHvDriftBias, HiSimHvElectricalGradient,
    HiSimHvExplicitSeriesBias, HiSimHvExternalBias, HiSimHvGateBodyConductances,
    HiSimHvImpactPoint, HiSimHvIntrinsicBias, HiSimHvJunctionBias, HiSimHvJunctionCharge,
    HiSimHvJunctionCurrent, HiSimHvLeakagePoint, HiSimHvNode as Node, HiSimHvNqsEquilibrium,
    HiSimHvNqsState, HiSimHvOptionalTerminal, HiSimHvTopology, PreparedHiSimHvDepletionChannel,
    PreparedHiSimHvDrift, PreparedHiSimHvExplicitSeries, PreparedHiSimHvInstance,
    PreparedHiSimHvJunctionCharges, PreparedHiSimHvJunctionDiodes, PreparedHiSimHvModel,
    PreparedHiSimHvNormalChannel, PreparedHiSimHvTransport, evaluate_hisim_hv_generated_heat,
    prepare_hisim_hv_depletion_channel, prepare_hisim_hv_drift, prepare_hisim_hv_explicit_series,
    prepare_hisim_hv_gate_body, prepare_hisim_hv_junction_charges,
    prepare_hisim_hv_junction_diodes, prepare_hisim_hv_normal_channel, prepare_hisim_hv_topology,
    prepare_hisim_hv_transport, topology::model_integer,
};
use crate::{ModelError, ModelVariant, MosPolarity, differential::Differential};
use model_kernel_api::residual::Incidence;
use std::sync::Arc;

mod coordinates;
use coordinates::{Coordinates, Layout, pullback};

/// Maximum independent local coordinates: six external and nine hidden.
pub const HISIM_HV_MAX_COORDINATES: usize = 15;
type Jet = Differential<HISIM_HV_MAX_COORDINATES>;

// Each active physical branch contributes independently before cancellation.
// The largest topology has nine channel/leakage, four NQS, two series,
// two junction, four gate/body and two thermal contributions.
const MAX_TERMS: usize = 23;
type Term = (Incidence, f64);

#[derive(Clone, Debug, PartialEq)]
pub(super) struct Contributions {
    terms: [Term; MAX_TERMS],
    count: usize,
}

impl Contributions {
    const fn new() -> Self {
        Self {
            terms: [(Incidence::Owned { row: 0 }, 0.); MAX_TERMS],
            count: 0,
        }
    }

    const fn push(&mut self, incidence: Incidence, value: f64) {
        self.terms[self.count] = (incidence, value);
        self.count += 1;
    }

    pub(super) fn terms(&self) -> &[Term] {
        &self.terms[..self.count]
    }
}

/// One generalized physical equation: F + dQ/dt = 0.
///
/// Gradients are in the prepared device's node order. Electrical rows use
/// A/C, thermal rows W/J, and internal charge rows A/C. Unused gradient
/// entries are zero; only the active prefix is part of the device.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HiSimHvDeviceRow {
    pub residual: Jet,
    pub storage: Jet,
}

/// One complete, allocation-free local trial evaluation.
#[derive(Clone, Debug, PartialEq)]
pub struct HiSimHvDevicePoint {
    rows: [HiSimHvDeviceRow; HISIM_HV_MAX_COORDINATES],
    count: usize,
    pub(super) contributions: Contributions,
    pub(super) reversed: bool,
    /// Native source-referred series-noise spectra in physical D/S order.
    pub series_noise_a2_per_hz: [f64; 2],
    /// Channel spectra at the requested frequency, if noise was requested.
    pub channel_noise: Option<HiSimHvChannelNoise>,
}

impl HiSimHvDevicePoint {
    /// Residual/storage rows in the same order as the prepared node list.
    #[must_use = "rows are the physical local equations"]
    pub fn rows(&self) -> &[HiSimHvDeviceRow] {
        &self.rows[..self.count]
    }
}

#[derive(Debug)]
enum Channel {
    Enhancement(Box<PreparedHiSimHvNormalChannel>),
    Depletion(Box<PreparedHiSimHvDepletionChannel>),
}

struct ChannelPoint {
    current: HiSimHvDrainCurrent,
    impact: HiSimHvImpactPoint,
    leakage: HiSimHvLeakagePoint,
    charges: HiSimHvChargeNetwork,
    overlap: HiSimHvDrainOverlap,
    nqs: Option<HiSimHvNqsEquilibrium>,
    noise: Option<HiSimHvChannelNoise>,
}

impl Channel {
    fn evaluate(
        &self,
        c: &Coordinates,
        transport: &PreparedHiSimHvTransport,
        frequency: Option<f64>,
    ) -> Result<ChannelPoint, ModelError> {
        let intrinsic = c.intrinsic_bias();
        let external = c.external_bias();
        let drop = c.drain_drop.value;
        match self {
            Self::Enhancement(prepared) => {
                let p = prepared
                    .evaluate_with_parasitics(intrinsic, external, drop, c.reversed, transport)?;
                Ok(ChannelPoint {
                    current: p.channel.access.current,
                    impact: p.impact,
                    leakage: p.leakage,
                    charges: if p.nqs.is_some() {
                        p.parasitic_charges
                    } else {
                        p.quasistatic_charge_network()?
                    },
                    overlap: p.physical_drain_overlap,
                    nqs: p.nqs,
                    noise: frequency
                        .map(|f| prepared.noise_at_state(intrinsic, &p, transport, f))
                        .transpose()?,
                })
            }
            Self::Depletion(prepared) => {
                let p = prepared
                    .evaluate_with_parasitics(intrinsic, external, drop, c.reversed, transport)?;
                Ok(ChannelPoint {
                    current: p.channel.access.current,
                    impact: p.impact,
                    leakage: p.leakage,
                    charges: if p.nqs.is_some() {
                        p.parasitic_charges
                    } else {
                        p.quasistatic_charge_network()?
                    },
                    overlap: p.physical_drain_overlap,
                    nqs: p.nqs,
                    noise: frequency
                        .map(|f| prepared.noise_at_state(&p.channel, transport, f))
                        .transpose()?,
                })
            }
        }
    }
}

#[derive(Debug)]
enum Series {
    None,
    Conventional(PreparedHiSimHvExplicitSeries),
    Drift(PreparedHiSimHvDrift),
    /// CORDRIFT allocated primes before binning, but binned NOVER is zero.
    /// Native CORSRD is reset, drift is disabled, and load uses `RES_MIN`.
    InactiveDrift,
}

#[derive(Debug)]
pub struct PreparedHiSimHvDevice {
    model: Arc<PreparedHiSimHvModel>,
    instance: PreparedHiSimHvInstance,
    topology: HiSimHvTopology,
    layout: Layout,
    channel: Channel,
    series: Series,
    gate_body: HiSimHvGateBodyConductances,
    polarity: f64,
}

impl PreparedHiSimHvDevice {
    /// Active independent coordinates, external positions first.
    ///
    /// Temperature is local rise in kelvin (not absolute); NQS coordinates
    /// are native polarity-normalized signed charge in coulombs.
    #[must_use = "node order defines trial coordinates and result rows"]
    pub fn nodes(&self) -> &[Node] {
        self.layout.nodes()
    }

    /// The resolved source topology, including aliases and supplied ground.
    #[must_use = "topology distinguishes aliases and independent states"]
    pub const fn topology(&self) -> HiSimHvTopology {
        self.topology
    }
}

/// Bind the native physical device to an already prepared ordered occurrence.
/// # Errors
/// Invalid context, node combination or constitutive preparation.
pub fn prepare_hisim_hv_device(
    model: Arc<PreparedHiSimHvModel>,
    instance: PreparedHiSimHvInstance,
    fifth: HiSimHvOptionalTerminal,
    sixth: HiSimHvOptionalTerminal,
) -> Result<PreparedHiSimHvDevice, ModelError> {
    let topology = prepare_hisim_hv_topology(&model, &instance, fifth, sixth)?;
    let layout = Layout::new(topology, fifth, sixth);
    let depletion =
        model.variant() == ModelVariant::HiSimHv2 && model_integer(&model, "codep")? != 0;
    let channel = if depletion {
        Channel::Depletion(Box::new(prepare_hisim_hv_depletion_channel(
            &model, &instance,
        )?))
    } else {
        Channel::Enhancement(Box::new(prepare_hisim_hv_normal_channel(
            &model, &instance,
        )?))
    };
    let series = if let Some(drift) = prepare_hisim_hv_drift(&model, &instance)? {
        Series::Drift(drift)
    } else if let Some(conventional) = prepare_hisim_hv_explicit_series(&model, &instance)? {
        Series::Conventional(conventional)
    } else if model.variant() == ModelVariant::HiSimHv2 && model_integer(&model, "cordrift")? == 1 {
        Series::InactiveDrift
    } else {
        Series::None
    };
    let gate_body = prepare_hisim_hv_gate_body(&model, &instance)?;
    let polarity = if model.polarity() == MosPolarity::Nmos {
        1.
    } else {
        -1.
    };
    Ok(PreparedHiSimHvDevice {
        model,
        instance,
        topology,
        layout,
        channel,
        series,
        gate_body,
        polarity,
    })
}

#[derive(Debug)]
pub(super) struct ThermalState {
    transport: PreparedHiSimHvTransport,
    diodes: PreparedHiSimHvJunctionDiodes,
    junction_charges: PreparedHiSimHvJunctionCharges,
}

impl PreparedHiSimHvDevice {
    pub(super) fn physical_incidence(&self, reversed: bool) -> Vec<Incidence> {
        let topology = self.topology;
        let hv1 = self.model.variant() == ModelVariant::HiSimHv1;
        let (drain, source, outer_drain, outer_source) = if reversed {
            (
                topology.source_prime,
                topology.drain_prime,
                Node::External(2),
                Node::External(0),
            )
        } else {
            (
                topology.drain_prime,
                topology.source_prime,
                Node::External(0),
                Node::External(2),
            )
        };
        let gate = topology.gate_prime;
        let body = topology.body_prime;
        let mut terms = Vec::new();
        let branch = |terms: &mut Vec<Incidence>, first, second| {
            if first != second
                && let (Some(positive), Some(negative)) =
                    (self.layout.index(first), self.layout.index(second))
            {
                terms.push(Incidence::branch(positive, negative));
            }
        };
        let owned = |terms: &mut Vec<Incidence>, node| {
            if let Some(row) = self.layout.index(node) {
                terms.extend([Incidence::Owned { row }; 2]);
            }
        };
        for (first, second) in [
            (drain, source),
            if hv1 {
                (drain, source)
            } else {
                (outer_drain, outer_source)
            },
            (drain, body),
            (if hv1 { drain } else { outer_drain }, body),
            (gate, drain),
            (gate, source),
            (gate, body),
            (drain, body),
            (source, body),
        ] {
            branch(&mut terms, first, second);
        }
        if let Some(nodes) = topology.nqs {
            for node in nodes {
                owned(&mut terms, node);
            }
        }
        for (first, second) in [
            (Node::External(0), topology.drain_prime),
            (Node::External(2), topology.source_prime),
            (topology.drain_body, Node::External(0)),
            (topology.source_body, Node::External(2)),
        ] {
            branch(&mut terms, first, second);
        }
        if self.gate_body.gate_siemens.is_some() {
            branch(&mut terms, Node::External(1), topology.gate_prime);
        }
        if self.gate_body.body.is_some() {
            for node in [Node::External(3), topology.drain_body, topology.source_body] {
                branch(&mut terms, topology.body_prime, node);
            }
        }
        if let Some(node) = topology.temperature {
            owned(&mut terms, node);
        }
        terms
    }

    fn thermal_state(&self, ambient: f64, rise: f64) -> Result<ThermalState, ModelError> {
        let transport = prepare_hisim_hv_transport(&self.model, &self.instance, ambient, rise)?;
        let diodes = prepare_hisim_hv_junction_diodes(&self.model, &self.instance, &transport)?;
        let junction_charges =
            prepare_hisim_hv_junction_charges(&self.model, &self.instance, &transport)?;
        Ok(ThermalState {
            transport,
            diodes,
            junction_charges,
        })
    }

    pub(super) fn prepare_ambient(&self, ambient: f64) -> Result<Option<ThermalState>, ModelError> {
        let state = self.thermal_state(ambient, 0.)?;
        Ok(self.topology.temperature.is_none().then_some(state))
    }
}

struct Stamp<'a> {
    layout: &'a Layout,
    point: HiSimHvDevicePoint,
}

impl<'a> Stamp<'a> {
    const fn new(layout: &'a Layout) -> Self {
        Self {
            layout,
            point: HiSimHvDevicePoint {
                rows: [HiSimHvDeviceRow {
                    residual: Jet::constant(0.),
                    storage: Jet::constant(0.),
                }; HISIM_HV_MAX_COORDINATES],
                count: layout.count,
                contributions: Contributions::new(),
                reversed: false,
                series_noise_a2_per_hz: [0.; 2],
                channel_noise: None,
            },
        }
    }

    fn row(&mut self, node: Node, residual: Jet, storage: Jet) {
        if let Some(index) = self.layout.index(node) {
            let row = &mut self.point.rows[index];
            row.residual = row.residual + residual;
            row.storage = row.storage + storage;
        }
    }

    fn pair(&mut self, first: Node, second: Node, residual: Jet, storage: Jet) {
        if first != second {
            self.row(first, residual, storage);
            self.row(second, -residual, -storage);
        }
    }

    fn current(&mut self, first: Node, second: Node, current: Jet) {
        if first != second
            && let (Some(a), Some(b)) = (self.layout.index(first), self.layout.index(second))
        {
            self.point
                .contributions
                .push(Incidence::branch(a, b), current.value);
        }
        self.pair(first, second, current, Jet::constant(0.));
    }

    fn owned(&mut self, node: Node, terms: [f64; 2]) {
        if let Some(row) = self.layout.index(node) {
            for value in terms {
                self.point
                    .contributions
                    .push(Incidence::Owned { row }, value);
            }
        }
    }

    fn charge(&mut self, first: Node, second: Node, charge: Jet) {
        self.pair(first, second, Jet::constant(0.), charge);
    }

    fn charges(
        &mut self,
        nodes: [Node; 4],
        charges: HiSimHvChannelTerminalCharges,
        coords: &[Jet; 4],
        polarity: f64,
    ) {
        // The source is the conservative remainder, not an independent charge.
        let [gate, drain, source, body] = nodes;
        for (node, charge) in [
            (gate, charges.gate),
            (drain, charges.drain),
            (body, charges.bulk),
        ] {
            self.charge(node, source, polarity * pullback(charge, coords));
        }
    }

    fn finish(self) -> Result<HiSimHvDevicePoint, ModelError> {
        for row in self.point.rows() {
            row.residual.checked("HiSIM-HV assembled residual")?;
            row.storage.checked("HiSIM-HV assembled storage")?;
        }
        Ok(self.point)
    }
}

const fn current_jet(current: HiSimHvDrainCurrent) -> Differential<7> {
    let g = current.electrical_derivative_a_per_v;
    Differential {
        value: current.current_a,
        gradient: [
            g.inner_vgs,
            g.inner_vds,
            g.inner_vbs,
            current.temperature_derivative_a_per_kelvin,
            g.outer_vgs,
            g.outer_vds,
            g.outer_vbs,
        ],
    }
}

const fn drain_current(jet: Differential<7>) -> HiSimHvDrainCurrent {
    let [g, d, b, t, ge, de, be] = jet.gradient;
    HiSimHvDrainCurrent {
        current_a: jet.value,
        electrical_derivative_a_per_v: HiSimHvElectricalGradient {
            inner_vgs: g,
            inner_vds: d,
            inner_vbs: b,
            outer_vgs: ge,
            outer_vds: de,
            outer_vbs: be,
        },
        temperature_derivative_a_per_kelvin: t,
    }
}

impl PreparedHiSimHvDevice {
    fn stamp_channel(
        &self,
        stamp: &mut Stamp<'_>,
        coordinates: &Coordinates,
        point: &ChannelPoint,
    ) -> HiSimHvDrainCurrent {
        let [gate, drain, source, body] = coordinates.inner_nodes;
        let [_, outer_drain, outer_source, _] = coordinates.outer_nodes;
        let impact = coordinates.impact();
        let channel = coordinates.channel();
        let mut current = current_jet(point.current);
        let feedback = point.impact.bulk_feedback_current_a;
        let hv1 = self.model.variant() == ModelVariant::HiSimHv1;
        stamp.current(drain, source, self.polarity * pullback(current, &channel));
        if hv1 {
            let [ig, id, ib, dt, eg, ed, eb, _] = feedback.gradient;
            let feedback = Differential {
                value: feedback.value,
                gradient: [ig, id, ib, dt, eg, ed, eb],
            };
            stamp.current(drain, source, self.polarity * pullback(feedback, &channel));
            current = current + feedback;
        } else {
            stamp.current(
                outer_drain,
                outer_source,
                self.polarity * pullback(feedback, &impact),
            );
        }
        stamp.current(
            drain,
            body,
            self.polarity * pullback(point.impact.channel_current_a, &impact),
        );
        stamp.current(
            if hv1 { drain } else { outer_drain },
            body,
            self.polarity * pullback(point.impact.drift_current_a, &impact),
        );
        for (first, second, leakage) in [
            (gate, drain, point.leakage.gate_to_drain),
            (gate, source, point.leakage.gate_to_source),
            (gate, body, point.leakage.gate_to_body),
            (drain, body, point.leakage.drain_to_body),
            (source, body, point.leakage.source_to_body),
        ] {
            stamp.current(
                first,
                second,
                self.polarity * pullback(leakage, &coordinates.inner),
            );
        }
        drain_current(current)
    }

    fn stamp_charges(
        &self,
        stamp: &mut Stamp<'_>,
        coordinates: &Coordinates,
        point: &ChannelPoint,
    ) -> Result<(), ModelError> {
        stamp.charges(
            coordinates.inner_nodes,
            point.charges.intrinsic,
            &coordinates.inner,
            self.polarity,
        );
        stamp.charges(
            coordinates.outer_nodes,
            point.charges.external,
            &coordinates.outer,
            self.polarity,
        );
        let [gate, drain, source, _] = coordinates.outer_nodes;
        stamp.charge(
            gate,
            drain,
            self.polarity * pullback(point.charges.gate_drain_prime, &coordinates.outer),
        );
        stamp.charge(
            gate,
            source,
            self.polarity * pullback(point.charges.gate_source_prime, &coordinates.outer),
        );
        if let Some(nqs) = point.nqs {
            let state = nqs.evaluate(HiSimHvNqsState {
                inversion_charge_c: coordinates.qi.value,
                bulk_charge_c: coordinates.qb.value,
            })?;
            let [gate, drain, source, body] = coordinates.inner_nodes;
            let coords = coordinates.nqs();
            // Partition the inversion charge between D/S and connect the
            // bulk state directly to gate. This avoids numerical cancellation
            // of a bulk-state perturbation in the source storage row.
            for (node, charge) in [
                (drain, state.drain_charge_c),
                (source, state.source_charge_c),
                (body, state.body_charge_c),
            ] {
                stamp.charge(node, gate, self.polarity * pullback(charge, &coords));
            }
            for (node, coordinate, target, delay) in [
                (
                    Node::InversionCharge,
                    coordinates.qi.value,
                    nqs.inversion_charge_c.value,
                    nqs.inversion_delay_s.value,
                ),
                (
                    Node::BulkCharge,
                    coordinates.qb.value,
                    nqs.bulk_charge_c.value,
                    nqs.bulk_delay_s.value,
                ),
            ] {
                stamp.owned(node, [coordinate / delay, -target / delay]);
            }
            stamp.row(
                Node::InversionCharge,
                pullback(state.inversion_residual_a, &coords),
                coordinates.qi,
            );
            stamp.row(
                Node::BulkCharge,
                pullback(state.bulk_residual_a, &coords),
                coordinates.qb,
            );
        }
        Ok(())
    }

    fn stamp_series(
        &self,
        stamp: &mut Stamp<'_>,
        c: &Coordinates,
        p: &ChannelPoint,
        transport: &PreparedHiSimHvTransport,
    ) -> Result<(), ModelError> {
        let mut currents = [Jet::constant(0.); 2];
        let mut noise = [0.; 2];
        match &self.series {
            Series::None => {}
            Series::InactiveDrift => {
                currents = [c.drain_drop / 1e-4, c.source_drop / 1e-4];
            }
            Series::Conventional(series) => {
                let bias = HiSimHvExplicitSeriesBias {
                    gate_source: c.physical_outer[0].value,
                    drain_source: c.physical_outer[1].value,
                    body_source: c.physical_outer[2].value,
                    drain_drop: c.drain_drop.value,
                    source_drop: c.source_drop.value,
                    substrate_voltage: c.substrate.map(|v| v.value),
                };
                let point = series.evaluate(bias, &transport.temperature)?;
                for (i, branch) in [point.drain, point.source].into_iter().enumerate() {
                    if let Some(branch) = branch {
                        currents[i] = pullback(branch.current_a, &c.explicit_series());
                        noise[i] = branch.noise_a2_per_hz;
                    }
                }
            }
            Series::Drift(series) => {
                let point = series.evaluate(
                    HiSimHvDriftBias {
                        intrinsic: c.intrinsic_bias(),
                        external: c.external_bias(),
                        reversed: c.reversed,
                        drain_drop_v: c.drain_drop.value,
                        source_drop_v: c.source_drop.value,
                        substrate_voltage_v: c.substrate.map(|v| v.value),
                    },
                    p.overlap,
                    &transport.temperature,
                )?;
                let coords = c.drift();
                currents = [
                    pullback(point.drain_current_a, &coords),
                    pullback(point.source_current_a, &coords),
                ];
                noise = [point.drain_noise_a2_per_hz, point.source_noise_a2_per_hz];
            }
        }
        for (i, (external, prime)) in [
            (Node::External(0), self.topology.drain_prime),
            (Node::External(2), self.topology.source_prime),
        ]
        .into_iter()
        .enumerate()
        {
            if external != prime {
                stamp.current(external, prime, self.polarity * currents[i]);
                stamp.point.series_noise_a2_per_hz[i] = noise[i];
            }
        }
        Ok(())
    }

    fn stamp_junctions(
        &self,
        stamp: &mut Stamp<'_>,
        c: &Coordinates,
        thermal: &ThermalState,
    ) -> Result<(), ModelError> {
        let bias = HiSimHvJunctionBias {
            bulk_source_v: c.junction[1].value,
            bulk_drain_v: c.junction[0].value,
        };
        let currents = thermal.diodes.evaluate(bias)?;
        let charges = thermal.junction_charges.evaluate(bias)?;
        for (i, (body, terminal, current, charge)) in [
            (
                self.topology.drain_body,
                Node::External(0),
                currents.bulk_drain,
                charges.bulk_drain,
            ),
            (
                self.topology.source_body,
                Node::External(2),
                currents.bulk_source,
                charges.bulk_source,
            ),
        ]
        .into_iter()
        .enumerate()
        {
            stamp.current(
                body,
                terminal,
                self.polarity * junction_current(current, c.junction[i], c.temperature),
            );
            stamp.charge(
                body,
                terminal,
                self.polarity * junction_charge(charge, c.junction[i], c.temperature),
            );
        }
        Ok(())
    }

    fn stamp_gate_body(&self, stamp: &mut Stamp<'_>, c: &Coordinates) {
        let t = self.topology;
        if let Some(gate) = self.gate_body.gate_siemens {
            stamp.current(Node::External(1), t.gate_prime, gate * c.gate_drop);
        }
        if let Some(body) = self.gate_body.body {
            for ((target, conductance), drop) in [
                (Node::External(3), body.contact),
                (t.drain_body, body.drain),
                (t.source_body, body.source),
            ]
            .into_iter()
            .zip(c.body_drop)
            {
                stamp.current(t.body_prime, target, conductance * drop);
            }
        }
    }

    fn stamp_heat(
        &self,
        stamp: &mut Stamp<'_>,
        c: &Coordinates,
        current: HiSimHvDrainCurrent,
        transport: &PreparedHiSimHvTransport,
    ) -> Result<(), ModelError> {
        if let Some(node) = self.topology.temperature {
            let heat = evaluate_hisim_hv_generated_heat(
                transport,
                HiSimHvDrainBias {
                    inner_vds_v: c.inner[1].value,
                    outer_vds_v: c.outer[1].value,
                },
                current,
            )?
            .ok_or(ModelError::MismatchedPreparedContext)?;
            let thermal = transport
                .thermal_branch
                .ok_or(ModelError::MismatchedPreparedContext)?;
            let p = heat.generated_power_electrical_derivative_w_per_v;
            let power = drain_current_jet(
                heat.generated_power_w,
                p,
                heat.generated_power_temperature_derivative_w_per_kelvin,
            );
            let conducted = thermal.conductance_w_per_kelvin * c.temperature;
            let generated = pullback(power, &c.channel());
            stamp.owned(node, [conducted.value, -generated.value]);
            let residual = conducted - generated;
            stamp.row(
                node,
                residual,
                thermal.heat_capacity_j_per_kelvin * c.temperature,
            );
        }
        Ok(())
    }

    /// Evaluate physical residuals, charges, and analytic Jacobians.
    ///
    /// Trial electrical voltages are unnormalized. Circuit temperature is
    /// ambient kelvin; the thermal coordinate is temperature rise. Solver
    /// gmin, limiting, integration, and accepted history remain external.
    /// # Errors
    /// Invalid coordinate shape or nonphysical trial.
    pub fn evaluate(
        &self,
        coordinates: &[f64],
        circuit_temperature_kelvin: f64,
    ) -> Result<HiSimHvDevicePoint, ModelError> {
        self.evaluate_trial(coordinates, circuit_temperature_kelvin, None, None)
    }

    /// Evaluate the physical equations and source-referred noise at one solved trial.
    ///
    /// Noise is evaluated from the same channel state as the equations. Native
    /// drain/source resistor spectra use the external-to-prime pairs; thermal,
    /// flicker, and induced-gate channel spectra use the drain/source prime pair.
    /// # Errors
    /// Invalid coordinate shape, frequency, or nonphysical trial.
    pub fn evaluate_with_noise(
        &self,
        coordinates: &[f64],
        circuit_temperature_kelvin: f64,
        frequency: f64,
    ) -> Result<HiSimHvDevicePoint, ModelError> {
        if !frequency.is_finite() || frequency <= 0. {
            return Err(ModelError::InvalidPhysicalParameter(
                "HiSIM-HV noise frequency",
            ));
        }
        self.evaluate_trial(
            coordinates,
            circuit_temperature_kelvin,
            Some(frequency),
            None,
        )
    }

    pub(super) fn evaluate_trial(
        &self,
        coordinates: &[f64],
        circuit_temperature_kelvin: f64,
        frequency: Option<f64>,
        cached: Option<&ThermalState>,
    ) -> Result<HiSimHvDevicePoint, ModelError> {
        let c = Coordinates::new(&self.layout, self.topology, self.polarity, coordinates)?;
        let computed;
        let thermal = if let Some(state) = cached {
            state
        } else {
            computed = self.thermal_state(circuit_temperature_kelvin, c.temperature.value)?;
            &computed
        };
        let transport = &thermal.transport;
        let channel = self.channel.evaluate(&c, transport, frequency)?;
        let mut stamp = Stamp::new(&self.layout);
        stamp.point.channel_noise = channel.noise;
        stamp.point.reversed = c.reversed;
        let current = self.stamp_channel(&mut stamp, &c, &channel);
        self.stamp_charges(&mut stamp, &c, &channel)?;
        self.stamp_series(&mut stamp, &c, &channel, transport)?;
        self.stamp_junctions(&mut stamp, &c, thermal)?;
        self.stamp_gate_body(&mut stamp, &c);
        self.stamp_heat(&mut stamp, &c, current, transport)?;
        stamp.finish()
    }
}

const fn drain_current_jet(value: f64, g: HiSimHvElectricalGradient, t: f64) -> Differential<7> {
    current_jet(HiSimHvDrainCurrent {
        current_a: value,
        electrical_derivative_a_per_v: g,
        temperature_derivative_a_per_kelvin: t,
    })
}

fn junction_current(current: HiSimHvJunctionCurrent, voltage: Jet, temperature: Jet) -> Jet {
    pullback(
        Differential {
            value: current.current_a,
            gradient: [
                current.conductance_siemens,
                current.temperature_derivative_a_per_kelvin,
            ],
        },
        &[voltage, temperature],
    )
}

fn junction_charge(charge: HiSimHvJunctionCharge, voltage: Jet, temperature: Jet) -> Jet {
    pullback(
        Differential {
            value: charge.charge_coulomb,
            gradient: [
                charge.capacitance_farad,
                charge.charge_temperature_derivative_coulomb_per_kelvin,
            ],
        },
        &[voltage, temperature],
    )
}
