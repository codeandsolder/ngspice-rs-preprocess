//! Conservative physical residuals on the reduced device topology.
//!
//! The thermal coordinate, when present, is the rise above a shared reference. Electrical
//! voltages, branch currents and charges have physical terminal polarity.

use model_kernel_api::{
    Equation, Error, Result, TemperatureContext,
    derivative::{Builder, Patterns},
    residual::{Incidence, Layout as ResidualLayout},
    taylor::arithmetic::Scalar,
};

use crate::{
    BaseBias, CollectorBias, Depletion, Epilayer, HighField, Intrinsic, JunctionBias, Model,
    Polarity, Prepared, Reverse, ReverseBias, SubstrateBias, Temperature,
};

/// Maximum local equation count: 11 electrical nodes and one thermal node.
pub const MAX_ROWS: usize = 12;

/// Physical coordinates before exact-short collapse.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(usize)]
pub enum Node {
    C,
    B,
    E,
    S,
    Thermal,
    E1,
    B1,
    B2,
    C1,
    C2,
    C3,
    C4,
}

impl Node {
    pub const ALL: [Self; MAX_ROWS] = [
        Self::C,
        Self::B,
        Self::E,
        Self::S,
        Self::Thermal,
        Self::E1,
        Self::B1,
        Self::B2,
        Self::C1,
        Self::C2,
        Self::C3,
        Self::C4,
    ];

    #[must_use = "the name is the physical coordinate identity"]
    pub const fn name(self) -> &'static str {
        match self {
            Self::C => "c",
            Self::B => "b",
            Self::E => "e",
            Self::S => "s",
            Self::Thermal => "thermal",
            Self::E1 => "e1",
            Self::B1 => "b1",
            Self::B2 => "b2",
            Self::C1 => "c1",
            Self::C2 => "c2",
            Self::C3 => "c3",
            Self::C4 => "c4",
        }
    }
}

/// Thermal topology is selected explicitly at artifact binding.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ThermalMode {
    #[default]
    Isothermal,
    Internal,
    External,
}

/// Frozen physical node-to-row mapping, with terminal rows first.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Layout {
    slots: [usize; MAX_ROWS],
    nodes: [Option<Node>; MAX_ROWS],
    count: usize,
    terminals: usize,
}

impl Layout {
    /// Resolve nominal exact-short collapse and optional terminal topology.
    ///
    /// # Errors
    /// Invalid model or an explicit thermal row with zero thermal resistance.
    pub fn new(model: &Model, substrate: bool, thermal: ThermalMode) -> Result<Self> {
        model.validate()?;
        if thermal != ThermalMode::Isothermal && model.thermal.rth == 0. {
            return Err(Error::Domain(
                "zero resistance in live thermal topology".into(),
            ));
        }
        let mut layout = Self {
            slots: [MAX_ROWS; MAX_ROWS],
            nodes: [None; MAX_ROWS],
            count: 0,
            terminals: 0,
        };
        for node in [C, B, E] {
            layout.add(node);
        }
        if substrate {
            layout.add(S);
        }
        if thermal == ThermalMode::External {
            layout.add(Thermal);
        }
        layout.terminals = layout.count;
        for node in [E1, B1, B2, C1, C2] {
            layout.add(node);
        }
        // C4 is separated from C1 by the intrinsic buried-layer resistor.
        if model.resistances.rcbli > 0. {
            layout.add(C4);
        } else {
            layout.slots[C4 as usize] = layout.slot(C1);
        }
        // C3 is separated from C4 by the extrinsic buried-layer resistor.
        if model.resistances.rcblx > 0. {
            layout.add(C3);
        } else {
            layout.slots[C3 as usize] = layout.slot(C4);
        }
        if thermal == ThermalMode::Internal {
            layout.add(Thermal);
        }
        Ok(layout)
    }

    const fn add(&mut self, node: Node) {
        self.slots[node as usize] = self.count;
        self.nodes[self.count] = Some(node);
        self.count += 1;
    }

    const fn slot(self, node: Node) -> usize {
        self.slots[node as usize]
    }

    /// Resolve a physical node, including aliases, or absence.
    #[must_use = "the slot binds the physical node to a local row"]
    pub const fn node(self, node: Node) -> Option<usize> {
        let slot = self.slot(node);
        if slot == MAX_ROWS { None } else { Some(slot) }
    }

    /// Number of local equations after collapse.
    #[must_use = "the count sizes local residual and Jacobian buffers"]
    pub const fn count(self) -> usize {
        self.count
    }

    /// Number of external terminals, including an explicit thermal port.
    #[must_use = "the count sizes the public terminal binding"]
    pub const fn terminal_count(self) -> usize {
        self.terminals
    }

    /// Identity of each actual row, excluding collapsed aliases.
    #[must_use = "the row identity determines the descriptor domain"]
    pub const fn row(self, index: usize) -> Option<Node> {
        if index < self.count {
            self.nodes[index]
        } else {
            None
        }
    }
}

// The complete static electrical incidence order, before exact-short
// reduction. Repeated endpoints retain independent physical terms.
const STATIC_BRANCHES: [([Node; 2], usize); 16] = [
    ([E, E1], 1),
    ([B, B1], 1),
    ([C, C3], 1),
    ([C3, C4], 1),
    ([C4, C1], 1),
    ([C1, C2], 1),
    ([C2, E1], 1),
    ([B1, E1], 1),
    ([B2, E1], 3),
    ([B1, B2], 1),
    ([C2, B2], 1),
    ([B1, C4], 2),
    ([B, C3], 1),
    ([B1, S], 1),
    ([B, S], 1),
    ([S, C1], 1),
];
// 19 current terms, their corresponding heat terms, and two thermal
// balance terms (ambient loss and effective-coordinate correction).
const MAX_STATIC_TERMS: usize = 40;

impl Layout {
    // Temperature affects every physical law except the constant overlap
    // capacitors. A dissipative branch also contributes heat at its own
    // voltage, and the effective junction correction uses core controls.
    fn support(
        self,
        builder: &mut Builder,
        ends: [Node; 2],
        controls: &[Node],
        current: bool,
        temperature: bool,
    ) -> Result<()> {
        let [Some(p), Some(n)] = ends.map(|node| self.node(node)) else {
            return Ok(());
        };
        if p == n {
            return Ok(());
        }
        let thermal = self.node(Thermal);
        let columns = controls
            .iter()
            .filter_map(|&node| self.node(node))
            .chain(thermal.filter(|_| temperature));
        builder.branch(p, n, columns.clone())?;
        if current && let Some(row) = thermal {
            builder.row(row, columns.chain([p, n]))?;
        }
        Ok(())
    }

    fn patterns(self) -> Result<Patterns> {
        let mut g = Builder::new(self.count())?;
        let mut c = Builder::new(self.count())?;
        let core = &[B2, E1, C1, C2];
        let distributed = &[B1, B2, E1, C1, C2];
        // Union over the permitted reverse gain and substrate selectors.
        for ends in [
            [E, E1],
            [B, B1],
            [C, C3],
            [C3, C4],
            [C4, C1],
            [B1, E1],
            [S, C1],
        ] {
            self.support(&mut g, ends, &ends, true, true)?;
        }
        for (ends, controls) in [
            ([C1, C2], &[B2, C1, C2][..]),
            ([C2, E1], &core[..]),
            ([B2, E1], &core[..]),
            ([B1, B2], &distributed[..]),
            ([C2, B2], &core[..]),
            ([B1, C4], &[B1, C4]),
            ([B, C3], &[B, C3, S]),
            ([B1, S], &[B1, C4, S]),
            ([B, S], &[B, C3, S]),
        ] {
            self.support(&mut g, ends, controls, true, true)?;
        }
        for (ends, controls) in [
            ([B2, E1], &core[..]),
            ([B1, E1], &[B1, E1]),
            ([B2, C2], &core[..]),
            ([B1, B2], &distributed[..]),
            ([B1, C4], &[B1, C4]),
            ([B, C3], &[B, C3, S]),
            ([S, C1], &[S, C1]),
        ] {
            self.support(&mut c, ends, controls, false, true)?;
        }
        for ends in [[B, E], [B, C]] {
            self.support(&mut c, ends, &ends, false, false)?;
        }
        if let Some(row) = self.node(Thermal) {
            g.row(
                row,
                core.iter().filter_map(|&node| self.node(node)).chain([row]),
            )?;
            c.insert(row, row)?;
        }
        Ok(Patterns {
            conductance: g.finish(),
            capacitance: c.finish(),
            admittance: None,
        })
    }

    pub(crate) fn residual(self, equations: &[Equation]) -> Result<ResidualLayout> {
        let thermal = self.node(Thermal);
        let mut terms = Vec::new();
        for (ends, count) in STATIC_BRANCHES {
            let [Some(positive), Some(negative)] = ends.map(|node| self.node(node)) else {
                continue;
            };
            if positive == negative {
                continue;
            }
            for _ in 0..count {
                terms.push(Incidence::branch(positive, negative));
                if let Some(row) = thermal {
                    terms.push(Incidence::Owned { row });
                }
            }
        }
        if let Some(row) = thermal {
            terms.extend([Incidence::Owned { row }; 2]);
        }
        ResidualLayout::new(equations, terms, self.patterns()?)
    }
}

/// Current residual and conservative storage on the same local coordinates.
#[derive(Clone, Copy, Debug)]
pub struct DevicePoint<S> {
    current: [S; MAX_ROWS],
    charge: [S; MAX_ROWS],
    count: usize,
    static_terms: [f64; MAX_STATIC_TERMS],
    static_count: usize,
}

impl<S> DevicePoint<S> {
    #[must_use = "the current residual must be stamped in the containing circuit"]
    pub fn current(&self) -> &[S] {
        &self.current[..self.count]
    }

    /// Evaluated static physical components in the reduced layout order.
    #[must_use = "physical contributions supply the uncancelled balance scale"]
    pub fn static_terms(&self) -> &[f64] {
        &self.static_terms[..self.static_count]
    }

    #[must_use = "the storage residual must be integrated by the containing circuit"]
    pub fn charge(&self) -> &[S] {
        &self.charge[..self.count]
    }
}

/// A prepared occurrence and its immutable physical topology.
#[derive(Clone, Copy, Debug)]
pub struct Device {
    prepared: Prepared,
    reference_kelvin: f64,
    ambient_rise: f64,
    layout: Layout,
    gmin: f64,
}

impl Device {
    /// Prepare a model with a fixed terminal topology.
    ///
    /// # Errors
    /// Invalid topology, physical parameters or conductance floor.
    pub fn new(
        model: &Model,
        temperature: TemperatureContext,
        multiplicity: f64,
        substrate: bool,
        thermal: ThermalMode,
        gmin: f64,
    ) -> Result<Self> {
        temperature.validate()?;
        if !gmin.is_finite() || gmin < 0. {
            return Err(Error::Domain("invalid 504.12.1 conductance floor".into()));
        }
        let layout = Layout::new(model, substrate, thermal)?;
        let prepared = model.prepare(temperature.ambient_kelvin(), multiplicity)?;
        let ambient_rise = temperature.ambient_rise + model.temperature.dta;
        if thermal != ThermalMode::Isothermal && prepared.thermal_resistance() == 0. {
            return Err(Error::Domain("thermal resistance underflow".into()));
        }
        Ok(Self {
            prepared,
            reference_kelvin: temperature.reference_kelvin,
            ambient_rise,
            layout,
            gmin,
        })
    }

    #[must_use = "the layout fixes row identity"]
    pub const fn layout(&self) -> Layout {
        self.layout
    }

    #[must_use = "the physical preparation defines the constitutive law"]
    pub const fn prepared(&self) -> &Prepared {
        &self.prepared
    }

    pub(super) const fn reference_kelvin(&self) -> f64 {
        self.reference_kelvin
    }

    pub(super) const fn ambient_rise(&self) -> f64 {
        self.ambient_rise
    }

    /// Evaluate all current and storage equations with shared scalar
    /// arithmetic; derivatives can be obtained from the same evaluation.
    ///
    /// # Errors
    /// Incorrect coordinate shape or nonrepresentable physical state.
    pub fn evaluate<S: Scalar>(&self, coordinates: &[S]) -> Result<DevicePoint<S>> {
        let Physical {
            bias,
            epilayer,
            junction,
            intrinsic,
            reverse,
            high_field,
        } = self.physical(coordinates)?;
        let mut assembly = Assembly::new(bias);
        assembly.contacts();
        assembly.intrinsic(epilayer, intrinsic, high_field);
        assembly.reverse(reverse);
        assembly.storage(
            junction,
            intrinsic,
            reverse,
            self.prepared.model(),
            self.prepared.multiplicity(),
        );
        assembly.thermal(&self.prepared, epilayer, intrinsic, high_field);
        assembly.finish()
    }
    pub(super) fn physical<'a, S: Scalar>(&self, coordinates: &'a [S]) -> Result<Physical<'a, S>> {
        let bias = Bias::new(self, coordinates)?;
        let temperature = bias.temperature;
        let epilayer = self.prepared.epilayer(
            temperature,
            CollectorBias {
                base_contact: bias.voltage(Node::B2, Node::C1),
                epilayer: bias.voltage(Node::C1, Node::C2),
            },
        )?;
        let junction = self
            .prepared
            .depletion(temperature, bias.junctions(), epilayer)?;
        let intrinsic =
            self.prepared
                .intrinsic(temperature, bias.base(), junction, epilayer, self.gmin)?;
        let reverse = self
            .prepared
            .reverse(temperature, bias.reverse(), self.gmin)?;
        let high_field = self.prepared.high_field(
            temperature,
            bias.voltage(Node::B2, Node::E1),
            bias.voltage(Node::B2, Node::C1),
            junction,
            epilayer,
            intrinsic,
        )?;
        Ok(Physical {
            bias,
            epilayer,
            junction,
            intrinsic,
            reverse,
            high_field,
        })
    }
}

pub struct Physical<'a, S> {
    pub bias: Bias<'a, S>,
    pub epilayer: Epilayer<S>,
    pub junction: Depletion<S>,
    pub intrinsic: Intrinsic<S>,
    pub reverse: Reverse<S>,
    pub high_field: HighField<S>,
}

pub struct Bias<'a, S> {
    layout: Layout,
    coordinates: &'a [S],
    polarity: f64,
    pub temperature: Temperature<S>,
    thermal_rise: S,
}

impl<'a, S: Scalar> Bias<'a, S> {
    fn new(device: &Device, coordinates: &'a [S]) -> Result<Self> {
        let layout = device.layout;
        if coordinates.len() != layout.count()
            || !coordinates.iter().copied().all(Scalar::is_finite)
        {
            return Err(Error::Shape("504.12.1 device coordinates"));
        }
        let kelvin = layout.node(Node::Thermal).map_or_else(
            || S::constant(device.prepared.ambient()),
            |row| coordinates[row].offset(device.reference_kelvin),
        );
        let polarity = match device.prepared.model().polarity {
            Polarity::Npn => 1.,
            Polarity::Pnp => -1.,
        };
        Ok(Self {
            layout,
            coordinates,
            polarity,
            temperature: device.prepared.at_temperature(kelvin)?,
            thermal_rise: layout.node(Node::Thermal).map_or_else(
                || S::constant(0.),
                |row| coordinates[row].offset(-device.ambient_rise),
            ),
        })
    }

    pub(super) fn voltage(&self, positive: Node, negative: Node) -> S {
        (self.coordinates[self.layout.slot(positive)]
            - self.coordinates[self.layout.slot(negative)])
        .scale(self.polarity)
    }

    fn base(&self) -> BaseBias<S> {
        BaseBias {
            bulk_emitter: self.voltage(Node::B2, Node::E1),
            sidewall_emitter: self.voltage(Node::B1, Node::E1),
            base_resistance: self.voltage(Node::B1, Node::B2),
        }
    }

    fn reverse(&self) -> ReverseBias<S> {
        ReverseBias {
            internal_base: self.voltage(Node::B1, Node::C4),
            external_base: self.voltage(Node::B, Node::C3),
            substrate: self.layout.node(Node::S).map(|_| SubstrateBias {
                intrinsic_collector: self.voltage(Node::S, Node::C1),
                internal_buried_layer: self.voltage(Node::S, Node::C4),
                external_buried_layer: self.voltage(Node::S, Node::C3),
            }),
        }
    }

    fn junctions(&self) -> JunctionBias<S> {
        JunctionBias {
            bulk_emitter: self.voltage(Node::B2, Node::E1),
            sidewall_emitter: self.voltage(Node::B1, Node::E1),
            base_contact: self.voltage(Node::B2, Node::C1),
            extrinsic_collector: self.voltage(Node::B1, Node::C4),
            external_collector: self.voltage(Node::B, Node::C3),
            substrate_collector: self
                .layout
                .node(Node::S)
                .map_or_else(|| S::constant(0.), |_| self.voltage(Node::S, Node::C1)),
        }
    }
}

use Node::{B, B1, B2, C, C1, C2, C3, C4, E, E1, S, Thermal};

struct Assembly<'a, S> {
    bias: Bias<'a, S>,
    point: DevicePoint<S>,
    power: S,
}

impl<'a, S: Scalar> Assembly<'a, S> {
    fn new(bias: Bias<'a, S>) -> Self {
        Self {
            point: DevicePoint {
                current: [S::constant(0.); MAX_ROWS],
                charge: [S::constant(0.); MAX_ROWS],
                count: bias.layout.count(),
                static_terms: [0.; MAX_STATIC_TERMS],
                static_count: 0,
            },
            bias,
            power: S::constant(0.),
        }
    }

    const fn record(&mut self, value: f64) {
        self.point.static_terms[self.point.static_count] = value;
        self.point.static_count += 1;
    }

    fn current(&mut self, ends: [Node; 2], value: S, components: &[S]) {
        let [positive, negative] = ends.map(|node| self.bias.layout.slot(node));
        if positive == negative {
            return;
        }
        let thermal = self.bias.layout.node(Thermal).is_some();
        let voltage = self.bias.voltage(ends[0], ends[1]).value();
        for &component in components {
            self.record(component.value() * self.bias.polarity);
            if thermal {
                self.record(-component.value() * voltage);
            }
        }
        self.branch(ends, value, false);
    }

    fn current_branch(&mut self, ends: [Node; 2], value: S) {
        self.current(ends, value, &[value]);
    }

    fn branch(&mut self, ends: [Node; 2], value: S, storage: bool) {
        let [positive, negative] = ends.map(|node| self.bias.layout.slot(node));
        if positive == negative {
            return;
        }
        let physical = value.scale(self.bias.polarity);
        let rows = if storage {
            &mut self.point.charge
        } else {
            &mut self.point.current
        };
        rows[positive] = rows[positive] + physical;
        rows[negative] = rows[negative] - physical;
        if !storage && self.bias.layout.node(Node::Thermal).is_some() {
            self.power = value.mul_add(self.bias.voltage(ends[0], ends[1]), self.power);
        }
    }

    fn resistor(&mut self, ends: [Node; 2], resistance: S) {
        if self.bias.layout.slot(ends[0]) != self.bias.layout.slot(ends[1]) {
            self.current_branch(ends, self.bias.voltage(ends[0], ends[1]) / resistance);
        }
    }

    fn contacts(&mut self) {
        let r = self.bias.temperature.resistance;
        self.resistor([E, E1], r.re);
        self.resistor([B, B1], r.rbc);
        self.resistor([C, C3], r.rcc);
        self.resistor([C3, C4], r.rcblx);
        self.resistor([C4, C1], r.rcbli);
    }

    fn intrinsic(&mut self, epilayer: Epilayer<S>, intrinsic: Intrinsic<S>, field: HighField<S>) {
        self.current_branch([C1, C2], epilayer.current);
        self.current_branch([C2, E1], intrinsic.transfer_current);
        self.current_branch([B1, E1], intrinsic.sidewall_base_current);
        self.current(
            [B2, E1],
            intrinsic.bulk_base_current + intrinsic.nonideal_base_current - field.tunneling_current,
            &[
                intrinsic.bulk_base_current,
                intrinsic.nonideal_base_current,
                -field.tunneling_current,
            ],
        );
        self.current_branch([B1, B2], intrinsic.base_spreading_current);
        self.current_branch([C2, B2], field.avalanche_current);
    }

    fn reverse(&mut self, reverse: Reverse<S>) {
        self.current(
            [B1, C4],
            reverse.internal_base_current + reverse.nonideal_base_current,
            &[reverse.internal_base_current, reverse.nonideal_base_current],
        );
        self.current_branch([B, C3], reverse.external_base_current);
        if self.bias.layout.node(Node::S).is_some() {
            self.current_branch([B1, Node::S], reverse.internal_substrate_current);
            self.current_branch([B, Node::S], reverse.external_substrate_current);
            self.current_branch([Node::S, C1], reverse.substrate_collector_current);
        }
    }

    fn storage(
        &mut self,
        junction: Depletion<S>,
        intrinsic: Intrinsic<S>,
        reverse: Reverse<S>,
        model: &Model,
        multiplicity: f64,
    ) {
        self.branch(
            [B2, E1],
            junction.bulk_emitter + intrinsic.emitter_charge + intrinsic.forward_base_charge,
            true,
        );
        self.branch([B1, E1], junction.sidewall_emitter, true);
        self.branch(
            [B2, C2],
            junction.intrinsic_collector
                + intrinsic.reverse_base_charge
                + intrinsic.epilayer_charge,
            true,
        );
        self.branch([B1, B2], intrinsic.crowding_charge, true);
        self.branch(
            [B1, C4],
            junction.extrinsic_collector + reverse.internal_charge,
            true,
        );
        self.branch(
            [B, C3],
            junction.external_collector + reverse.external_charge,
            true,
        );
        if self.bias.layout.node(Node::S).is_some() {
            self.branch([Node::S, C1], junction.substrate_collector, true);
        }
        self.branch(
            [B, E],
            self.bias
                .voltage(B, E)
                .scale(model.junctions.cbeo * multiplicity),
            true,
        );
        self.branch(
            [B, C],
            self.bias
                .voltage(B, C)
                .scale(model.junctions.cbco * multiplicity),
            true,
        );
    }

    fn thermal(
        &mut self,
        prepared: &Prepared,
        epilayer: Epilayer<S>,
        intrinsic: Intrinsic<S>,
        field: HighField<S>,
    ) {
        let Some(row) = self.bias.layout.node(Node::Thermal) else {
            return;
        };
        // Transport dissipates power at its effective junction coordinate,
        // not at the raw C2 node. Correct the three affected branch powers.
        let raw = self.bias.voltage(B2, C2);
        let effective =
            if epilayer.current.value() > 0. && epilayer.reverse_exponential.value() > 0. {
                self.bias.temperature.vt * epilayer.reverse_exponential.ln()
            } else {
                raw
            };
        let correction = (epilayer.current - intrinsic.transfer_current - field.avalanche_current)
            * (effective - raw);
        let rise = self.bias.thermal_rise;
        let ambient_loss = rise.scale(prepared.thermal_resistance().recip());
        self.record(ambient_loss.value());
        self.record(-correction.value());
        self.point.current[row] = ambient_loss - self.power - correction;
        self.point.charge[row] = rise.scale(prepared.thermal_capacitance());
    }

    fn finish(self) -> Result<DevicePoint<S>> {
        if self
            .point
            .current()
            .iter()
            .chain(self.point.charge())
            .copied()
            .all(Scalar::is_finite)
            && self
                .point
                .static_terms()
                .iter()
                .all(|term| term.is_finite())
        {
            Ok(self.point)
        } else {
            Err(Error::Domain("nonfinite 504.12.1 device residual".into()))
        }
    }
}
