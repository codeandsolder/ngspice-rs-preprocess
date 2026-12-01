//! Node aliases and exact chain-rule pullback to physical coordinates.
use super::{
    HISIM_HV_MAX_COORDINATES, HiSimHvExternalBias, HiSimHvIntrinsicBias, HiSimHvOptionalTerminal,
    HiSimHvTopology, Jet, Node,
};
use crate::{ModelError, differential::Differential};

#[derive(Debug)]
pub(super) struct Layout {
    nodes: [Node; HISIM_HV_MAX_COORDINATES],
    pub(super) count: usize,
}

impl Layout {
    pub(super) fn new(
        t: HiSimHvTopology,
        fifth: HiSimHvOptionalTerminal,
        sixth: HiSimHvOptionalTerminal,
    ) -> Self {
        let mut result = Self {
            nodes: [Node::Ground; HISIM_HV_MAX_COORDINATES],
            count: 0,
        };
        for node in [
            Node::External(0),
            Node::External(1),
            Node::External(2),
            Node::External(3),
        ] {
            result.push(node);
        }
        for (i, terminal) in [(4, fifth), (5, sixth)] {
            if terminal == HiSimHvOptionalTerminal::Connected {
                result.push(Node::External(i));
            }
        }
        for node in [
            t.drain_prime,
            t.source_prime,
            t.gate_prime,
            t.body_prime,
            t.drain_body,
            t.source_body,
        ] {
            result.push(node);
        }
        for node in t.temperature.into_iter().chain(t.nqs.into_iter().flatten()) {
            result.push(node);
        }
        result
    }

    fn push(&mut self, node: Node) {
        if node != Node::Ground && self.index(node).is_none() {
            self.nodes[self.count] = node;
            self.count += 1;
        }
    }

    pub(super) fn nodes(&self) -> &[Node] {
        &self.nodes[..self.count]
    }
    pub(super) fn index(&self, node: Node) -> Option<usize> {
        self.nodes().iter().position(|&n| n == node)
    }
    fn coordinate(&self, node: Node, values: &[f64]) -> Jet {
        self.index(node).map_or_else(
            || Jet::constant(0.),
            |index| Jet::coordinate(values[index], index, 1.),
        )
    }
}

/// Compose a local derivative with the exact coordinate Jacobian; the local
/// value is retained rather than approximated by a linearized value.
pub(super) fn pullback<const N: usize>(value: Differential<N>, coordinates: &[Jet; N]) -> Jet {
    Jet {
        value: value.value,
        gradient: std::array::from_fn(|i| {
            value
                .gradient
                .iter()
                .zip(coordinates)
                .fold(0., |sum, (&derivative, coord)| {
                    derivative.mul_add(coord.gradient[i], sum)
                })
        }),
    }
}

pub(super) struct Coordinates {
    pub(super) inner_nodes: [Node; 4],
    pub(super) outer_nodes: [Node; 4],
    pub(super) inner: [Jet; 4],
    pub(super) outer: [Jet; 4],
    pub(super) physical_outer: [Jet; 4],
    pub(super) reversed: bool,
    pub(super) temperature: Jet,
    pub(super) drain_drop: Jet,
    pub(super) source_drop: Jet,
    pub(super) substrate: Option<Jet>,
    pub(super) junction: [Jet; 2],
    pub(super) gate_drop: Jet,
    pub(super) body_drop: [Jet; 3],
    pub(super) qi: Jet,
    pub(super) qb: Jet,
}

fn bias(
    nodes: [Node; 4],
    voltage: impl Fn(Node) -> Jet,
    temperature: Jet,
    polarity: f64,
) -> [Jet; 4] {
    let [gate, drain, source, body] = nodes.map(voltage);
    [
        polarity * (gate - source),
        polarity * (drain - source),
        polarity * (body - source),
        temperature,
    ]
}
const fn oriented(nodes: [Node; 4], reversed: bool) -> [Node; 4] {
    let [g, d, s, b] = nodes;
    if reversed { [g, s, d, b] } else { nodes }
}

impl Coordinates {
    pub(super) fn new(
        layout: &Layout,
        topology: HiSimHvTopology,
        polarity: f64,
        values: &[f64],
    ) -> Result<Self, ModelError> {
        if values.len() != layout.count || !values.iter().all(|voltage| voltage.is_finite()) {
            return Err(ModelError::InvalidPhysicalParameter(
                "HiSIM-HV trial coordinates",
            ));
        }
        let voltage = |node| layout.coordinate(node, values);
        let drain = Node::External(0);
        let gate = Node::External(1);
        let source = Node::External(2);
        let body = Node::External(3);
        let temperature = topology
            .temperature
            .map_or_else(|| Jet::constant(0.), voltage);
        let reversed = polarity
            * (voltage(topology.drain_prime).value - voltage(topology.source_prime).value)
            < 0.;
        let inner_nodes = oriented(
            [
                topology.gate_prime,
                topology.drain_prime,
                topology.source_prime,
                topology.body_prime,
            ],
            reversed,
        );
        let outer_nodes = oriented(
            [topology.gate_prime, drain, source, topology.body_prime],
            reversed,
        );
        let drop = |first, second| voltage(first) - voltage(second);
        Ok(Self {
            inner_nodes,
            outer_nodes,
            inner: bias(inner_nodes, voltage, temperature, polarity),
            outer: bias(outer_nodes, voltage, temperature, polarity),
            physical_outer: bias(
                [topology.gate_prime, drain, source, topology.body_prime],
                voltage,
                temperature,
                polarity,
            ),
            reversed,
            temperature,
            drain_drop: polarity * drop(drain, topology.drain_prime),
            source_drop: polarity * drop(source, topology.source_prime),
            substrate: topology.substrate.map(|node| {
                if node == Node::Ground {
                    Jet::constant(0.)
                } else {
                    polarity * drop(node, source)
                }
            }),
            junction: [
                polarity * drop(topology.drain_body, drain),
                polarity * drop(topology.source_body, source),
            ],
            gate_drop: drop(gate, topology.gate_prime),
            body_drop: [
                drop(topology.body_prime, body),
                drop(topology.body_prime, topology.drain_body),
                drop(topology.body_prime, topology.source_body),
            ],
            qi: voltage(Node::InversionCharge),
            qb: voltage(Node::BulkCharge),
        })
    }

    pub(super) const fn intrinsic_bias(&self) -> HiSimHvIntrinsicBias {
        HiSimHvIntrinsicBias {
            vgs: self.inner[0].value,
            vds: self.inner[1].value,
            vbs: self.inner[2].value,
        }
    }
    pub(super) const fn external_bias(&self) -> HiSimHvExternalBias {
        HiSimHvExternalBias {
            vgs: self.outer[0].value,
            vds: self.outer[1].value,
            vbs: self.outer[2].value,
        }
    }
    pub(super) const fn channel(&self) -> [Jet; 7] {
        let [g, d, b, t] = self.inner;
        let [ge, de, be, _] = self.outer;
        [g, d, b, t, ge, de, be]
    }
    pub(super) const fn impact(&self) -> [Jet; 8] {
        let [g, d, b, t, ge, de, be] = self.channel();
        [g, d, b, t, ge, de, be, self.drain_drop]
    }
    pub(super) const fn nqs(&self) -> [Jet; 6] {
        let [g, d, b, t] = self.inner;
        [g, d, b, t, self.qi, self.qb]
    }
    pub(super) fn explicit_series(&self) -> [Jet; 7] {
        let [g, d, b, t] = self.physical_outer;
        [
            g,
            d,
            b,
            t,
            self.drain_drop,
            self.source_drop,
            self.substrate.unwrap_or_default(),
        ]
    }
    pub(super) fn drift(&self) -> [Jet; 10] {
        let [g, d, b, t, ge, de, be] = self.channel();
        [
            g,
            d,
            b,
            t,
            ge,
            de,
            be,
            self.drain_drop,
            self.source_drop,
            self.substrate.unwrap_or_default(),
        ]
    }
}
