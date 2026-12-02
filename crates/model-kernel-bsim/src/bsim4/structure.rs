//! Immutable physical derivative support for exact BSIM4 topology.
//!
//! Every possible contribution is derived from the same intrinsic,
//! contact and extrinsic branch dependencies as the physical assembler.

use super::{
    Bsim4Layout,
    layout::{D, G, S},
};
use model_compact_intrinsic::{
    Bsim4NativeGate, Bsim4NativeOccurrenceMetadata, Bsim4NativeSeriesLaw,
};
use model_kernel_api::{
    Error, Result,
    derivative::{Builder, Patterns, SmallSlots},
    residual::Layout,
};

/// At most four terminals, two series primes, two gate coordinates,
/// three body coordinates and one independent deficit coordinate.
pub(super) type Slots = SmallSlots<12>;

#[derive(Debug)]
pub(super) struct DerivativeSlots {
    pub conductance: Slots,
    pub capacitance: Slots,
    pub admittance: Slots,
}

impl DerivativeSlots {
    pub(super) fn bind(layout: &Layout) -> Result<Self> {
        Ok(Self {
            conductance: Slots::bind(layout.conductance())?,
            capacitance: Slots::bind(layout.capacitance())?,
            admittance: Slots::bind(
                layout
                    .admittance()
                    .ok_or(Error::Schema("missing BSIM4 AC support"))?,
            )?,
        })
    }
}

fn current_network(
    layout: Bsim4Layout,
    metadata: Bsim4NativeOccurrenceMetadata,
    g: &mut Builder,
) -> Result<()> {
    let [d, gate, s, _] = layout.intrinsic;
    for (a, b) in [(D, d), (S, s)] {
        g.branch(a, b, [a, b])?;
        if metadata.series_law == Bsim4NativeSeriesLaw::BiasDependent {
            g.branch(a, b, layout.intrinsic)?;
        }
    }
    for (a, b) in [(G, layout.overlap_gate), (layout.overlap_gate, gate)] {
        g.branch(a, b, [a, b])?;
    }
    // Only the distributed gate branch has intrinsic channel controls.
    // In midgate mode the external electrode remains a local resistor.
    match metadata.gate {
        Bsim4NativeGate::Distributed => g.branch(G, gate, layout.intrinsic)?,
        Bsim4NativeGate::Midgate => {
            g.branch(layout.overlap_gate, gate, layout.intrinsic)?;
        }
        Bsim4NativeGate::Direct | Bsim4NativeGate::Electrode => (),
    }
    for (a, b) in layout.body_edges() {
        g.branch(a, b, [a, b])?;
    }
    Ok(())
}

pub(super) fn patterns(
    layout: Bsim4Layout,
    metadata: Bsim4NativeOccurrenceMetadata,
) -> Result<Patterns> {
    let [drain, gate, source, bulk] = layout.intrinsic;
    let [drain_bulk, source_bulk] = layout.junction_bulk;
    let mut conductance_builder = Builder::new(layout.width)?;
    let mut capacitance_builder = Builder::new(layout.width)?;
    // Intrinsic channel, edge leakage, substrate and gate tunnelling
    // use the three normalized bias axes and their common source.
    for row in layout.intrinsic {
        conductance_builder.row(row, layout.intrinsic)?;
    }
    current_network(layout, metadata, &mut conductance_builder)?;
    for (a, z) in [(drain_bulk, drain), (source_bulk, source)] {
        conductance_builder.branch(a, z, [a, z])?;
        capacitance_builder.branch(a, z, [a, z])?;
    }
    for row in [drain, source, bulk] {
        capacitance_builder.branch(layout.overlap_gate, row, [layout.overlap_gate, row])?;
    }
    if let Some(state) = layout.deficit {
        // Intrinsic QS storage is replaced by the charge-deficit equation.
        // Its charge includes the equilibrium channel charge, while its
        // relaxation currents couple the state to the D/G/S equations.
        let controls = layout.intrinsic.into_iter().chain([state]);
        conductance_builder.row(state, controls.clone())?;
        capacitance_builder.row(state, controls)?;
        for row in [drain, gate, source] {
            conductance_builder.row(row, [state])?;
        }
    } else {
        for row in layout.intrinsic {
            capacitance_builder.row(row, layout.intrinsic)?;
        }
    }
    let conductance = conductance_builder.finish();
    let capacitance = capacitance_builder.finish();
    let mut admittance_builder = Builder::new(layout.width)?;
    for (row, column) in conductance.coordinates().chain(capacitance.coordinates()) {
        if layout.deficit != Some(row) && layout.deficit != Some(column) {
            admittance_builder.insert(row, column)?;
        }
    }
    // Native AC uses intrinsic storage even when the transient state is
    // present. The state is pinned independently of ACNQSMOD.
    for row in layout.intrinsic {
        admittance_builder.row(row, layout.intrinsic)?;
    }
    if let Some(state) = layout.deficit {
        admittance_builder.insert(state, state)?;
    }
    Ok(Patterns {
        conductance,
        capacitance,
        admittance: Some(admittance_builder.finish()),
    })
}
