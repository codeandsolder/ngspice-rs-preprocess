//! Local constitutive assembly. Intrinsic, overlap, and junction derivatives
//! are evaluated at their own independent coordinate systems.

use super::{
    Bsim4Layout, Bsim4Prepared, domain,
    layout::{D, G, S},
    stamp::{Kind, Stamp},
};
use model_compact_intrinsic::{
    Bsim4Bias, Bsim4ChargePoint, Bsim4IntrinsicPoint, Bsim4NativeGateVoltages, Bsim4NativeNqsPoint,
    Jet, MosPolarity, PreparedBsim4NativeNqs,
};
use model_kernel_api::{
    Error, Result,
    residual::Incidence,
    taylor::{
        GuardRecorder,
        arithmetic::{DifferentiableScalar, Scalar},
    },
};

pub(super) fn polarity(prepared: &Bsim4Prepared) -> f64 {
    if prepared.physical.metadata().polarity == MosPolarity::Nmos {
        1.
    } else {
        -1.
    }
}

struct Coordinates<'a, T> {
    layout: Bsim4Layout,
    values: &'a [T],
    sign: f64,
}

impl<T: Scalar> Coordinates<'_, T> {
    fn drop(&self, a: usize, b: usize) -> T {
        (self.values[a] - self.values[b]).scale(self.sign)
    }

    fn intrinsic<const N: usize>(&self, axes: [usize; N]) -> Bsim4Bias<Jet<T, N>> {
        let [d, g, s, b] = self.layout.intrinsic;
        let seed = |value: T, coordinate| Jet {
            value,
            gradient: axes.map(|axis| T::constant(f64::from(axis == coordinate))),
        };
        Bsim4Bias {
            gate: seed(self.drop(g, s), 0),
            drain: seed(self.drop(d, s), 1),
            bulk: seed(self.drop(b, s), 2),
        }
    }

    fn derivative_axes<const N: usize>(&self, axes: [usize; N]) -> [super::stamp::Axis; N] {
        let all = self.layout.intrinsic_axes();
        axes.map(|axis| all[axis])
    }

    fn overlap(&self) -> Bsim4Bias<T> {
        let [d, _, s, b] = self.layout.intrinsic;
        Bsim4Bias {
            gate: self.drop(self.layout.overlap_gate, s),
            drain: self.drop(d, s),
            bulk: self.drop(b, s),
        }
    }
}

fn intrinsic_current<T: Scalar, const N: usize>(
    layout: Bsim4Layout,
    physical: &Bsim4IntrinsicPoint<Jet<T, N>>,
    stamp: &mut Stamp<'_>,
    delay: Option<f64>,
    axes: [super::stamp::Axis; N],
) -> Result<()> {
    let [d, g, s, b] = layout.intrinsic;
    let channel = &physical.channel;
    let gate = &physical.gate_tunneling;
    let edge = &physical.edge_leakage;
    let zero = Jet::constant(0.);
    let (ids, idb, isb) = if channel.saturation.transport.bias.reverse {
        (-channel.drain_current_a, zero, channel.substrate_current_a)
    } else {
        (channel.drain_current_a, channel.substrate_current_a, zero)
    };
    stamp.delay(delay);
    stamp.jet(Kind::Current, Incidence::branch(d, s), axes, ids)?;
    stamp.delay(None);
    for (a, z, current) in [
        (d, b, idb),
        (s, b, isb),
        (d, b, edge.drain_to_bulk_a),
        (s, b, edge.source_to_bulk_a),
        (g, d, gate.gate_to_drain_channel_a),
        (g, s, gate.gate_to_source_channel_a),
        (g, d, gate.gate_to_drain_edge_a),
        (g, s, gate.gate_to_source_edge_a),
        (g, b, gate.gate_to_bulk_accumulation_a),
        (g, b, gate.gate_to_bulk_inversion_a),
    ] {
        stamp.jet(Kind::Current, Incidence::branch(a, z), axes, current)?;
    }
    Ok(())
}

fn intrinsic_charge<T: Scalar, const N: usize>(
    layout: Bsim4Layout,
    charge: Bsim4ChargePoint<Jet<T, N>>,
    stamp: &mut Stamp<'_>,
    axes: [super::stamp::Axis; N],
) -> Result<()> {
    let [d, g, s, b] = layout.intrinsic;
    // The original source is the charge conservation reference, not a
    // mode-selected source or an extrinsic contact.
    for (row, value) in [(d, charge.drain), (g, charge.gate), (b, charge.bulk)] {
        stamp.jet(Kind::Charge, Incidence::branch(row, s), axes, value)?;
    }
    Ok(())
}

fn transient<T: DifferentiableScalar, const N: usize>(
    law: &PreparedBsim4NativeNqs,
    coordinates: &Coordinates<'_, T>,
    point: &Bsim4NativeNqsPoint<Jet<T, N>>,
    stamp: &mut Stamp<'_>,
    row: usize,
    axes: [super::stamp::Axis; N],
    first: bool,
) -> Result<()> {
    let layout = coordinates.layout;
    let [d, g, s, _] = layout.intrinsic;
    let normalized_deficit = coordinates.values[row].scale(coordinates.sign);
    let result = law
        .transient(point, Jet::constant_value(normalized_deficit))
        .map_err(|error| domain(&error))?;
    let state_slope = point
        .relaxation_rate_per_s
        .value
        .scale(PreparedBsim4NativeNqs::STATE_SCALE);
    for (kind, incidence, value, derivative) in [
        (
            Kind::Current,
            Incidence::Owned { row },
            result.state_current,
            state_slope,
        ),
        (
            Kind::Current,
            Incidence::branch(d, g),
            result.relaxation_currents.drain,
            state_slope * point.drain_fraction.value,
        ),
        (
            Kind::Current,
            Incidence::branch(s, g),
            result.relaxation_currents.source,
            state_slope * (T::constant(1.) - point.drain_fraction.value),
        ),
        (
            Kind::Charge,
            Incidence::Owned { row },
            result.state_charge,
            T::constant(PreparedBsim4NativeNqs::STATE_SCALE),
        ),
    ] {
        stamp.jet(kind, incidence, axes, value)?;
        if first {
            stamp.partial(kind, incidence, (row, None), derivative)?;
        }
    }
    Ok(())
}

fn intrinsic<T: DifferentiableScalar, const N: usize>(
    prepared: &Bsim4Prepared,
    coordinates: &Coordinates<'_, T>,
    stamp: &mut Stamp<'_>,
    guards: &mut GuardRecorder<'_>,
    seeds: [usize; N],
    first: bool,
) -> Result<()> {
    let layout = coordinates.layout;
    let axes = coordinates.derivative_axes(seeds);
    let [_, g, _, _] = layout.intrinsic;
    let bias = coordinates.intrinsic(seeds);
    let physical = prepared
        .physical
        .intrinsic()
        .evaluate(bias, guards)
        .map_err(|e| domain(&e))?;
    let gate = prepared
        .physical
        .gate()
        .evaluate(
            Bsim4NativeGateVoltages {
                external: Jet::constant(0.),
                midgate: Jet::constant(0.),
                intrinsic: Jet::constant(0.),
            },
            &physical.channel,
        )
        .map_err(|error| domain(&error))?;
    let nqs = if layout.deficit.is_some() && !stamp.is_ac()
        || stamp.is_ac() && prepared.physical.metadata().ac_nqs
    {
        let law = prepared
            .physical
            .nqs()
            .ok_or(Error::Schema("BSIM4 NQS law"))?;
        Some((
            law,
            law.evaluate(&physical, &gate, guards)
                .map_err(|error| domain(&error))?,
        ))
    } else {
        None
    };
    let delay = if stamp.is_ac() {
        nqs.as_ref()
            .map(|(_, point)| point.relaxation_rate_per_s.value.value())
    } else {
        None
    };
    intrinsic_current(layout, &physical, stamp, delay, axes)?;
    if stamp.is_ac() {
        if let Some((law, point)) = &nqs {
            let response = law.ac(point, &physical).map_err(|error| domain(&error))?;
            intrinsic_charge(layout, response.instantaneous_charges, stamp, axes)?;
            stamp.delay(delay);
            intrinsic_charge(layout, response.delayed_charges, stamp, axes)?;
            stamp.delay(None);
        } else {
            intrinsic_charge(layout, physical.charges, stamp, axes)?;
        }
        // The native AC load isolates the transient-only deficit coordinate,
        // even when ACNQS is disabled; it is not the transient DAE's AC stamp.
        if let Some(row) = layout.deficit {
            stamp.tie_ac_deficit(row)?;
        }
    } else if let Some(row) = layout.deficit {
        let (law, point) = nqs
            .as_ref()
            .ok_or(Error::Schema("BSIM4 transient deficit law"))?;
        transient(law, coordinates, point, stamp, row, axes, first)?;
    } else {
        intrinsic_charge(layout, physical.charges, stamp, axes)?;
    }
    series(prepared, coordinates, stamp, seeds, first)?;
    for (a, b, branch) in [
        (G, layout.overlap_gate, gate.external_branch),
        (layout.overlap_gate, g, gate.midgate_branch),
    ] {
        if let Some(branch) = branch {
            let drop = coordinates.drop(a, b);
            let incidence = Incidence::branch(a, b);
            stamp.jet(
                Kind::Current,
                incidence,
                axes,
                branch.conductance_s * Jet::constant_value(drop),
            )?;
            if first {
                stamp.partial(
                    Kind::Current,
                    incidence,
                    (a, Some(b)),
                    branch.conductance_s.value,
                )?;
            }
        }
    }
    Ok(())
}

fn series<T: DifferentiableScalar, const N: usize>(
    prepared: &Bsim4Prepared,
    coordinates: &Coordinates<'_, T>,
    stamp: &mut Stamp<'_>,
    seeds: [usize; N],
    first: bool,
) -> Result<()> {
    let layout = coordinates.layout;
    let axes = coordinates.derivative_axes(seeds);
    let [d, _, s, _] = layout.intrinsic;
    let drops = [coordinates.drop(D, d), coordinates.drop(S, s)];
    let series = prepared
        .physical
        .series()
        .evaluate(coordinates.intrinsic(seeds), drops.map(Jet::constant_value))
        .map_err(|e| domain(&e))?;
    for ((a, z), branch) in [(D, d), (S, s)].into_iter().zip(series) {
        if let Some(branch) = branch {
            let incidence = Incidence::branch(a, z);
            stamp.jet(Kind::Current, incidence, axes, branch.current_a)?;
            if first {
                stamp.partial(
                    Kind::Current,
                    incidence,
                    (a, Some(z)),
                    branch.conductance_s.value,
                )?;
            }
        }
    }
    Ok(())
}

fn extrinsic<T: DifferentiableScalar>(
    prepared: &Bsim4Prepared,
    coordinates: &Coordinates<'_, T>,
    stamp: &mut Stamp<'_>,
    guards: &mut GuardRecorder<'_>,
) -> Result<()> {
    let layout = coordinates.layout;
    let [d, _, s, b] = layout.intrinsic;
    let [db, sb] = layout.junction_bulk;
    let overlap = prepared
        .physical
        .intrinsic()
        .overlap()
        .evaluate(coordinates.overlap())
        .map_err(|e| domain(&e))?;
    for (row, branch) in [(d, overlap.drain), (s, overlap.source), (b, overlap.bulk)] {
        stamp.branch(
            Kind::Charge,
            layout.overlap_gate,
            row,
            branch.charge_c,
            branch.capacitance_f,
        )?;
    }
    let edges = [(db, d), (sb, s)];
    for (index, (bulk, terminal)) in edges.into_iter().enumerate() {
        let junction = prepared.physical.junctions().junctions[index]
            .evaluate_law(
                coordinates.drop(bulk, terminal),
                if index == 0 { 128 } else { 142 },
                guards,
            )
            .map_err(|e| domain(&e))?;
        stamp.branch(
            Kind::Current,
            bulk,
            terminal,
            junction.current_a,
            junction.conductance_s,
        )?;
        stamp.branch(
            Kind::Charge,
            bulk,
            terminal,
            junction.charge_c,
            junction.capacitance_f,
        )?;
    }
    for (bulk, terminal) in edges {
        stamp.branch(
            Kind::Current,
            bulk,
            terminal,
            coordinates.drop(bulk, terminal).scale(prepared.gmin),
            T::constant(prepared.gmin),
        )?;
    }
    Ok(())
}

fn body<T: Scalar>(
    prepared: &Bsim4Prepared,
    coordinates: &Coordinates<'_, T>,
    stamp: &mut Stamp<'_>,
) -> Result<()> {
    if let Some(body) = prepared.physical.body() {
        let branches = [
            body.external_to_prime,
            body.external_to_drain,
            body.external_to_source,
            body.prime_to_drain,
            body.prime_to_source,
        ];
        for ((a, b), branch) in coordinates.layout.body_edges().into_iter().zip(branches) {
            let value = branch
                .current(coordinates.drop(a, b))
                .map_err(|e| domain(&e))?;
            stamp.branch(
                Kind::Current,
                a,
                b,
                value,
                T::constant(branch.conductance_s),
            )?;
        }
    }
    Ok(())
}

pub(super) fn assemble<T: DifferentiableScalar>(
    prepared: &Bsim4Prepared,
    layout: Bsim4Layout,
    values: &[T],
    mut stamp: Stamp<'_>,
    guards: &mut GuardRecorder<'_>,
) -> Result<()> {
    if values.len() != layout.width {
        return Err(Error::Shape("BSIM4 coordinates"));
    }
    let coordinates = Coordinates {
        layout,
        values,
        sign: polarity(prepared),
    };
    intrinsic(prepared, &coordinates, &mut stamp, guards, [0, 1, 2], true)?;
    extrinsic(prepared, &coordinates, &mut stamp, guards)?;
    body(prepared, &coordinates, &mut stamp)?;
    stamp.finish()
}

/// A single-coordinate tile bounds the live high-order jet temporaries.
/// Primal values and guards are emitted only by the first tile; independent
/// extrinsic laws are evaluated once, outside the intrinsic derivative loop.
pub(super) fn assemble_tiled<T: DifferentiableScalar>(
    prepared: &Bsim4Prepared,
    layout: Bsim4Layout,
    values: &[T],
    mut stamp: Stamp<'_>,
    guards: &mut GuardRecorder<'_>,
) -> Result<()> {
    if values.len() != layout.width {
        return Err(Error::Shape("BSIM4 coordinates"));
    }
    let coordinates = Coordinates {
        layout,
        values,
        sign: polarity(prepared),
    };
    intrinsic(prepared, &coordinates, &mut stamp, guards, [0], true)?;
    extrinsic(prepared, &coordinates, &mut stamp, guards)?;
    body(prepared, &coordinates, &mut stamp)?;
    stamp.derivatives_only();
    for axis in [1, 2] {
        intrinsic(
            prepared,
            &coordinates,
            &mut stamp,
            &mut GuardRecorder::disabled(),
            [axis],
            false,
        )?;
    }
    stamp.finish()
}
