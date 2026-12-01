use super::{TestResult, close, prepare, recipe, samples};
use model_compact_intrinsic::{HiSimHvGroup, HiSimHvKernel, HiSimHvNode, ParameterValue};
use model_kernel_api::{
    Artifact, EquationKind, PointBuffer,
    batch::{BatchOutput, LaneUpdate, PreparedTile},
    noise::{Injection, Sink, Source},
};
use std::sync::Arc;

#[derive(Default)]
struct Sources(Vec<(String, f64, Vec<Injection>)>);
impl Sink for Sources {
    fn push(&mut self, source: Source<'_>) -> model_kernel_api::Result<()> {
        self.0.push((
            source.name.to_owned(),
            source.density,
            source.injections.to_vec(),
        ));
        Ok(())
    }
}

fn artifact_for(
    family: i32,
    polarity: i32,
    card: usize,
) -> TestResult<(Arc<Artifact<HiSimHvKernel>>, Vec<f64>)> {
    let (model, input) = recipe(family, polarity, card)?;
    let group = HiSimHvGroup::new(model, vec![input])?;
    Ok((group.artifact(0, 0., [42; 16])?, group.defaults(0.)))
}

#[test]
fn artifact_matches_local_native_qualified_points() -> TestResult {
    for sample in samples()? {
        let device = prepare(sample.family, sample.polarity, sample.card)?;
        let (artifact, defaults) = artifact_for(sample.family, sample.polarity, sample.card)?;
        let candidate = artifact.prepare(&defaults, sample.temperature)?;
        let n = sample.values.len();
        let mut coordinates = sample.values.clone();
        let topology = device.topology();
        if let Some(thermal) = topology.temperature {
            let i = device
                .nodes()
                .iter()
                .position(|&node| node == thermal)
                .ok_or("thermal row")?;
            assert_eq!(
                artifact.descriptor().equations[i].kind,
                EquationKind::Thermal
            );
            coordinates[i] += sample.temperature;
        }
        let mut buffer = PointBuffer::new(n)?;
        artifact.evaluate(&candidate, &coordinates, &mut buffer.point())?;
        let point = buffer.point();
        let expected = device.evaluate_with_noise(&sample.values, sample.temperature, 1e6)?;
        for (i, row) in expected.rows().iter().enumerate() {
            assert!(close(point.current[i], row.residual.value, 1e-11, 1e-24));
            assert!(close(point.charge[i], row.storage.value, 1e-11, 1e-28));
            for j in 0..n {
                assert!(close(
                    point.conductance[i * n + j],
                    row.residual.gradient[j],
                    1e-10,
                    1e-20
                ));
                assert!(close(
                    point.capacitance[i * n + j],
                    row.storage.gradient[j],
                    1e-10,
                    1e-25
                ));
            }
        }
        let mut sources = Sources::default();
        artifact.evaluate_noise(&candidate, &coordinates, 1e6, &mut sources)?;
        let channel = expected.channel_noise.ok_or("channel noise")?;
        for (name, density, first, second) in [
            (
                "rd",
                expected.series_noise_a2_per_hz[0],
                topology.drain_prime,
                HiSimHvNode::External(0),
            ),
            (
                "rs",
                expected.series_noise_a2_per_hz[1],
                topology.source_prime,
                HiSimHvNode::External(2),
            ),
            (
                "id",
                channel.thermal,
                topology.drain_prime,
                topology.source_prime,
            ),
            (
                "flicker",
                channel.flicker,
                topology.drain_prime,
                topology.source_prime,
            ),
            (
                "ign",
                channel.induced_gate,
                topology.drain_prime,
                topology.source_prime,
            ),
        ] {
            let source = sources.0.iter().find(|source| source.0 == name);
            if density == 0. || first == second {
                assert!(source.is_none());
            } else {
                let (_, actual, injections) = source.ok_or("missing source")?;
                assert!(close(*actual, density, 1e-10, 1e-45));
                assert_eq!(injections.len(), 2);
                for (term, node, coefficient) in [
                    (injections[0], first, 1_f64),
                    (injections[1], second, -1_f64),
                ] {
                    assert_eq!(device.nodes()[term.row], node);
                    assert_eq!(term.re.to_bits(), coefficient.to_bits());
                    assert_eq!(term.im.to_bits(), 0_f64.to_bits());
                }
            }
        }
    }
    Ok(())
}

#[test]
fn group_batch_candidate_rollback() -> TestResult {
    let (model, input) = recipe(1, 1, 0)?;
    let group = HiSimHvGroup::new(model, vec![input.clone(), input])?;
    let artifact = group.artifact(1, 0., [43; 16])?;
    let defaults = group.defaults(0.);
    let slot = |name: &str| {
        artifact
            .descriptor()
            .parameters
            .iter()
            .position(|p| p.name == name)
            .ok_or("missing parameter")
    };
    let mut changed = defaults.clone();
    changed[slot("i1_w")?] *= 2.;
    let mut invalid = changed.clone();
    invalid[slot("i1_l")?] = -1.;
    let mut tile = PreparedTile::new(&artifact, &[(&defaults, 300.15), (&defaults, 300.15)])?;
    let coordinates = [2., 5., 0., -0.5, 2., 5., 0., -0.5];
    let mut out = BatchOutput::new(4, 2)?;
    tile.evaluate(&coordinates, &mut out)?;
    let before = out.current.clone();
    let updates = [
        LaneUpdate {
            lane: 0,
            values: &changed,
            ambient_kelvin: 300.15,
        },
        LaneUpdate {
            lane: 1,
            values: &invalid,
            ambient_kelvin: 300.15,
        },
    ];
    assert!(tile.stage_replacements(&artifact, &updates).is_err());
    tile.evaluate(&coordinates, &mut out)?;
    assert_eq!(
        out.current.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        before.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    );
    drop(tile.stage_replacements(&artifact, &updates[..1])?);
    tile.evaluate(&coordinates, &mut out)?;
    assert_eq!(
        out.current.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        before.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    );
    tile.stage_replacements(&artifact, &updates[..1])?.commit();
    tile.evaluate(&coordinates, &mut out)?;
    assert!(!close(out.current[0], before[0], 1e-6, 1e-15));
    assert_eq!(out.current[4].to_bits(), before[4].to_bits());
    let mut scalar = PointBuffer::new(4)?;
    artifact.evaluate(
        &artifact.prepare(&changed, 300.15)?,
        &coordinates[..4],
        &mut scalar.point(),
    )?;
    assert_eq!(
        out.current[..4]
            .iter()
            .map(|v| v.to_bits())
            .collect::<Vec<_>>(),
        scalar
            .point()
            .current
            .iter()
            .map(|v| v.to_bits())
            .collect::<Vec<_>>()
    );
    Ok(())
}

#[test]
fn earlier_occurrence_cannot_change_group_topology() -> TestResult {
    let (model, mut input) = recipe(1, 1, 1)?;
    // Instance-selected gate network; changing the first occurrence must be
    // rejected even when the artifact selects an unchanged second occurrence.
    input
        .parameters
        .assign("corg", ParameterValue::Integer(0))?;
    let group = HiSimHvGroup::new(model, vec![input.clone(), input])?;
    let artifact = group.artifact(1, 0., [44; 16])?;
    let mut candidate = group.defaults(0.);
    let slot = artifact
        .descriptor()
        .parameters
        .iter()
        .position(|p| p.name == "i0_corg")
        .ok_or("corg slot")?;
    candidate[slot] = 1.;
    assert!(artifact.prepare(&candidate, 300.15).is_err());
    Ok(())
}

#[test]
fn native_family_gmin_policy() -> TestResult {
    for family in [1, 2] {
        let (model, input) = recipe(family, 1, 0)?;
        let group = HiSimHvGroup::new(model, vec![input])?;
        let artifact = group.artifact(0, 0., [45; 16])?;
        let coords = [1., 5., 0., -0.25];
        let mut baseline = PointBuffer::new(4)?;
        let mut changed = PointBuffer::new(4)?;
        let gmin = 1e-4;
        artifact.evaluate(
            &artifact.prepare(&group.defaults(0.), 300.15)?,
            &coords,
            &mut baseline.point(),
        )?;
        artifact.evaluate(
            &artifact.prepare(&group.defaults(gmin), 300.15)?,
            &coords,
            &mut changed.point(),
        )?;
        let baseline = baseline.point();
        let changed = changed.point();
        let conductance = if family == 1 { 2. * gmin } else { 0. };
        let expected = [
            1.25 * conductance,
            0.,
            0.25 * conductance,
            -1.5 * conductance,
        ];
        for (i, expected) in expected.into_iter().enumerate() {
            assert!(close(
                changed.current[i] - baseline.current[i],
                expected,
                1e-10,
                1e-20
            ));
        }
        let mut jac = [0.; 16];
        for i in [0, 2] {
            jac[i * 4 + i] += conductance;
            jac[15] += conductance;
            jac[i * 4 + 3] -= conductance;
            jac[12 + i] -= conductance;
        }
        for (i, expected) in jac.into_iter().enumerate() {
            assert!(close(
                changed.conductance[i] - baseline.conductance[i],
                expected,
                1e-10,
                1e-20
            ));
        }
        assert_eq!(
            baseline
                .charge
                .iter()
                .map(|v| v.to_bits())
                .collect::<Vec<_>>(),
            changed
                .charge
                .iter()
                .map(|v| v.to_bits())
                .collect::<Vec<_>>()
        );
    }
    Ok(())
}
