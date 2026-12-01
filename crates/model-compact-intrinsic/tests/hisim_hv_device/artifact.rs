use super::{TestResult, close, prepare, recipe, samples};
use model_compact_intrinsic::{HiSimHvGroup, HiSimHvKernel, HiSimHvNode, ParameterValue};
use model_kernel_api::{
    Artifact, EquationKind, PointBuffer, TemperatureContext,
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
        let candidate =
            artifact.prepare(&defaults, TemperatureContext::uniform(sample.temperature))?;
        let n = sample.values.len();
        let coordinates = &sample.values;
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
        }
        let mut buffer = PointBuffer::new(artifact.descriptor())?;
        artifact.evaluate(&candidate, coordinates, &mut buffer.point())?;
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
        artifact.evaluate_noise(&candidate, coordinates, 1e6, &mut sources)?;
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
    let mut tile = PreparedTile::new(
        &artifact,
        &[
            (&defaults, TemperatureContext::uniform(300.15)),
            (&defaults, TemperatureContext::uniform(300.15)),
        ],
    )?;
    let coordinates = [2., 5., 0., -0.5, 2., 5., 0., -0.5];
    let mut out = BatchOutput::new(artifact.descriptor(), 2)?;
    tile.evaluate(&coordinates, &mut out)?;
    let snapshot = |out: &BatchOutput| {
        [
            &out.current,
            &out.charge,
            &out.conductance,
            &out.capacitance,
            &out.residual,
        ]
        .map(|v| v.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
    };
    let before = snapshot(&out);
    let tolerances = out.tolerances.clone();
    let updates = [
        LaneUpdate {
            lane: 0,
            values: &changed,
            temperature: TemperatureContext::uniform(300.15),
        },
        LaneUpdate {
            lane: 1,
            values: &invalid,
            temperature: TemperatureContext::uniform(300.15),
        },
    ];
    assert!(tile.stage_replacements(&artifact, &updates).is_err());
    tile.evaluate(&coordinates, &mut out)?;
    assert_eq!(snapshot(&out), before);
    assert_eq!(out.tolerances, tolerances);
    drop(tile.stage_replacements(&artifact, &updates[..1])?);
    tile.evaluate(&coordinates, &mut out)?;
    assert_eq!(snapshot(&out), before);
    assert_eq!(out.tolerances, tolerances);
    tile.stage_replacements(&artifact, &updates[..1])?.commit();
    tile.evaluate(&coordinates, &mut out)?;
    let mut scalar = PointBuffer::new(artifact.descriptor())?;
    artifact.evaluate(
        &artifact.prepare(&changed, TemperatureContext::uniform(300.15))?,
        &coordinates[..4],
        &mut scalar.point(),
    )?;
    let point = scalar.point();
    let after = snapshot(&out);
    for (i, field) in [
        point.current,
        point.charge,
        point.conductance,
        point.capacitance,
        point.residual.values,
    ]
    .into_iter()
    .enumerate()
    {
        let n = field.len();
        assert_eq!(
            &after[i][..n],
            field.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
        assert_eq!(&after[i][n..], &before[i][n..]);
    }
    assert_eq!(&out.tolerances[..4], point.residual.tolerances);
    assert_eq!(&out.tolerances[4..], &tolerances[4..]);
    assert_ne!(&after[0][..4], &before[0][..4]);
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
    assert!(
        artifact
            .prepare(&candidate, TemperatureContext::uniform(300.15))
            .is_err()
    );
    Ok(())
}

#[test]
fn native_family_gmin_policy() -> TestResult {
    for family in [1, 2] {
        let (model, input) = recipe(family, 1, 0)?;
        let group = HiSimHvGroup::new(model, vec![input])?;
        let artifact = group.artifact(0, 0., [45; 16])?;
        let coords = [1., 5., 0., -0.25];
        let mut baseline = PointBuffer::new(artifact.descriptor())?;
        let mut changed = PointBuffer::new(artifact.descriptor())?;
        let gmin = 1e-4;
        artifact.evaluate(
            &artifact.prepare(&group.defaults(0.), TemperatureContext::uniform(300.15))?,
            &coords,
            &mut baseline.point(),
        )?;
        artifact.evaluate(
            &artifact.prepare(&group.defaults(gmin), TemperatureContext::uniform(300.15))?,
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

// At native equilibrium the relaxation residual is nearly zero, but
// its constituent state and equilibrium currents are individually finite.
#[test]
fn physical_contributions_preserve_nqs_cancellation() -> TestResult {
    use model_kernel_api::residual::{AbsoluteTolerance, Incidence};
    for sample in samples()?
        .into_iter()
        .filter(|s| s.card == 2 || s.card == 3 || s.card == 4)
    {
        let (artifact, defaults) = artifact_for(sample.family, sample.polarity, sample.card)?;
        let prepared =
            artifact.prepare(&defaults, TemperatureContext::uniform(sample.temperature))?;
        let coordinates = sample.values;
        let mut buffer = PointBuffer::new(artifact.descriptor())?;
        artifact.evaluate(&prepared, &coordinates, &mut buffer.point())?;
        let point = buffer.point();
        for (row, equation) in artifact.descriptor().equations.iter().enumerate() {
            if equation.kind != EquationKind::Internal {
                continue;
            }
            let terms = artifact
                .descriptor()
                .residual
                .terms()
                .iter()
                .zip(point.residual.values.iter())
                .filter_map(|(incidence, &value)| {
                    (*incidence == Incidence::Owned { row }).then_some(value)
                })
                .collect::<Vec<_>>();
            assert_eq!(terms.len(), 2);
            assert!(close(terms[0] + terms[1], point.current[row], 1e-8, 1e-13));
            if coordinates[row].abs() > 1e-24 {
                assert!(terms[0].abs() > point.current[row].abs());
                assert!(terms[0] * terms[1] < 0.);
            }
            assert_eq!(point.residual.tolerances[row], AbsoluteTolerance::KCL);
        }
    }
    Ok(())
}

#[test]
fn shared_reference_preserves_sub_ulp_heat_and_energy() -> TestResult {
    use model_compact_intrinsic::{prepare_hisim_hv_instance, prepare_hisim_hv_transport};
    use model_kernel_api::residual::Incidence;
    for family in [1, 2] {
        let sample = samples()?
            .into_iter()
            .find(|p| p.family == family && p.card == 2)
            .ok_or("missing thermal witness")?;
        let (artifact, defaults) = artifact_for(family, sample.polarity, sample.card)?;
        let (model, input) = recipe(family, sample.polarity, sample.card)?;
        let instance = prepare_hisim_hv_instance(&model, &input.parameters)?;
        let row = artifact
            .descriptor()
            .equations
            .iter()
            .position(|e| e.kind == EquationKind::Thermal)
            .ok_or("thermal row")?;
        let heat = artifact
            .descriptor()
            .residual
            .terms()
            .iter()
            .position(|term| *term == Incidence::Owned { row })
            .ok_or("conducted heat term")?;
        for reference_kelvin in [233.15, 300.15, 398.15] {
            for (ambient_rise, delta) in [(0., 1e-22), (2_f64.powi(-30), 2_f64.powi(-60))] {
                let temperature = TemperatureContext {
                    reference_kelvin,
                    ambient_rise,
                };
                let prepared = artifact.prepare(&defaults, temperature)?;
                let mut x = sample.values.clone();
                x[row] = ambient_rise + delta;
                assert_eq!((x[row] - ambient_rise).to_bits(), delta.to_bits());
                assert_eq!(
                    (reference_kelvin + x[row]).to_bits(),
                    temperature.ambient_kelvin().to_bits()
                );
                let mut out = PointBuffer::new(artifact.descriptor())?;
                artifact.evaluate(&prepared, &x, &mut out.point())?;
                let p = out.point();
                let network = prepare_hisim_hv_transport(
                    &model,
                    &instance,
                    temperature.ambient_kelvin(),
                    delta,
                )?
                .thermal_branch
                .ok_or("active thermal network")?;
                let energy = network.heat_capacity_j_per_kelvin * delta;
                assert!(energy > 0.);
                assert_eq!(p.charge[row].to_bits(), energy.to_bits());
                let conducted = p.residual.values[heat];
                assert!(conducted > 0.);
                assert_eq!(
                    conducted.to_bits(),
                    (network.conductance_w_per_kelvin * delta).to_bits()
                );
                let tile = PreparedTile::new(&artifact, &[(&defaults, temperature)])?;
                let mut batch = BatchOutput::new(artifact.descriptor(), 1)?;
                tile.evaluate(&x, &mut batch)?;
                assert_eq!(batch.charge[row].to_bits(), energy.to_bits());
                assert_eq!(batch.residual[heat].to_bits(), conducted.to_bits());
                // Zero rise has no conducted heat or stored thermal energy,
                // even though the same electrical point generates power.
                x[row] = ambient_rise;
                artifact.evaluate(&prepared, &x, &mut out.point())?;
                let zero = out.point();
                assert_eq!(zero.charge[row].abs().to_bits(), 0);
                assert_eq!(zero.residual.values[heat].abs().to_bits(), 0);
            }
        }
    }
    Ok(())
}
