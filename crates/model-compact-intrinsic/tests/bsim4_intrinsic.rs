use model_compact_intrinsic::{
    Bsim4Bias, Bsim4InstanceDefaults, Bsim4ModelDefaults, ParameterValue,
};
use model_kernel_api::taylor::{
    GuardRecorder, GuardTrace,
    arithmetic::{Scalar, Series},
};

mod bsim4_fixture;
use bsim4_fixture::TestResult;

fn conserve(values: [f64; 4], label: &str) {
    let scale = values.iter().map(|value| value.abs()).sum::<f64>();
    assert!(
        values.iter().sum::<f64>().abs() <= 8. * f64::EPSILON * scale,
        "{label}: {values:?}"
    );
}

fn same_coefficients<const N: usize>(actual: [&Series; N], expected: [&Series; N]) {
    for (a, b) in actual.into_iter().zip(expected) {
        for degree in 0..=2 {
            assert_eq!(
                a.coefficient(degree).to_bits(),
                b.coefficient(degree).to_bits()
            );
        }
    }
}
const fn channel_fields(
    point: &model_compact_intrinsic::Bsim4CurrentPoint<Series>,
) -> [&Series; 47] {
    [
        &point.saturation.transport.bias.drain_v,
        &point.saturation.transport.bias.effective_body_v,
        &point.saturation.transport.bias.surface_potential_v,
        &point.saturation.transport.bias.sqrt_surface_potential,
        &point.saturation.transport.bias.depletion_width_m,
        &point.saturation.transport.bias.short_channel_theta,
        &point.saturation.transport.bias.threshold_v,
        &point.saturation.transport.bias.subthreshold_factor,
        &point.saturation.transport.bias.noise_carrier_density,
        &point.saturation.transport.bias.effective_gate_source_v,
        &point.saturation.transport.bias.effective_gate_drain_v,
        &point.saturation.transport.bias.effective_gate_v,
        &point.saturation.transport.bias.effective_overdrive_v,
        &point.saturation.transport.effective_width_m,
        &point.saturation.transport.internal_resistance_ohm,
        &point.saturation.transport.internal_conductance_s,
        &point.saturation.transport.zero_overdrive_bulk_factor,
        &point.saturation.transport.bulk_factor,
        &point.saturation.transport.noise_bulk_factor,
        &point.saturation.transport.mobility_denominator,
        &point.saturation.transport.mobility_m2_per_vs,
        &point.saturation.transport.velocity_oxide_width,
        &point.saturation.transport.saturation_field_length_v,
        &point.saturation.lambda,
        &point.saturation.saturation_drain_v,
        &point.saturation.effective_drain_v,
        &point.saturation.excess_drain_v,
        &point.saturation.overshoot_factor,
        &point.saturation.saturation_field_v_per_m,
        &point.saturation.saturation_field_length_v,
        &point.saturation.saturation_early_v,
        &point.centroid_m,
        &point.effective_oxide_capacitance_f_per_m2,
        &point.beta_a_per_v2,
        &point.linear_conductance_s,
        &point.pocket_factor,
        &point.gate_early_factor,
        &point.clm_coefficient,
        &point.clm_early_v,
        &point.dibl_early_v,
        &point.dits_early_v,
        &point.scbe_early_v,
        &point.channel_conductance_s,
        &point.noise_conductance_s,
        &point.source_velocity_factor,
        &point.drain_current_a,
        &point.substrate_current_a,
    ]
}
fn compare_channel(
    actual: &model_compact_intrinsic::Bsim4CurrentPoint<Series>,
    expected: &model_compact_intrinsic::Bsim4CurrentPoint<Series>,
) {
    assert_eq!(
        actual.saturation.transport.bias.reverse,
        expected.saturation.transport.bias.reverse
    );
    same_coefficients(channel_fields(actual), channel_fields(expected));
}
fn compare_charges(
    actual: &model_compact_intrinsic::Bsim4ChargePoint<Series>,
    expected: &model_compact_intrinsic::Bsim4ChargePoint<Series>,
) {
    same_coefficients(
        [&actual.gate, &actual.drain, &actual.source, &actual.bulk],
        [
            &expected.gate,
            &expected.drain,
            &expected.source,
            &expected.bulk,
        ],
    );
}
fn compare_gate_tunneling(
    actual: &model_compact_intrinsic::Bsim4GateCurrentPoint<Series>,
    expected: &model_compact_intrinsic::Bsim4GateCurrentPoint<Series>,
) {
    same_coefficients(
        [
            &actual.accumulation_oxide_v,
            &actual.depletion_inversion_oxide_v,
            &actual.partition_coefficient,
            &actual.channel_current_a,
            &actual.gate_to_drain_channel_a,
            &actual.gate_to_source_channel_a,
            &actual.gate_to_drain_edge_a,
            &actual.gate_to_source_edge_a,
            &actual.gate_to_bulk_accumulation_a,
            &actual.gate_to_bulk_inversion_a,
        ],
        [
            &expected.accumulation_oxide_v,
            &expected.depletion_inversion_oxide_v,
            &expected.partition_coefficient,
            &expected.channel_current_a,
            &expected.gate_to_drain_channel_a,
            &expected.gate_to_source_channel_a,
            &expected.gate_to_drain_edge_a,
            &expected.gate_to_source_edge_a,
            &expected.gate_to_bulk_accumulation_a,
            &expected.gate_to_bulk_inversion_a,
        ],
    );
}
fn compare_edge_leakage(
    actual: &model_compact_intrinsic::Bsim4GidlPoint<Series>,
    expected: &model_compact_intrinsic::Bsim4GidlPoint<Series>,
) {
    same_coefficients(
        [&actual.drain_to_bulk_a, &actual.source_to_bulk_a],
        [&expected.drain_to_bulk_a, &expected.source_to_bulk_a],
    );
}

fn validate_assembly(
    point: &model_compact_intrinsic::Bsim4IntrinsicPoint<Series>,
    scalar: &model_compact_intrinsic::Bsim4IntrinsicPoint<f64>,
    trace: &GuardTrace,
    label: &str,
) {
    let currents = [
        point.currents.gate,
        point.currents.drain,
        point.currents.source,
        point.currents.bulk,
    ];
    let charges = [
        point.charges.gate,
        point.charges.drain,
        point.charges.source,
        point.charges.bulk,
    ];
    let scalar_currents = [
        scalar.currents.gate,
        scalar.currents.drain,
        scalar.currents.source,
        scalar.currents.bulk,
    ];
    conserve(scalar_currents, label);
    for degree in 0..=2 {
        conserve(currents.map(|v| v.coefficient(degree)), label);
        conserve(charges.map(|v| v.coefficient(degree)), label);
    }
    assert!(currents.iter().all(|v| v.is_finite()));
    let mut sites = std::collections::BTreeSet::new();
    assert_eq!(
        trace
            .records()
            .iter()
            .filter(|guard| guard.site == 0)
            .count(),
        1
    );
    for guard in trace.records() {
        assert!(
            sites.insert(guard.site),
            "duplicate site {} in {label}",
            guard.site
        );
    }
}

#[test]
fn shared_intrinsic_pipeline_retains_all_qualified_laws_and_guard_identity() -> TestResult {
    // Use all model variants from the independently qualified downstream
    // stages, including material-wide EOT, CV, leakage and overlap options.
    let fixtures = [
        include_str!("fixtures/bsim4/current.tsv"),
        include_str!("fixtures/bsim4/gate_current.tsv"),
        include_str!("fixtures/bsim4/gidl.tsv"),
        include_str!("fixtures/bsim4/charge.tsv"),
        include_str!("fixtures/bsim4/overlap.tsv"),
    ];
    let mut cases = 0;
    for fixture in fixtures {
        for case in bsim4_fixture::cases(fixture) {
            let case = case?;
            let [length, width, nf] = case.geometry.ok_or("missing geometry")?;
            let model = Bsim4ModelDefaults::prepare(case.revision, case.model_inputs, 315.15)?;
            let instance = Bsim4InstanceDefaults::prepare(
                &model,
                [
                    ("l", ParameterValue::Real(length)),
                    ("w", ParameterValue::Real(width)),
                    ("nf", ParameterValue::Real(nf)),
                ]
                .into_iter()
                .chain(case.instance_inputs),
                1.,
            )?;
            let instances = std::slice::from_ref(&instance);
            let intrinsic = model.prepare_native_intrinsic(instances, case.temperature)?;
            let current = model.prepare_native_currents(instances, case.temperature)?;
            let charge = model.prepare_native_charges(instances, case.temperature)?;
            let gate = instance.prepare_gate_current(case.temperature)?;
            let leakage = instance.prepare_gidl(case.temperature)?;
            let overlap = instance.prepare_overlap(case.temperature)?;
            assert_eq!(intrinsic[0].overlap(), &overlap);
            assert!(!case.expected.is_empty(), "{}", case.label);
            for [vg, vd, vb] in [
                [-0.2, 0.7, -0.4],
                [0.9, 1.2, -0.3],
                [1.2, -0.8, -1.],
                [0.6, 0., 0.],
            ] {
                let voltages = Bsim4Bias {
                    gate: vg,
                    drain: vd,
                    bulk: vb,
                };
                let scalar = intrinsic[0].evaluate(voltages, &mut GuardRecorder::disabled())?;
                let bias = Bsim4Bias {
                    gate: Series::from_coefficients([vg, 0.023, 0.001])?,
                    drain: Series::from_coefficients([vd, -0.017, 0.002])?,
                    bulk: Series::from_coefficients([vb, 0.011, -0.003])?,
                };
                let mut trace = GuardTrace::default();
                let point = intrinsic[0].evaluate(bias, &mut GuardRecorder::new(&mut trace))?;
                compare_channel(
                    &point.channel,
                    &current[0].evaluate(bias, &mut GuardRecorder::disabled())?,
                );
                compare_charges(
                    &point.charges,
                    &charge[0].evaluate(bias, &mut GuardRecorder::disabled())?,
                );
                compare_gate_tunneling(
                    &point.gate_tunneling,
                    &gate.evaluate(bias, &mut GuardRecorder::disabled())?,
                );
                compare_edge_leakage(
                    &point.edge_leakage,
                    &leakage.evaluate(bias, &mut GuardRecorder::disabled())?,
                );
                validate_assembly(&point, &scalar, &trace, case.label);
                cases += 1;
            }
        }
    }
    assert_eq!(cases, 1544);
    Ok(())
}
