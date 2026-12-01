use model_compact_intrinsic::{
    Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4Revision, ParameterValue,
    PreparedBsim4NativeModel,
};

mod bsim4_fixture;
use bsim4_fixture::TestResult;

fn fields(model: &PreparedBsim4NativeModel) -> [(&'static str, f64); 8] {
    let oxide = model.physical_oxide;
    let [phi, gate, threshold, overdrive, centroid, iterations] =
        model.eot_extraction.map_or([0.; 6], |p| {
            [
                p.surface_potential_v,
                p.effective_gate_v,
                p.threshold_v,
                p.overdrive_v,
                p.centroid_m,
                f64::from(p.iterations),
            ]
        });
    [
        ("toxp", oxide.thickness_m),
        ("coxp", oxide.capacitance_f_per_m2),
        ("phi", phi),
        ("gate", gate),
        ("vth", threshold),
        ("overdrive", overdrive),
        ("centroid", centroid),
        ("iterations", iterations),
    ]
}

#[test]
fn exact_native_oxide_extraction_matches_independent_c() -> TestResult {
    let mut cases = 0;
    let mut comparisons = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/eot.tsv")) {
        let case = case?;
        let [l, w, nf] = case.geometry.ok_or("missing geometry")?;
        let model = Bsim4ModelDefaults::prepare(case.revision, case.model_inputs, 315.15)?;
        let instance = Bsim4InstanceDefaults::prepare(
            &model,
            [
                ("l", ParameterValue::Real(l)),
                ("w", ParameterValue::Real(w)),
                ("nf", ParameterValue::Real(nf)),
            ]
            .into_iter()
            .chain(case.instance_inputs),
            1.,
        )?;
        let group = model.prepare_native_model(&[instance], case.temperature)?;
        assert_eq!(group.channels.len(), 1);
        assert_eq!(case.expected.len(), 8);
        for ((name, actual), (reference, expected)) in fields(&group).into_iter().zip(case.expected)
        {
            assert_eq!(name, reference);
            let floor = match name {
                "toxp" | "centroid" => 1e-300,
                _ => 1.,
            };
            assert!(
                (actual - expected).abs() <= 2e-10 * expected.abs().max(floor),
                "{}/{}/{name}: {actual:.17e} != {expected:.17e}",
                case.revision.version(),
                case.label
            );
            comparisons += 1;
        }
        cases += 1;
    }
    assert_eq!(cases, 42);
    assert_eq!(comparisons, 336);
    Ok(())
}

#[test]
fn shared_model_oxide_uses_native_traversal_order() -> TestResult {
    for revision in [Bsim4Revision::V464, Bsim4Revision::V470] {
        let model = Bsim4ModelDefaults::prepare(
            revision,
            [
                ("mtrlmod", ParameterValue::Integer(1)),
                ("eot", ParameterValue::Real(1.5e-9)),
            ],
            300.15,
        )?;
        let first =
            Bsim4InstanceDefaults::prepare(&model, [("delvto", ParameterValue::Real(0.05))], 1.)?;
        let second =
            Bsim4InstanceDefaults::prepare(&model, [("delvto", ParameterValue::Real(0.2))], 1.)?;
        let a = model.prepare_native_model(std::slice::from_ref(&first), 300.15)?;
        let b = model.prepare_native_model(std::slice::from_ref(&second), 300.15)?;
        assert_ne!(
            a.physical_oxide.thickness_m.to_bits(),
            b.physical_oxide.thickness_m.to_bits()
        );
        let ab = model.prepare_native_model(&[first.clone(), second.clone()], 300.15)?;
        let ba = model.prepare_native_model(&[second, first], 300.15)?;
        assert_eq!(ab.physical_oxide, b.physical_oxide);
        assert_eq!(ba.physical_oxide, a.physical_oxide);
        assert_eq!(ab.channels, [a.channels[0].clone(), b.channels[0].clone()]);
        assert_eq!(ba.channels, [b.channels[0].clone(), a.channels[0].clone()]);
        assert!(model.prepare_native_model(&[], 300.15).is_err());
    }
    Ok(())
}
