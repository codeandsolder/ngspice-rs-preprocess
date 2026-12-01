//! Native setup allocation and source-terminal binding witnesses.
use model_compact_intrinsic::{
    BoundParameters, Bsim3SoiBodyMode, Bsim3SoiInternalNode, Bsim3SoiNode, ModelError,
    ModelVariant, ParameterScope, ParameterValue, PreparedBsim3SoiModel, prepare_bsim3_soi_model,
    prepare_bsim3_soi_occurrence,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn node_number(
    node: Bsim3SoiNode,
    internal: &[Bsim3SoiInternalNode],
) -> Result<i32, Box<dyn std::error::Error>> {
    Ok(match node {
        Bsim3SoiNode::Ground => 0,
        Bsim3SoiNode::External(position) => i32::try_from(position + 1)?,
        Bsim3SoiNode::Internal(role) => i32::try_from(
            8 + internal
                .iter()
                .position(|&n| n == role)
                .ok_or("unallocated node")?,
        )?,
    })
}

const fn allocation_name(role: Bsim3SoiInternalNode) -> &'static str {
    match role {
        Bsim3SoiInternalNode::DrainPrime => "drain",
        Bsim3SoiInternalNode::SourcePrime => "source",
        Bsim3SoiInternalNode::Body => "Body",
        Bsim3SoiInternalNode::Thermal => "Temp",
    }
}

fn case_model(
    variant: ModelVariant,
    body: i32,
    heat: i32,
    series: i32,
    rbody: f64,
) -> Result<PreparedBsim3SoiModel, Box<dyn std::error::Error>> {
    Ok(prepare_bsim3_soi_model(
        &BoundParameters::bind(
            variant,
            ParameterScope::Model,
            [
                ("rbody", ParameterValue::Real(rbody)),
                (
                    "rbsh",
                    ParameterValue::Real(if body == 2 { 20.0 } else { 0.0 }),
                ),
                ("shmod", ParameterValue::Integer(i32::from(heat != 0))),
                (
                    "rth0",
                    ParameterValue::Real(if heat == 2 { 1000.0 } else { 0.0 }),
                ),
                (
                    "rsh",
                    ParameterValue::Real(if series != 0 { 10.0 } else { 0.0 }),
                ),
            ],
        )?,
        300.15,
    )?)
}

fn compare_case(variant: ModelVariant, line: &str) -> TestResult {
    let fields: Vec<_> = line.split('\t').collect();
    assert_eq!(fields.len(), 15);
    let count = fields[0].parse()?;
    let body = fields[1].parse::<i32>()?;
    let heat = fields[2].parse::<i32>()?;
    let series = fields[3].parse::<i32>()?;
    let debug = fields[4].parse()?;
    let rbody = if body == 1 { 12.0 } else { 0.0 };
    let model = case_model(variant, body, heat, series, rbody)?;
    let mut instance = vec![
        ("nrd", ParameterValue::Real(f64::from(series & 1))),
        ("nrs", ParameterValue::Real(f64::from((series >> 1) & 1))),
        ("debug", ParameterValue::Integer(debug)),
    ];
    if fields[5] != "-" {
        instance.push(("tnodeout", ParameterValue::Flag(fields[5] == "1")));
    }
    let instance = BoundParameters::bind(variant, ParameterScope::Instance, instance)?;
    let prepared = prepare_bsim3_soi_occurrence(&model, &instance, 300.15, count)?;
    let topology = prepared.topology();
    let internal: Vec<_> = topology.internal_nodes().collect();
    let mut allocations: Vec<_> = internal.iter().copied().map(allocation_name).collect();
    allocations.extend(topology.debug_outputs());
    let mode = match topology.body_mode {
        Bsim3SoiBodyMode::Absent | Bsim3SoiBodyMode::Floating => 0,
        Bsim3SoiBodyMode::ResistiveTie => 1,
        Bsim3SoiBodyMode::IdealTie => 2,
    };
    let numbers = [
        node_number(topology.drain_prime, &internal)?,
        node_number(topology.source_prime, &internal)?,
        node_number(topology.body, &internal)?,
        node_number(topology.thermal.unwrap_or(Bsim3SoiNode::Ground), &internal)?,
        mode,
        i32::from(topology.body_mode == Bsim3SoiBodyMode::Floating),
    ];
    for (number, index) in numbers.into_iter().zip([6, 7, 8, 10, 11, 12]) {
        assert_eq!(
            number,
            fields[index].parse::<i32>()?,
            "{variant:?}: {line}, column {index}"
        );
    }
    if mode == 1 {
        assert_eq!(
            node_number(
                topology.body_contact.ok_or("missing active contact")?,
                &internal
            )?,
            fields[9].parse::<i32>()?,
            "{line}"
        );
    } else {
        assert_eq!(
            topology.body_contact, None,
            "inactive native pNode is not a physical coordinate"
        );
    }
    let slot = variant
        .parameter(ParameterScope::Model, "rbody")
        .ok_or("rbody")?
        .slot;
    let expected_body = fields[13].parse::<f64>()?;
    assert_eq!(
        prepared.model_parameters().get_slot(slot),
        Some(&ParameterValue::Real(expected_body))
    );
    assert_eq!(
        topology.body_resistance_defaulted,
        expected_body.to_bits() != rbody.to_bits()
    );
    assert_eq!(
        model.parameters().get_slot(slot),
        Some(&ParameterValue::Real(rbody)),
        "native override must remain local"
    );
    assert_eq!(topology.terminal_count, count);
    assert_eq!(allocations.join(","), fields[14], "{variant:?}: {line}");
    Ok(())
}

#[test]
fn native_terminal_topologies() -> TestResult {
    for (variant, fixture, count) in [
        (
            ModelVariant::Bsim3SoiFd,
            include_str!("fixtures/bsim3-soi-topology/55-topology.tsv"),
            147,
        ),
        (
            ModelVariant::Bsim3SoiDd,
            include_str!("fixtures/bsim3-soi-topology/56-topology.tsv"),
            147,
        ),
        (
            ModelVariant::Bsim3SoiPd,
            include_str!("fixtures/bsim3-soi-topology/57-topology.tsv"),
            435,
        ),
    ] {
        assert_eq!(fixture.lines().skip(1).count(), count);
        for line in fixture.lines().skip(1) {
            compare_case(variant, line)?;
        }
    }
    Ok(())
}

#[test]
fn rejects_unsupported_terminal_counts() -> TestResult {
    let variant = ModelVariant::Bsim3SoiPd;
    let model = prepare_bsim3_soi_model(
        &BoundParameters::bind(variant, ParameterScope::Model, [])?,
        300.15,
    )?;
    let instance = BoundParameters::bind(variant, ParameterScope::Instance, [])?;
    for count in [0, 3, 8, usize::MAX] {
        assert_eq!(
            prepare_bsim3_soi_occurrence(&model, &instance, 300.15, count),
            Err(ModelError::InvalidTerminalCount(count))
        );
    }
    Ok(())
}
