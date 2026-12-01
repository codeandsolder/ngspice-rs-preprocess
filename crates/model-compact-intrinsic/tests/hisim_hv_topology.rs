//! Native topology inventories and exact optional terminal aliases.
use model_compact_intrinsic::{
    BoundParameters, HiSimHvNode as Node, HiSimHvOptionalTerminal as OptionalTerminal,
    HiSimHvTopology, ModelError, ModelVariant, ParameterScope, ParameterValue,
    PreparedHiSimHvInstance, PreparedHiSimHvModel, prepare_hisim_hv_explicit_series,
    prepare_hisim_hv_instance, prepare_hisim_hv_instances, prepare_hisim_hv_model,
    prepare_hisim_hv_topology,
};
type TestResult = Result<(), Box<dyn std::error::Error>>;
const CARDS: [[f64; 5]; 5] = [
    [0., 0., 0., 0., 0.],
    [0.002, 0.003, 0., 0., 0.],
    [0., 0., 0., 10., 0.],
    [0., 0., 0.002, 0., 0.01],
    [0., 0., 0., 0., 0.01],
];

const fn optional(value: i32) -> Result<OptionalTerminal, ModelError> {
    match value {
        0 => Ok(OptionalTerminal::Absent),
        1 => Ok(OptionalTerminal::Ground),
        2 => Ok(OptionalTerminal::Connected),
        _ => Err(ModelError::InvalidPhysicalParameter("fixture terminal")),
    }
}

fn node_mask(topology: HiSimHvTopology) -> i32 {
    let nqs = topology.nqs;
    [
        topology.drain_prime == Node::DrainPrime,
        topology.source_prime == Node::SourcePrime,
        topology.gate_prime == Node::GatePrime,
        topology.body_prime == Node::BodyPrime,
        topology.drain_body == Node::DrainBody,
        topology.source_body == Node::SourceBody,
        topology.temperature == Some(Node::Temperature),
        nqs.is_some_and(|nodes| nodes[0] == Node::InversionCharge),
        nqs.is_some_and(|nodes| nodes[1] == Node::BulkCharge),
    ]
    .into_iter()
    .enumerate()
    .fold(0, |mask, (bit, allocated)| {
        mask | (i32::from(allocated) << bit)
    })
}

type Row = [i32; 15];

fn prepare_model(row: &Row) -> Result<PreparedHiSimHvModel, Box<dyn std::error::Error>> {
    let [family, mode, drift, card, gate_sheet, nqs, ..] = *row;
    let variant = if family == 1 {
        ModelVariant::HiSimHv1
    } else {
        ModelVariant::HiSimHv2
    };
    let [rd, rs, rdvd, rsh, binning] = CARDS[usize::try_from(card)?];
    let mut fields = vec![
        ("corsrd", ParameterValue::Integer(mode)),
        ("conqs", ParameterValue::Integer(nqs)),
        ("cosym", ParameterValue::Integer(0)),
        ("corg", ParameterValue::Integer(1)),
        ("corbnet", ParameterValue::Integer(1)),
    ];
    fields.extend(
        [
            ("rd", rd),
            ("rs", rs),
            ("rdvd", rdvd),
            ("rsh", rsh),
            ("lrd", binning),
            ("lrs", binning),
            ("rdict1", 1.),
            ("rdict2", 1.),
            ("rdslp1", 0.),
            ("rdslp2", 0.),
            ("rshg", f64::from(gate_sheet)),
        ]
        .map(|(name, value)| (name, ParameterValue::Real(value))),
    );
    if family == 2 {
        fields.extend([
            ("cordrift", ParameterValue::Integer(drift)),
            ("nover", ParameterValue::Real(1e17)),
            ("loverld", ParameterValue::Real(5e-7)),
        ]);
    }
    Ok(prepare_hisim_hv_model(&BoundParameters::bind(
        variant,
        ParameterScope::Model,
        fields,
    )?)?)
}

fn bind_instance(model: &PreparedHiSimHvModel, row: &Row) -> Result<BoundParameters, ModelError> {
    let [_, _, _, _, _, _, sub, heat, gate, body, nrd, nrs, _, _, _] = *row;
    BoundParameters::bind(
        model.variant(),
        ParameterScope::Instance,
        [
            ("l", ParameterValue::Real(3e-6)),
            ("w", ParameterValue::Real(30e-6)),
            ("nf", ParameterValue::Real(3.)),
            ("nrd", ParameterValue::Real(f64::from(nrd))),
            ("nrs", ParameterValue::Real(f64::from(nrs))),
            ("cosubnode", ParameterValue::Integer(sub)),
            ("coselfheat", ParameterValue::Integer(heat)),
            ("corg", ParameterValue::Integer(gate)),
            ("corbnet", ParameterValue::Integer(body)),
        ],
    )
}

fn compare(
    model: &PreparedHiSimHvModel,
    instance: &PreparedHiSimHvInstance,
    row: &Row,
) -> TestResult {
    let [
        family,
        _,
        _,
        _,
        _,
        _,
        sub,
        heat,
        _,
        _,
        _,
        _,
        fifth,
        sixth,
        expected,
    ] = *row;
    let topology = prepare_hisim_hv_topology(model, instance, optional(fifth)?, optional(sixth)?)?;
    assert_eq!(node_mask(topology), expected, "{row:?} {topology:?}");
    if let Some(series) = prepare_hisim_hv_explicit_series(model, instance)? {
        assert_eq!(
            series.prime_nodes(),
            [
                topology.drain_prime == Node::DrainPrime,
                topology.source_prime == Node::SourcePrime
            ]
        );
    }
    assert_eq!(
        topology.substrate,
        match (sub, fifth, family) {
            (1, 1, _) | (0, 1, 1) => Some(Node::Ground),
            (1, 2, _) => Some(Node::External(4)),
            _ => None,
        }
    );
    assert_eq!(
        topology.temperature,
        match (heat, sub, fifth, sixth) {
            (0, _, _, _) => None,
            (1, 0, 2, 0) => Some(Node::External(4)),
            (1, 1, _, 2) => Some(Node::External(5)),
            _ => Some(Node::Temperature),
        }
    );
    Ok(())
}

#[test]
fn native_node_inventories() -> TestResult {
    let rows = include_str!("fixtures/hisim-hv-topology-ngspice47.txt")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| -> Result<Row, Box<dyn std::error::Error>> {
            Ok(line
                .split_whitespace()
                .map(str::parse)
                .collect::<Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| "fixture width")?)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut count = 0;
    for group in rows.chunk_by(|a, b| a[..6] == b[..6]) {
        let model = prepare_model(&group[0])?;
        // Native model instance lists are traversed in reverse card order.
        let inputs = group
            .iter()
            .rev()
            .map(|row| bind_instance(&model, row))
            .collect::<Result<Vec<_>, _>>()?;
        let instances = prepare_hisim_hv_instances(&model, &inputs)?;
        for (row, instance) in group.iter().zip(instances.iter().rev()) {
            compare(&model, instance, row)?;
            count += 1;
        }
    }
    assert_eq!(count, 3000);
    Ok(())
}

#[test]
fn reject_invalid_optional_terminal_positions() -> TestResult {
    for variant in [ModelVariant::HiSimHv1, ModelVariant::HiSimHv2] {
        let model =
            prepare_hisim_hv_model(&BoundParameters::bind(variant, ParameterScope::Model, [])?)?;
        let instance = prepare_hisim_hv_instance(
            &model,
            &BoundParameters::bind(
                variant,
                ParameterScope::Instance,
                [("cosubnode", ParameterValue::Integer(0))],
            )?,
        )?;
        for fifth in [
            OptionalTerminal::Absent,
            OptionalTerminal::Ground,
            OptionalTerminal::Connected,
        ] {
            for sixth in [OptionalTerminal::Ground, OptionalTerminal::Connected] {
                assert!(prepare_hisim_hv_topology(&model, &instance, fifth, sixth).is_err());
            }
        }
        let other =
            prepare_hisim_hv_model(&BoundParameters::bind(variant, ParameterScope::Model, [])?)?;
        assert!(matches!(
            prepare_hisim_hv_topology(
                &other,
                &instance,
                OptionalTerminal::Absent,
                OptionalTerminal::Absent
            ),
            Err(ModelError::MismatchedPreparedContext)
        ));
    }
    Ok(())
}
