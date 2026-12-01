//! Native physical gate/body branch currents measured at converged operating points.
use model_compact_intrinsic::{
    BoundParameters, HiSimHvBodyConductances, ModelError, ModelVariant, ParameterScope,
    ParameterValue, PreparedHiSimHvModel, prepare_hisim_hv_gate_body, prepare_hisim_hv_instance,
    prepare_hisim_hv_model,
};
type TestResult = Result<(), Box<dyn std::error::Error>>;
const CARDS: [[f64; 4]; 4] = [
    [100., 50., 100., 200.],
    [5., 10., 20., 30.],
    [1e-5, 1e-4, 2e-4, 5e-4],
    [10., 0.02, 0.01, 0.005],
];

fn model(family: i32, polarity: i32, card: usize) -> Result<PreparedHiSimHvModel, ModelError> {
    let variant = if family == 1 {
        ModelVariant::HiSimHv1
    } else {
        ModelVariant::HiSimHv2
    };
    let [sheet, contact, drain, source] = CARDS[card];
    let mut fields = vec![
        (
            if polarity < 0 { "pmos" } else { "nmos" },
            ParameterValue::Flag(true),
        ),
        ("corg", ParameterValue::Integer(1)),
        ("corbnet", ParameterValue::Integer(1)),
        ("corsrd", ParameterValue::Integer(0)),
    ];
    fields.extend(
        [
            ("rshg", sheet),
            ("rbpb", contact),
            ("rbpd", drain),
            ("rbps", source),
            ("gbmin", 1e-7),
            ("xwd", 0.2e-6),
            ("xl", 0.1e-6),
            ("xw", 0.2e-6),
        ]
        .map(|(name, value)| (name, ParameterValue::Real(value))),
    );
    if family == 2 {
        fields.push(("cordrift", ParameterValue::Integer(0)));
    }
    prepare_hisim_hv_model(&BoundParameters::bind(
        variant,
        ParameterScope::Model,
        fields,
    )?)
}

fn close_branch(conductance: f64, first: f64, second: f64, expected: f64, row: &str) {
    let actual = conductance * (first - second);
    // Native voltage exports are rounded independently; include the explicit
    // subtraction roundoff bound rather than dividing by a tiny voltage drop.
    let voltage_roundoff = 16. * f64::EPSILON * first.abs().max(second.abs()) * conductance.abs();
    let tolerance = 2e-8f64.mul_add(actual.abs().max(expected.abs()), voltage_roundoff + 1e-16);
    assert!(
        (actual - expected).abs() <= tolerance,
        "{row}, actual {actual:e}, expected {expected:e}, bound {tolerance:e}"
    );
}

#[test]
fn native_gate_body_network() -> TestResult {
    let mut count = 0;
    for line in include_str!("fixtures/hisim-hv-gate-body-ngspice47.txt")
        .lines()
        .filter(|line| !line.starts_with('#'))
    {
        let mut fields = line.split_whitespace();
        let family = fields.next().ok_or("family")?.parse()?;
        let polarity = fields.next().ok_or("polarity")?.parse()?;
        let _temperature = fields.next().ok_or("temperature")?.parse::<f64>()?;
        let card = fields.next().ok_or("card")?.parse()?;
        let rest: [f64; 18] = fields
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "fixture width")?;
        let [
            length,
            width,
            multiplicity,
            fingers,
            contacts,
            gate_width,
            gate_length,
            vg,
            _vd,
            vb,
            ig,
            ib,
            ibd,
            ibs,
            gp,
            bp,
            db,
            sb,
        ] = rest;
        let model = model(family, polarity, card)?;
        let instance = prepare_hisim_hv_instance(
            &model,
            &BoundParameters::bind(
                model.variant(),
                ParameterScope::Instance,
                [
                    ("l", length),
                    ("w", width),
                    ("m", multiplicity),
                    ("nf", fingers),
                    ("ngcon", contacts),
                    ("xgw", gate_width),
                    ("xgl", gate_length),
                ]
                .map(|(name, value)| (name, ParameterValue::Real(value))),
            )?,
        )?;
        let network = prepare_hisim_hv_gate_body(&model, &instance)?;
        let gate = network.gate_siemens.ok_or("native gate branch missing")?;
        let body = network.body.ok_or("native body branches missing")?;
        for (conductance, first, second, current) in [
            (gate, vg, gp, ig),
            (body.contact_siemens, vb, bp, ib),
            (body.drain_siemens, bp, db, ibd),
            (body.source_siemens, bp, sb, ibs),
        ] {
            close_branch(conductance, first, second, current, line);
        }
        count += 1;
    }
    assert_eq!(count, 512);
    Ok(())
}

#[test]
fn allocated_branches_and_load_gates_are_distinct() -> TestResult {
    for variant in [ModelVariant::HiSimHv1, ModelVariant::HiSimHv2] {
        for model_enable in [0, 1] {
            let model = prepare_hisim_hv_model(&BoundParameters::bind(
                variant,
                ParameterScope::Model,
                [
                    ("corg", ParameterValue::Integer(model_enable)),
                    ("corbnet", ParameterValue::Integer(model_enable)),
                    ("rshg", ParameterValue::Real(10.)),
                ],
            )?)?;
            let instance = prepare_hisim_hv_instance(
                &model,
                &BoundParameters::bind(
                    variant,
                    ParameterScope::Instance,
                    [
                        ("corg", ParameterValue::Integer(1)),
                        ("corbnet", ParameterValue::Integer(1)),
                        ("rbpb", ParameterValue::Real(0.)),
                        ("rbpd", ParameterValue::Real(1e-4)),
                        ("rbps", ParameterValue::Real(-1.)),
                    ],
                )?,
            )?;
            let network = prepare_hisim_hv_gate_body(&model, &instance)?;
            let gate = network.gate_siemens.ok_or("allocated gate missing")?;
            assert_eq!(gate > 0., model_enable != 0);
            assert_eq!(
                network.body,
                Some(HiSimHvBodyConductances {
                    contact_siemens: 0.,
                    drain_siemens: 1000. * f64::from(model_enable),
                    source_siemens: 0.,
                })
            );
            let disabled = prepare_hisim_hv_instance(
                &model,
                &BoundParameters::bind(
                    variant,
                    ParameterScope::Instance,
                    [
                        ("corg", ParameterValue::Integer(0)),
                        ("corbnet", ParameterValue::Integer(0)),
                    ],
                )?,
            )?;
            let network = prepare_hisim_hv_gate_body(&model, &disabled)?;
            assert_eq!(network.gate_siemens, None);
            assert_eq!(network.body, None);
        }
    }
    Ok(())
}
