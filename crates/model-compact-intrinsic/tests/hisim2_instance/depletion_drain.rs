//! Independent `HiSIM2` depletion-mode effective drain voltage witnesses.
use super::{TestResult, prepare_fixture, source};
use model_compact_intrinsic::{
    HiSim2DepletionDrain, HiSim2DepletionDrainDifferential, HiSim2DepletionDrainInput,
    HiSim2DepletionDrainPoint, ParameterScope, prepare_hisim2_instance, prepare_hisim2_model,
};

const CARDS: [(&str, usize); 10] = [
    (
        include_str!("../fixtures/hisim2/depletion_drain/default.txt"),
        160,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_drain/thin.txt"),
        160,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_drain/medium.txt"),
        160,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_drain/high_doping.txt"),
        160,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_drain/light.txt"),
        160,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_drain/pmos_quantum.txt"),
        160,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_drain/thick_low.txt"),
        279,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_drain/graded_hot.txt"),
        280,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_drain/transport_custom_n.txt"),
        140,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_drain/transport_custom_p.txt"),
        140,
    ),
];

fn numbers(line: &str) -> Result<[f64; 10], Box<dyn std::error::Error>> {
    line.split_whitespace()
        .map(str::parse::<f64>)
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| format!("expected ten fields: {line}").into())
}

const fn input(values: [f64; 4]) -> HiSim2DepletionDrainInput {
    HiSim2DepletionDrainInput {
        drain_v: values[0],
        gate_v: values[1],
        body_v: values[2],
        oxide_capacitance_f_m2: values[3],
    }
}

const fn fields(point: HiSim2DepletionDrainPoint) -> [HiSim2DepletionDrainDifferential; 3] {
    [point.electrostatic, point.endpoint, point.resistive]
}

const fn partials(field: &HiSim2DepletionDrainDifferential) -> [f64; 4] {
    [
        field.d_drain,
        field.d_gate,
        field.d_body,
        field.d_oxide_capacitance,
    ]
}

#[test]
fn native_depletion_drain_maps() -> TestResult {
    let mut count = 0;
    let mut worst = 0_f64;
    for (card, (fixture, expected_rows)) in CARDS.into_iter().enumerate() {
        let (instance, rows) = prepare_fixture(fixture)?;
        let law = instance
            .depletion_drain()
            .ok_or("missing depletion drain law")?;
        assert_eq!(rows.lines().count(), expected_rows);
        for line in rows.lines() {
            let row = numbers(line)?;
            let point = law.evaluate(input([row[0], row[1], row[2], row[3]]))?;
            for (field, expected) in fields(point).into_iter().zip(&row[4..7]) {
                let error = (field.value_v - expected).abs();
                worst = worst.max(error);
                assert!(
                    error
                        <= (8. * f64::EPSILON)
                            .mul_add(expected.abs().max(field.value_v.abs()), 5e-14),
                    "card {card}: {line}: {:?} != {expected:e}",
                    field.value_v
                );
                assert!(field.value_v >= 0. && field.value_v <= row[0]);
                count += 1;
            }
        }
    }
    assert_eq!(count, 5397);
    println!("{count} native drain-map values; maximum error {worst:e} V");
    Ok(())
}

fn check_partials(
    law: &HiSim2DepletionDrain,
    coordinates: [f64; 4],
) -> Result<(usize, f64), Box<dyn std::error::Error>> {
    let actual = fields(law.evaluate(input(coordinates))?);
    if coordinates[0] <= 0.001 {
        for field in actual {
            assert_eq!(partials(&field), [1., 0., 0., 0.]);
            assert_eq!(field.value_v, coordinates[0]);
        }
        return Ok((12, 0.));
    }
    let mut worst = 0_f64;
    for axis in 0..4 {
        let scale = coordinates[axis]
            .abs()
            .max(if axis == 3 { 1e-3 } else { 0.1 });
        let h = if axis == 0 {
            (1e-6 * scale).min(0.25 * (coordinates[0] - 0.001))
        } else {
            1e-6 * scale
        };
        let mut high = coordinates;
        high[axis] += h;
        let mut low = coordinates;
        low[axis] -= h;
        let hi = fields(law.evaluate(input(high))?);
        let lo = fields(law.evaluate(input(low))?);
        for (index, ((field, hi), lo)) in actual.into_iter().zip(hi).zip(lo).enumerate() {
            let numeric = (hi.value_v - lo.value_v) / (high[axis] - low[axis]);
            let scale = numeric
                .abs()
                .max(partials(&field)[axis].abs())
                .max(field.value_v.abs() / scale)
                .max(1e-15);
            let error = (numeric - partials(&field)[axis]).abs() / scale;
            worst = worst.max(error);
            assert!(
                error <= 5e-6,
                "coords {coordinates:?}, map {index} axis {axis}: analytic {:e}, numeric {numeric:e}, scaled {error:e}",
                partials(&field)[axis]
            );
        }
    }
    Ok((12, worst))
}

#[test]
fn depletion_drain_analytic_partials() -> TestResult {
    let mut count = 0;
    let mut worst = 0_f64;
    for (fixture, _) in CARDS {
        let (instance, rows) = prepare_fixture(fixture)?;
        let law = instance
            .depletion_drain()
            .ok_or("missing depletion drain law")?;
        for line in rows.lines() {
            let row = numbers(line)?;
            let (n, error) = check_partials(&law, [row[0], row[1], row[2], row[3]])?;
            count += n;
            worst = worst.max(error);
        }
    }
    assert_eq!(count, 21588);
    println!("{count} drain-map derivative/identity checks; maximum scaled error {worst:e}");
    Ok(())
}

#[test]
fn depletion_drain_branch_and_domain() -> TestResult {
    let (instance, _) = prepare_fixture(CARDS[0].0)?;
    let law = instance
        .depletion_drain()
        .ok_or("missing depletion drain law")?;
    for drain in [0., 0.001_f64.next_down(), 0.001] {
        for field in fields(law.evaluate(input([drain, -2., -0.8, 0.011]))?) {
            assert_eq!(field.value_v, drain);
            assert_eq!(partials(&field), [1., 0., 0., 0.]);
        }
    }
    let above = law.evaluate(input([0.001_f64.next_up(), -2., -0.8, 0.011]))?;
    assert!(above.endpoint.value_v < 0.001);
    assert!(above.endpoint.d_gate > 0.);
    for invalid in [
        [-0.1, 0., 0., 0.01],
        [f64::NAN, 0., 0., 0.01],
        [0.2, f64::INFINITY, 0., 0.01],
        [0.2, 0., 0., 0.],
        [0.2, 0., f64::NAN, 0.01],
    ] {
        assert!(law.evaluate(input(invalid)).is_err());
    }
    let model = prepare_hisim2_model(&source(ParameterScope::Model, &[])?)?;
    let enhancement =
        prepare_hisim2_instance(&model, &source(ParameterScope::Instance, &[])?, 300.15)?;
    assert!(enhancement.depletion_drain().is_none());
    Ok(())
}
