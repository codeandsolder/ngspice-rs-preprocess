//! Independent native `HiSIM2` CODEP endpoint witnesses and implicit Jacobians.
use model_compact_intrinsic::{
    BoundParameters, HiSim2DepletionDifferential, HiSim2DepletionEndpoint, HiSim2DepletionInput,
    HiSim2DepletionPoint, HiSim2DepletionRegion, ModelVariant, ParameterScope, ParameterValue,
    PreparedHiSim2Instance, prepare_hisim2_instance, prepare_hisim2_model,
};

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;

struct Card {
    fixture: &'static str,
    expected_rows: usize,
    overrides: &'static [(&'static str, ParameterValue)],
}

const CARDS: [Card; 8] = [
    Card {
        fixture: include_str!("fixtures/hisim2/depletion/default.txt"),
        expected_rows: 320,
        overrides: &[],
    },
    Card {
        fixture: include_str!("fixtures/hisim2/depletion/thin.txt"),
        expected_rows: 320,
        overrides: &[("tndep", ParameterValue::Real(2e-8))],
    },
    Card {
        fixture: include_str!("fixtures/hisim2/depletion/medium.txt"),
        expected_rows: 320,
        overrides: &[
            ("tndep", ParameterValue::Real(8e-8)),
            ("ndepm", ParameterValue::Real(2e17)),
        ],
    },
    Card {
        fixture: include_str!("fixtures/hisim2/depletion/high_doping.txt"),
        expected_rows: 320,
        overrides: &[
            ("tndep", ParameterValue::Real(5e-8)),
            ("ndepm", ParameterValue::Real(8e17)),
            ("nsubc", ParameterValue::Real(2e17)),
        ],
    },
    Card {
        fixture: include_str!("fixtures/hisim2/depletion/light.txt"),
        expected_rows: 320,
        overrides: &[
            ("tndep", ParameterValue::Real(1.5e-7)),
            ("ndepm", ParameterValue::Real(3e16)),
            ("nsubc", ParameterValue::Real(8e16)),
        ],
    },
    Card {
        fixture: include_str!("fixtures/hisim2/depletion/pmos_quantum.txt"),
        expected_rows: 320,
        overrides: &[
            ("pmos", ParameterValue::Flag(true)),
            ("tndep", ParameterValue::Real(7e-8)),
            ("ndepm", ParameterValue::Real(1.5e17)),
            ("qme1", ParameterValue::Real(2e-9)),
            ("qme2", ParameterValue::Real(2.)),
            ("qme3", ParameterValue::Real(2e-10)),
        ],
    },
    Card {
        fixture: include_str!("fixtures/hisim2/depletion/thick_low.txt"),
        expected_rows: 558,
        overrides: &[
            ("tndep", ParameterValue::Real(1e-6)),
            ("ndepm", ParameterValue::Real(5e15)),
            ("nsubc", ParameterValue::Real(1e16)),
        ],
    },
    Card {
        fixture: include_str!("fixtures/hisim2/depletion/graded_hot.txt"),
        expected_rows: 560,
        overrides: &[
            ("tndep", ParameterValue::Real(4e-7)),
            ("ndepm", ParameterValue::Real(2e17)),
            ("ndepml", ParameterValue::Real(1.2)),
            ("ndepmlp", ParameterValue::Real(1.5)),
            ("nsubc", ParameterValue::Real(3e17)),
        ],
    },
];

fn prepare(
    temperature: f64,
    overrides: &[(&str, ParameterValue)],
    codep: i32,
) -> TestResult<PreparedHiSim2Instance> {
    let model = BoundParameters::bind(
        ModelVariant::HiSim2,
        ParameterScope::Model,
        [
            ("codep", codep),
            ("coadov", 0),
            ("coqy", 0),
            ("corecip", 0),
            ("corsrd", 0),
        ]
        .map(|(name, value)| (name, ParameterValue::Integer(value)))
        .into_iter()
        .chain(overrides.iter().cloned()),
    )?;
    let occurrence = BoundParameters::bind(
        ModelVariant::HiSim2,
        ParameterScope::Instance,
        [
            ("l", ParameterValue::Real(4e-7)),
            ("w", ParameterValue::Real(2e-6)),
        ],
    )?;
    Ok(prepare_hisim2_instance(
        &prepare_hisim2_model(&model)?,
        &occurrence,
        temperature,
    )?)
}

struct Witness {
    material: [f64; 6],
    law: HiSim2DepletionEndpoint,
    rows: &'static str,
}

impl Card {
    fn witness(&self) -> TestResult<Witness> {
        let (header, rows) = self
            .fixture
            .split_once("--\n")
            .ok_or("missing depletion rows")?;
        let mut lines = header.lines();
        let temperature = lines
            .next()
            .and_then(|line| line.strip_prefix("temperature "))
            .ok_or("missing temperature")?
            .parse()?;
        let material: [f64; 6] = numbers(
            lines
                .next()
                .and_then(|line| line.strip_prefix("material "))
                .ok_or("missing material")?,
        )?;
        let instance = prepare(temperature, self.overrides, 1)?;
        let channel = instance.channel();
        let film = channel
            .depletion_mode
            .ok_or("missing depletion preparation")?;
        let values = [
            film.layer_thickness_m,
            film.doping_m3,
            channel.doping.substrate_m3,
            channel.electrostatics.bulk_charge[0],
            channel.electrostatics.bulk_charge[1],
            film.potentials_v[1],
        ];
        for (actual, expected) in values.into_iter().zip(material) {
            assert!((actual - expected).abs() <= 2e-13 * actual.abs().max(expected.abs()));
        }
        Ok(Witness {
            material,
            law: instance
                .depletion_endpoint()
                .ok_or("missing endpoint law")?,
            rows,
        })
    }
}

fn numbers<const N: usize>(line: &str) -> TestResult<[f64; N]> {
    let values = line
        .split_whitespace()
        .map(str::parse::<f64>)
        .collect::<Result<Vec<_>, _>>()?;
    values
        .try_into()
        .map_err(|_| format!("expected {N} fields: {line}").into())
}

const fn input(values: [f64; 4]) -> HiSim2DepletionInput {
    HiSim2DepletionInput {
        body_v: values[0],
        gate_v: values[1],
        oxide_capacitance_f_m2: values[2],
        endpoint_v: values[3],
    }
}

const fn fields(point: &HiSim2DepletionPoint) -> [HiSim2DepletionDifferential; 7] {
    [
        point.poisson.surface,
        point.poisson.layer,
        point.poisson.junction,
        point.projected.surface,
        point.projected.layer,
        point.projected.junction,
        point.surface_charge_c_m2,
    ]
}

fn region(value: f64) -> TestResult<HiSim2DepletionRegion> {
    match value {
        1. => Ok(HiSim2DepletionRegion::Accumulation),
        2. => Ok(HiSim2DepletionRegion::DepletionOrInversion),
        3. => Ok(HiSim2DepletionRegion::FullyDepleted),
        _ => Err(format!("unknown native region {value}").into()),
    }
}

// Independently evaluate the original native dimensional residual, without
// the Rust solver's translated coordinates or completed-square expression.
fn native_ceiling(value: f64, bound: f64, delta: f64, power: i32) -> f64 {
    if value <= bound - delta {
        return value;
    }
    let ratio = (value - bound + delta) / delta;
    bound - delta + delta * ratio / (1. + ratio.powi(2 * power)).powf(1. / f64::from(2 * power))
}

fn residuals(
    material: [f64; 6],
    bias: HiSim2DepletionInput,
    point: &HiSim2DepletionPoint,
) -> [f64; 2] {
    const QE: f64 = 1.602_191_8e-19;
    const ESI: f64 = 1.034_943e-10;
    let [t, nd, ns, _, _, vbi] = material;
    let s = point.poisson.surface.value;
    let b = point.poisson.layer.value;
    let j = point.poisson.junction.value;
    let film_charge = QE * nd;
    let substrate_charge = QE * ns;
    let scale = film_charge * ESI * t * t;
    let quadratic = s.mul_add(s, (2. * j).mul_add(-s, j * j));
    let reference = (film_charge * film_charge).mul_add(
        t.powi(4),
        (4. * scale).mul_add(j + s, 4. * ESI * ESI * quadratic),
    ) / (8. * scale);
    let geometry = b - native_ceiling(reference, bias.endpoint_v, 0.12, 4);
    let drop = -native_ceiling(j - b, 0., 0.1, 2);
    let wd = native_ceiling((2. * ESI / film_charge * drop).sqrt(), t, 1e-8, 2);
    let ws = (2. * ESI / substrate_charge * (j - bias.body_v + vbi)).sqrt();
    let charge = (-substrate_charge).mul_add(
        ws,
        film_charge.mul_add(
            wd,
            bias.oxide_capacitance_f_m2
                .mul_add(bias.gate_v - s, point.surface_charge_c_m2.value),
        ),
    );
    [geometry, charge]
}

#[test]
fn native_depletion_endpoint_potentials_and_residuals() -> TestResult {
    let mut count = 0;
    let mut worst = 0_f64;
    let mut worst_residual = [0_f64; 2];
    let mut regions = [0_usize; 3];
    let mut full = 0;
    for (card, spec) in CARDS.iter().enumerate() {
        let witness = spec.witness()?;
        let mut rows = 0;
        for line in witness.rows.lines() {
            let row = numbers::<16>(line)?;
            let bias = input([row[0], row[1], row[2], row[3]]);
            let point = witness
                .law
                .evaluate(bias)
                .map_err(|e| format!("card {card}: {line}: {e}"))?;
            assert_eq!(point.region, region(row[10])?, "card {card}: {line}");
            assert_eq!(
                point.junction_fully_depleted,
                matches!(row[11], 1.),
                "card {card}: {line}"
            );
            full += usize::from(point.junction_fully_depleted);
            regions[match point.region {
                HiSim2DepletionRegion::Accumulation => 0,
                HiSim2DepletionRegion::DepletionOrInversion => 1,
                HiSim2DepletionRegion::FullyDepleted => 2,
            }] += 1;
            for (field, expected) in fields(&point).iter().zip(&row[4..10]) {
                let error = (field.value - expected).abs();
                worst = worst.max(error);
                assert!(
                    error
                        <= (8. * f64::EPSILON)
                            .mul_add(field.value.abs().max(expected.abs()), 5e-13),
                    "card {card}: {line}: {:?} != {expected:e}",
                    field.value
                );
                count += 1;
            }
            for (i, r) in residuals(witness.material, bias, &point)
                .into_iter()
                .enumerate()
            {
                worst_residual[i] = worst_residual[i].max(r.abs());
                let tolerance = if i == 0 {
                    5e-13
                } else {
                    5e-13 * bias.oxide_capacitance_f_m2
                };
                assert!(
                    r.abs() <= tolerance,
                    "card {card} residual {i}: {r:e}: {line}"
                );
            }
            rows += 1;
        }
        assert_eq!(rows, spec.expected_rows);
    }
    println!(
        "{count} native potential values; maximum error {worst:e} V; residual maxima {worst_residual:?}; region counts {regions:?}; fully depleted junctions {full}"
    );
    assert!(regions.into_iter().all(|n| n > 0));
    assert!(full > 0);
    Ok(())
}

#[test]
fn depletion_endpoint_implicit_partials() -> TestResult {
    let mut count = 0;
    let mut max_error = 0_f64;
    for (card, spec) in CARDS.iter().enumerate() {
        let witness = spec.witness()?;
        // Sample both source and drain from every fourth external-bias row.
        for (i, line) in witness
            .rows
            .lines()
            .enumerate()
            .filter(|(i, _)| (i / 2) % 4 == 0)
        {
            let row = numbers::<16>(line)?;
            let coordinates = [row[0], row[1], row[2], row[3]];
            let point = witness.law.evaluate(input(coordinates))?;
            let actual = fields(&point);
            for (index, field) in actual.iter().enumerate() {
                let expected = if index < 6 { 1. } else { 0. };
                let sum = field.partials[0] + field.partials[1] + field.partials[3];
                assert!(
                    (sum - expected).abs()
                        <= 8.
                            * f64::EPSILON
                            * (1. + field.partials[0].abs() + field.partials[1].abs())
                );
            }
            for axis in 0..4 {
                let scale = coordinates[axis]
                    .abs()
                    .max(if axis == 2 { 1e-3 } else { 0.1 });
                let h = 1e-6 * scale;
                let mut high = coordinates;
                let mut low = coordinates;
                high[axis] += h;
                low[axis] -= h;
                let hi = witness.law.evaluate(input(high))?;
                let lo = witness.law.evaluate(input(low))?;
                assert_eq!(hi.region, lo.region, "region boundary card {card} row {i}");
                assert_eq!(
                    hi.neutral_surface, lo.neutral_surface,
                    "guard boundary card {card} row {i}"
                );
                for (j, ((field, hi), lo)) in
                    actual.iter().zip(fields(&hi)).zip(fields(&lo)).enumerate()
                {
                    let numeric = (hi.value - lo.value) / (2. * h);
                    let error = (numeric - field.partials[axis]).abs()
                        / numeric
                            .abs()
                            .max(field.partials[axis].abs())
                            .max(field.value.abs() / scale)
                            .max(1e-15);
                    max_error = max_error.max(error);
                    assert!(
                        error <= 5e-6,
                        "card {card} row {i} field {j}:{axis}: analytic {:e}, numeric {numeric:e}, scaled {error:e}",
                        field.partials[axis]
                    );
                    count += 1;
                }
            }
        }
    }
    println!(
        "{count} independently finite-differenced endpoint partials; maximum scaled error {max_error:e}"
    );
    Ok(())
}

#[test]
fn depletion_neutral_guard_and_invalid_domains() -> TestResult {
    let law = CARDS[0].witness()?.law;
    // Independently computed neutral-film geometry root and charge-balanced
    // gate voltage; the original signed sqrt guard has no classical root here.
    let coordinates = [-0.3, -8.974_874_587_857_707e-9, 0.011_510_444_14, 0.];
    let point = law.evaluate(input(coordinates))?;
    assert!(point.neutral_surface);
    assert_eq!(point.poisson.surface.value, point.poisson.layer.value);
    assert!((point.poisson.layer.value + 8.974_874_569_019_127e-9).abs() < 2e-15);
    assert!(point.surface_charge_c_m2.value.abs() < 1e-15);
    for shift in [-1e-10, 1e-10] {
        let mut shifted = coordinates;
        shifted[1] += shift;
        let neighbor = law.evaluate(input(shifted))?;
        assert!(neighbor.neutral_surface);
        assert_eq!(neighbor.poisson.layer.value, point.poisson.layer.value);
        assert!(
            coordinates[2]
                .mul_add(
                    shift,
                    neighbor.surface_charge_c_m2.value - point.surface_charge_c_m2.value
                )
                .abs()
                < 1e-19
        );
    }
    for shift in [-1e-8, 1e-8] {
        let mut shifted = coordinates;
        shifted[1] += shift;
        assert!(!law.evaluate(input(shifted))?.neutral_surface);
    }
    for invalid in [
        [1., 0., 0.01, 0.],
        [-0.3, 1., 0., 0.],
        [-0.3, f64::NAN, 0.01, 0.],
        [-0.3, 1., 0.01, f64::INFINITY],
    ] {
        assert!(law.evaluate(input(invalid)).is_err());
    }
    assert!(prepare(300.15, &[], 0)?.depletion_endpoint().is_none());
    let normalized = prepare(300.15, &[("tndep", ParameterValue::Real(0.))], 1)?;
    let mode = normalized
        .channel()
        .depletion_mode
        .ok_or("missing depletion preparation")?;
    assert_eq!(mode.layer_thickness_m, 1e-7);
    assert!(normalized.depletion_endpoint().is_some());
    Ok(())
}

#[test]
fn depletion_endpoint_voltage_translation() -> TestResult {
    for spec in &CARDS {
        let law = spec.witness()?.law;
        for coordinates in [
            [-0.8, -1.2, 0.011, 0.],
            [-0.3, 1.3, 0.008, 0.2],
            [0.2, -0.5, 0.012, 0.05],
        ] {
            let base = law.evaluate(input(coordinates))?;
            for shift in [-1.25, 0.73] {
                let mut shifted = coordinates;
                for axis in [0, 1, 3] {
                    shifted[axis] += shift;
                }
                let point = law.evaluate(input(shifted))?;
                assert_eq!(base.region, point.region);
                assert_eq!(base.junction_fully_depleted, point.junction_fully_depleted);
                for (i, (a, b)) in fields(&base).into_iter().zip(fields(&point)).enumerate() {
                    let expected = if i < 6 { a.value + shift } else { a.value };
                    let floor = if i < 6 { 2e-13 } else { 2e-16 };
                    assert!((b.value - expected).abs() <= floor);
                }
            }
        }
    }
    Ok(())
}
