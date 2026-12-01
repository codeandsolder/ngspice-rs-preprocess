//! Independent high-precision projected `HiSIM2` channel witnesses.
use super::{TestResult, prepare_fixture};
use model_compact_intrinsic::{
    HiSim2ConductionDifferential, HiSim2DepletionConductionInput, HiSim2DepletionConductionPoint,
    HiSim2DepletionSheets, HiSim2ProjectedEndpoint,
};

const CARDS: [(&str, &str, usize); 15] = [
    (
        include_str!("../fixtures/hisim2/depletion_conduction/default.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/default.jac"),
        160,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/external_reset.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/external_reset.jac"),
        120,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/gdl_series.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/gdl_series.jac"),
        120,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/graded_hot.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/graded_hot.jac"),
        280,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/high_doping.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/high_doping.jac"),
        160,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/light.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/light.jac"),
        160,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/medium.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/medium.jac"),
        160,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/mobility_custom.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/mobility_custom.jac"),
        120,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/pmos_quantum.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/pmos_quantum.jac"),
        160,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/ptl_gdl.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/ptl_gdl.jac"),
        120,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/signed_parasitic.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/signed_parasitic.jac"),
        120,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/thick_low.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/thick_low.jac"),
        279,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/thin.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/thin.jac"),
        160,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/transport_custom_n.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/transport_custom_n.jac"),
        140,
    ),
    (
        include_str!("../fixtures/hisim2/depletion_conduction/transport_custom_p.txt"),
        include_str!("../fixtures/hisim2/depletion_conduction/transport_custom_p.jac"),
        140,
    ),
];

fn numbers(line: &str) -> Result<Vec<f64>, Box<dyn std::error::Error>> {
    Ok(line
        .split_whitespace()
        .map(str::parse::<f64>)
        .collect::<Result<Vec<_>, _>>()?)
}

const fn input(row: &[f64]) -> HiSim2DepletionConductionInput {
    HiSim2DepletionConductionInput {
        drain_v: row[0],
        drain_symmetry_v: row[1],
        body_symmetry_v: row[2],
        body_v: row[3],
        oxide_capacitance_f_m2: row[4],
        resistive_drain_v: row[5],
        source: HiSim2ProjectedEndpoint {
            potentials_v: [row[6], row[7], row[8]],
            fully_projected: row[13] > 0.,
        },
        drain: HiSim2ProjectedEndpoint {
            potentials_v: [row[9], row[10], row[11]],
            fully_projected: row[14] > 0.,
        },
        drain_quasi_fermi_v: row[12],
    }
}

const fn sheets(s: &HiSim2DepletionSheets) -> [HiSim2ConductionDifferential; 7] {
    [
        s.surface,
        s.electrons,
        s.surface_depletion,
        s.minority,
        s.film,
        s.substrate,
        s.front,
    ]
}

const fn fields(point: &HiSim2DepletionConductionPoint) -> [HiSim2ConductionDifferential; 30] {
    let source = sheets(&point.endpoints[0]);
    let drain = sheets(&point.endpoints[1]);
    [
        source[0],
        source[1],
        source[2],
        source[3],
        source[4],
        source[5],
        source[6],
        drain[0],
        drain[1],
        drain[2],
        drain[3],
        drain[4],
        drain[5],
        drain[6],
        point.parallel_sheets[0],
        point.parallel_sheets[1],
        point.channel_drop,
        point.smoothed_drop,
        point.drift_diffusion,
        point.mobility[0],
        point.mobility[1],
        point.mobility[2],
        point.currents[0],
        point.currents[1],
        point.currents[2],
        point.parasitic_current,
        point.total_current,
        point.corrected_current,
        point.charge_density[0],
        point.charge_density[1],
    ]
}

// The full reference is evaluated at exact binary64 coordinates; coefficients
// in the native setup differ by rounding. Keep a dimensioned absolute floor
// only for cancellation of independently rounded charge/current contributions.
const fn floor(field: usize) -> f64 {
    match field {
        16 | 17 => 1e-45,
        22..=27 => 1e-24,
        _ => 1e-25,
    }
}

fn residual_roundoff(row: &[f64]) -> [f64; 4] {
    let sheet = 8. * f64::EPSILON * row[48];
    let charge = row[15 + 14].abs();
    let residual_current = row[15 + 23].abs();
    // The local mobility changes with density as well as current's explicit
    // charge factor. For the nonnegative scattering controls in these cards,
    // a factor two bounds the resulting current sensitivity.
    let current = if charge > 0. {
        2. * sheet * residual_current / charge
    } else {
        0.
    };
    let total = row[15 + 26];
    let corrected = row[15 + 27];
    let correction = if total == 0. { 1. } else { corrected / total };
    [sheet, current, current, current * correction * correction]
}

fn value_roundoff(row: &[f64], field: usize) -> f64 {
    let bounds = residual_roundoff(row);
    match field {
        14 => bounds[0],
        23 => bounds[1],
        26 => bounds[2],
        27 => bounds[3],
        _ => 0.,
    }
}

#[test]
fn native_projected_channel_values() -> TestResult {
    let mut count = 0;
    let mut worst = 0_f64;
    let mut worst_absolute = [0_f64; 30];
    let mut failures = [0_usize; 30];
    let mut worst_failure = [0_f64; 30];
    for (card, (fixture, _, expected_rows)) in CARDS.into_iter().enumerate() {
        let (instance, rows) = prepare_fixture(fixture)?;
        let law = instance
            .depletion_conduction()
            .ok_or("missing depletion conduction law")?;
        assert_eq!(rows.lines().count(), expected_rows);
        for line in rows.lines() {
            let row = numbers(line)?;
            assert_eq!(row.len(), 49);
            let point = law
                .evaluate(input(&row))
                .map_err(|e| format!("card {card}: {line}: {e}"))?;
            for (j, (field, expected)) in fields(&point).into_iter().zip(&row[15..45]).enumerate() {
                let error = (field.value - expected).abs();
                let scale = field.value.abs().max(expected.abs());
                worst = worst.max(error / scale.max(floor(j)));
                worst_absolute[j] = worst_absolute[j].max(error);
                let limit = 5e-10_f64.mul_add(scale, floor(j) + value_roundoff(&row, j));
                if error > limit {
                    failures[j] += 1;
                    if error / limit > worst_failure[j] {
                        worst_failure[j] = error / limit;
                        eprintln!(
                            "value card {card} external {:?} field {j}: actual {:.17e}, expected {expected:.17e}, error {error:.17e}, limit {limit:.17e}",
                            &row[45..48],
                            field.value
                        );
                    }
                }
                count += 1;
            }
        }
    }
    assert_eq!(count, 71970);
    eprintln!("value failures by field {failures:?}; max limit ratios {worst_failure:?}");
    assert!(failures.into_iter().all(|n| n == 0));
    println!(
        "{count} independent local values; maximum relative error {worst:e}; absolute maxima {worst_absolute:?}"
    );
    Ok(())
}

#[test]
fn projected_channel_independent_partials() -> TestResult {
    let mut count = 0;
    let mut worst = 0_f64;
    let mut failures = [0_usize; 30];
    let mut worst_failure = [0_f64; 30];
    for (card, (_, fixture, _)) in CARDS.into_iter().enumerate() {
        let (instance, rows) = prepare_fixture(fixture)?;
        let law = instance
            .depletion_conduction()
            .ok_or("missing depletion conduction law")?;
        for line in rows.lines() {
            let row = numbers(line)?;
            assert_eq!(row.len(), 439);
            let actual = fields(&law.evaluate(input(&row))?);
            for axis in 0..13 {
                let coordinate_scale = row[axis].abs().max(if axis == 4 { 1e-3 } else { 0.1 });
                for (j, field) in actual.iter().enumerate() {
                    let expected = row[49 + axis * 30 + j];
                    let derivative = field.partials[axis];
                    let error = (derivative - expected).abs();
                    let scale = expected
                        .abs()
                        .max(derivative.abs())
                        .max(field.value.abs() / coordinate_scale)
                        .max(floor(j) / coordinate_scale);
                    worst = worst.max(error / scale);
                    if error > 5e-7 * scale {
                        failures[j] += 1;
                        if error / scale > worst_failure[j] {
                            worst_failure[j] = error / scale;
                            eprintln!(
                                "partial card {card} external {:?} field {j} axis {axis}: actual {derivative:.17e}, expected {expected:.17e}, scaled error {:.17e}",
                                &row[45..48],
                                error / scale
                            );
                        }
                    }
                    count += 1;
                }
            }
        }
    }
    assert_eq!(count, 60060);
    eprintln!("partial failures by field {failures:?}; max scaled errors {worst_failure:?}");
    assert!(failures.into_iter().all(|n| n == 0));
    println!("{count} independent local partials; maximum scaled error {worst:e}");
    Ok(())
}
