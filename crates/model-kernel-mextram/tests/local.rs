use model_kernel_api::{
    Result,
    taylor::arithmetic::{Scalar, Series},
};
use model_kernel_mextram::{CollectorBias, JunctionBias, Model, Polarity, Prepared};

const WIDTH: usize = 18;

fn model(polarity: Polarity, custom: bool) -> Model {
    let mut model = Model {
        polarity,
        ..Model::default()
    };
    if custom {
        let junction = &mut model.junctions;
        junction.pe = 0.31;
        junction.pc = 0.65;
        junction.xp = 0.17;
        junction.mc = 0.73;
        junction.xcje = 0.13;
        junction.xcjc = 0.28;
        junction.vde = 0.84;
        junction.vdc = 0.61;
        junction.cje = 112e-15;
        junction.cjc = 49e-15;
        model.substrate.ps = 0.42;
        model.substrate.vds = 0.55;
        model.substrate.cjs = 150e-15;
        model.base.xext = 0.22;
        model.resistances.rcv = 95.;
        model.resistances.scrcv = 870.;
        model.collector.ihc = 0.007;
        model.collector.axi = 0.12;
    }
    model
}

fn evaluate<S: Scalar>(prepared: &Prepared, bias: [S; 7]) -> Result<[S; WIDTH]> {
    let [be, side, bc, drop, ext, outer, sub] = bias;
    let temperature = prepared.at_temperature(S::constant(prepared.ambient()))?;
    let epi = prepared.epilayer(
        temperature,
        CollectorBias {
            base_contact: bc,
            epilayer: drop,
        },
    )?;
    let charges = prepared.depletion(
        temperature,
        JunctionBias {
            bulk_emitter: be,
            sidewall_emitter: side,
            base_contact: bc,
            extrinsic_collector: ext,
            external_collector: outer,
            substrate_collector: sub,
        },
        epi,
    )?;
    Ok([
        epi.current,
        epi.quasi_saturation_current,
        epi.injection_fraction,
        epi.base_density,
        epi.contact_density,
        epi.reverse_exponential,
        epi.charge_voltage,
        epi.charge_smoothing_width,
        epi.capacitance_ratio,
        charges.emitter_voltage,
        charges.collector_voltage,
        charges.bulk_emitter,
        charges.sidewall_emitter,
        charges.intrinsic_collector,
        charges.extrinsic_collector,
        charges.external_collector,
        charges.substrate_collector,
        charges.bulk_emitter_slope,
    ])
}

/// Independent Simpson quadrature of Eq. 4.99. The derivative of
/// 2p - ln(1+p) with respect to normalized junction bias is p, so
/// Ec/Vc1c2 is the mean carrier density along the epilayer. Unlike the
/// reference difference of two nearly equal square roots/logarithms,
/// this witness remains well conditioned in weak injection and at zero.
fn reverse_injection(prepared: &Prepared, bc: f64, drop: f64) -> Result<(f64, f64)> {
    const STEPS: u32 = 4096;
    let temperature = prepared.at_temperature(prepared.ambient())?;
    let mut density_sum = 0.;
    let mut slope_sum = 0.;
    for i in 0..=STEPS {
        let fraction = f64::from(i) / f64::from(STEPS);
        let bias = fraction.mul_add(drop, bc) - temperature.junction.vdc;
        let exponential = (bias / temperature.vt).exp();
        let density = 2. * exponential / (1. + 4.0_f64.mul_add(exponential, 1.).sqrt());
        let derivative = density * (1. + density) / 2.0_f64.mul_add(density, 1.);
        let weight: f64 = if i == 0 || i == STEPS {
            1.
        } else if i % 2 == 0 {
            2.
        } else {
            4.
        };
        density_sum = weight.mul_add(density, density_sum);
        slope_sum = weight.mul_add(derivative * fraction / temperature.vt, slope_sum);
    }
    let mean = density_sum / (3. * f64::from(STEPS));
    let mean_slope = slope_sum / (3. * f64::from(STEPS));
    Ok((mean / (1. + mean), mean_slope / (1. + mean).powi(2)))
}

#[test]
fn independent_local_points_and_jacobians() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let mut lines = include_str!("fixtures/local.tsv").lines();
    let header = lines.next().ok_or("missing local reference header")?;
    let names = header.split_whitespace().collect::<Vec<_>>();
    assert_eq!(names.len(), 11 + 3 * WIDTH);
    let mut failures = Vec::new();
    for line in lines {
        let row: Vec<_> = line.split_whitespace().collect();
        assert_eq!(row.len(), names.len());
        let polarity = if row[0] == "1" {
            Polarity::Npn
        } else {
            Polarity::Pnp
        };
        let prepared = model(polarity, row[3] == "custom")
            .prepare(row[1].parse::<f64>()? + 273.15, row[2].parse()?)?;
        let mut bias = [0.; 7];
        for (index, value) in bias.iter_mut().enumerate() {
            *value = row[4 + index].parse()?;
        }
        let actual = evaluate(&prepared, bias)?;
        let case = row[..11].join(" ");
        for direction in 0..3 {
            let mut germ = [Series::constant(0.); 7];
            for (index, value) in bias.iter().enumerate() {
                let slope = f64::from(u8::from(
                    (direction == 1 && index == 3) || (direction == 2 && index < 2),
                ));
                germ[index] = Series::from_coefficients([*value, slope])?;
            }
            let derivative = evaluate(&prepared, germ)?;
            for index in 0..WIDTH {
                let column = 11 + direction * WIDTH + index;
                let expected = if index == 2 && bias[3] <= 0. {
                    // The VA oracle's near-zero approximation and cancellation
                    // are not physical changes to the constitutive law.
                    let (fraction, slope) = reverse_injection(&prepared, bias[2], bias[3])?;
                    match direction {
                        0 => fraction,
                        1 => slope,
                        _ => 0.,
                    }
                } else {
                    row[column].parse::<f64>()?
                };
                let value = if direction == 0 {
                    actual[index]
                } else {
                    derivative[index].coefficient(1)
                };
                let point = actual[index];
                let tolerance = 1e-11_f64.mul_add(point.abs(), 5e-9 * expected.abs());
                if (value - expected).abs() > tolerance {
                    failures.push(format!(
                        "{case} {}: {value:.17e} vs {expected:.17e}, tolerance {tolerance:e}",
                        names[column]
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    Ok(())
}
