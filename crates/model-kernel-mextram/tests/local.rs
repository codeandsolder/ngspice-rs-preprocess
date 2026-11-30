use model_kernel_api::{
    Result,
    taylor::arithmetic::{Scalar, Series},
};
use model_kernel_mextram::{
    Avalanche, BaseBias, CollectorBias, JunctionBias, Model, Polarity, Prepared, ReverseBias,
    ReverseGain, SubstrateBias,
};

const WIDTH: usize = 48;

fn model(polarity: Polarity, variant: &str) -> Model {
    let mut model = Model {
        polarity,
        ..Model::default()
    };
    if variant == "custom" {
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
        model.base.deg = 0.04;
        model.base.xrec = 0.17;
        model.base.xibi = 0.28;
        model.charge.mtau = 1.3;
        model.charge.ke = 0.75;
        model.charge.xqb = 0.23;
        model.avalanche = Avalanche::Distributed;
        model.base.izeb = 2e-12;
        model.base.nzeb = 19.;
    }
    match variant {
        "basic" | "limited" | "unlimited" => {
            model.reverse_substrate = true;
            model.substrate.icss = 12e-18;
            model.reverse_gain = match variant {
                "basic" => ReverseGain::Basic,
                "limited" => ReverseGain::OhmicAsymptote,
                _ => ReverseGain::NoOhmicAsymptote,
            };
        }
        _ => {}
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
    let intrinsic = prepared.intrinsic(
        temperature,
        BaseBias {
            bulk_emitter: be,
            sidewall_emitter: side,
            base_resistance: side - be,
        },
        charges,
        epi,
        1e-13,
    )?;
    let reverse = prepared.reverse(
        temperature,
        ReverseBias {
            internal_base: ext,
            external_base: outer,
            substrate: Some(SubstrateBias {
                intrinsic_collector: sub,
                internal_buried_layer: sub - bc - (side - be) + ext,
                external_buried_layer: sub - bc - (side - be).offset(0.01) + outer,
            }),
        },
        1e-13,
    )?;
    let high_field = prepared.high_field(temperature, be, bc, charges, epi, intrinsic)?;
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
        intrinsic.forward_current,
        intrinsic.reverse_current,
        intrinsic.transfer_current,
        intrinsic.bulk_base_current,
        intrinsic.sidewall_base_current,
        intrinsic.nonideal_base_current,
        intrinsic.base_resistance,
        intrinsic.base_spreading_current,
        intrinsic.normalized_current_charge,
        intrinsic.normalized_base_charge,
        intrinsic.normalized_forward_density,
        intrinsic.normalized_reverse_density,
        intrinsic.emitter_storage,
        intrinsic.emitter_charge,
        intrinsic.forward_base_charge,
        intrinsic.reverse_base_charge,
        intrinsic.epilayer_charge,
        intrinsic.crowding_charge,
        reverse.nonideal_base_current,
        reverse.internal_base_current,
        reverse.external_base_current,
        reverse.internal_substrate_current,
        reverse.external_substrate_current,
        reverse.substrate_collector_current,
        reverse.internal_charge,
        reverse.external_charge,
        reverse.external_attenuation,
        high_field.avalanche_current,
        high_field.generation,
        high_field.tunneling_current,
    ])
}

/// Independent Simpson quadrature of Eq. 4.99. The derivative of
/// 2p - ln(1+p) with respect to normalized junction bias is p, so
/// Ec/Vc1c2 is the mean carrier density along the epilayer. Unlike the
/// reference difference of two nearly equal square roots/logarithms,
/// this witness remains well conditioned in weak injection and at zero.
fn reverse_injection(prepared: &Prepared, bc: f64, drop: f64) -> Result<[(f64, f64); 2]> {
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
    let fraction = mean / (1. + mean);
    let slope = mean_slope / (1. + mean).powi(2);
    let carrier = |voltage: f64| {
        let exponential = ((voltage - temperature.junction.vdc) / temperature.vt).exp();
        2. * exponential / (1. + 4.0_f64.mul_add(exponential, 1.).sqrt())
    };
    let base_density = carrier(bc + drop);
    let total_density = base_density + carrier(bc) + 2.;
    let density_slope =
        base_density * (1. + base_density) / (2.0_f64.mul_add(base_density, 1.) * temperature.vt);
    let storage_scale = 2. * temperature.storage.tepi * temperature.vt / temperature.resistance.rcv;
    let storage = storage_scale * fraction * total_density;
    let storage_slope = storage_scale * slope.mul_add(total_density, fraction * density_slope);
    Ok([(fraction, slope), (storage, storage_slope)])
}

/// Independent evaluation of the reverse tunneling law using quadrature of
/// 1-exprel(a) = `integral_0^1` (1-exp(a*t)) dt. This keeps the original
/// formula meaningful when the modified field diverges near zero.
fn tunneling_witness(prepared: &Prepared, bias: f64) -> Result<f64> {
    let temperature = prepared.at_temperature(prepared.ambient())?;
    let transport = temperature.transport;
    if bias >= 0. || transport.izeb == 0. || transport.nzeb == 0. {
        return Ok(0.);
    }
    let pe = prepared.model().junctions.pe;
    let vde = temperature.junction.vde;
    let normalized = bias / vde;
    let first = pe * (3. * normalized).mul_add(1. - pe, pe.mul_add(-pe, 1.));
    let modified_field = (6. * normalized * normalized).mul_add(-(pe - 1. + normalized), first)
        / (6. * (-normalized).powf(2. + pe));
    let scale = (2. - pe).exp2();
    let argument = scale * transport.nzeb * bias / (transport.vgzeb * modified_field);
    let cap = vde * (1. - 3_f64.powf(-pe.recip()));
    let limited = (0.1 * vde).mul_add(-((bias - cap) / (0.1 * vde)).exp().ln_1p(), bias);
    let field = (1. - limited / vde).powf(1. - pe);
    // Quadrature only at small arguments: the ordinary reference is
    // well conditioned outside this range.
    let remainder = if argument.abs() < 0.125 {
        const STEPS: u32 = 4096;
        let mut sum = 0.;
        for i in 0..=STEPS {
            let weight: f64 = if i == 0 || i == STEPS {
                1.
            } else if i % 2 == 0 {
                2.
            } else {
                4.
            };
            let sample = -((argument * f64::from(i)) / f64::from(STEPS)).exp_m1();
            sum = weight.mul_add(sample, sum);
        }
        sum / (3. * f64::from(STEPS))
    } else {
        1. - argument.exp_m1() / argument
    };
    let depth = -bias * remainder;
    Ok(transport.izeb
        * depth
        * field
        * (transport.nzeb * (1. - 0.5 * scale / field)).exp()
        * (pe - 1.).exp2()
        / vde)
}

fn tunneling_derivative(prepared: &Prepared, bias: f64) -> Result<f64> {
    if bias >= 0. || prepared.model().base.izeb == 0. || prepared.model().base.nzeb == 0. {
        return Ok(0.);
    }
    let step = bias.abs() * 1e-4;
    let outer = tunneling_witness(prepared, 2.0_f64.mul_add(step, bias))?
        - tunneling_witness(prepared, 2.0_f64.mul_add(-step, bias))?;
    let inner =
        tunneling_witness(prepared, bias + step)? - tunneling_witness(prepared, bias - step)?;
    Ok(8.0_f64.mul_add(inner, -outer) / (12. * step))
}

#[test]
fn independent_local_points_and_jacobians() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let mut lines = include_str!("fixtures/local.tsv").lines();
    let header = lines.next().ok_or("missing local reference header")?;
    let names = header.split_whitespace().collect::<Vec<_>>();
    assert_eq!(names.len(), 11 + 3 * WIDTH);
    let mut failures = Vec::new();
    let rows = lines
        .map(|line| line.split_whitespace().collect::<Vec<_>>())
        .collect::<Vec<_>>();
    for row in &rows {
        assert_eq!(row.len(), names.len());
        let polarity = if row[0] == "1" {
            Polarity::Npn
        } else {
            Polarity::Pnp
        };
        let prepared =
            model(polarity, row[3]).prepare(row[1].parse::<f64>()? + 273.15, row[2].parse()?)?;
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
                let expected = if matches!(index, 2 | 34) && bias[3] <= 0. {
                    // The VA oracle's near-zero approximation and cancellation
                    // are not physical changes to the constitutive law.
                    let (fraction, slope) =
                        reverse_injection(&prepared, bias[2], bias[3])?[usize::from(index == 34)];
                    match direction {
                        0 => fraction,
                        1 => slope,
                        _ => 0.,
                    }
                } else if index == 47 && bias[0] < 0. {
                    match direction {
                        0 => tunneling_witness(&prepared, bias[0])?,
                        1 => 0.,
                        _ => tunneling_derivative(&prepared, bias[0])?,
                    }
                } else if row[3] == "unlimited" && matches!(index, 42 | 43) {
                    // EXMOD=2 in §4.9.2 partitions charge like EXMOD=1,
                    // but with Fex=1. The released VA applies partitioning
                    // only for mode 1; use its matched mode-1 witness,
                    // dividing out the documented attenuation.
                    let limited = rows
                        .iter()
                        .find(|other| {
                            other[3] == "limited"
                                && other[..3] == row[..3]
                                && other[4..11] == row[4..11]
                        })
                        .ok_or("missing matched limited reference")?;
                    if index == 42 {
                        limited[column].parse::<f64>()?
                    } else {
                        // These two directions do not change B-C3 or S-C3.
                        limited[column].parse::<f64>()? / limited[11 + 44].parse::<f64>()?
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
