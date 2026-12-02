//! Test the shared generalized equation representation, not a second device law.

use model_kernel_api::TemperatureContext as Temp;
use std::sync::Arc;

use model_kernel_api::{
    Binding, EquationKind, Error, PointBuffer, Result,
    batch::{BatchOutput, LaneUpdate, PreparedTile},
    noise::{Sink, Source},
};
use model_kernel_vdmos::{Bias, Instance, Model, Polarity, QuasiSaturation, artifact::artifact};

fn close(actual: f64, expected: f64, atol: f64, rtol: f64) {
    assert!(
        (actual - expected).abs() <= rtol.mul_add(actual.abs().max(expected.abs()), atol),
        "actual={actual:e}, expected={expected:e}"
    );
}

fn model(polarity: Polarity) -> Model {
    let mut model = Model::defaults(polarity);
    model.channel.lambda = 0.01;
    model.channel.tcvth = -0.003 * polarity.sign();
    model.series.rd = 0.04;
    model.series.rs = 0.02;
    model.series.rg = 2.;
    model.series.rb = 0.015;
    model.series.trd1 = 0.003;
    model.series.quasi_saturation = Some(QuasiSaturation { rq: 0.02, vq: 2. });
    model.diode.tt = 80e-9;
    model.diode.vp = 0.2;
    model.diode.ttt1 = 0.001;
    model.noise.kf = 1e-25;
    model
}

#[test]
fn generalized_jacobian_matches_numerical_derivatives()
-> std::result::Result<(), Box<dyn std::error::Error>> {
    for polarity in [Polarity::N, Polarity::P] {
        for thermal in [false, true] {
            let model = Arc::new(model(polarity).prepare()?);
            let artifact = artifact(Arc::clone(&model), thermal, [7; 16])?;
            let prepared = artifact.prepare(&[1.5], Temp::uniform(310.))?;
            let descriptor = artifact.descriptor();
            let width = descriptor.equations.len();
            let sign = polarity.sign();
            let coordinates: Vec<_> = descriptor
                .equations
                .iter()
                .map(|row| {
                    Ok(match row.name.as_str() {
                        "drain" => 2. * sign,
                        "gate" => 5.1 * sign,
                        "source" => 0.,
                        "drain_prime" => 1.9 * sign,
                        "gate_prime" => 5. * sign,
                        "source_prime" => 0.1 * sign,
                        "body_prime" => 0.02 * sign,
                        "junction" => 30.,
                        "case" => 10.,
                        "recovery" => 1e-8,
                        name => return Err(Error::Domain(format!("unexpected row: {name}"))),
                    })
                })
                .collect::<Result<Vec<_>>>()?;
            assert_eq!(
                descriptor
                    .equations
                    .iter()
                    .filter(|e| e.binding == Binding::Terminal)
                    .count(),
                if thermal { 5 } else { 3 }
            );
            let mut nominal = PointBuffer::new(artifact.descriptor())?;
            artifact.evaluate(&prepared, &coordinates, &mut nominal.point())?;
            let mut perturbed = coordinates.clone();
            let mut plus = PointBuffer::new(artifact.descriptor())?;
            let mut minus = PointBuffer::new(artifact.descriptor())?;
            for (column, equation) in descriptor.equations.iter().enumerate() {
                let step = match equation.kind {
                    EquationKind::Electrical => 1e-6,
                    EquationKind::Thermal => 1e-3,
                    EquationKind::Internal => 1e-11,
                };
                perturbed[column] = coordinates[column] + step;
                artifact.evaluate(&prepared, &perturbed, &mut plus.point())?;
                perturbed[column] = coordinates[column] - step;
                artifact.evaluate(&prepared, &perturbed, &mut minus.point())?;
                perturbed[column] = coordinates[column];
                let center = nominal.point();
                let pos = plus.point();
                let neg = minus.point();
                for row in 0..width {
                    let numeric_f = (pos.current[row] - neg.current[row]) / (2. * step);
                    let numeric_q = (pos.charge[row] - neg.charge[row]) / (2. * step);
                    // Use a rounding bound based on the actual differenced
                    // values, not a fixed relaxed Jacobian tolerance.
                    let f_round =
                        16. * f64::EPSILON * (pos.current[row].abs() + neg.current[row].abs())
                            / step;
                    let q_round =
                        16. * f64::EPSILON * (pos.charge[row].abs() + neg.charge[row].abs()) / step;
                    close(
                        descriptor
                            .residual
                            .conductance()
                            .value(center.conductance, row, column)?,
                        numeric_f,
                        f_round + 1e-9,
                        2e-5,
                    );
                    close(
                        descriptor
                            .residual
                            .capacitance()
                            .value(center.capacitance, row, column)?,
                        numeric_q,
                        q_round + 1e-16,
                        2e-5,
                    );
                }
            }
            // Independent gauge shift of every electrical potential.
            for (value, equation) in perturbed.iter_mut().zip(&descriptor.equations) {
                if equation.kind == EquationKind::Electrical {
                    *value += 0.75;
                }
            }
            artifact.evaluate(&prepared, &perturbed, &mut plus.point())?;
            for (actual, expected) in plus
                .point()
                .current
                .iter()
                .zip(nominal.point().current.iter())
            {
                close(*actual, *expected, 1e-12, 1e-12);
            }
        }
    }
    Ok(())
}

#[test]
fn recovery_row_transformation_preserves_physical_current()
-> std::result::Result<(), Box<dyn std::error::Error>> {
    for polarity in [Polarity::N, Polarity::P] {
        let mut m = Model::defaults(polarity);
        m.diode.tt = 100e-9;
        m.diode.vp = 0.3;
        m.diode.ttt1 = 0.002;
        let model = Arc::new(m.prepare()?);
        let artifact = artifact(Arc::clone(&model), true, [9; 16])?;
        let instance = artifact.prepare(&[2.], Temp::uniform(300.))?;
        let width = artifact.descriptor().equations.len();
        let idx = |name: &str| {
            artifact
                .descriptor()
                .equations
                .iter()
                .position(|eq| eq.name == name)
                .ok_or(Error::Shape("missing test coordinate"))
        };
        let mut x = vec![0.; width];
        let sign = polarity.sign();
        x[idx("drain")?] = -0.55 * sign;
        x[idx("gate")?] = -sign;
        x[idx("junction")?] = 30.;
        x[idx("case")?] = 10.;
        x[idx("recovery")?] = 2e-9;
        let raw = model
            .bind(Instance {
                multiplier: 2.,
                self_heating: true,
            })?
            .evaluate(Bias {
                vgs: -sign,
                vds: -0.55 * sign,
                vds_external: -0.55 * sign,
                vdiode: 0.55 * sign,
                recovery_node: 2e-9,
                temperature: 330.,
            })?;
        let recovery = raw.diode.recovery.ok_or(Error::Shape("missing recovery"))?;
        let mut out = PointBuffer::new(artifact.descriptor())?;
        artifact.evaluate(&instance, &x, &mut out.point())?;
        let point = out.point();
        let expected_source = raw.series.shunt.mul_add(
            -x[idx("drain")?],
            recovery.diode_charge_rate_gain.mul_add(
                -recovery.residual,
                raw.diode.current.value - raw.channel.value,
            ),
        );
        close(point.current[idx("source")?], expected_source, 1e-14, 1e-12);
        close(
            point.current[idx("recovery")?],
            recovery.residual,
            1e-18,
            1e-12,
        );
        close(
            point.charge[idx("recovery")?],
            recovery.stored_charge.value,
            1e-24,
            1e-12,
        );
        // At a converged recovery equation dQs/dt=-Fq. The row
        // transformation is exact even when the gain varies with temperature.
        close(
            raw.series.shunt.mul_add(
                x[idx("drain")?],
                point.current[idx("source")?] + raw.channel.value,
            ),
            recovery
                .diode_charge_rate_gain
                .mul_add(-recovery.residual, raw.diode.current.value),
            1e-14,
            1e-12,
        );
    }
    Ok(())
}

#[derive(Default)]
struct Collect(Vec<(String, f64)>);
impl Sink for Collect {
    fn push(&mut self, source: Source<'_>) -> Result<()> {
        assert_eq!(source.injections.len(), 2);
        self.0.push((source.name.into(), source.density));
        Ok(())
    }
}

#[test]
fn artifact_tiles_and_noise_preserve_native_model_laws()
-> std::result::Result<(), Box<dyn std::error::Error>> {
    let model = Arc::new(Model::defaults(Polarity::N).prepare()?);
    let artifact = artifact(Arc::clone(&model), false, [5; 16])?;
    let one = artifact.prepare(&[1.], Temp::uniform(300.))?;
    let two = artifact.prepare(&[2.], Temp::uniform(300.))?;
    let tile = PreparedTile::new(
        &artifact,
        &[(&[1.], Temp::uniform(300.)), (&[2.], Temp::uniform(300.))],
    )?;
    let width = artifact.descriptor().equations.len();
    assert_eq!(width, 3);
    let x = [2., 5., 0.];
    let mut output = BatchOutput::new(artifact.descriptor(), 2)?;
    tile.evaluate(&[2., 5., 0., 2., 5., 0.], &mut output)?;
    let mut point = PointBuffer::new(artifact.descriptor())?;
    for (lane, prepared) in [&one, &two].into_iter().enumerate() {
        artifact.evaluate(prepared, &x, &mut point.point())?;
        assert_eq!(output.point(lane)?.current, point.point().current);
        assert_eq!(output.point(lane)?.capacitance, point.point().capacitance);
    }
    let mut noise = Collect::default();
    artifact.evaluate_noise(&one, &x, 1e3, &mut noise)?;
    let device = model.bind(Instance::default())?;
    let raw = device.evaluate(Bias {
        vgs: 5.,
        vds: 2.,
        vds_external: 2.,
        vdiode: -2.,
        temperature: 300.,
        ..Bias::default()
    })?;
    let densities = device.noise_density(&raw, 1e3)?;
    assert_eq!(
        noise.0,
        vec![
            ("channel".into(), densities.channel),
            ("flicker".into(), densities.flicker)
        ]
    );
    Ok(())
}

#[test]
fn selective_lanes_reuse_actual_vdmos_physics_and_noise()
-> std::result::Result<(), Box<dyn std::error::Error>> {
    for polarity in [Polarity::N, Polarity::P] {
        let sign = polarity.sign();
        let artifact = artifact(
            Arc::new(Model::defaults(polarity).prepare()?),
            false,
            [9; 16],
        )?;
        let x = [2. * sign, 5. * sign, 0.];
        let coords = x.repeat(3);
        let unchanged = artifact.prepare(&[1.], Temp::uniform(300.))?;
        let changed = artifact.prepare(&[2.], Temp::uniform(310.))?;
        let expected = artifact.prepare(&[3.], Temp::uniform(375.))?;
        let mut out = BatchOutput::new(artifact.descriptor(), 3)?;
        let mut point = PointBuffer::new(artifact.descriptor())?;
        let mut tile = PreparedTile::from_prepared(
            &artifact,
            vec![
                artifact.prepare(&[1.], Temp::uniform(300.))?,
                changed,
                artifact.prepare(&[1.], Temp::uniform(300.))?,
            ],
        )?;
        tile.stage_replacements(
            &artifact,
            &[LaneUpdate {
                lane: 1,
                values: &[3.],
                temperature: Temp::uniform(375.),
            }],
        )?
        .commit();
        tile.evaluate(&coords, &mut out)?;
        for (lane, reference) in [&unchanged, &expected, &unchanged].into_iter().enumerate() {
            artifact.evaluate(reference, &x, &mut point.point())?;
            let scalar = point.point();
            let batch = out.point(lane)?;
            assert_eq!(scalar.current, batch.current);
            assert_eq!(scalar.conductance, batch.conductance);
            assert_eq!(scalar.charge, batch.charge);
            assert_eq!(scalar.capacitance, batch.capacitance);
            let mut other = PointBuffer::new(artifact.descriptor())?;
            tile.evaluate_lane(lane, &x, &mut other.point())?;
            let other = other.point();
            assert_eq!(scalar.current, other.current);
            assert_eq!(scalar.conductance, other.conductance);
            assert_eq!(scalar.charge, other.charge);
            assert_eq!(scalar.capacitance, other.capacitance);
            let mut expected_noise = Collect::default();
            artifact.evaluate_noise(reference, &x, 1e3, &mut expected_noise)?;
            let mut lane_noise = Collect::default();
            tile.evaluate_lane_noise(lane, &x, 1e3, &mut lane_noise)?;
            assert_eq!(expected_noise.0, lane_noise.0);
        }
    }
    Ok(())
}

#[test]
fn changing_temperature_backward_euler_recovery_is_equivalent()
-> std::result::Result<(), Box<dyn std::error::Error>> {
    for polarity in [Polarity::N, Polarity::P] {
        let sign = polarity.sign();
        let mut model = Model::defaults(polarity);
        model.diode.tt = 100e-9;
        model.diode.vp = 0.4;
        model.diode.ttt1 = 0.005;
        let native = Arc::new(model.prepare()?);
        let kernel = artifact(Arc::clone(&native), true, [2; 16])?;
        let instance = kernel.prepare(&[1.], Temp::uniform(300.))?;
        let device = native.bind(Instance {
            multiplier: 1.,
            self_heating: true,
        })?;
        let bias = |temperature, recovery_node, vdiode| Bias {
            vgs: -sign,
            vds: -vdiode,
            vds_external: -vdiode,
            vdiode,
            temperature,
            recovery_node,
        };
        let old = device
            .evaluate(bias(300., 2e-9, 0.6 * sign))?
            .diode
            .recovery
            .ok_or(Error::Shape("missing recovery"))?;
        let next_zero = device
            .evaluate(bias(350., 0., 0.5 * sign))?
            .diode
            .recovery
            .ok_or(Error::Shape("missing recovery"))?;
        let step = 20e-9;
        // Independently solve the affine backward-Euler recovery equation:
        // Fq(0)+qp/VP+(TT_new*qp-Qs_old)/h=0.
        let qp = (old.stored_charge.value / step - next_zero.residual)
            / (next_zero.d_node + next_zero.stored_charge.d_voltage / step);
        let next = device.evaluate(bias(350., qp, 0.5 * sign))?;
        let recovery = next
            .diode
            .recovery
            .ok_or(Error::Shape("missing recovery"))?;
        let rate = (recovery.stored_charge.value - old.stored_charge.value) / step;
        close(recovery.residual + rate, 0., 1e-18, 1e-12);
        let coords: Vec<_> = kernel
            .descriptor()
            .equations
            .iter()
            .map(|row| {
                Ok(match row.name.as_str() {
                    "drain" => -0.5 * sign,
                    "gate" => -sign,
                    "source" => 0.,
                    "junction" => 50.,
                    "case" => 15.,
                    "recovery" => qp,
                    name => return Err(Error::Domain(format!("unexpected row: {name}"))),
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let mut out = PointBuffer::new(kernel.descriptor())?;
        kernel.evaluate(&instance, &coords, &mut out.point())?;
        let source = out.point().current[2];
        let expected = (next.series.shunt * 0.5).mul_add(
            sign,
            recovery
                .diode_charge_rate_gain
                .mul_add(rate, next.diode.current.value)
                - next.channel.value,
        );
        close(source, expected, 1e-14, 1e-12);
    }
    Ok(())
}

#[test]
fn physical_taylor_reconstructs_electrothermal_laws()
-> std::result::Result<(), Box<dyn std::error::Error>> {
    use model_kernel_api::taylor::{TaylorBuffer, TaylorInput};
    const ORDER: usize = 64;
    for polarity in [Polarity::N, Polarity::P] {
        for thermal in [false, true] {
            for (drain, grading_one) in [(2., false), (-0.5, false), (6., true)] {
                let mut parameters = model(polarity);
                if grading_one {
                    parameters.diode.m = 1.;
                    parameters.diode.tm1 = 0.002;
                }
                parameters.diode.breakdown = Some(model_kernel_vdmos::Breakdown {
                    bv: 5.,
                    ibv: 1e-4,
                    nbv: 1.2,
                });
                let compiled = artifact(Arc::new(parameters.prepare()?), thermal, [8; 16])?;
                let prepared = compiled.prepare(&[1.5], Temp::uniform(310.))?;
                let width = compiled.descriptor().equations.len();
                let mut coefficients = vec![0.; width * (ORDER + 1)];
                let sign = polarity.sign();
                for (i, eq) in compiled.descriptor().equations.iter().enumerate() {
                    let (value, slope, curvature) = match eq.name.as_str() {
                        "drain" => (drain * sign, 0.02 * sign, 0.001),
                        "gate" => (5.1 * sign, 0.03 * sign, -0.002),
                        "source" => (0., -0.01, 0.001),
                        "drain_prime" => ((drain - 0.1) * sign, 0.017 * sign, 0.002),
                        "gate_prime" => (5. * sign, 0.025 * sign, -0.001),
                        "source_prime" => (0.1 * sign, 0.003, -0.002),
                        "body_prime" => (0.02 * sign, 0.007, 0.001),
                        "junction" => (if grading_one { 300.15 - 310. } else { 30. }, 0.7, -0.1),
                        "case" => (10., 0.3, 0.05),
                        "recovery" => (1e-8, 2e-10, -1e-11),
                        name => return Err(format!("unexpected coordinate {name}").into()),
                    };
                    coefficients[i] = value;
                    coefficients[width + i] = slope;
                    coefficients[2 * width + i] = curvature;
                }
                let mut series_buffer = TaylorBuffer::new(compiled.descriptor(), ORDER)?;
                compiled.evaluate_taylor(
                    &prepared,
                    TaylorInput {
                        order: ORDER,
                        coefficients: &coefficients,
                    },
                    &mut series_buffer.point(),
                )?;
                let series_point = series_buffer.point();
                // Independent 100-digit differentiation of the external drain
                // row (series resistance, diode, recovery, and shunt) for this
                // forward-body-diode case. The degree-22 value specifically
                // detects cancellation in separately expanded exponentials.
                if polarity == Polarity::N && thermal && drain.to_bits() == (-0.5_f64).to_bits() {
                    close(
                        series_point.current[22 * width],
                        -3.870_974_049_562_93e-35,
                        0.,
                        1e-8,
                    );
                }
                let mut scalar = PointBuffer::new(compiled.descriptor())?;
                for tau in [0., -0.25, 0.25, 0.5] {
                    let reconstruct = |coeff: &[f64], stride: usize, i: usize| -> f64 {
                        (0..=ORDER)
                            .rev()
                            .fold(0., |v: f64, k| v.mul_add(tau, coeff[k * stride + i]))
                    };
                    let coords: Vec<_> = (0..width)
                        .map(|i| reconstruct(&coefficients, width, i))
                        .collect();
                    compiled.evaluate(&prepared, &coords, &mut scalar.point())?;
                    let scalar_point = scalar.point();
                    for (series, expected, stride, atol) in [
                        (&*series_point.current, &*scalar_point.current, width, 1e-11),
                        (&*series_point.charge, &*scalar_point.charge, width, 1e-21),
                        (
                            &*series_point.conductance,
                            &*scalar_point.conductance,
                            compiled.descriptor().residual.conductance().slots(),
                            1e-11,
                        ),
                        (
                            &*series_point.capacitance,
                            &*scalar_point.capacitance,
                            compiled.descriptor().residual.capacitance().slots(),
                            1e-21,
                        ),
                    ] {
                        for (i, expected) in expected.iter().enumerate() {
                            close(reconstruct(series, stride, i), *expected, atol, 2e-8);
                        }
                    }
                }
                verify_taylor_chain_rule(compiled.descriptor(), ORDER, &coefficients, &series_point).map_err(|error| format!("polarity={polarity:?} thermal={thermal} drain={drain} grading_one={grading_one}: {error}"))?;
            }
        }
    }
    Ok(())
}

fn verify_taylor_chain_rule(
    descriptor: &model_kernel_api::Descriptor,
    order: usize,
    coefficients: &[f64],
    series_point: &model_kernel_api::taylor::TaylorPoint<'_>,
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    let width = descriptor.equations.len();
    for (quantity, values, jac, pattern) in [
        (
            "F",
            &*series_point.current,
            &*series_point.conductance,
            descriptor.residual.conductance(),
        ),
        (
            "Q",
            &*series_point.charge,
            &*series_point.capacitance,
            descriptor.residual.capacitance(),
        ),
    ] {
        let slots = pattern.slots();
        for k in 0..order {
            let degree = f64::from(u32::try_from(k + 1)?);
            for row in 0..width {
                let mut sum = 0.;
                let mut norm = 0.;
                for j in 0..=k {
                    let weight = f64::from(u32::try_from(k + 1 - j)?);
                    for col in 0..width {
                        let term = pattern.value(&jac[j * slots..(j + 1) * slots], row, col)?
                            * coefficients[(k + 1 - j) * width + col]
                            * weight;
                        sum += term;
                        norm += term.abs();
                    }
                }
                let actual = degree * values[(k + 1) * width + row];
                // Normwise roundoff floor on the normalized polynomial:
                // high-order coefficients can be exponentially smaller than
                // the row scale, particularly in a thermal germ. Retain the
                // coefficientwise check wherever it is numerically resolved.
                let row_scale = (1..=order).try_fold(0_f64, |scale, n| {
                    Ok::<_, std::num::TryFromIntError>(
                        scale.max(f64::from(u32::try_from(n)?) * values[n * width + row].abs()),
                    )
                })?;
                let rounding_floor = 256. * f64::EPSILON * row_scale;
                if (actual - sum).abs()
                    > 1e-8_f64.mul_add(norm + actual.abs().max(sum.abs()), rounding_floor)
                {
                    return Err(format!("{quantity} degree={} row={row} actual={actual:e} chain={sum:e} norm={norm:e}", k+1).into());
                }
            }
        }
    }
    Ok(())
}

#[test]
fn taylor_selects_vgd_join_from_right_germ() -> std::result::Result<(), Box<dyn std::error::Error>>
{
    use model_kernel_api::taylor::{TaylorBuffer, TaylorInput};
    for polarity in [Polarity::N, Polarity::P] {
        let m = Model::defaults(polarity);
        let gate = m.gate;
        let a = artifact(Arc::new(m.prepare()?), false, [11; 16])?;
        let prepared = a.prepare(&[1.], Temp::uniform(300.15))?;
        let width = a.descriptor().equations.len();
        assert_eq!(width, 3);
        // Both tanh and atan have the same first and third coefficients;
        // they diverge at degree five. Q is their physical antiderivative.
        let scale = (gate.cgdmax - gate.cgdmin) / (1. + std::f64::consts::FRAC_PI_2);
        let mut out = TaylorBuffer::new(a.descriptor(), 6)?;
        let sign = polarity.sign();
        for direction in [-1., 1.] {
            let mut x = [0.; 21];
            x[0] = 4. * sign;
            x[1] = x[0];
            x[4] = direction * sign;
            a.evaluate_taylor(
                &prepared,
                TaylorInput {
                    order: 6,
                    coefficients: &x,
                },
                &mut out.point(),
            )?;
            let p = out.point();
            let guard = p
                .guards
                .records()
                .iter()
                .find(|guard| guard.site == 4)
                .ok_or(Error::Shape("missing gate charge guard"))?;
            assert_eq!(guard.selected, direction < 0.);
            close(guard.surface.coefficient(1), gate.a * direction, 0., 1e-14);
            let expected =
                scale * gate.a.powi(5) * if direction > 0. { 2. / 15. } else { -1. / 5. };
            // Gate-row, drain-column entry equals minus Cgd.
            let pattern = a.descriptor().residual.capacitance();
            let slots = pattern.slots();
            close(
                pattern.value(&p.capacitance[5 * slots..6 * slots], 1, 0)?,
                -expected,
                1e-22,
                1e-12,
            );
            close(
                p.charge[6 * 3 + 1],
                sign * expected * direction / 6.,
                1e-22,
                1e-12,
            );
        }
    }
    Ok(())
}

fn verify_channel_junction_guard(
    out: &mut model_kernel_api::taylor::TaylorBuffer,
    site: u16,
    expected: f64,
    direction: f64,
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    use model_kernel_api::taylor::GuardPredicate;
    let point = out.point();
    let guards = point.guards.records();
    let guard = guards
        .iter()
        .find(|guard| guard.site == site)
        .ok_or(Error::Shape("missing channel or junction guard"))?;
    let predicate = if matches!(site, 1..=3) {
        GuardPredicate::Greater
    } else {
        GuardPredicate::Less
    };
    assert_eq!(guard.predicate, predicate, "site {site}");
    close(guard.surface.coefficient(0), 0., 1e-15, 0.);
    close(guard.surface.coefficient(1), expected, 1e-14, 1e-12);
    assert_eq!(
        guard.selected,
        if predicate == GuardPredicate::Less {
            expected < 0.
        } else {
            expected > 0.
        },
        "site {site}, direction {direction}"
    );
    // Matching is irrelevant with IBV=0. Avalanche is lazy:
    // it must not appear on the forward continuation side.
    assert!(!guards.iter().any(|guard| guard.site == 9));
    if site == 5 {
        assert_eq!(guards.iter().any(|guard| guard.site == 6), guard.selected);
    }
    Ok(())
}

#[test]
fn executed_channel_and_junction_guards_follow_thermal_and_electrical_germs()
-> std::result::Result<(), Box<dyn std::error::Error>> {
    use model_kernel_api::taylor::{TaylorBuffer, TaylorInput};
    const VT: f64 = 8.617_333_262_145e-5 * 300.15;
    for polarity in [Polarity::N, Polarity::P] {
        let sign = polarity.sign();
        let mut m = Model::defaults(polarity);
        m.channel.theta = 0.1;
        m.channel.ksubthres = 0.;
        m.channel.subshift = 0.25;
        m.channel.tcvth = -0.003 * sign;
        m.diode.tt = 50e-9;
        m.diode.vp = 0.2;
        m.diode.breakdown = Some(model_kernel_vdmos::Breakdown {
            bv: 5.,
            ibv: 0.,
            nbv: 1.,
        });
        let a = artifact(Arc::new(m.prepare()?), true, [15; 16])?;
        let p = a.prepare(&[1.], Temp::uniform(300.15))?;
        let tile = PreparedTile::new(&a, &[(&[1.], Temp::uniform(300.15))])?;
        let width = a.descriptor().equations.len();
        assert_eq!(width, 6);
        let mut buffer = TaylorBuffer::new(a.descriptor(), 2)?;
        for direction in [-1., 1.] {
            // Normalized drain, gate, thermal slope; independent expected
            // signed surface slope. Each case lands on a distinct join.
            for (site, drain, gate, drain_rate, gate_rate, thermal_rate, expected) in [
                (0, 0., 4.5, 0.04 * direction, 0., 0., 0.04 * direction),
                (
                    1,
                    1.,
                    3.,
                    0.,
                    0.04 * direction,
                    2.,
                    0.04_f64.mul_add(direction, 0.006),
                ),
                (
                    2,
                    1.,
                    3.25,
                    0.,
                    0.04 * direction,
                    2.,
                    0.04_f64.mul_add(direction, 0.006),
                ),
                (3, 1., 4.25, 0.04 * direction, 0., 0., -0.04 * direction),
                (4, 4.5, 4.5, 0., 0.04 * direction, 0., 0.04 * direction),
                (
                    5,
                    3. * VT,
                    4.5,
                    0.04 * direction,
                    0.,
                    2.,
                    (-0.04_f64).mul_add(direction, 6. * 8.617_333_262_145e-5),
                ),
                (6, 5., 4.5, 0.04 * direction, 0., 0., -0.04 * direction),
                (8, -0.4, 4.5, 0.04 * direction, 0., 0., -0.04 * direction),
            ] {
                let x = [
                    drain * sign,
                    gate * sign,
                    0.,
                    0.,
                    0.,
                    1e-12,
                    drain_rate * sign,
                    gate_rate * sign,
                    0.,
                    thermal_rate,
                    0.,
                    0.,
                    0.,
                    0.,
                    0.,
                    0.,
                    0.,
                    0.,
                ];
                let input = TaylorInput {
                    order: 2,
                    coefficients: &x,
                };
                a.evaluate_taylor(&p, input, &mut buffer.point())?;
                verify_channel_junction_guard(&mut buffer, site, expected, direction)?;
                tile.evaluate_lane_taylor(0, input, &mut buffer.point())?;
                verify_channel_junction_guard(&mut buffer, site, expected, direction)?;
            }
        }
    }
    Ok(())
}

#[test]
fn temperature_guards_select_depletion_and_avalanche_matching_germs()
-> std::result::Result<(), Box<dyn std::error::Error>> {
    use model_kernel_api::taylor::{GuardPredicate, TaylorBuffer, TaylorInput};
    const T: f64 = 300.15;
    const KQ: f64 = 8.617_333_262_145e-5;
    for polarity in [Polarity::N, Polarity::P] {
        let sign = polarity.sign();
        for site in [7, 9] {
            let mut m = Model::defaults(polarity);
            m.diode.vj = 5.;
            m.diode.fc = 0.5;
            m.diode.tt = 50e-9;
            m.diode.vp = 0.2;
            let reverse = m.diode.is.ln().exp() * 5. / (KQ * T);
            m.diode.breakdown = Some(model_kernel_vdmos::Breakdown {
                bv: 5.,
                ibv: reverse,
                nbv: 0.5,
            });
            // Independent analytic derivative of Is*BV/Vt at nominal T.
            let expected_matching =
                reverse * (m.diode.eg / (m.diode.n * KQ * T) + m.diode.xti / m.diode.n - 1.) / T;
            // Differentiate the temperature-adjusted depletion potential.
            let bandgap_slope = -7.02e-4 * T * (T + 2216.) / (T + 1108.).powi(2);
            let expected_clamp = f64::midpoint(
                3.0_f64.mul_add(-KQ, 5. / T),
                (bandgap_slope - (1.16 - 7.02e-4 * T * T / (T + 1108.)) / T)
                    * KQ
                    * 1.602_176_634e-19
                    / 1.380_649e-23,
            );
            let a = artifact(Arc::new(m.prepare()?), true, [16; 16])?;
            let p = a.prepare(&[1.], Temp::uniform(T))?;
            let tile = PreparedTile::new(&a, &[(&[1.], Temp::uniform(T))])?;
            let width = a.descriptor().equations.len();
            assert_eq!(width, 6);
            let mut buffer = TaylorBuffer::new(a.descriptor(), 2)?;
            for direction in [-1., 1.] {
                let drain = if site == 7 { -0.5 } else { 6. };
                let x = [
                    drain * sign,
                    4.5 * sign,
                    0.,
                    0.,
                    0.,
                    1e-12,
                    0.,
                    0.,
                    0.,
                    direction,
                    0.,
                    0.,
                    0.,
                    0.,
                    0.,
                    0.,
                    0.,
                    0.,
                ];
                let input = TaylorInput {
                    order: 2,
                    coefficients: &x,
                };
                let verify = |out: &mut TaylorBuffer| -> Result<()> {
                    let point = out.point();
                    let guard = point
                        .guards
                        .records()
                        .iter()
                        .find(|guard| guard.site == site)
                        .ok_or(Error::Shape("missing temperature guard"))?;
                    let (predicate, slope) = if site == 7 {
                        (GuardPredicate::Greater, expected_clamp * direction)
                    } else {
                        (GuardPredicate::Less, expected_matching * direction)
                    };
                    assert_eq!(guard.predicate, predicate);
                    close(guard.surface.coefficient(0), 0., 1e-15, 0.);
                    close(guard.surface.coefficient(1), slope, 1e-20, 1e-10);
                    assert_eq!(
                        guard.selected,
                        if site == 7 { slope > 0. } else { slope < 0. }
                    );
                    Ok(())
                };
                a.evaluate_taylor(&p, input, &mut buffer.point())?;
                verify(&mut buffer)?;
                tile.evaluate_lane_taylor(0, input, &mut buffer.point())?;
                verify(&mut buffer)?;
            }
        }
    }
    Ok(())
}

#[test]
fn sub_ulp_thermal_coordinates_preserve_heat_and_storage()
-> std::result::Result<(), Box<dyn std::error::Error>> {
    use model_kernel_api::TemperatureContext;
    let mut model = Model::defaults(Polarity::N);
    model.thermal.rthjc = 2.;
    model.thermal.rthca = 4.;
    model.thermal.cthj = 8e-6;
    let compiled = artifact(Arc::new(model.prepare()?), true, [31; 16])?;
    let width = compiled.descriptor().equations.len();
    let row = |name| {
        compiled
            .descriptor()
            .equations
            .iter()
            .position(|eq| eq.name == name)
            .ok_or(Error::Shape("thermal row"))
    };
    let junction_row = row("junction")?;
    let case_row = row("case")?;
    let mut buffer = PointBuffer::new(compiled.descriptor())?;
    for origin in [250., 300.15, 500.] {
        let context = TemperatureContext {
            reference_kelvin: origin,
            ambient_rise: -1e-22,
        };
        let prepared = compiled.prepare(&[2.], context)?;
        let tile = PreparedTile::new(&compiled, &[(&[2.], context)])?;
        let mut batch = BatchOutput::new(compiled.descriptor(), 1)?;
        let mut coordinates = vec![0.; width];
        coordinates[junction_row] = 3e-22;
        coordinates[case_row] = 1e-22;
        assert_eq!(
            (origin + coordinates[junction_row]).to_bits(),
            (origin + coordinates[case_row]).to_bits()
        );
        compiled.evaluate(&prepared, &coordinates, &mut buffer.point())?;
        tile.evaluate(&coordinates, &mut batch)?;
        let scalar = buffer.point();
        let vector = batch.point(0)?;
        let junction_flow =
            (coordinates[junction_row] - coordinates[case_row]) * 2. / model.thermal.rthjc;
        let case_flow = (coordinates[case_row] - context.ambient_rise) * 2. / model.thermal.rthca;
        close(scalar.current[junction_row], junction_flow, 0., 1e-14);
        close(
            scalar.current[case_row],
            case_flow - junction_flow,
            0.,
            1e-14,
        );
        close(
            scalar.charge[junction_row],
            coordinates[junction_row] * model.thermal.cthj * 2.,
            0.,
            1e-14,
        );
        assert_eq!(scalar.current, vector.current);
        assert_eq!(scalar.charge, vector.charge);
    }
    Ok(())
}

#[test]
fn structural_support_covers_every_series_alias_and_dynamic_topology()
-> std::result::Result<(), Box<dyn std::error::Error>> {
    use model_kernel_api::taylor::{TaylorBuffer, TaylorInput};
    for polarity in [Polarity::N, Polarity::P] {
        for thermal in [false, true] {
            for recovery in [false, true] {
                for series in 0_u8..16 {
                    for quasi in [false, true] {
                        if quasi && series & 1 == 0 {
                            continue;
                        }
                        let mut parameters = model(polarity);
                        if series & 1 == 0 {
                            parameters.series.rd = 0.;
                        }
                        if series & 2 == 0 {
                            parameters.series.rg = 0.;
                        }
                        if series & 4 == 0 {
                            parameters.series.rs = 0.;
                        }
                        if series & 8 == 0 {
                            parameters.series.rb = 0.;
                        }
                        if !quasi {
                            parameters.series.quasi_saturation = None;
                        }
                        if !recovery {
                            parameters.diode.vp = 0.;
                        }
                        parameters.series.trg1 = 0.001;
                        parameters.series.trs1 = 0.002;
                        parameters.diode.trb1 = 0.003;
                        let compiled =
                            artifact(Arc::new(parameters.prepare()?), thermal, [11; 16])?;
                        let prepared = compiled.prepare(&[2.], Temp::uniform(310.))?;
                        let descriptor = compiled.descriptor();
                        let g = descriptor.residual.conductance();
                        let c = descriptor.residual.capacitance();
                        let width = descriptor.equations.len();
                        assert!(g.slots() <= width * width);
                        assert!(c.slots() <= width * width);
                        let mut scalar = PointBuffer::new(descriptor)?;
                        let mut taylor = TaylorBuffer::new(descriptor, 2)?;
                        let sign = polarity.sign();
                        for drain in [2., -0.5] {
                            let mut germ = vec![0.; width * 3];
                            for (i, eq) in descriptor.equations.iter().enumerate() {
                                let (value, slope) = match eq.name.as_str() {
                                    "drain" => (drain * sign, 0.025 * sign),
                                    "gate" => (5.1 * sign, 0.03 * sign),
                                    "source" => (0., -0.01),
                                    "drain_prime" => ((drain - 0.1) * sign, 0.017 * sign),
                                    "gate_prime" => (5. * sign, 0.025 * sign),
                                    "source_prime" => (0.1 * sign, 0.003),
                                    "body_prime" => (0.02 * sign, 0.007),
                                    "junction" => (30., 0.7),
                                    "case" => (10., 0.3),
                                    "recovery" => (1e-8, 2e-10),
                                    name => {
                                        return Err(format!("unexpected coordinate {name}").into());
                                    }
                                };
                                germ[i] = value;
                                germ[width + i] = slope;
                            }
                            compiled.evaluate(&prepared, &germ[..width], &mut scalar.point())?;
                            compiled.evaluate_taylor(
                                &prepared,
                                TaylorInput {
                                    order: 2,
                                    coefficients: &germ,
                                },
                                &mut taylor.point(),
                            )?;
                            let point = scalar.point();
                            let coeff = taylor.point();
                            for (actual, expected) in [
                                (&coeff.current[..width], &*point.current),
                                (&coeff.charge[..width], &*point.charge),
                                (&coeff.conductance[..g.slots()], &*point.conductance),
                                (&coeff.capacitance[..c.slots()], &*point.capacitance),
                            ] {
                                for (&lhs, &rhs) in actual.iter().zip(expected) {
                                    close(lhs, rhs, 1e-24, 1e-12);
                                }
                            }
                            verify_taylor_chain_rule(descriptor, 2, &germ, &coeff)?;
                        }
                    }
                }
            }
        }
    }
    Ok(())
}
