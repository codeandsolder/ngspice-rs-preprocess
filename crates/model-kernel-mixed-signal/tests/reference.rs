//! Independent terminal references and exact small-signal derivative checks.
use model_kernel_mixed_signal::{
    driver::{ComplementaryDriver, Linearization},
    ladder::R2rLadder,
};
use std::error::Error;

type TestResult = Result<(), Box<dyn Error>>;

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual:.17e} != {expected:.17e} (tol {tolerance:.3e})"
    );
}

#[test]
fn powered_ladder_reference_currents() -> TestResult {
    for line in include_str!("fixtures/driven.tsv").lines().skip(1) {
        let fields: Vec<_> = line.split_whitespace().collect();
        let [
            resistance,
            termination,
            twos,
            code,
            reference,
            ret,
            output,
            iref,
            return_current,
            iout,
        ] = fields.as_slice()
        else {
            return Err("invalid DAC fixture row".into());
        };
        let code = code.parse::<u64>()? ^ if *twos == "1" { 2048 } else { 0 };
        let ladder = R2rLadder::reduce(code, 12, *termination == "1", resistance.parse()?)?;
        let reference = reference.parse::<f64>()?;
        let ret = ret.parse::<f64>()?;
        let output = output.parse::<f64>()?;
        let actual = [
            ladder.reference_return.mul_add(
                reference - ret,
                ladder.reference_output * (reference - output),
            ),
            ladder
                .reference_return
                .mul_add(ret - reference, ladder.return_output * (ret - output)),
            ladder
                .return_output
                .mul_add(output - ret, ladder.reference_output * (output - reference)),
        ];
        for (value, expected) in actual.into_iter().zip([iref, return_current, iout]) {
            close(value, expected.parse()?, 4e-17);
        }
        let noise = ladder.thermal_noise()?;
        close(noise.output, 1. / resistance.parse::<f64>()?, 4e-17);
        close(noise.cross, -ladder.reference_output, 0.);
    }
    // A wide code retains the least significant contribution even when its
    // complement rounds to unity. Signed finite resistance is permitted for
    // deterministic execution, but not an equilibrium passive noise law.
    let low = R2rLadder::reduce(1, 64, false, 1.)?;
    assert_eq!(low.reference_output, 2_f64.powi(-64));
    let negative = R2rLadder::reduce(17, 12, false, -100.)?;
    assert!(negative.reference_output < 0. && negative.thermal_noise().is_err());
    assert!(R2rLadder::reduce(256, 8, false, 1.).is_err());
    assert!(R2rLadder::reduce(0, 0, false, 1.).is_err());
    Ok(())
}

#[test]
fn disconnected_ladder_reference_currents() -> TestResult {
    for line in include_str!("fixtures/off.tsv").lines().skip(1) {
        let values = line
            .split_whitespace()
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [
            resistance,
            gmin,
            termination,
            reference,
            ret,
            output,
            iref,
            iout,
        ] = values.as_slice()
        else {
            return Err("invalid DAC power-down fixture row".into());
        };
        let (ladder, noise) = R2rLadder::disconnected_with_thermal_noise(
            12,
            *termination != 0.,
            *resistance,
            *gmin,
            0.1 * gmin,
        )?;
        assert_eq!(
            ladder,
            R2rLadder::disconnected(12, *termination != 0., *resistance, *gmin, 0.1 * gmin)?
        );
        let actual_ref = ladder.reference_return.mul_add(
            reference - ret,
            ladder.reference_output * (reference - output),
        );
        let actual_out = ladder
            .return_output
            .mul_add(output - ret, ladder.reference_output * (output - reference));
        for (actual, expected) in [(actual_ref, *iref), (actual_out, *iout)] {
            close(actual, expected, 5e-14 * expected.abs().max(gmin.abs()));
        }
        assert!(noise.output <= ladder.reference_output + ladder.return_output);
        // All thermal covariance is a sum of independent generators.
        assert!(noise.cross.abs() <= noise.reference.sqrt().mul_add(noise.output.sqrt(), 1e-18));
    }
    let (ladder, noise) = R2rLadder::disconnected_with_thermal_noise(12, true, 1e3, 0., 0.)?;
    assert_eq!(
        [
            ladder.reference_output,
            ladder.return_output,
            ladder.reference_return
        ],
        [0.; 3]
    );
    assert_eq!([noise.reference, noise.output, noise.cross], [0.; 3]);
    Ok(())
}

#[test]
fn complementary_driver_dc_reference() -> TestResult {
    for line in include_str!("fixtures/driver_dc.tsv").lines().skip(1) {
        let fields: Vec<_> = line.split_whitespace().collect();
        let [
            dd,
            ss,
            reference,
            code,
            buffer,
            output,
            idd,
            iss,
            iref,
            iout,
        ] = fields.as_slice()
        else {
            return Err("invalid driver fixture row".into());
        };
        let (dd, ss, reference, buffer, output) = (
            dd.parse::<f64>()?,
            ss.parse::<f64>()?,
            reference.parse::<f64>()?,
            buffer.parse::<f64>()?,
            output.parse::<f64>()?,
        );
        let ladder = R2rLadder::reduce(code.parse()?, 12, false, 1000.)?;
        let total = ladder.reference_output + ladder.return_output;
        let target = ladder
            .return_output
            .mul_add(ss, ladder.reference_output * reference)
            / total;
        let reference_current = -(ladder.reference_return
            + ladder.reference_output * ladder.return_output / total)
            * (reference - ss);
        let response = ComplementaryDriver::new(buffer, 0.001, 0.5, 1e-15)?.evaluate(
            target - output,
            dd - output,
            output - ss,
            true,
        )?;
        for (actual, expected) in [
            (-response.source.current, idd),
            (response.sink.current - reference_current, iss),
            (reference_current, iref),
            (response.source.current - response.sink.current, iout),
        ] {
            close(actual, expected.parse()?, 5e-15);
        }
    }
    Ok(())
}

#[test]
fn exact_derivatives_match_the_current_not_the_alternate_tangent() -> TestResult {
    let driver = ComplementaryDriver::new(17., 0.002, 0.3, 1e-8)?;
    let eps = 1e-7;
    for command in [-0.3, -0.002, -0.001, 0., 0.001, 0.002, 0.3] {
        for drop in [-0.1, 0., 0.01, 0.299, 0.3, 0.7] {
            let at = driver.evaluate(command, drop, drop, true)?;
            let plus = driver.evaluate(command + eps, drop, drop, true)?;
            let minus = driver.evaluate(command - eps, drop, drop, true)?;
            close(
                (plus.source.current - minus.source.current) / (2. * eps),
                at.source.command_derivative,
                4e-6,
            );
            close(
                (plus.sink.current - minus.sink.current) / (2. * eps),
                -at.sink.command_derivative,
                4e-6,
            );
            let plus = driver.evaluate(command, drop + eps, drop + eps, true)?;
            let minus = driver.evaluate(command, drop - eps, drop - eps, true)?;
            close(
                (plus.source.current - minus.source.current) / (2. * eps),
                at.source.drop_derivative,
                4e-7,
            );
            close(
                (plus.sink.current - minus.sink.current) / (2. * eps),
                at.sink.drop_derivative,
                4e-7,
            );
            let off = driver.evaluate(command, drop, drop, false)?;
            assert_eq!(off.source.current, 1e-8 * drop);
            assert_eq!(off.source.command_derivative, 0.);
            assert_eq!(off.source.drop_derivative, 1e-8);
        }
    }
    Ok(())
}

// Independent complex KCL solution for the loaded internal ladder node.
fn loaded_ladder_node(
    ladder: R2rLadder,
    [cp, cn]: [f64; 2],
    [dp, sp, rp]: [f64; 3],
    w: f64,
) -> [f64; 2] {
    let total = ladder.reference_output + ladder.return_output;
    let denominator_re = (cp + cn).mul_add(1e-12, total);
    let denominator_im = (cp + cn) * w;
    let rhs_re = 1e-12_f64.mul_add(
        cn.mul_add(sp, cp * dp),
        ladder
            .return_output
            .mul_add(sp, ladder.reference_output * rp),
    );
    let rhs_im = w * cn.mul_add(sp, cp * dp);
    let denominator = denominator_im.mul_add(denominator_im, denominator_re * denominator_re);
    let z_re = rhs_im.mul_add(denominator_im, rhs_re * denominator_re) / denominator;
    let z_im = rhs_re.mul_add(-denominator_im, rhs_im * denominator_re) / denominator;
    [z_re, z_im]
}

#[test]
fn explicit_alternate_small_signal_tangent_matches_reference_basis() -> TestResult {
    for line in include_str!("fixtures/driver_ac.tsv").lines().skip(1) {
        let f: Vec<_> = line.split_whitespace().collect();
        let [
            dd,
            ss,
            reference,
            output,
            word,
            buffer,
            lsb,
            twos,
            cp,
            cn,
            col,
            freq,
            idd_re,
            idd_im,
            iss_re,
            iss_im,
            iref_re,
            iref_im,
            iout_re,
            iout_im,
        ] = f.as_slice()
        else {
            return Err("invalid driver AC row".into());
        };
        let (dd, ss, reference, output, buffer, cp, cn, freq) = (
            dd.parse::<f64>()?,
            ss.parse::<f64>()?,
            reference.parse::<f64>()?,
            output.parse::<f64>()?,
            buffer.parse::<f64>()?,
            cp.parse::<f64>()?,
            cn.parse::<f64>()?,
            freq.parse::<f64>()?,
        );
        let word = word.parse::<u64>()? ^ if *twos == "1" { 2048 } else { 0 };
        let ladder = R2rLadder::reduce(word, 12, *lsb == "1", 1000.)?;
        let total = ladder.reference_output + ladder.return_output;
        let target = ladder
            .return_output
            .mul_add(ss, ladder.reference_output * reference)
            / total;
        let response = ComplementaryDriver::new(buffer, 0.001, 0.5, 1e-15)?.small_signal(
            target - output,
            dd - output,
            output - ss,
            true,
            Linearization {
                clamp_negative_gain: true,
                compliance_slope_scale: 2.,
            },
        )?;
        let col = col.parse::<usize>()?;
        let [dp, sp, rp, op] = [0, 1, 2, 3].map(|i| f64::from(u8::from(col == i)));
        let w = std::f64::consts::TAU * freq;
        let [z_re, z_im] = loaded_ladder_node(ladder, [cp, cn], [dp, sp, rp], w);
        let mut actual = [[0.; 2]; 4];
        for (quadrature, z, dp, sp, rp, op) in
            [(0, z_re, dp, sp, rp, op), (1, z_im, 0., 0., 0., 0.)]
        {
            let command = z - op;
            let source = response
                .source
                .drop_derivative
                .mul_add(dp - op, response.source.command_derivative * command);
            let sink = response
                .sink
                .drop_derivative
                .mul_add(op - sp, -response.sink.command_derivative * command);
            let cap_top = if quadrature == 0 {
                cp * w.mul_add(z_im, 1e-12 * (dp - z))
            } else {
                cp * w.mul_add(f64::from(u8::from(col == 0)) - z_re, -1e-12 * z)
            };
            let cap_bottom = if quadrature == 0 {
                cn * w.mul_add(z_im, 1e-12 * (sp - z))
            } else {
                cn * w.mul_add(f64::from(u8::from(col == 1)) - z_re, -1e-12 * z)
            };
            actual[0][quadrature] = -source - cap_top;
            actual[1][quadrature] = ladder
                .reference_return
                .mul_add(rp - sp, ladder.return_output.mul_add(z - sp, sink))
                - cap_bottom;
            actual[2][quadrature] = ladder
                .reference_return
                .mul_add(sp - rp, -ladder.reference_output * (rp - z));
            actual[3][quadrature] = source - sink;
        }
        for (value, expected) in actual.into_iter().flatten().zip([
            idd_re, idd_im, iss_re, iss_im, iref_re, iref_im, iout_re, iout_im,
        ]) {
            close(value, expected.parse()?, 5e-14);
        }
    }
    Ok(())
}

/// A one-ULP distance from either smooth endpoint must not be rounded away
/// by forming a dimensionless ratio close to unity before subtracting.
#[test]
fn driver_retains_adjacent_crossover_and_compliance_slopes() -> TestResult {
    for crossover in [0.003_f64, 0.17, 1e-300, 1e200] {
        let resistance = crossover;
        let driver = ComplementaryDriver::new(resistance, crossover, 0.37, 0.)?;
        let command = (-crossover).next_up();
        let slope = 0.5 * ((command + crossover) / crossover);
        let source = driver.evaluate(command, 1., 1., true)?.source;
        let expected_current = slope * slope;
        let expected_gain = slope / resistance;
        close(source.current / expected_current, 1., 8. * f64::EPSILON);
        close(
            source.command_derivative / expected_gain,
            1.,
            8. * f64::EPSILON,
        );
    }
    for compliance in [0.37_f64, 0.13, 1e-150, 1e150] {
        let driver = ComplementaryDriver::new(1., 0.01, compliance, 0.)?;
        let drop = compliance.next_down();
        let expected = 2. * ((compliance - drop) / compliance) / compliance;
        let response = driver.evaluate(1., drop, compliance, true)?.source;
        close(response.drop_derivative / expected, 1., 8. * f64::EPSILON);
    }
    Ok(())
}

#[test]
fn driver_preserves_finite_extreme_scale_responses() -> TestResult {
    // The branch gain is ~1e400 and the compliance ratio ~1e-400.
    // Neither can be represented alone, but all three outputs are finite.
    let response = ComplementaryDriver::new(1e-200, 1., 1e300, 0.)?
        .evaluate(1e200, 1e-100, 1e300, true)?
        .source;
    for (actual, expected) in [
        (response.current, 2.),
        (response.command_derivative, 2e-200),
        (response.drop_derivative, 2e100),
    ] {
        close(actual / expected, 1., 16. * f64::EPSILON);
    }
    // Below-rail compliance is unrepresentably large in isolation. Its
    // products with the physical command value and derivative are finite.
    let response = ComplementaryDriver::new(1e200, 1e-110, 1e-200, 0.)?
        .evaluate(1e-100, -1e200, 1., true)?
        .source;
    for (actual, expected) in [
        (response.current, -2e100),
        (response.command_derivative, -2e200),
        (response.drop_derivative, 2e-100),
    ] {
        close(actual / expected, 1., 16. * f64::EPSILON);
    }
    // Inactive branch with a compliance derivative that would overflow.
    let response = ComplementaryDriver::new(1., 0.01, f64::from_bits(1), 0.125)?
        .evaluate(-1., 0.5, 1., true)?
        .source;
    assert_eq!(response.current, 0.0625);
    assert_eq!(response.command_derivative, 0.);
    assert_eq!(response.drop_derivative, 0.125);
    Ok(())
}

#[test]
fn signed_driver_and_explicit_small_signal_tangents() -> TestResult {
    let driver = ComplementaryDriver::new(-2., 0.1, 0.5, -0.01)?;
    let source = driver.evaluate(1., 0.25, 1., true)?.source;
    close(source.current, -0.3775, 2. * f64::EPSILON);
    close(source.command_derivative, -0.375, 2. * f64::EPSILON);
    close(source.drop_derivative, -1.01, 2. * f64::EPSILON);
    let response = driver.evaluate(1., -0.25, 1., true)?;
    let exact = driver.small_signal(1., -0.25, 1., true, Linearization::EXACT)?;
    assert_eq!(
        response.source.command_derivative,
        exact.source.command_derivative
    );
    assert_eq!(
        response.source.drop_derivative,
        exact.source.drop_derivative
    );
    let alternative = driver.small_signal(
        1.,
        -0.25,
        1.,
        true,
        Linearization {
            clamp_negative_gain: true,
            compliance_slope_scale: 2.,
        },
    )?;
    assert_eq!(alternative.source.command_derivative, 0.);
    close(alternative.source.drop_derivative, -4.01, 4. * f64::EPSILON);
    assert_eq!(driver.evaluate(1., -0.25, 1., true)?, response);
    Ok(())
}
