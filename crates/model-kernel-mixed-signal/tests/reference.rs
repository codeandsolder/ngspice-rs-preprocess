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
            iret,
            iout,
        ] = fields.as_slice()
        else {
            panic!("invalid DAC fixture row");
        };
        let code = code.parse::<u64>()? ^ if *twos == "1" { 2048 } else { 0 };
        let ladder = R2rLadder::reduce(code, 12, *termination == "1", resistance.parse()?)?;
        let reference = reference.parse::<f64>()?;
        let ret = ret.parse::<f64>()?;
        let output = output.parse::<f64>()?;
        let actual = [
            ladder.reference_output * (reference - output)
                + ladder.reference_return * (reference - ret),
            ladder.return_output * (ret - output) + ladder.reference_return * (ret - reference),
            ladder.reference_output * (output - reference) + ladder.return_output * (output - ret),
        ];
        for (value, expected) in actual.into_iter().zip([iref, iret, iout]) {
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
            panic!("invalid DAC power-down fixture row");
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
        let actual_ref = ladder.reference_output * (reference - output)
            + ladder.reference_return * (reference - ret);
        let actual_out =
            ladder.reference_output * (output - reference) + ladder.return_output * (output - ret);
        for (actual, expected) in [(actual_ref, *iref), (actual_out, *iout)] {
            close(actual, expected, 5e-14 * expected.abs().max(gmin.abs()));
        }
        assert!(noise.output <= ladder.reference_output + ladder.return_output);
        // All thermal covariance is a sum of independent generators.
        assert!(noise.cross.abs() <= noise.reference.sqrt() * noise.output.sqrt() + 1e-18);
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
            panic!("invalid driver fixture row");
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
        let target = (ladder.reference_output * reference + ladder.return_output * ss) / total;
        let reference_current = -(ladder.reference_return
            + ladder.reference_output * ladder.return_output / total)
            * (reference - ss);
        let response = ComplementaryDriver::new(buffer, 0.001, 0.5, 1e-15)?.evaluate(
            target - output,
            dd - output,
            output - ss,
            true,
            Linearization::EXACT,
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
            let at = driver.evaluate(command, drop, drop, true, Linearization::EXACT)?;
            let plus = driver.evaluate(command + eps, drop, drop, true, Linearization::EXACT)?;
            let minus = driver.evaluate(command - eps, drop, drop, true, Linearization::EXACT)?;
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
            let plus =
                driver.evaluate(command, drop + eps, drop + eps, true, Linearization::EXACT)?;
            let minus =
                driver.evaluate(command, drop - eps, drop - eps, true, Linearization::EXACT)?;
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
            let off = driver.evaluate(command, drop, drop, false, Linearization::EXACT)?;
            assert_eq!(off.source.current, 1e-8 * drop);
            assert_eq!(off.source.command_derivative, 0.);
            assert_eq!(off.source.drop_derivative, 1e-8);
        }
    }
    Ok(())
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
            panic!("invalid driver AC row");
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
        let target = (ladder.reference_output * reference + ladder.return_output * ss) / total;
        let response = ComplementaryDriver::new(buffer, 0.001, 0.5, 1e-15)?.evaluate(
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
        // Independent complex KCL solution for the loaded internal ladder
        // node. The pure material driver returns real local derivatives.
        let w = std::f64::consts::TAU * freq;
        let denominator_re = total + (cp + cn) * 1e-12;
        let denominator_im = (cp + cn) * w;
        let rhs_re =
            ladder.reference_output * rp + ladder.return_output * sp + 1e-12 * (cp * dp + cn * sp);
        let rhs_im = w * (cp * dp + cn * sp);
        let denominator = denominator_re * denominator_re + denominator_im * denominator_im;
        let z_re = (rhs_re * denominator_re + rhs_im * denominator_im) / denominator;
        let z_im = (rhs_im * denominator_re - rhs_re * denominator_im) / denominator;
        let mut actual = [[0.; 2]; 4];
        for (quadrature, z, dp, sp, rp, op) in
            [(0, z_re, dp, sp, rp, op), (1, z_im, 0., 0., 0., 0.)]
        {
            let command = z - op;
            let source = response.source.command_derivative * command
                + response.source.drop_derivative * (dp - op);
            let sink = -response.sink.command_derivative * command
                + response.sink.drop_derivative * (op - sp);
            let cap_top = if quadrature == 0 {
                cp * (1e-12 * (dp - z) + w * z_im)
            } else {
                cp * (-1e-12 * z + w * (f64::from(u8::from(col == 0)) - z_re))
            };
            let cap_bottom = if quadrature == 0 {
                cn * (1e-12 * (sp - z) + w * z_im)
            } else {
                cn * (-1e-12 * z + w * (f64::from(u8::from(col == 1)) - z_re))
            };
            actual[0][quadrature] = -source - cap_top;
            actual[1][quadrature] = sink
                - ladder.return_output * (sp - z)
                - ladder.reference_return * (sp - rp)
                - cap_bottom;
            actual[2][quadrature] =
                -ladder.reference_output * (rp - z) - ladder.reference_return * (rp - sp);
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
