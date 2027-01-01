//! Exact input-limit derivatives and independent forced-terminal witnesses.
use model_kernel_mixed_signal::driver::input::{InputShaper, RailRelativeLimit};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "actual={actual:.17e}, expected={expected:.17e}"
    );
}

#[test]
fn independent_input_voltage_shaping() -> TestResult {
    let optional = |offset: &str, width: &str| {
        if offset == "-" && width == "-" {
            Ok(None)
        } else {
            Ok::<_, Box<dyn std::error::Error>>(Some(RailRelativeLimit::new(
                offset.parse()?,
                width.parse()?,
            )?))
        }
    };
    let mut count = 0;
    for row in include_str!("fixtures/amplifier_input.tsv").lines().skip(1) {
        let fields = row.split('\t').collect::<Vec<_>>();
        let [case, high, high_width, low, low_width, inv, non, current] = fields.as_slice() else {
            return Err("invalid input-shaping fixture row".into());
        };
        let shaper = InputShaper {
            upper: optional(high, high_width)?,
            lower: optional(low, low_width)?,
        };
        let positive = shaper.evaluate(non.parse()?, 5., 0.)?;
        let negative = shaper.evaluate(inv.parse()?, 5., 0.)?;
        let predicted = 0.01 * (positive.voltage - negative.voltage);
        let expected = current.parse::<f64>()?;
        assert!(
            (predicted - expected).abs() <= 1e-12,
            "{case}: predicted={predicted:.17e} expected={expected:.17e}; {row}"
        );
        count += 1;
    }
    assert_eq!(count, 1604);
    Ok(())
}

#[test]
fn exact_input_and_rail_partials_even_with_reversed_limits() -> TestResult {
    let h = 1e-6;
    for (upper, lower) in [(-0.2, 0.2), (-4., 4.)] {
        let shaper = InputShaper {
            upper: Some(RailRelativeLimit::new(upper, 0.3)?),
            lower: Some(RailRelativeLimit::new(lower, 0.7)?),
        };
        for input in [-1., 0.13, 1.11, 2.7, 4.77, 5.2, 8.] {
            let at = shaper.evaluate(input, 5., 0.)?;
            close(
                (shaper.evaluate(input + h, 5., 0.)?.voltage
                    - shaper.evaluate(input - h, 5., 0.)?.voltage)
                    / (2. * h),
                at.input_derivative,
                2e-9,
            );
            close(
                (shaper.evaluate(input, 5. + h, 0.)?.voltage
                    - shaper.evaluate(input, 5. - h, 0.)?.voltage)
                    / (2. * h),
                at.upper_derivative,
                2e-9,
            );
            close(
                (shaper.evaluate(input, 5., h)?.voltage - shaper.evaluate(input, 5., -h)?.voltage)
                    / (2. * h),
                at.lower_derivative,
                2e-9,
            );
            close(
                at.input_derivative + at.upper_derivative + at.lower_derivative,
                1.,
                4. * f64::EPSILON,
            );
        }
    }
    Ok(())
}

#[test]
fn hard_and_extreme_input_limit_boundaries() -> TestResult {
    let shaper = InputShaper {
        upper: Some(RailRelativeLimit::new(-0.5, 0.)?),
        lower: Some(RailRelativeLimit::new(0.5, 0.)?),
    };
    let at = shaper.evaluate(4.5, 5., 0.)?;
    assert_eq!(at.voltage, 4.5);
    assert_eq!(at.input_derivative, 1.);
    let at = shaper.evaluate(6., 5., 0.)?;
    assert_eq!(at.voltage, 4.5);
    assert_eq!(at.input_derivative, 0.);
    assert_eq!(at.upper_derivative, 1.);
    let at = shaper.evaluate(-1., 5., 0.)?;
    assert_eq!(at.voltage, 0.5);
    assert_eq!(at.lower_derivative, 1.);
    let shaper = InputShaper {
        upper: Some(RailRelativeLimit::new(-1e-100, 1e-100)?),
        lower: None,
    };
    let at = shaper.evaluate(1e200, 1e200, 0.)?;
    assert_eq!(at.voltage, 1e200);
    assert_eq!(at.input_derivative, 0.25);
    assert_eq!(at.upper_derivative, 0.75);
    let shaper = InputShaper {
        upper: Some(RailRelativeLimit::new(0., 1e100)?),
        lower: None,
    };
    let at = shaper.evaluate(1e-100, 0., 0.)?;
    close(at.upper_derivative / 2e-200, 1., 4. * f64::EPSILON);
    Ok(())
}
