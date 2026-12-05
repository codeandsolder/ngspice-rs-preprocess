//! Independent amplifier terminal observations and constitutive derivative checks.
use model_kernel_mixed_signal::driver::{
    ComplementaryDriver, CurrentLimit, Linearization, RailMaterial,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "actual={actual:.17e}, expected={expected:.17e}, error={:.17e}",
        actual - expected
    );
}

const fn rail(compliance_voltage: f64, leakage: f64, limit: Option<CurrentLimit>) -> RailMaterial {
    RailMaterial {
        compliance_voltage,
        leakage,
        thermal_conductance: 0.,
        limit,
    }
}

fn material(fields: &[&str]) -> Result<(ComplementaryDriver, f64), Box<dyn std::error::Error>> {
    let [
        cross,
        source,
        sink,
        leak,
        source_max,
        source_knee,
        sink_max,
        sink_knee,
    ] = fields
    else {
        return Err("invalid amplifier material row".into());
    };
    let limit = |maximum: &str, knee: &str| {
        if maximum == "-" && knee == "-" {
            Ok(None)
        } else {
            Ok::<_, Box<dyn std::error::Error>>(Some(CurrentLimit::new(
                maximum.parse()?,
                knee.parse()?,
            )?))
        }
    };
    let cross = cross.parse()?;
    let leak = leak.parse()?;
    let driver = ComplementaryDriver::from_current_command(
        cross,
        rail(source.parse()?, leak, limit(source_max, source_knee)?),
        rail(sink.parse()?, leak, limit(sink_max, sink_knee)?),
    )?;
    Ok((driver, cross))
}

#[test]
fn independent_amplifier_dc() -> TestResult {
    let mut count = 0;
    for row in include_str!("fixtures/amplifier_dc.tsv").lines().skip(1) {
        let fields = row.split('\t').collect::<Vec<_>>();
        let [
            case,
            parameters @ ..,
            command,
            source_drop,
            sink_drop,
            powered,
            source,
            sink,
        ] = fields.as_slice()
        else {
            return Err("invalid DC fixture row".into());
        };
        let (driver, _) = material(parameters)?;
        let response = driver.evaluate(
            command.parse()?,
            source_drop.parse()?,
            sink_drop.parse()?,
            *powered == "1",
        )?;
        let expected = [source.parse::<f64>()?, sink.parse::<f64>()?];
        for (actual, expected) in [response.source.current, response.sink.current]
            .into_iter()
            .zip(expected)
        {
            assert!(
                (actual - expected).abs() <= 1e-12,
                "{case}: actual={actual:.17e} expected={expected:.17e}; {row}"
            );
        }
        count += 1;
    }
    assert_eq!(count, 7426);
    Ok(())
}

fn static_ac(
    fixture: &str,
    count_expected: usize,
    double_crossover_slope: bool,
    tolerance: f64,
) -> TestResult {
    let mut count = 0;
    for row in fixture.lines().skip(1) {
        let fields = row.split('\t').collect::<Vec<_>>();
        let [
            case,
            parameters @ ..,
            command,
            source_drop,
            sink_drop,
            delta_command,
            delta_source,
            delta_sink,
            source,
            sink,
        ] = fields.as_slice()
        else {
            return Err("invalid AC fixture row".into());
        };
        let (driver, cross) = material(parameters)?;
        let command = command.parse::<f64>()?;
        let response = driver.small_signal(
            command,
            source_drop.parse()?,
            sink_drop.parse()?,
            true,
            Linearization {
                clamp_negative_gain: true,
                compliance_slope_scale: if double_crossover_slope && command.abs() < cross {
                    2.
                } else {
                    1.
                },
            },
        )?;
        let delta_command = delta_command.parse::<f64>()?;
        let actual = [
            response.source.command_derivative.mul_add(
                delta_command,
                response.source.drop_derivative * delta_source.parse::<f64>()?,
            ),
            response.sink.command_derivative.mul_add(
                -delta_command,
                response.sink.drop_derivative * delta_sink.parse::<f64>()?,
            ),
        ];
        for (actual, expected) in actual
            .into_iter()
            .zip([source.parse::<f64>()?, sink.parse()?])
        {
            assert!(
                (actual - expected).abs() <= tolerance,
                "{case}: actual={actual:.17e} expected={expected:.17e}; {row}"
            );
        }
        count += 1;
    }
    assert_eq!(count, count_expected);
    Ok(())
}

#[test]
fn independent_amplifier_static_ac() -> TestResult {
    static_ac(include_str!("fixtures/amplifier_ac.tsv"), 160, true, 1e-10)
}

#[test]
fn independent_boundary_ac() -> TestResult {
    static_ac(
        include_str!("fixtures/amplifier_boundary_ac.tsv"),
        78,
        true,
        1e-15,
    )
}

#[test]
fn independent_affine_dc_and_ac() -> TestResult {
    let mut count = 0;
    for row in include_str!("fixtures/amplifier_affine.tsv")
        .lines()
        .skip(1)
    {
        let fields = row.split('\t').collect::<Vec<_>>();
        let [
            case,
            parameters @ ..,
            selector,
            affine,
            source_drop,
            sink_drop,
            source,
            sink,
        ] = fields.as_slice()
        else {
            return Err("invalid affine DC fixture row".into());
        };
        let (driver, _) = material(parameters)?;
        let response = driver.evaluate_affine(
            selector.parse()?,
            affine.parse()?,
            source_drop.parse()?,
            sink_drop.parse()?,
            true,
        )?;
        for (actual, expected) in [response.source.current, response.sink.current]
            .into_iter()
            .zip([source.parse::<f64>()?, sink.parse()?])
        {
            assert!(
                (actual - expected).abs() <= 1e-12,
                "{case}: actual={actual:.17e} expected={expected:.17e}; {row}"
            );
        }
        count += 1;
    }
    assert_eq!(count, 734);
    static_ac(
        include_str!("fixtures/amplifier_affine_ac.tsv"),
        72,
        false,
        1e-14,
    )
}

#[test]
fn hard_limits_disabled_branches_and_explicit_noise() -> TestResult {
    let mut source = rail(0.3, 0.125, Some(CurrentLimit::new(0.5, 0.)?));
    source.thermal_conductance = 0.0625;
    let sink = rail(0.75, -0.25, Some(CurrentLimit::new(0., 0.)?));
    let driver = ComplementaryDriver::from_current_command(0., source, sink)?;
    for (command, amplitude, derivative) in [
        (-0.2, 0., 0.),
        (0., 0., 0.),
        (0.25, 0.25, 1.),
        (0.5, 0.5, 1.),
        (0.75, 0.5, 0.),
    ] {
        let result = driver.evaluate(command, 1., 1., true)?;
        assert_eq!(result.source.current, amplitude + 0.125);
        assert_eq!(result.source.command_derivative, derivative);
        assert_eq!(result.sink.current, -0.25);
        assert_eq!(result.sink.command_derivative, 0.);
    }
    let off = driver.evaluate(0.75, 1., 1., false)?;
    assert_eq!(off.source.current, 0.125);
    assert_eq!(off.sink.current, -0.25);
    assert_eq!(driver.thermal_noise().source, 0.0625);
    assert_eq!(driver.thermal_noise().sink, 0.);
    for (maximum, knee) in [
        (-1., 0.),
        (0., 1.),
        (1., -1.),
        (f64::INFINITY, 0.),
        (1., f64::NAN),
    ] {
        assert!(CurrentLimit::new(maximum, knee).is_err());
    }
    Ok(())
}

#[test]
fn asymmetric_affine_newton_partials() -> TestResult {
    let driver = ComplementaryDriver::from_current_command(
        0.125,
        rail(0.5, 0.013, Some(CurrentLimit::new(0.5, 0.5)?)),
        rail(0.75, 0.007, Some(CurrentLimit::new(0.6, 0.25)?)),
    )?;
    let h = 1e-7;
    // Do not straddle the actual material's derivative discontinuities.
    for selector in [-0.9, -0.41, -0.08, 0., 0.08, 0.32, 0.9] {
        for affine in [-0.47, 0.21, 0.78] {
            for drop in [-0.3, 0.09, 0.33, 1.] {
                let at = driver.evaluate_affine(selector, affine, drop, drop, true)?;
                let plus = driver.evaluate_affine(selector + h, affine, drop, drop, true)?;
                let minus = driver.evaluate_affine(selector - h, affine, drop, drop, true)?;
                close(
                    (plus.source.current - minus.source.current) / (2. * h),
                    at.source.selector_derivative,
                    1e-8,
                );
                close(
                    (plus.sink.current - minus.sink.current) / (2. * h),
                    -at.sink.selector_derivative,
                    1e-8,
                );
                let plus = driver.evaluate_affine(selector, affine + h, drop, drop, true)?;
                let minus = driver.evaluate_affine(selector, affine - h, drop, drop, true)?;
                close(
                    (plus.source.current - minus.source.current) / (2. * h),
                    at.source.affine_derivative,
                    1e-8,
                );
                close(
                    (plus.sink.current - minus.sink.current) / (2. * h),
                    -at.sink.affine_derivative,
                    1e-8,
                );
                let plus = driver.evaluate_affine(selector, affine, drop + h, drop + h, true)?;
                let minus = driver.evaluate_affine(selector, affine, drop - h, drop - h, true)?;
                close(
                    (plus.source.current - minus.source.current) / (2. * h),
                    at.source.drop_derivative,
                    1e-8,
                );
                close(
                    (plus.sink.current - minus.sink.current) / (2. * h),
                    at.sink.drop_derivative,
                    1e-8,
                );
                let ordinary = driver.evaluate(selector, drop, drop, true)?;
                let coincident = driver.evaluate_affine(selector, selector, drop, drop, true)?;
                close(ordinary.source.current, coincident.source.current, 1e-16);
                close(ordinary.sink.current, coincident.sink.current, 1e-16);
                close(
                    ordinary.source.command_derivative,
                    coincident.source.selector_derivative + coincident.source.affine_derivative,
                    1e-16,
                );
                close(
                    ordinary.sink.command_derivative,
                    coincident.sink.selector_derivative + coincident.sink.affine_derivative,
                    1e-16,
                );
            }
        }
    }
    Ok(())
}

#[test]
fn pole_limited_stage_has_asymmetric_selection_and_singular_boundary() -> TestResult {
    let rail = rail(0.5, 0., None);
    let driver = ComplementaryDriver::from_pole_command(2., 0.125, rail, rail)?;
    for (e, source, sink) in [
        (-2.5, 0., 0.),
        (-1., 0., 2.),
        (-0.125, 0., 0.),
        (-0.1, 0., 0.),
        (0., 0., 0.),
        (1., 2., 0.),
        (2.5, 0., 0.),
    ] {
        let response = driver.evaluate(e, 1., 1., true)?;
        assert_eq!(response.source.current, source);
        assert_eq!(response.sink.current, sink);
        if e.abs().to_bits() == 1_f64.to_bits() {
            assert_eq!(
                response.source.command_derivative + response.sink.command_derivative,
                4.
            );
        }
    }
    assert!(driver.evaluate(2., 1., 1., true).is_err());
    assert!(driver.evaluate(-2., 1., 1., true).is_err());
    assert!(driver.evaluate(2., 1., 1., false).is_ok());
    Ok(())
}

#[test]
fn limited_driver_retains_extreme_intermediate_products() -> TestResult {
    let source = rail(1e-200, 0., Some(CurrentLimit::new(1e-100, 1e-100)?));
    let sink = rail(1., 0., Some(CurrentLimit::new(0., 0.)?));
    let driver = ComplementaryDriver::from_current_command(0., source, sink)?;
    // Gain ~1e-400 multiplied by negative compliance ~1e300.
    let response = driver.evaluate(1e100, -1e100, 0., true)?.source;
    close(response.current / -2e200, 1., 8. * f64::EPSILON);
    close(response.command_derivative / -2e-100, 1., 8. * f64::EPSILON);
    close(response.drop_derivative / 2e100, 1., 8. * f64::EPSILON);
    // The local crossover coordinate 2*c would overflow.
    let source = rail(1., 0., Some(CurrentLimit::new(0.25, 0.125)?));
    let driver = ComplementaryDriver::from_current_command(1e308, source, sink)?;
    let response = driver.evaluate(5e307, 1., 1., true)?.source;
    close(response.current, 0.09375, 8. * f64::EPSILON);
    assert!(response.command_derivative > 0.);
    Ok(())
}

#[test]
fn current_limit_retains_knee_smaller_than_one_ulp_of_maximum() -> TestResult {
    let source = rail(1., 0., Some(CurrentLimit::new(1e100, 1e-100)?));
    let sink = rail(1., 0., None);
    let driver = ComplementaryDriver::from_current_command(0., source, sink)?;
    let result = driver.evaluate(1e100, 1., 1., true)?;
    assert_eq!(result.source.current, 1e100);
    assert_eq!(result.source.command_derivative, 0.25);
    Ok(())
}

#[test]
fn tangent_does_not_require_representable_dc_current() -> TestResult {
    let source = rail(1., 1e308, None);
    let sink = rail(1., 0., None);
    let driver = ComplementaryDriver::from_current_command(0., source, sink)?;
    assert!(driver.evaluate(0., 2., 0., false).is_err());
    let tangent = driver.small_signal(0., 2., 0., false, Linearization::EXACT)?;
    assert_eq!(tangent.source.drop_derivative, 1e308);
    assert_eq!(tangent.source.command_derivative, 0.);
    Ok(())
}

#[test]
fn opposing_unrepresentable_current_terms_cancel_before_rounding() -> TestResult {
    let source = rail(2., -1e308, None);
    let sink = rail(1., 0., None);
    let driver = ComplementaryDriver::from_current_command(0., source, sink)?;
    let result = driver.evaluate(1e308, -2., 0., true)?;
    assert_eq!(result.source.current, 0.);
    assert_eq!(result.source.command_derivative, -2.);
    assert_eq!(result.source.drop_derivative, 0.);
    let affine = driver.evaluate_affine(1e308, 1e308, -2., 0., true)?;
    assert_eq!(affine.source.current, 0.);
    assert_eq!(affine.source.drop_derivative, 0.);
    Ok(())
}
