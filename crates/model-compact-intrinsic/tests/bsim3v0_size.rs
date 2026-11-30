use model_compact_intrinsic::{
    ModelError, ModelVariant, MosPolarity, ParameterScope, ParameterType, ParameterValue,
    bsim3v0::{Bsim3V0InstanceSetup, Bsim3V0ModelSetup, size_dependent_names},
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn fixture(input: &str) -> Result<Bsim3V0InstanceSetup, Box<dyn std::error::Error>> {
    let mut nominal = 300.15;
    let mut temperature = 300.15;
    let mut polarity = MosPolarity::Nmos;
    let mut model = Vec::new();
    let mut instance = Vec::new();
    for line in input.lines().filter(|line| !line.starts_with('#')) {
        let mut words = line.split_whitespace();
        let kind = words.next().ok_or("input scope")?;
        if kind == "t" {
            nominal = words.next().ok_or("nominal temperature")?.parse()?;
            temperature = words.next().ok_or("temperature")?.parse()?;
            continue;
        }
        let (scope, destination) = match kind {
            "m" => (ParameterScope::Model, &mut model),
            "i" => (ParameterScope::Instance, &mut instance),
            _ => return Err(format!("invalid scope {kind}").into()),
        };
        let name = words.next().ok_or("parameter name")?;
        let spec = ModelVariant::Bsim3V0
            .parameter(scope, name)
            .ok_or("schema")?;
        let value = match spec.kind {
            ParameterType::Real => ParameterValue::Real(words.next().ok_or("scalar")?.parse()?),
            ParameterType::Integer => {
                ParameterValue::Integer(words.next().ok_or("selector")?.parse()?)
            }
            ParameterType::Flag => ParameterValue::Flag(words.next().ok_or("flag")? == "1"),
            ParameterType::RealVector => ParameterValue::RealVector(
                words.by_ref().map(str::parse).collect::<Result<_, _>>()?,
            ),
            ParameterType::Text => return Err("unexpected text value".into()),
        };
        if scope == ParameterScope::Model && value == ParameterValue::Flag(true) {
            polarity = match name {
                "nmos" => MosPolarity::Nmos,
                "pmos" => MosPolarity::Pmos,
                _ => return Err("unknown polarity flag".into()),
            };
        }
        assert!(words.next().is_none(), "{line}");
        destination.push((name, value));
    }
    let prepared = Bsim3V0ModelSetup::prepare(model, polarity, nominal)?;
    Ok(prepared.prepare_instance(instance, temperature)?)
}

fn coefficient(prepared: &Bsim3V0InstanceSetup, name: &str) -> Option<f64> {
    Some(match name {
        "length" => prepared.geometry.length,
        "width" => prepared.geometry.width,
        "multiplier" => prepared.multiplier,
        "nqsmod" => f64::from(prepared.nqs_mod),
        "ad" => prepared.drain.area,
        "as" => prepared.source.area,
        "pd" => prepared.drain.perimeter,
        "ps" => prepared.source.perimeter,
        "nrd" => prepared.drain.squares,
        "nrs" => prepared.source.squares,
        "drain_conductance" => prepared.drain.series_conductance,
        "source_conductance" => prepared.source.series_conductance,
        "icvds" => prepared.initial_voltages[0],
        "icvgs" => prepared.initial_voltages[1],
        "icvbs" => prepared.initial_voltages[2],
        "off" => f64::from(u8::from(prepared.off)),
        "polarity" => match prepared.polarity {
            MosPolarity::Nmos => 1.,
            MosPolarity::Pmos => -1.,
        },
        "pb" => prepared.pb,
        "pbsw" => prepared.pbsw,
        "vtm" => prepared.thermal_voltage,
        "vcrit" => prepared.vcrit,
        "factor1" => prepared.factor1,
        _ => return prepared.pparam(name),
    })
}

fn check_fixture(reference: &str) -> TestResult {
    let (inputs, output) = reference.split_once("\n--\n").ok_or("fixture separator")?;
    let prepared = fixture(inputs)?;
    assert_eq!(prepared, fixture(inputs)?);
    let mut checked = std::collections::BTreeSet::new();
    for line in output.lines() {
        let (name, value) = line.split_once(' ').ok_or("reference row")?;
        let expected: f64 = value.parse()?;
        let actual =
            coefficient(&prepared, name).ok_or_else(|| format!("unknown coefficient {name}"))?;
        let tolerance = 2e-12 * expected.abs().max(actual.abs()).max(1e-30);
        assert!(
            actual.is_finite() && (actual - expected).abs() <= tolerance,
            "{name}: expected {expected:.17e}, actual {actual:.17e}"
        );
        assert!(checked.insert(name), "duplicate {name}");
    }
    for name in size_dependent_names() {
        assert!(
            checked.contains(name),
            "missing size-dependent parameter {name}"
        );
    }
    assert_eq!(checked.len(), 125);
    Ok(())
}

#[test]
fn native_v30_size_and_temperature_reference() -> TestResult {
    for case in [
        include_str!("fixtures/bsim3v0/default-size.txt"),
        include_str!("fixtures/bsim3v0/derived-size.txt"),
        include_str!("fixtures/bsim3v0/positive-k2-size.txt"),
        include_str!("fixtures/bsim3v0/binned-size.txt"),
    ] {
        check_fixture(case)?;
    }
    Ok(())
}

#[test]
fn independent_occurrences_and_invalid_geometry() -> TestResult {
    use ParameterValue::{Real, RealVector};
    let model = Bsim3V0ModelSetup::prepare([("rsh", Real(25.))], MosPolarity::Nmos, 300.15)?;
    let first = model.prepare_instance([("nrd", Real(2.))], 300.15)?;
    let second = model.prepare_instance([("nrd", Real(5.))], 300.15)?;
    assert_eq!(first.geometry, second.geometry);
    assert_eq!(first.drain.series_conductance, 0.02);
    assert_eq!(second.drain.series_conductance, 0.008);
    for input in [
        ("l", Real(0.)),
        ("w", Real(-1e-6)),
        ("m", Real(0.)),
        ("ic", RealVector(vec![])),
        ("ic", RealVector(vec![0.; 4])),
    ] {
        assert!(model.prepare_instance([input], 300.15).is_err());
    }
    let model = Bsim3V0ModelSetup::prepare([("dlc", Real(1e-6))], MosPolarity::Nmos, 300.15)?;
    assert!(model.prepare_instance([("l", Real(1e-6))], 300.15).is_err());
    assert!(model.prepare_instance([], 0.).is_err());
    Ok(())
}

#[test]
fn native_body_effect_warnings_are_ordered() -> TestResult {
    use ParameterValue::Real;
    use model_compact_intrinsic::bsim3v0::Bsim3V0BodyWarning;
    let model = Bsim3V0ModelSetup::prepare(
        [
            ("k2", Real(0.1)),
            ("gamma2", Real(0.3)),
            ("nsub", Real(1e17)),
            ("vbx", Real(-0.2)),
        ],
        MosPolarity::Nmos,
        300.15,
    )?;
    let instance = model.prepare_instance([], 300.15)?;
    assert_eq!(
        instance.warnings(),
        [
            Bsim3V0BodyWarning::MissingK1,
            Bsim3V0BodyWarning::IgnoredBodyParameter("nsub"),
            Bsim3V0BodyWarning::IgnoredBodyParameter("vbx"),
            Bsim3V0BodyWarning::IgnoredBodyParameter("gamma2"),
        ]
    );
    Ok(())
}

#[test]
fn native_v30_intrinsic_dc_reference() -> TestResult {
    use model_compact_intrinsic::bsim3v0::Bsim3V0Bias;
    use model_kernel_api::taylor::GuardRecorder;
    let mut count = 0;
    for reference in [
        include_str!("fixtures/bsim3v0/nmos-default-dc.txt"),
        include_str!("fixtures/bsim3v0/nmos-mob2-dc.txt"),
        include_str!("fixtures/bsim3v0/pmos-mob3-dc.txt"),
        include_str!("fixtures/bsim3v0/nmos-short-dc.txt"),
    ] {
        let (inputs, output) = reference.split_once("\n--\n").ok_or("fixture separator")?;
        let prepared = fixture(inputs)?;
        for line in output.lines().filter(|line| !line.starts_with('#')) {
            let values: Vec<f64> = line
                .split_whitespace()
                .map(str::parse)
                .collect::<Result<_, _>>()?;
            let [
                vd,
                vg,
                vb,
                ids,
                vth,
                vdsat,
                fd_d,
                fd_g,
                fd_b,
                native_gds,
                native_gm,
                native_gmbs,
            ]: [f64; 12] = values.try_into().map_err(|_| "invalid row width")?;
            let point = prepared.evaluate_channel(
                Bsim3V0Bias {
                    vds: vd,
                    vgs: vg,
                    vbs: vb,
                },
                &mut GuardRecorder::disabled(),
            )?;
            let cancellation = 16. * f64::EPSILON * vdsat.abs() * native_gds.abs();
            // The central difference at exactly zero VDS has a native
            // subtractive roundoff floor in addition to its ordinary error.
            let zero_fd_noise = if vd == 0. { cancellation / 1e-5 } else { 0. };
            let c_jacobian = if vd < 0. {
                [
                    native_gds + native_gm + native_gmbs,
                    -native_gm,
                    -native_gmbs,
                ]
            } else {
                [native_gds, native_gm, native_gmbs]
            };
            if vd == 0. {
                assert_eq!(point.ids, 0.);
                assert_eq!(point.dids[1], 0.);
                assert_eq!(point.dids[2], 0.);
            }
            for (name, expected, actual, rel, abs) in [
                (
                    "ids",
                    ids,
                    point.ids,
                    2e-6,
                    // The native subtractive Vdseff can leave a residual
                    // of a few ulps of Vdsat even at zero drain voltage.
                    1e-27 + cancellation,
                ),
                ("vth", vth, point.threshold, 1e-8, 1e-11),
                ("vdsat", vdsat, point.vdsat, 1e-8, 1e-11),
                ("dVds", fd_d, point.dids[0], 5e-5, 1e-23),
                ("dVgs", fd_g, point.dids[1], 5e-5, 1e-23 + zero_fd_noise),
                ("dVbs", fd_b, point.dids[2], 5e-5, 1e-23 + zero_fd_noise),
                ("C_gds", c_jacobian[0], point.dids[0], 5e-6, 1e-23),
                (
                    "C_gm",
                    c_jacobian[1],
                    point.dids[1],
                    5e-6,
                    1e-23 + cancellation,
                ),
                (
                    "C_gmbs",
                    c_jacobian[2],
                    point.dids[2],
                    5e-6,
                    1e-23 + cancellation,
                ),
            ] {
                let tolerance = f64::mul_add(rel, expected.abs().max(actual.abs()), abs);
                assert!(
                    (actual - expected).abs() <= tolerance,
                    "{inputs}\n{vd} {vg} {vb} {name}: expected {expected:.17e}, actual {actual:.17e}, tolerance {tolerance:.17e}"
                );
            }
            assert_eq!(point.reverse, vd < 0.);
            count += 1;
        }
    }
    assert_eq!(count, 108);
    Ok(())
}

#[test]
fn channel_taylor_derivatives_and_mode_guards() -> TestResult {
    use model_compact_intrinsic::bsim3v0::Bsim3V0Bias;
    use model_kernel_api::taylor::{GuardRecorder, GuardTrace, arithmetic::Series};
    let (inputs, _) = include_str!("fixtures/bsim3v0/nmos-mob2-dc.txt")
        .split_once("\n--\n")
        .ok_or("fixture")?;
    let instance = fixture(inputs)?;
    for (drain, slope) in [(0.8, 0.1), (-0.8, 0.1), (0., -0.1), (0., 0.1)] {
        let series = Bsim3V0Bias {
            vds: Series::from_coefficients([drain, slope, 0.01, 0.])?,
            vgs: Series::from_coefficients([1.7, 0.3, -0.02, 0.])?,
            vbs: Series::from_coefficients([-1., 0.05, 0.03, 0.])?,
        };
        let mut trace = GuardTrace::default();
        let point = instance.evaluate_channel(series, &mut GuardRecorder::new(&mut trace))?;
        let expected_reverse = drain < 0. || (drain == 0. && slope < 0.);
        assert_eq!(point.reverse, expected_reverse);
        let mode = trace
            .records()
            .iter()
            .find(|guard| guard.site == 0)
            .ok_or("mode guard")?;
        assert_eq!(mode.selected, expected_reverse);
        let mut sites = std::collections::BTreeSet::new();
        assert!(trace.records().iter().all(|guard| sites.insert(guard.site)));
        let evaluate = |time: f64| -> Result<_, ModelError> {
            let at = |s: Series| {
                (0..=s.order())
                    .rev()
                    .fold(0., |sum: f64, k| sum.mul_add(time, s.coefficient(k)))
            };
            instance.evaluate_channel(
                Bsim3V0Bias {
                    vds: at(series.vds),
                    vgs: at(series.vgs),
                    vbs: at(series.vbs),
                },
                &mut GuardRecorder::disabled(),
            )
        };
        let h = 1e-4;
        for time in [h, 2. * h] {
            let native = evaluate(time)?;
            for (germ, scalar) in [
                (point.ids, native.ids),
                (point.isub, native.isub),
                (point.dids[0], native.dids[0]),
                (point.dids[1], native.dids[1]),
                (point.dids[2], native.dids[2]),
            ] {
                let evaluated = (0..=germ.order())
                    .rev()
                    .fold(0., |sum: f64, k| sum.mul_add(time, germ.coefficient(k)));
                let tolerance = 2e-8_f64.mul_add(scalar.abs().max(evaluated.abs()), 1e-18);
                assert!(
                    (evaluated - scalar).abs() <= tolerance,
                    "{drain} {slope}: {evaluated:e} != {scalar:e}"
                );
            }
        }
        let chain = point.dids[2].coefficient(0).mul_add(
            0.05,
            point.dids[1]
                .coefficient(0)
                .mul_add(0.3, point.dids[0].coefficient(0) * slope),
        );
        assert!((point.ids.coefficient(1) - chain).abs() <= 1e-12 * chain.abs().max(1e-30));
    }
    // A nonzero tiny drain voltage must not be rounded to zero by the
    // subtraction in the original Vdseff formula.
    let point = instance.evaluate_channel(
        Bsim3V0Bias {
            vds: 1e-18,
            vgs: 2.,
            vbs: -0.1,
        },
        &mut GuardRecorder::disabled(),
    )?;
    assert!(point.ids > 0. && point.vdseff > 0.);
    assert!((point.ids / 1e-18 - point.dids[0]).abs() <= 1e-10 * point.dids[0].abs());
    Ok(())
}

#[test]
fn native_v30_internal_channel_observables() -> TestResult {
    use model_compact_intrinsic::bsim3v0::Bsim3V0Bias;
    use model_kernel_api::taylor::GuardRecorder;
    let mut count = 0;
    for reference in [
        include_str!("fixtures/bsim3v0/nmos-default-dc-internal.txt"),
        include_str!("fixtures/bsim3v0/nmos-mob2-dc-internal.txt"),
        include_str!("fixtures/bsim3v0/pmos-mob3-dc-internal.txt"),
        include_str!("fixtures/bsim3v0/nmos-short-dc-internal.txt"),
    ] {
        let (inputs, output) = reference.split_once("\n--\n").ok_or("fixture separator")?;
        let prepared = fixture(inputs)?;
        for line in output.lines().filter(|line| !line.starts_with('#')) {
            let values: Vec<f64> = line
                .split_whitespace()
                .map(str::parse)
                .collect::<Result<_, _>>()?;
            let [vd, vg, vb, mobility, qinv, isub, fd_d, fd_g, fd_b]: [f64; 9] =
                values.try_into().map_err(|_| "invalid row width")?;
            let point = prepared.evaluate_channel(
                Bsim3V0Bias {
                    vds: vd,
                    vgs: vg,
                    vbs: vb,
                },
                &mut GuardRecorder::disabled(),
            )?;
            for (name, expected, actual, rel, abs) in [
                ("mobility", mobility, point.mobility, 2e-8, 1e-14),
                ("qinv", qinv, point.qinv, 2e-6, 1e-29),
                ("isub", isub, point.isub, 2e-6, 1e-27),
                ("dIsub/dVds", fd_d, point.disub[0], 5e-5, 1e-23),
                ("dIsub/dVgs", fd_g, point.disub[1], 5e-5, 1e-23),
                ("dIsub/dVbs", fd_b, point.disub[2], 5e-5, 1e-23),
            ] {
                let tolerance = f64::mul_add(rel, expected.abs().max(actual.abs()), abs);
                assert!(
                    (actual - expected).abs() <= tolerance,
                    "{inputs}\n{vd} {vg} {vb} {name}: expected {expected:.17e}, actual {actual:.17e}, tolerance {tolerance:.17e}"
                );
            }
            count += 1;
        }
    }
    assert_eq!(count, 108);
    Ok(())
}
