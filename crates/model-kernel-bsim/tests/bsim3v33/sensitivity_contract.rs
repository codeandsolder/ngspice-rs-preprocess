use super::*;
use model_kernel_api::taylor::arithmetic::{Scalar, Tangent};
use model_kernel_bsim::bsim3v33::{Bsim3Sensitivity, OperatingAsk, ParameterDirection};

fn direction(scope: ParameterScope, name: &str) -> TestResult<ParameterDirection> {
    let slot = ModelVariant::Bsim3V33
        .parameter(scope, name)
        .ok_or("missing parameter specification")?
        .slot;
    Ok(match scope {
        ParameterScope::Model => ParameterDirection::Model(slot),
        ParameterScope::Instance => ParameterDirection::Instance(slot),
    })
}

fn check_primal(value: Tangent, expected: f64, label: &str) {
    assert!(value.is_finite(), "nonfinite parameter germ for {label}");
    close(label, value.coefficient(0), expected, 3e-12, 1e-28);
}

fn check_observations(
    artifact: &Artifact<Bsim3V33Kernel>,
    prepared: &Prepared<Bsim3V33Kernel>,
    coordinates: &[f64],
    sensitivity: &Bsim3Sensitivity,
) -> TestResult {
    let mut buffer = PointBuffer::new(artifact.descriptor())?;
    let observed = artifact.evaluate_observed(prepared, coordinates, &mut buffer.point())?;
    let germ = &sensitivity.observations;
    assert_eq!(observed.polarity, germ.polarity);
    for &ask in OperatingAsk::ALL {
        match (germ.ask(ask), observed.ask(ask)) {
            (Some(value), Some(expected)) => check_primal(value, expected, ask.keyword()),
            (None, None) => {}
            _ => {
                return Err(format!(
                    "parameter evaluation changed availability of {}",
                    ask.keyword()
                )
                .into());
            }
        }
    }
    for (actual, expected) in [
        (germ.intrinsic.voltage, observed.intrinsic.voltage),
        (germ.intrinsic.current, observed.intrinsic.current),
        (germ.external_current, observed.external_current),
    ] {
        for (value, reference) in actual.into_iter().zip(expected) {
            check_primal(value, reference, "terminal observation");
        }
    }
    match (germ.intrinsic.charge, observed.intrinsic.charge) {
        (Some(actual), Some(expected)) => {
            for (value, reference) in actual.into_iter().zip(expected) {
                check_primal(value, reference, "terminal storage");
            }
        }
        (None, None) => {}
        _ => return Err("parameter evaluation changed terminal storage availability".into()),
    }
    match (germ.deficit, observed.deficit) {
        (Some(actual), Some(expected)) => {
            check_primal(actual.coordinate, expected.coordinate, "deficit coordinate");
            check_primal(actual.residual, expected.residual, "deficit residual");
            check_primal(actual.storage, expected.storage, "deficit storage");
        }
        (None, None) => {}
        _ => return Err("parameter evaluation changed deficit layout".into()),
    }
    let metadata = artifact.metadata(prepared)?;
    check_primal(germ.multiplier, metadata.multiplier, "multiplicity");
    check_primal(
        sensitivity.temperature_k,
        metadata.temperature_k,
        "temperature",
    );
    check_primal(
        sensitivity.nominal_temperature_k,
        metadata.nominal_temperature_k,
        "nominal temperature",
    );
    let g = sensitivity.geometry;
    let m = metadata.geometry;
    for (value, expected) in [
        (g.drawn_length, m.drawn_length),
        (g.drawn_width, m.drawn_width),
        (g.effective_length, m.effective_length),
        (g.effective_width, m.effective_width),
        (g.cv_length, m.cv_length),
        (g.cv_width, m.cv_width),
        (g.drain_area, m.drain_area),
        (g.source_area, m.source_area),
        (g.drain_perimeter, m.drain_perimeter),
        (g.source_perimeter, m.source_perimeter),
        (g.drain_conductance, m.drain_conductance),
        (g.source_conductance, m.source_conductance),
        (g.reported_length, m.reported_length),
    ] {
        check_primal(value, expected, "geometry");
    }
    Ok(())
}

fn check_width_derivative(
    out: &model_kernel_api::Point<'_>,
    plus: &Sample,
    minus: &Sample,
    h: f64,
    storage: bool,
) {
    for (name, actual, high, low) in [
        ("F", &*out.current, &plus.current, &minus.current),
        (
            "branch",
            &*out.residual.values,
            &plus.components,
            &minus.components,
        ),
        (
            "J",
            &*out.conductance,
            &plus.conductance,
            &minus.conductance,
        ),
        ("Q", &*out.charge, &plus.charge, &minus.charge),
        (
            "C",
            &*out.capacitance,
            &plus.capacitance,
            &minus.capacitance,
        ),
    ] {
        if !storage && matches!(name, "Q" | "C") {
            assert!(actual.iter().all(|value| value.is_nan()));
            continue;
        }
        assert_eq!(actual.len(), high.len());
        assert_eq!(actual.len(), low.len());
        for (index, ((value, high), low)) in actual.iter().zip(high).zip(low).enumerate() {
            let expected = (high - low) / (2. * h);
            let floor = 128. * f64::EPSILON * high.abs().max(low.abs()) / (2. * h);
            close(
                &format!("width derivative {name}[{index}]"),
                *value,
                expected,
                8e-5,
                floor,
            );
        }
    }
}

#[test]
fn parameter_observations_are_the_prepared_point_in_all_layouts() -> TestResult {
    for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
        let sign = if polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        for squares in [[0., 0.], [2., 0.], [0., 3.], [2., 3.]] {
            for capmod in 0..=3 {
                for (nqs, acnqs, xpart, requirement) in [
                    (0, 0, 0., ChargeRequirement::QuasiStatic),
                    (1, 0, 0.5, ChargeRequirement::Dynamic),
                    (0, 1, 1., ChargeRequirement::Dynamic),
                    (1, 1, 0., ChargeRequirement::Dynamic),
                    (1, 0, 0., ChargeRequirement::StaticAllowed),
                    (0, 0, -1., ChargeRequirement::StaticAllowed),
                ] {
                    let mut context = model_with_parameters(
                        polarity,
                        1,
                        capmod,
                        [
                            ("nqsmod", Integer(nqs)),
                            ("acnqsmod", Integer(acnqs)),
                            ("xpart", Real(xpart)),
                        ],
                    )?;
                    let (artifact, _) = artifact(
                        &mut context,
                        &instance(squares, 2.)?,
                        1e-12,
                        [111; 16],
                        requirement,
                    )?;
                    let mut parameters = values(&artifact);
                    let width = 6.7e-6;
                    let h = width * 2e-5;
                    edit(&artifact, &mut parameters, "w", width)?;
                    edit(&artifact, &mut parameters, "m", 1.7)?;
                    let temperature = Temp {
                        reference_kelvin: 315.,
                        ambient_rise: 35.,
                    };
                    let prepared = artifact.prepare(&parameters, temperature)?;
                    edit(&artifact, &mut parameters, "w", width + h)?;
                    let plus = artifact.prepare(&parameters, temperature)?;
                    edit(&artifact, &mut parameters, "w", width - h)?;
                    let minus = artifact.prepare(&parameters, temperature)?;
                    let width_direction = direction(ParameterScope::Instance, "w")?;
                    let metadata = artifact.metadata(&prepared)?;
                    for drain in [-0.8_f64, 0.8] {
                        let mut coordinates = vec![0.; artifact.descriptor().equations.len()];
                        coordinates[..4].copy_from_slice(
                            &[drain, 1.8, 0., drain.min(0.) - 0.35].map(|v| sign * v),
                        );
                        coordinates[metadata.intrinsic_rows[0]] =
                            sign * if squares[0] > 0. { drain - 0.01 } else { drain };
                        coordinates[metadata.intrinsic_rows[2]] =
                            sign * if squares[1] > 0. { 0.01 } else { 0. };
                        if let Some(row) = metadata.deficit_row {
                            coordinates[row] = -sign * 1.8e-6;
                        }
                        let mut buffer = PointBuffer::new(artifact.descriptor())?;
                        for derivative in [
                            ParameterDirection::Temperature,
                            width_direction,
                            direction(ParameterScope::Instance, "m")?,
                            direction(ParameterScope::Model, "vth0")?,
                        ] {
                            let mut point = buffer.point();
                            let sensitivity = artifact.evaluate_parameter(&prepared, derivative, &coordinates, &mut point)
                                .map_err(|error| {
                                    eprintln!("F={:?} Q={:?} J={:?} C={:?} terms={:?}", point.current, point.charge, point.conductance, point.capacitance, point.residual.values);
                                    format!("{polarity:?} {squares:?} capmod={capmod} nqs={nqs} acnqs={acnqs} xpart={xpart} d={drain} {derivative:?}: {error}")
                                })?;
                            check_observations(&artifact, &prepared, &coordinates, &sensitivity)?;
                            if derivative == width_direction {
                                check_width_derivative(
                                    &point,
                                    &sample(&artifact, &plus, &coordinates)?,
                                    &sample(&artifact, &minus, &coordinates)?,
                                    h,
                                    artifact.descriptor().charge != Capability::Unavailable,
                                );
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn topology_changing_and_unbound_source_directions_are_refused() -> TestResult {
    for (rsh, squares, name, scope) in [
        (0., [2., 3.], "rsh", ParameterScope::Model),
        (25., [0., 3.], "nrd", ParameterScope::Instance),
        (25., [2., 0.], "nrs", ParameterScope::Instance),
        (25., [2., 3.], "u0", ParameterScope::Model),
        (25., [2., 3.], "mulu0", ParameterScope::Instance),
        (25., [2., 3.], "capmod", ParameterScope::Model),
    ] {
        let mut context = model_with_parameters(MosPolarity::Nmos, 1, 3, [("rsh", Real(rsh))])?;
        let (artifact, prepared) = artifact(
            &mut context,
            &instance(squares, 2.)?,
            1e-12,
            [112; 16],
            ChargeRequirement::QuasiStatic,
        )?;
        let metadata = artifact.metadata(&prepared)?;
        let mut coordinates = vec![0.; artifact.descriptor().equations.len()];
        coordinates[..4].copy_from_slice(&[0.8, 1.8, 0., -0.35]);
        coordinates[metadata.intrinsic_rows[0]] = 0.8;
        let mut buffer = PointBuffer::new(artifact.descriptor())?;
        let original = sample(&artifact, &prepared, &coordinates)?;
        let result = artifact.evaluate_parameter(
            &prepared,
            direction(scope, name)?,
            &coordinates,
            &mut buffer.point(),
        );
        assert!(
            matches!(result, Err(Error::Domain(_) | Error::Unsupported(_))),
            "{name}: {result:?}"
        );
        assert_eq!(original, sample(&artifact, &prepared, &coordinates)?);
    }
    Ok(())
}
