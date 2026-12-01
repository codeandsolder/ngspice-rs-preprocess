use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity, ParameterScope, ParameterValue,
    bsim3v33::{ModelDefaults, ModelSetup, SelectedVersion, bind_instance},
};
use model_kernel_api::TemperatureContext as Temp;
use model_kernel_api::{
    Artifact, Capability, Error, PointBuffer, Prepared,
    noise::{Sink, Source},
    taylor::{MAX_ORDER, TaylorBuffer, TaylorCapability, TaylorInput},
};
use model_kernel_bsim::bsim3v33::{Bsim3V33Kernel, ChargeRequirement, CompileError, artifact};

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;
use ParameterValue::{Integer, Real, Text};

fn model(polarity: MosPolarity, noi_mod: i32, cap_mod: i32) -> TestResult<ModelSetup> {
    model_with_parameters(polarity, noi_mod, cap_mod, [])
}

fn model_with_parameters(
    polarity: MosPolarity,
    noi_mod: i32,
    cap_mod: i32,
    extra: impl IntoIterator<Item = (&'static str, ParameterValue)>,
) -> TestResult<ModelSetup> {
    let source = BoundParameters::bind(
        ModelVariant::Bsim3V33,
        ParameterScope::Model,
        [
            ("rsh", Real(25.)),
            (
                "vth0",
                Real(if polarity == MosPolarity::Nmos {
                    0.6
                } else {
                    -0.6
                }),
            ),
            ("k1", Real(0.5)),
            ("k2", Real(-0.02)),
            ("tox", Real(8e-9)),
            ("noimod", Integer(noi_mod)),
            ("capmod", Integer(cap_mod)),
            ("kf", Real(1e-25)),
            ("af", Real(1.)),
            ("ef", Real(1.)),
            ("alpha0", Real(1e-8)),
            ("beta0", Real(0.1)),
            ("cgso", Real(3e-10)),
            ("cgdo", Real(2e-10)),
            ("cjsw", Real(1e-10)),
            ("cjswg", Real(2e-10)),
        ]
        .into_iter()
        .chain(extra),
    )?;
    Ok(ModelSetup::new(
        ModelDefaults::prepare(&source, polarity, 300.15, SelectedVersion::select(None)?)?,
        300.15,
    )?)
}

fn instance(squares: [f64; 2], multiplier: f64) -> TestResult<BoundParameters> {
    instance_geometry(squares, multiplier, [1e-6, 5e-6])
}

fn instance_geometry(
    squares: [f64; 2],
    multiplier: f64,
    [length, width]: [f64; 2],
) -> TestResult<BoundParameters> {
    Ok(bind_instance([
        ("l", Real(length)),
        ("w", Real(width)),
        ("m", Real(multiplier)),
        ("ad", Real(2e-12)),
        ("as", Real(3e-12)),
        ("pd", Real(7e-6)),
        ("ps", Real(9e-6)),
        ("nrd", Real(squares[0])),
        ("nrs", Real(squares[1])),
    ])?)
}

fn values(artifact: &Artifact<Bsim3V33Kernel>) -> Vec<f64> {
    artifact
        .descriptor()
        .parameters
        .iter()
        .map(|p| p.default)
        .collect()
}

fn edit(
    artifact: &Artifact<Bsim3V33Kernel>,
    values: &mut [f64],
    name: &str,
    value: f64,
) -> TestResult {
    let slot = artifact
        .descriptor()
        .parameters
        .iter()
        .position(|p| p.name == name)
        .ok_or("missing parameter")?;
    values[slot] = value;
    Ok(())
}

#[derive(Debug, PartialEq)]
struct Sample {
    components: Vec<f64>,
    current: Vec<f64>,
    charge: Vec<f64>,
    conductance: Vec<f64>,
    capacitance: Vec<f64>,
}

fn sample(
    artifact: &Artifact<Bsim3V33Kernel>,
    candidate: &Prepared<Bsim3V33Kernel>,
    bias: &[f64],
) -> TestResult<Sample> {
    let mut buffer = PointBuffer::new(artifact.descriptor())?;
    let mut out = buffer.point();
    artifact.evaluate(candidate, bias, &mut out)?;
    Ok(Sample {
        components: out.residual.values.to_vec(),
        current: out.current.to_vec(),
        charge: out.charge.to_vec(),
        conductance: out.conductance.to_vec(),
        capacitance: out.capacitance.to_vec(),
    })
}

fn close(label: &str, actual: f64, expected: f64, relative: f64, absolute: f64) {
    assert!(
        actual.is_finite()
            && expected.is_finite()
            && (actual - expected).abs()
                <= relative.mul_add(actual.abs().max(expected.abs()), absolute),
        "{label}: {actual:.17e} != {expected:.17e}"
    );
}

#[test]
fn candidate_shape_and_temperature_preserve_earlier_points() -> TestResult {
    let mut context = model(MosPolarity::Nmos, 1, 3)?;
    let template = instance([2., 3.], 2.)?;
    let original = context.clone();
    assert!(
        artifact(
            &mut context,
            &template,
            1e-12,
            [0; 16],
            ChargeRequirement::QuasiStatic
        )
        .is_err()
    );
    assert_eq!(context, original);
    let (artifact, a) = artifact(
        &mut context,
        &template,
        1e-12,
        [1; 16],
        ChargeRequirement::QuasiStatic,
    )?;
    assert_eq!(artifact.descriptor().equations.len(), 6);
    assert_eq!(artifact.descriptor().family, "bsim3v33");
    assert!(
        !artifact
            .descriptor()
            .parameters
            .iter()
            .any(|slot| slot.name == "mulu0")
    );
    let initial = values(&artifact);
    let bias = [0.8, 1.6, 0., -0.4, 0.79, 0.01];
    let expected = sample(&artifact, &a, &bias)?;
    assert_eq!(
        expected,
        sample(
            &artifact,
            &artifact.prepare(&initial, Temp::uniform(300.15))?,
            &bias
        )?
    );
    let (foreign, _) = model_kernel_bsim::bsim3v33::artifact(
        &mut context,
        &template,
        1e-12,
        [1; 16],
        ChargeRequirement::QuasiStatic,
    )?;
    assert!(matches!(
        foreign.noise_observations(&a, &bias),
        Err(Error::ForeignArtifact)
    ));
    let mut candidate = initial.clone();
    edit(&artifact, &mut candidate, "w", 7e-6)?;
    edit(&artifact, &mut candidate, "nrd", 5.)?;
    let b = artifact.prepare(&candidate, Temp::uniform(360.))?;
    assert_ne!(sample(&artifact, &b, &bias)?, expected);
    assert_eq!(sample(&artifact, &a, &bias)?, expected);
    let repeated = artifact.prepare(&initial, Temp::uniform(300.15))?;
    assert_eq!(sample(&artifact, &repeated, &bias)?, expected);
    edit(&artifact, &mut candidate, "nrd", 0.)?;
    assert!(matches!(
        artifact.prepare(&candidate, Temp::uniform(300.15)),
        Err(Error::Unsupported(_))
    ));
    assert_eq!(sample(&artifact, &a, &bias)?, expected);
    Ok(())
}

#[test]
fn unavailable_modes_are_refused_before_binding() -> TestResult {
    let template = instance([0., 0.], 1.)?;
    for capmod in [-1, 4, 5] {
        let mut context = model(MosPolarity::Nmos, 1, capmod)?;
        assert!(
            artifact(
                &mut context,
                &template,
                1e-12,
                [2; 16],
                ChargeRequirement::QuasiStatic
            )
            .is_err()
        );
    }
    let raw = BoundParameters::bind(
        ModelVariant::Bsim3V33,
        ParameterScope::Model,
        [("version", Text("3.2.4".into()))],
    )?;
    assert!(SelectedVersion::select(Some("3.2.4")).is_err());
    let selected = ModelDefaults::prepare(
        &raw,
        MosPolarity::Nmos,
        300.15,
        SelectedVersion::select(Some("3.3.0"))?,
    )?;
    assert_eq!(selected.version, "3.2.4");
    let mut context = model(MosPolarity::Nmos, 1, 3)?;
    let nqs = bind_instance([("nqsmod", Integer(1))])?;
    assert!(
        artifact(
            &mut context,
            &nqs,
            1e-12,
            [3; 16],
            ChargeRequirement::QuasiStatic
        )
        .is_err()
    );
    let mut no_noise = model(MosPolarity::Nmos, 7, 3)?;
    let (unavailable, _) = artifact(
        &mut no_noise,
        &template,
        1e-12,
        [4; 16],
        ChargeRequirement::QuasiStatic,
    )?;
    assert_eq!(unavailable.descriptor().noise, Capability::Unavailable);
    Ok(())
}

fn jacobian(
    artifact: &Artifact<Bsim3V33Kernel>,
    candidate: &Prepared<Bsim3V33Kernel>,
    bias: &[f64],
) -> TestResult {
    let n = bias.len();
    let point = sample(artifact, candidate, bias)?;
    for column in 0..n {
        let h = 1e-5;
        let mut plus = bias.to_vec();
        let mut minus = bias.to_vec();
        plus[column] += h;
        minus[column] -= h;
        let plus = sample(artifact, candidate, &plus)?;
        let minus = sample(artifact, candidate, &minus)?;
        for row in 0..n {
            close(
                "conductance",
                point.conductance[row * n + column],
                (plus.current[row] - minus.current[row]) / (2. * h),
                3e-5,
                5e-13,
            );
            close(
                "capacitance",
                point.capacitance[row * n + column],
                (plus.charge[row] - minus.charge[row]) / (2. * h),
                3e-5,
                1e-22,
            );
        }
    }
    Ok(())
}

#[test]
fn all_series_layouts_both_polarities_and_modes() -> TestResult {
    for capmod in 0..=3 {
        for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
            let sign = if polarity == MosPolarity::Nmos {
                1.
            } else {
                -1.
            };
            for squares in [[0., 0.], [2., 0.], [0., 3.], [2., 3.]] {
                let (artifact, _) = artifact(
                    &mut model(polarity, 1, capmod)?,
                    &instance(squares, 2.)?,
                    1e-12,
                    [5; 16],
                    ChargeRequirement::QuasiStatic,
                )?;
                let candidate = artifact.prepare(&values(&artifact), Temp::uniform(340.))?;
                for drain in [0.8f64, -0.8] {
                    let mut bias = vec![drain, 1.6, 0., drain.min(0.) - 0.3];
                    if squares[0] > 0. {
                        bias.push(drain - 0.01);
                    }
                    if squares[1] > 0. {
                        bias.push(0.01);
                    }
                    for voltage in &mut bias {
                        *voltage *= sign;
                    }
                    jacobian(&artifact, &candidate, &bias)?;
                }
            }
        }
    }
    Ok(())
}

fn check_taylor_abi_case(
    artifact: &Artifact<Bsim3V33Kernel>,
    prepared: &Prepared<Bsim3V33Kernel>,
    voltage: &[f64],
    context: &str,
) -> TestResult {
    let meta = artifact.metadata(prepared)?;
    let width = voltage.len();
    let mut coefficients = vec![0.; width * (MAX_ORDER + 1)];
    coefficients[..width].copy_from_slice(voltage);
    for (i, k) in (1_u32..).take(width).enumerate() {
        coefficients[width + i] = 0.002 * f64::from(k);
        coefficients[2 * width + i] = -0.0001 * f64::from(k);
    }
    let mut buffer = TaylorBuffer::new(width, MAX_ORDER)?;
    let mut out = buffer.point();
    artifact
        .evaluate_taylor(
            prepared,
            TaylorInput {
                order: MAX_ORDER,
                coefficients: &coefficients,
            },
            &mut out,
        )
        .map_err(|error| format!("{context}: {error}"))?;
    assert!(out.guards.records().iter().any(|g| g.site == 18));
    let scalar = sample(artifact, prepared, voltage)?;
    for (actual, expected, abs) in [
        (&out.current[..width], scalar.current.as_slice(), 1e-17),
        (&out.charge[..width], scalar.charge.as_slice(), 1e-27),
        (
            &out.conductance[..width * width],
            scalar.conductance.as_slice(),
            1e-14,
        ),
        (
            &out.capacitance[..width * width],
            scalar.capacitance.as_slice(),
            1e-25,
        ),
    ] {
        for (&a, &b) in actual.iter().zip(expected) {
            close(context, a, b, 2e-8, abs);
        }
    }
    let t = 0.01_f64;
    let reconstruct = |array: &[f64], stride: usize, i: usize| {
        (0..=MAX_ORDER).rev().fold(0., |acc: f64, degree| {
            acc.mul_add(t, array[degree * stride + i])
        })
    };
    let point = (0..width)
        .map(|i| reconstruct(&coefficients, width, i))
        .collect::<Vec<_>>();
    let scalar = sample(artifact, prepared, &point)?;
    for (array, expected, stride, abs) in [
        (&*out.current, scalar.current.as_slice(), width, 1e-17),
        (&*out.charge, scalar.charge.as_slice(), width, 1e-27),
        (
            &*out.conductance,
            scalar.conductance.as_slice(),
            width * width,
            1e-14,
        ),
        (
            &*out.capacitance,
            scalar.capacitance.as_slice(),
            width * width,
            1e-25,
        ),
    ] {
        for (i, &expected) in expected.iter().enumerate() {
            close(context, reconstruct(array, stride, i), expected, 2e-8, abs);
        }
    }
    // Storage belongs exclusively to intrinsic rows,
    // while split external rows carry the linear R law.
    for row in [0, 2] {
        if !meta.intrinsic_rows.contains(&row) {
            for degree in 0..=MAX_ORDER {
                assert_eq!(out.charge[degree * width + row], 0.);
                let offset = degree * width * width;
                assert!(
                    out.capacitance[offset + row * width..offset + (row + 1) * width]
                        .iter()
                        .all(|v| *v == 0.)
                );
            }
        }
    }
    Ok(())
}

#[test]
fn exact_taylor_abi_covers_all_storage_selectors_layouts_and_candidate_temperatures() -> TestResult
{
    let mut witnesses = 0;
    for capmod in 0..=3 {
        for partition in [0., 0.5, 1.] {
            for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
                let sign = if polarity == MosPolarity::Nmos {
                    1.
                } else {
                    -1.
                };
                for squares in [[0., 0.], [2., 0.], [0., 3.], [2., 3.]] {
                    let (artifact, _) = artifact(
                        &mut model_with_parameters(
                            polarity,
                            1,
                            capmod,
                            [
                                ("xpart", Real(partition)),
                                ("cgdl", Real(3e-10)),
                                ("cgsl", Real(4e-10)),
                            ],
                        )?,
                        &instance(squares, 2.)?,
                        1e-12,
                        [56; 16],
                        ChargeRequirement::QuasiStatic,
                    )?;
                    assert_eq!(
                        artifact.descriptor().taylor,
                        TaylorCapability::Computed {
                            max_order: MAX_ORDER
                        }
                    );
                    let mut slots = values(&artifact);
                    edit(&artifact, &mut slots, "m", 3.)?;
                    edit(&artifact, &mut slots, "gmin", 2e-12)?;
                    for temperature in [300.15, 350.] {
                        let prepared = artifact.prepare(&slots, Temp::uniform(temperature))?;
                        for drain in [0.8_f64, -0.8] {
                            let mut voltage = vec![drain, 1.6, 0., drain.min(0.) - 0.3];
                            if squares[0] > 0. {
                                voltage.push(drain - 0.01);
                            }
                            if squares[1] > 0. {
                                voltage.push(0.01);
                            }
                            for v in &mut voltage {
                                *v *= sign;
                            }
                            let context = format!(
                                "CAPMOD={capmod} XPART={partition} {polarity:?} squares={squares:?} temperature={temperature} drain={drain}"
                            );
                            check_taylor_abi_case(&artifact, &prepared, &voltage, &context)?;
                            witnesses += 1;
                        }
                    }
                }
            }
        }
    }
    eprintln!("qualified {witnesses} order-64 prepared ABI witnesses");
    Ok(())
}

// A germ of the complete prepared equations must reconstruct the independent
// scalar point, and its derivative must obey the chain rule through every row.
fn check_dynamic_germ(
    artifact: &Artifact<Bsim3V33Kernel>,
    prepared: &Prepared<Bsim3V33Kernel>,
    voltage: &[f64],
    label: &str,
    order: usize,
) -> TestResult<[bool; 2]> {
    let width = voltage.len();
    let metadata = artifact.metadata(prepared)?;
    let mut coefficients = vec![0.; width * (order + 1)];
    coefficients[..width].copy_from_slice(voltage);
    for (i, k) in (1_u32..).take(width).enumerate() {
        let scale = if metadata.deficit_row == Some(i) {
            1e-6
        } else {
            1.
        };
        coefficients[width + i] = 0.003 * f64::from(k) * scale;
        coefficients[2 * width + i] = -0.0002 * f64::from(k) * scale;
    }
    let mut buffer = TaylorBuffer::new(width, order)?;
    let mut out = buffer.point();
    artifact
        .evaluate_taylor(
            prepared,
            TaylorInput {
                order,
                coefficients: &coefficients,
            },
            &mut out,
        )
        .map_err(|error| format!("{label}, order={order}: {error}"))?;
    let mut partition_branches = [false; 2];
    if metadata.deficit_row.is_some() {
        assert!(out.guards.records().iter().any(|g| g.site == 180));
        if let Some(guard) = out.guards.records().iter().find(|g| g.site == 182) {
            partition_branches[usize::from(guard.selected)] = true;
        }
    } else {
        assert!(out.guards.records().iter().all(|g| g.site < 180));
    }
    check_dynamic_scalar_samples(artifact, prepared, &coefficients, &out, order, label)?;
    check_dynamic_chain_rule(&coefficients, &out, width, order, label)?;
    Ok(partition_branches)
}

fn check_dynamic_scalar_samples(
    artifact: &Artifact<Bsim3V33Kernel>,
    prepared: &Prepared<Bsim3V33Kernel>,
    coefficients: &[f64],
    out: &model_kernel_api::taylor::TaylorPoint<'_>,
    order: usize,
    label: &str,
) -> TestResult {
    let width = artifact.descriptor().equations.len();
    for target in [0., 0.025_f64, 0.0125] {
        let mut t = target;
        // A Taylor expansion is valid only on its executed smooth branch.
        // Bound the sample interval by the recorded physical guard surfaces.
        for _ in 0..32 {
            let stable = out.guards.records().iter().all(|guard| {
                let value = (0..=order).rev().fold(0., |acc: f64, degree| {
                    acc.mul_add(t, guard.surface.coefficient(degree))
                });
                let selected = match guard.predicate {
                    model_kernel_api::taylor::GuardPredicate::Less => value < 0.,
                    model_kernel_api::taylor::GuardPredicate::Greater => value > 0.,
                };
                value == 0. || selected == guard.selected
            });
            if stable {
                break;
            }
            t *= 0.5;
        }
        assert!(
            target == 0. || t > target * 1e-8,
            "{label}: no positive branch interval"
        );
        let reconstruct = |array: &[f64], stride: usize, i: usize| {
            (0..=order).rev().fold(0., |acc: f64, degree| {
                acc.mul_add(t, array[degree * stride + i])
            })
        };
        let x = (0..width)
            .map(|i| reconstruct(coefficients, width, i))
            .collect::<Vec<_>>();
        let scalar = sample(artifact, prepared, &x)?;
        for (kind, (array, expected, stride, abs)) in [
            (&*out.current, scalar.current.as_slice(), width, 1e-17),
            (&*out.charge, scalar.charge.as_slice(), width, 1e-27),
            (
                &*out.conductance,
                scalar.conductance.as_slice(),
                width * width,
                1e-14,
            ),
            (
                &*out.capacitance,
                scalar.capacitance.as_slice(),
                width * width,
                1e-25,
            ),
        ]
        .into_iter()
        .enumerate()
        {
            for (i, &expected) in expected.iter().enumerate() {
                close(
                    &format!("{label}, scalar kind={kind} index={i} t={t}"),
                    reconstruct(array, stride, i),
                    expected,
                    3e-8,
                    abs,
                );
            }
        }
    }
    Ok(())
}

fn check_dynamic_chain_rule(
    coefficients: &[f64],
    out: &model_kernel_api::taylor::TaylorPoint<'_>,
    width: usize,
    order: usize,
    label: &str,
) -> TestResult {
    for (residual, jacobian, absolute) in [
        (&*out.current, &*out.conductance, 1e-16),
        (&*out.charge, &*out.capacitance, 1e-27),
    ] {
        for degree in 0..order {
            for row in 0..width {
                let mut expected = 0.;
                for j in 0..=degree {
                    let k = degree - j + 1;
                    let scale = f64::from(u32::try_from(k)?);
                    for col in 0..width {
                        expected = (jacobian[j * width * width + row * width + col]
                            * coefficients[k * width + col])
                            .mul_add(scale, expected);
                    }
                }
                let actual =
                    residual[(degree + 1) * width + row] * f64::from(u32::try_from(degree + 1)?);
                close(
                    &format!("{label} chain degree={degree} row={row} abs={absolute}"),
                    actual,
                    expected,
                    3e-8,
                    absolute,
                );
            }
        }
    }
    Ok(())
}

#[test]
fn dynamic_taylor_covers_nqs_and_ac_only_layouts_and_state_histories() -> TestResult {
    let mut partition_branches = [false; 2];
    let mut witnesses = 0;
    for capmod in 0..=3 {
        for xpart in [0., 0.5, 1.] {
            for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
                let sign = if polarity == MosPolarity::Nmos {
                    1.
                } else {
                    -1.
                };
                for (nqs, acnqs) in [(0, 1), (1, 0), (1, 1)] {
                    for squares in [[0., 0.], [2., 0.], [0., 3.], [2., 3.]] {
                        let (artifact, _) = artifact(
                            &mut model_with_parameters(
                                polarity,
                                1,
                                capmod,
                                [
                                    ("nqsmod", Integer(nqs)),
                                    ("acnqsmod", Integer(acnqs)),
                                    ("xpart", Real(xpart)),
                                ],
                            )?,
                            &instance(squares, 2.)?,
                            1e-12,
                            [57; 16],
                            ChargeRequirement::Dynamic,
                        )?;
                        assert_eq!(
                            artifact.descriptor().taylor,
                            TaylorCapability::Computed {
                                max_order: MAX_ORDER
                            }
                        );
                        let mut slots = values(&artifact);
                        edit(&artifact, &mut slots, "m", 3.)?;
                        edit(&artifact, &mut slots, "l", 0.8e-6)?;
                        for temperature in [273.15, 350.] {
                            let candidate = artifact.prepare(&slots, Temp::uniform(temperature))?;
                            for drain in [-0.8_f64, 0.8] {
                                for (gate, deficit) in [(-0.2, 0.), (1.8, -1.8e-6), (0.4, 2.3e-6)] {
                                    let mut voltage = vec![drain, gate, 0., drain.min(0.) - 0.35];
                                    if squares[0] > 0. {
                                        voltage.push(drain - 0.01);
                                    }
                                    if squares[1] > 0. {
                                        voltage.push(0.01);
                                    }
                                    if nqs == 1 {
                                        voltage.push(deficit);
                                    }
                                    for v in &mut voltage {
                                        *v *= sign;
                                    }
                                    let label = format!(
                                        "CAPMOD={capmod} XPART={xpart} {polarity:?} NQS={nqs}/{acnqs} squares={squares:?} T={temperature} x={voltage:?}"
                                    );
                                    let seen = check_dynamic_germ(
                                        &artifact, &candidate, &voltage, &label, 12,
                                    )?;
                                    for i in 0..2 {
                                        partition_branches[i] |= seen[i];
                                    }
                                    if squares.map(f64::to_bits) == [2_f64, 3.].map(f64::to_bits)
                                        && temperature.to_bits() == 350_f64.to_bits()
                                        && gate.to_bits() == 1.8_f64.to_bits()
                                    {
                                        check_dynamic_germ(
                                            &artifact, &candidate, &voltage, &label, MAX_ORDER,
                                        )?;
                                    }
                                    witnesses += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    assert_eq!(partition_branches, [true; 2]);
    eprintln!("qualified {witnesses} augmented/AC-only Taylor witnesses");
    Ok(())
}

#[test]
fn nqs_deficit_germ_is_affine_at_fixed_bias_to_order_64() -> TestResult {
    for capmod in 0..=3 {
        for xpart in [0., 0.5, 1.] {
            for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
                let sign = if polarity == MosPolarity::Nmos {
                    1.
                } else {
                    -1.
                };
                let (artifact, _) = artifact(
                    &mut model_with_parameters(
                        polarity,
                        1,
                        capmod,
                        [("nqsmod", Integer(1)), ("xpart", Real(xpart))],
                    )?,
                    &instance([2., 3.], 2.)?,
                    1e-12,
                    [58; 16],
                    ChargeRequirement::Dynamic,
                )?;
                let prepared = artifact.prepare(&values(&artifact), Temp::uniform(330.))?;
                let width = artifact.descriptor().equations.len();
                let state = artifact
                    .metadata(&prepared)?
                    .deficit_row
                    .ok_or("missing deficit")?;
                for drain in [-0.8_f64, 0.8] {
                    let mut voltage = vec![
                        drain,
                        1.8,
                        0.,
                        drain.min(0.) - 0.35,
                        drain - 0.01,
                        0.01,
                        -1.8e-6,
                    ];
                    for value in &mut voltage {
                        *value *= sign;
                    }
                    let scalar = sample(&artifact, &prepared, &voltage)?;
                    let mut shifted = voltage.clone();
                    shifted[state] = f64::mul_add(sign, 2e-6, shifted[state]);
                    let other = sample(&artifact, &prepared, &shifted)?;
                    let mut coefficients = vec![0.; width * (MAX_ORDER + 1)];
                    coefficients[..width].copy_from_slice(&voltage);
                    for degree in 1..=MAX_ORDER {
                        coefficients[degree * width + state] =
                            sign * 1e-6 / f64::from(u32::try_from(degree)?);
                    }
                    let mut buffer = TaylorBuffer::new(width, MAX_ORDER)?;
                    let mut out = buffer.point();
                    artifact.evaluate_taylor(
                        &prepared,
                        TaylorInput {
                            order: MAX_ORDER,
                            coefficients: &coefficients,
                        },
                        &mut out,
                    )?;
                    for degree in 1..=MAX_ORDER {
                        let dz = coefficients[degree * width + state];
                        for row in 0..width {
                            close(
                                "affine state F",
                                out.current[degree * width + row],
                                scalar.conductance[row * width + state] * dz,
                                2e-12,
                                1e-20,
                            );
                            close(
                                "affine state Q",
                                out.charge[degree * width + row],
                                scalar.capacitance[row * width + state] * dz,
                                2e-12,
                                1e-28,
                            );
                            for col in 0..width {
                                let index = row * width + col;
                                let expected = (other.conductance[index]
                                    - scalar.conductance[index])
                                    / (sign * 2e-6)
                                    * dz;
                                close(
                                    "affine state G",
                                    out.conductance[degree * width * width + index],
                                    expected,
                                    2e-8,
                                    1e-16,
                                );
                                assert_eq!(out.capacitance[degree * width * width + index], 0.);
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[derive(Default)]
struct Sources(Vec<(String, f64, Vec<usize>)>);
impl Sink for Sources {
    fn push(&mut self, source: Source<'_>) -> model_kernel_api::Result<()> {
        self.0.push((
            source.name.into(),
            source.density,
            source.injections.iter().map(|entry| entry.row).collect(),
        ));
        Ok(())
    }
}

fn guard_bounded_time(
    guards: &model_kernel_api::taylor::GuardTrace,
    order: usize,
) -> TestResult<f64> {
    let mut time = 0.01_f64;
    for guard in guards.records() {
        let surface = &guard.surface;
        if let Some(first) = (0..=order).find(|&k| surface.coefficient(k) != 0.) {
            for k in first + 1..=order {
                let coefficient = surface.coefficient(k).abs();
                if coefficient != 0. {
                    let ratio = surface.coefficient(first).abs() / coefficient;
                    let power = u32::try_from(k - first)?;
                    time = time.min((ratio / 32.).powf(1. / f64::from(power)));
                }
            }
        }
    }
    Ok(time)
}

#[test]
fn taylor_abi_selects_the_right_hand_channel_orientation_at_zero_drain_bias() -> TestResult {
    const ORDER: usize = 12;
    for capmod in 0..=3 {
        for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
            let sign = if polarity == MosPolarity::Nmos {
                1.
            } else {
                -1.
            };
            let (artifact, _) = artifact(
                &mut model_with_parameters(polarity, 1, capmod, [])?,
                &instance([0., 0.], 2.)?,
                1e-12,
                [57; 16],
                ChargeRequirement::QuasiStatic,
            )?;
            let prepared = artifact.prepare(&values(&artifact), Temp::uniform(325.))?;
            let point = [0., sign * 1.6, 0., -sign * 0.3];
            for direction in [-1., 1.] {
                let mut coefficients = [0.; 4 * (ORDER + 1)];
                coefficients[..4].copy_from_slice(&point);
                coefficients[4] = sign * direction * 0.001;
                let mut buffer = TaylorBuffer::new(4, ORDER)?;
                let mut out = buffer.point();
                artifact.evaluate_taylor(
                    &prepared,
                    TaylorInput {
                        order: ORDER,
                        coefficients: &coefficients,
                    },
                    &mut out,
                )?;
                let orientation = out
                    .guards
                    .records()
                    .iter()
                    .find(|g| g.site == 18)
                    .ok_or("missing channel orientation guard")?;
                assert_eq!(orientation.selected, direction < 0.);
                close(
                    "orientation surface",
                    orientation.surface.coefficient(0),
                    0.,
                    0.,
                    0.,
                );
                close(
                    "orientation direction",
                    orientation.surface.coefficient(1),
                    direction * 0.001,
                    0.,
                    0.,
                );
                let native = sample(&artifact, &prepared, &point)?;
                for (actual, expected, abs) in [
                    (&out.current[..4], native.current.as_slice(), 1e-17),
                    (&out.charge[..4], native.charge.as_slice(), 1e-27),
                ] {
                    for (&a, &b) in actual.iter().zip(expected) {
                        close("join value", a, b, 2e-8, abs);
                    }
                }
                // Do not reconstruct through the nearby CLM cutoff (or any
                // other physical surface). Bound each nonconstant term by a
                // fraction of the leading term at the expansion point.
                let time = guard_bounded_time(out.guards, ORDER)?;
                assert!(time > 0.);
                let mut next = point;
                next[0] = coefficients[4] * time;
                let native = sample(&artifact, &prepared, &next)?;
                for (actual, expected, abs) in [
                    (&*out.current, native.current.as_slice(), 1e-17),
                    (&*out.charge, native.charge.as_slice(), 1e-27),
                ] {
                    for (i, &value) in expected.iter().enumerate() {
                        let reconstructed = (0..=ORDER).rev().fold(0., |acc: f64, degree| {
                            acc.mul_add(time, actual[degree * 4 + i])
                        });
                        close(
                            &format!(
                                "one-sided reconstruction CAPMOD={capmod} {polarity:?} direction={direction} time={time:e} row={i}"
                            ),
                            reconstructed,
                            value,
                            2e-8,
                            abs,
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn noise_scaling_and_injection_nodes_for_all_six_native_modes() -> TestResult {
    for mode in 1..=6 {
        let (artifact, _) = artifact(
            &mut model(MosPolarity::Nmos, mode, 3)?,
            &instance([2., 3.], 1.)?,
            1e-12,
            [6; 16],
            ChargeRequirement::QuasiStatic,
        )?;
        let initial = values(&artifact);
        let mut doubled = initial.clone();
        edit(&artifact, &mut doubled, "m", 2.)?;
        let a = artifact.prepare(&initial, Temp::uniform(320.))?;
        let b = artifact.prepare(&doubled, Temp::uniform(320.))?;
        let coordinates = [0.8, 1.8, 0., -0.3, 0.79, 0.01];
        let mut low = Sources::default();
        let mut high = Sources::default();
        let mut parallel = Sources::default();
        artifact.evaluate_noise(&a, &coordinates, 100., &mut low)?;
        artifact.evaluate_noise(&a, &coordinates, 1000., &mut high)?;
        artifact.evaluate_noise(&b, &coordinates, 100., &mut parallel)?;
        assert_eq!(low.0.len(), 4);
        let noise = artifact.noise_observations(&a, &coordinates)?;
        let thermal = 4. * 1.380_648_52e-23 * 320.;
        let [fa, fb, fc] = noise.flicker_factors;
        for (index, expected) in [
            thermal * noise.drain_conductance,
            thermal * noise.source_conductance,
            thermal * noise.channel,
            noise.flicker_numerator / (100_f64.powf(noise.flicker_exponent) * fa * fb * fc),
        ]
        .into_iter()
        .enumerate()
        {
            assert_eq!(low.0[index].1.to_bits(), expected.to_bits());
        }
        assert!(matches!(
            artifact.noise_observations(&a, &coordinates[..4]),
            Err(Error::Shape(_))
        ));
        let mut bad = coordinates;
        bad[2] = f64::NAN;
        assert!(matches!(
            artifact.noise_observations(&a, &bad),
            Err(Error::Domain(_))
        ));
        for (index, (name, density, rows)) in low.0.iter().enumerate() {
            assert_eq!(
                rows,
                &match name.as_str() {
                    "rd" => vec![0, 4],
                    "rs" => vec![2, 5],
                    "id" | "1overf" => vec![4, 5],
                    _ => return Err("unknown source".into()),
                }
            );
            close(name, parallel.0[index].1, 2. * density, 1e-12, 1e-40);
            close(
                name,
                high.0[index].1,
                if name == "1overf" {
                    density / 10.
                } else {
                    *density
                },
                1e-12,
                1e-40,
            );
        }
        close(
            "rd thermal",
            low.0[0].1,
            4. * 1.380_648_52e-23 * 320. / 50.,
            1e-14,
            0.,
        );
        close(
            "rs thermal",
            low.0[1].1,
            4. * 1.380_648_52e-23 * 320. / 75.,
            1e-14,
            0.,
        );
    }
    Ok(())
}

struct NativeRow {
    polarity: MosPolarity,
    temperature: f64,
    squares: [f64; 2],
    voltage: [f64; 4],
    excitation: usize,
    frequency: f64,
    dc: [f64; 4],
    ac: [[f64; 2]; 4],
}

impl NativeRow {
    fn parse(line: &str) -> TestResult<Self> {
        let data = line
            .split_whitespace()
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        Self::from_values(
            data.try_into()
                .map_err(|_| "invalid native fixture width")?,
        )
    }

    fn from_values(data: [f64; 22]) -> TestResult<Self> {
        let [
            sign,
            temperature,
            nrd,
            nrs,
            vd,
            vg,
            vs,
            vb,
            excitation,
            frequency,
            id,
            ig,
            is,
            ib,
            idr,
            idi,
            igr,
            igi,
            isr,
            isi,
            ibr,
            ibi,
        ] = data;
        let excitation = [0.0f64, 1., 2., 3.]
            .iter()
            .position(|v| v.to_bits() == excitation.to_bits())
            .ok_or("invalid excitation")?;
        Ok(Self {
            polarity: if sign > 0. {
                MosPolarity::Nmos
            } else {
                MosPolarity::Pmos
            },
            temperature: temperature + 273.15,
            squares: [nrd, nrs],
            voltage: [vd, vg, vs, vb],
            excitation,
            frequency,
            dc: [id, ig, is, ib],
            ac: [[idr, idi], [igr, igi], [isr, isi], [ibr, ibi]],
        })
    }

    fn coordinates(&self) -> (Vec<f64>, Vec<[f64; 2]>) {
        let mut voltage = self.voltage.to_vec();
        let mut ac = (0..4)
            .map(|row| [f64::from(row == self.excitation), 0.])
            .collect::<Vec<_>>();
        for (row, squares) in [(0, self.squares[0]), (2, self.squares[1])] {
            if squares > 0. {
                let resistance = 25. * squares / 2.;
                voltage.push(self.dc[row].mul_add(resistance, self.voltage[row]));
                ac.push([
                    self.ac[row][0].mul_add(resistance, ac[row][0]),
                    self.ac[row][1] * resistance,
                ]);
            }
        }
        (voltage, ac)
    }
}

struct NativeCapRow {
    key: [f64; 8],
    raw: [[f64; 4]; 4],
    derivative: [[f64; 4]; 4],
}

impl NativeCapRow {
    fn parse(line: &str) -> TestResult<Self> {
        let data = line
            .split_whitespace()
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        if data.len() != 40 {
            return Err("invalid C-V fixture width".into());
        }
        Ok(Self {
            key: data[..8].try_into()?,
            raw: std::array::from_fn(|r| std::array::from_fn(|c| data[8 + 4 * r + c])),
            derivative: std::array::from_fn(|r| std::array::from_fn(|c| data[24 + 4 * r + c])),
        })
    }

    fn intrinsic_rows(&self) -> [usize; 4] {
        let drain = if self.key[2] > 0. { 4 } else { 0 };
        let source = if self.key[3] > 0. {
            if drain == 4 { 5 } else { 4 }
        } else {
            2
        };
        [drain, 1, source, 3]
    }

    fn check(&self, native: &NativeRow, point: &Sample, ac: &[[f64; 2]]) -> Vec<[f64; 2]> {
        let sign = if native.polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        let key = [
            sign,
            native.temperature - 273.15,
            native.squares[0],
            native.squares[1],
            native.voltage[0],
            native.voltage[1],
            native.voltage[2],
            native.voltage[3],
        ];
        assert_eq!(self.key, key);
        let rows = self.intrinsic_rows();
        let n = ac.len();
        let omega = std::f64::consts::TAU * native.frequency;
        let mut correction = vec![[0.; 2]; n];
        for (r, row) in rows.into_iter().enumerate() {
            for (c, column) in rows.into_iter().enumerate() {
                let derivative = self.derivative[r][c];
                close(
                    &format!(
                        "independent C-V {:?} {:?} [{r},{c}]",
                        native.polarity, native.voltage
                    ),
                    point.capacitance[row * n + column],
                    derivative,
                    3e-6,
                    1e-22,
                );
                // The raw native AC stamp is not always dQ/dV. Compare at
                // the *measured* native AC coordinates, correcting its
                // residual with the independently differentiated charge.
                let delta = omega * (derivative - self.raw[r][c]);
                correction[row][0] = (-delta).mul_add(ac[column][1], correction[row][0]);
                correction[row][1] = delta.mul_add(ac[column][0], correction[row][1]);
            }
        }
        correction
    }
}

fn check_native_ac(
    native: &NativeRow,
    capacitance: &NativeCapRow,
    point: &Sample,
    ac: &[[f64; 2]],
) {
    let n = ac.len();
    let omega = std::f64::consts::TAU * native.frequency;
    let correction = capacitance.check(native, point, ac);
    for (row, delta) in correction.into_iter().enumerate() {
        let expected = if row < 4 { -native.dc[row] } else { 0. };
        close("native DC", point.current[row], expected, 1e-7, 1e-12);
        let mut observed = [0.; 2];
        for (column, [re, im]) in ac.iter().copied().enumerate() {
            let g = point.conductance[row * n + column];
            let wc = omega * point.capacitance[row * n + column];
            observed[0] += g.mul_add(re, -wc * im);
            observed[1] += g.mul_add(im, wc * re);
        }
        let raw = if row < 4 {
            native.ac[row].map(|v| -v)
        } else {
            [0.; 2]
        };
        let expected = [raw[0] + delta[0], raw[1] + delta[1]];
        for (part, (actual, expected)) in observed.into_iter().zip(expected).enumerate() {
            close(
                &format!(
                    "native AC {:?} {:?} {:?} excitation {} row {row} part {part}",
                    native.polarity, native.squares, native.voltage, native.excitation
                ),
                actual,
                expected,
                1e-7,
                1e-12,
            );
        }
    }
}

#[test]
fn native_dc_ac_series_terminal_witnesses() -> TestResult {
    let ac = include_str!("fixtures/bsim3v33-dcac-ngspice47.txt")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .collect::<Vec<_>>();
    let cv = include_str!("fixtures/bsim3v33-cv-ngspice47.txt")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(ac.len(), 256);
    assert_eq!(cv.len() * 4, ac.len());
    for (group, cv) in ac.as_chunks::<4>().0.iter().zip(cv) {
        let capacitance = NativeCapRow::parse(cv)?;
        for line in group {
            let native = NativeRow::parse(line)?;
            let (artifact, _) = artifact(
                &mut model(native.polarity, 1, 3)?,
                &instance(native.squares, 2.)?,
                1e-12,
                [7; 16],
                ChargeRequirement::QuasiStatic,
            )?;
            let prepared =
                artifact.prepare(&values(&artifact), Temp::uniform(native.temperature))?;
            let (coordinates, ac) = native.coordinates();
            let point = sample(&artifact, &prepared, &coordinates)?;
            check_native_ac(&native, &capacitance, &point, &ac);
        }
    }
    Ok(())
}

fn fixture_integer(value: f64, allowed: std::ops::RangeInclusive<i32>) -> TestResult<i32> {
    allowed
        .into_iter()
        .find(|&candidate| f64::from(candidate).to_bits() == value.to_bits())
        .ok_or_else(|| format!("invalid discrete witness value {value}").into())
}

#[derive(Debug, Clone, Copy)]
struct ChargeCase {
    capmod: i32,
    xpart: f64,
    geometry: [f64; 2],
    overlap_doping: [f64; 3],
}

impl ChargeCase {
    const CTM: Self = Self {
        capmod: 3,
        xpart: 0.,
        geometry: [1e-6, 5e-6],
        overlap_doping: [0.; 3],
    };

    fn parse(data: &[f64]) -> TestResult<Self> {
        let capmod = (0..=3)
            .find(|mode| f64::from(*mode).to_bits() == data[0].to_bits())
            .ok_or("invalid CAPMOD")?;
        Ok(Self {
            capmod,
            xpart: data[1],
            geometry: data[2..4].try_into()?,
            overlap_doping: data[4..7].try_into()?,
        })
    }

    fn compile(
        self,
        polarity: MosPolarity,
        noise: i32,
        squares: [f64; 2],
    ) -> TestResult<std::sync::Arc<Artifact<Bsim3V33Kernel>>> {
        let [drain_overlap, source_overlap, gate_doping] = self.overlap_doping;
        artifact(
            &mut model_with_parameters(
                polarity,
                noise,
                self.capmod,
                [
                    ("xpart", Real(self.xpart)),
                    ("cgdl", Real(drain_overlap)),
                    ("cgsl", Real(source_overlap)),
                    ("ngate", Real(gate_doping)),
                ],
            )?,
            &instance_geometry(squares, 2., self.geometry)?,
            1e-12,
            [33; 16],
            ChargeRequirement::QuasiStatic,
        )
        .map(|(artifact, _)| artifact)
        .map_err(Into::into)
    }
}

fn witness_fields(line: &str) -> TestResult<Vec<f64>> {
    Ok(line
        .split_whitespace()
        .map(str::parse::<f64>)
        .collect::<Result<Vec<_>, _>>()?)
}

fn witness_rows(source: &str) -> impl Iterator<Item = TestResult<Vec<f64>>> {
    source
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(witness_fields)
}

fn check_noise(case: ChargeCase, fields: &[f64]) -> TestResult {
    let [
        sign,
        temperature,
        mode,
        frequency,
        drain,
        gate,
        source,
        bulk,
        channel,
        flicker,
    ] = *fields
    else {
        return Err("invalid noise fixture".into());
    };
    let polarity = if sign > 0. {
        MosPolarity::Nmos
    } else {
        MosPolarity::Pmos
    };
    let mode = (1..=6)
        .find(|m| f64::from(*m).to_bits() == mode.to_bits())
        .ok_or("invalid NOIMOD")?;
    let artifact = case.compile(polarity, mode, [0.; 2])?;
    let prepared = artifact.prepare(&values(&artifact), Temp::uniform(temperature + 273.15))?;
    let coordinates = [drain, gate, source, bulk];
    let mut sources = Sources::default();
    artifact.evaluate_noise(&prepared, &coordinates, frequency, &mut sources)?;
    for (name, reference) in [("id", channel), ("1overf", flicker)] {
        let density = sources
            .0
            .iter()
            .find(|entry| entry.0 == name)
            .ok_or("missing generator")?
            .1;
        close(
            &format!("native noise {name}, {case:?} {polarity:?} mode {mode} {coordinates:?}"),
            density,
            reference,
            2e-6,
            1e-35,
        );
    }
    Ok(())
}

#[test]
fn native_noise_spectra() -> TestResult {
    let mut count = 0;
    for fields in witness_rows(include_str!("fixtures/bsim3v33-noise-ngspice47.txt")) {
        check_noise(ChargeCase::CTM, &fields?)?;
        count += 1;
    }
    assert_eq!(count, 192);
    Ok(())
}

fn check_transient(case: ChargeCase, fields: &[f64]) -> TestResult {
    let [
        sign,
        temperature,
        time,
        drain,
        gate,
        source,
        bulk,
        drain_rate,
        gate_rate,
        source_rate,
        bulk_rate,
        id,
        ig,
        is,
        ib,
    ] = *fields
    else {
        return Err("invalid transient fixture".into());
    };
    let polarity = if sign > 0. {
        MosPolarity::Nmos
    } else {
        MosPolarity::Pmos
    };
    let artifact = case.compile(polarity, 1, [0.; 2])?;
    let candidate = artifact.prepare(&values(&artifact), Temp::uniform(temperature + 273.15))?;
    let coordinates = [drain, gate, source, bulk];
    let rate = [drain_rate, gate_rate, source_rate, bulk_rate];
    let point = sample(&artifact, &candidate, &coordinates)?;
    for (row, reference) in [id, ig, is, ib].into_iter().enumerate() {
        let current = point.capacitance[row * 4..row * 4 + 4]
            .iter()
            .zip(rate)
            .fold(point.current[row], |sum, (cap, dvdt)| {
                cap.mul_add(dvdt, sum)
            });
        // Native transient companion differentiation is finite-step, unlike Jq * dV/dt.
        close(
            &format!("native transient {case:?} {polarity:?} {coordinates:?} t={time:e} row={row}"),
            current,
            -reference,
            1e-4,
            1e-10,
        );
    }
    Ok(())
}

#[test]
fn native_transient_terminal_currents() -> TestResult {
    let mut count = 0;
    for fields in witness_rows(include_str!("fixtures/bsim3v33-transient-ngspice47.txt")) {
        check_transient(ChargeCase::CTM, &fields?)?;
        count += 1;
    }
    assert_eq!(count, 56);
    Ok(())
}

#[test]
fn native_observations_share_the_terminal_evaluation() -> TestResult {
    for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
        let sign = if polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        for squares in [[0., 0.], [1., 0.], [0., 2.], [1., 2.]] {
            let mut context = model(polarity, 1, 3)?;
            let template = instance(squares, 2.)?;
            let physical = context.clone().prepare_instance(&template)?;
            let (model, _) = artifact(
                &mut context,
                &template,
                1e-12,
                [22; 16],
                ChargeRequirement::QuasiStatic,
            )?;
            let candidate = model.prepare(&values(&model), Temp::uniform(300.15))?;
            let meta = model.metadata(&candidate)?;
            assert_eq!(meta.polarity, physical.setup().polarity);
            assert_eq!(
                meta.multiplier.to_bits(),
                physical.setup().multiplier.to_bits()
            );
            assert_eq!(meta.vth0.to_bits(), physical.setup().vth0.to_bits());
            assert_eq!(meta.vcrit.to_bits(), physical.critical_voltage().to_bits());
            let width = model.descriptor().equations.len();
            let mut buffer = PointBuffer::new(model.descriptor())?;
            for vds in [-0.8_f64, 0.8] {
                let mut x = vec![0.; width];
                x[0] = sign * vds;
                x[1] = sign * 1.5;
                x[3] = sign * -0.3;
                x[meta.intrinsic_rows[0]] = sign * (vds - 0.02);
                x[meta.intrinsic_rows[2]] = sign * 0.01;
                let expected = sample(&model, &candidate, &x)?;
                let observation = model.evaluate_observed(&candidate, &x, &mut buffer.point())?;
                let terminal = meta.intrinsic_rows.map(|row| x[row]);
                let (direct_point, direct) = physical.terminal_point_observed(terminal, 1e-12)?;
                assert_eq!(observation.native, direct);
                assert_eq!(
                    observation.intrinsic.voltage.map(f64::to_bits),
                    terminal.map(f64::to_bits)
                );
                assert_eq!(
                    observation.intrinsic.current.map(f64::to_bits),
                    direct_point.current.map(f64::to_bits)
                );
                assert_eq!(
                    observation.intrinsic.charge,
                    direct_point.storage.map(|storage| storage.charge)
                );
                assert_eq!(
                    observation.external_current.map(f64::to_bits),
                    std::array::from_fn(|i| expected.current[i].to_bits())
                );
                let out = buffer.point();
                assert_eq!(out.current, expected.current);
                assert_eq!(out.charge, expected.charge);
                assert_eq!(out.conductance, expected.conductance);
                assert_eq!(out.capacitance, expected.capacitance);
            }
        }
    }
    Ok(())
}

fn check_static_bias(
    static_model: &std::sync::Arc<Artifact<Bsim3V33Kernel>>,
    prepared: &Prepared<Bsim3V33Kernel>,
    initial: &[f64],
    qs: &Artifact<Bsim3V33Kernel>,
    qs_candidate: &Prepared<Bsim3V33Kernel>,
    x: [f64; 6],
) -> TestResult {
    let mut buffer = PointBuffer::new(static_model.descriptor())?;
    let point = static_model.evaluate_observed(prepared, &x, &mut buffer.point())?;
    assert!(point.native.charge.is_none());
    assert!(point.intrinsic.charge.is_none());
    assert!(
        point
            .ask(model_kernel_bsim::bsim3v33::OperatingAsk::GateCharge)
            .is_none()
    );
    let mut reference = PointBuffer::new(qs.descriptor())?;
    let expected = qs.evaluate_observed(qs_candidate, &x, &mut reference.point())?;
    assert_eq!(point.native.dc, expected.native.dc);
    let out = buffer.point();
    let expected = reference.point();
    assert_eq!(out.current, expected.current);
    assert_eq!(out.conductance, expected.conductance);
    assert!(
        out.charge
            .iter()
            .chain(out.capacitance.iter())
            .all(|value| value.is_nan())
    );
    assert!(matches!(
        static_model.evaluate_noise(prepared, &x, 1e3, &mut Sources::default()),
        Err(Error::Unsupported(_))
    ));
    // Independent voltage perturbations verify the DC Jacobian.
    let h = 1e-5;
    for column in 0..x.len() {
        let mut plus = x;
        let mut minus = x;
        plus[column] += h;
        minus[column] -= h;
        let p = sample(static_model, prepared, &plus)?;
        let m = sample(static_model, prepared, &minus)?;
        for row in 0..x.len() {
            close(
                "static Jacobian",
                out.conductance[row * x.len() + column],
                (p.current[row] - m.current[row]) / (2. * h),
                2e-5,
                1e-13,
            );
        }
    }
    let hot = static_model.prepare(initial, Temp::uniform(360.))?;
    let changed = static_model.evaluate_observed(&hot, &x, &mut reference.point())?;
    assert_ne!(changed.native.dc, point.native.dc);
    assert_eq!(
        static_model.evaluate_observed(prepared, &x, &mut reference.point())?,
        point
    );
    Ok(())
}

#[test]
fn static_only_modes_preserve_dc_without_claiming_storage_or_noise() -> TestResult {
    for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
        let sign = if polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        let (qs, _) = artifact(
            &mut model(polarity, 1, 3)?,
            &instance([1., 2.], 2.)?,
            1e-12,
            [23; 16],
            ChargeRequirement::QuasiStatic,
        )?;
        let qs_candidate = qs.prepare(&values(&qs), Temp::uniform(330.))?;
        for (cap_mod, nqs, acnqs) in [
            (-1, 0, 0),
            (4, 0, 0),
            (5, 0, 0),
            (3, 1, 0),
            (3, 0, 1),
            (3, 1, 1),
        ] {
            let mut context = model(polarity, 1, cap_mod)?;
            let baseline = instance([1., 2.], 2.)?;
            let template = bind_instance(
                ModelVariant::Bsim3V33
                    .parameters(ParameterScope::Instance)
                    .iter()
                    .filter_map(|spec| {
                        baseline
                            .get_slot(spec.slot)
                            .cloned()
                            .map(|value| (spec.name, value))
                    })
                    .chain([("nqsmod", Integer(nqs)), ("acnqsmod", Integer(acnqs))]),
            )?;
            let before = context.clone();
            assert!(
                artifact(
                    &mut context,
                    &template,
                    1e-12,
                    [24; 16],
                    ChargeRequirement::QuasiStatic
                )
                .is_err()
            );
            assert_eq!(context, before);
            let (static_model, _) = artifact(
                &mut context,
                &template,
                1e-12,
                [25; 16],
                ChargeRequirement::StaticAllowed,
            )?;
            assert_eq!(static_model.descriptor().charge, Capability::Unavailable);
            assert_eq!(static_model.descriptor().noise, Capability::Unavailable);
            assert_eq!(
                static_model.descriptor().taylor,
                TaylorCapability::Unavailable
            );
            let initial = values(&static_model);
            let prepared = static_model.prepare(&initial, Temp::uniform(330.))?;
            let metadata = static_model.metadata(&prepared)?;
            assert!(!metadata.charge_mode.available());
            assert!(metadata.charge_mode.require().is_err());
            for vds in [-0.8_f64, 0.8] {
                let x = [vds, 1.6, 0., -0.3 + vds.min(0.), vds - 0.01, 0.01].map(|v| sign * v);
                check_static_bias(&static_model, &prepared, &initial, &qs, &qs_candidate, x)?;
            }
        }
    }
    Ok(())
}

#[test]
fn compile_errors_preserve_physical_diagnostics() -> TestResult {
    let source = BoundParameters::bind(
        ModelVariant::Bsim3V33,
        ParameterScope::Model,
        [("acm", Integer(1))],
    )?;
    let mut model = ModelSetup::new(
        ModelDefaults::prepare(
            &source,
            MosPolarity::Nmos,
            300.15,
            SelectedVersion::select(None)?,
        )?,
        300.15,
    )?;
    let before = model.clone();
    let result = artifact(
        &mut model,
        &instance([0., 0.], 1.)?,
        1e-12,
        [31; 16],
        ChargeRequirement::StaticAllowed,
    );
    assert!(
        matches!(result, Err(CompileError::Physical(model_compact_intrinsic::bsim3v33::Error::Unsupported { reference, .. })) if reference.contains("ACM_SourceDrainResistances"))
    );
    assert_eq!(model, before);
    Ok(())
}

#[test]
fn earlier_charge_models_differentiate_all_partition_and_overlap_branches() -> TestResult {
    for capmod in [0, 1, 2] {
        for xpart in [0., 0.5, 1.] {
            for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
                let sign = if polarity == MosPolarity::Nmos {
                    1.
                } else {
                    -1.
                };
                let mut context = model_with_parameters(
                    polarity,
                    1,
                    capmod,
                    [
                        ("xpart", Real(xpart)),
                        ("cgdl", Real(1.1e-10)),
                        ("cgsl", Real(2.7e-10)),
                        ("ngate", Real(2e20)),
                    ],
                )?;
                let (artifact, _) = artifact(
                    &mut context,
                    &instance_geometry([0., 0.], 2., [0.25e-6, 2.5e-6])?,
                    1e-12,
                    [31; 16],
                    ChargeRequirement::QuasiStatic,
                )?;
                assert_eq!(artifact.descriptor().charge, Capability::Computed);
                for temperature in [273.15, 358.15] {
                    let candidate =
                        artifact.prepare(&values(&artifact), Temp::uniform(temperature))?;
                    for drain in [-0.8f64, -0.05, 0.05, 0.8] {
                        for gate in [-1.6, -0.35, 0.4, 1.3, 1.8] {
                            for body in [-3., -0.3, 0.16] {
                                let bias =
                                    [drain, gate, 0., drain.min(0.) + body].map(|v| sign * v);
                                jacobian(&artifact, &candidate, &bias)?;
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
fn negative_partition_disables_storage_and_noise() -> TestResult {
    let template = instance([0., 0.], 1.)?;
    let mut context = model_with_parameters(MosPolarity::Nmos, 1, 2, [("xpart", Real(-1.))])?;
    assert!(
        artifact(
            &mut context,
            &template,
            1e-12,
            [32; 16],
            ChargeRequirement::QuasiStatic
        )
        .is_err()
    );
    let (artifact, _) = artifact(
        &mut context,
        &template,
        1e-12,
        [32; 16],
        ChargeRequirement::StaticAllowed,
    )?;
    assert_eq!(artifact.descriptor().charge, Capability::Unavailable);
    assert_eq!(artifact.descriptor().noise, Capability::Unavailable);
    assert_eq!(artifact.descriptor().taylor, TaylorCapability::Unavailable);
    let prepared = artifact.prepare(&values(&artifact), Temp::uniform(300.15))?;
    let mut buffer = TaylorBuffer::new(4, 0)?;
    assert!(matches!(
        artifact.evaluate_taylor(
            &prepared,
            TaylorInput {
                order: 0,
                coefficients: &[0.; 4]
            },
            &mut buffer.point()
        ),
        Err(Error::Unsupported(_))
    ));
    Ok(())
}

struct EarlierChargeRow {
    case: ChargeCase,
    native: [NativeRow; 4],
    charge: [f64; 4],
    capacitance: NativeCapRow,
}

impl EarlierChargeRow {
    fn parse(line: &str) -> TestResult<Self> {
        let data = line
            .split_whitespace()
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        if data.len() != 72 {
            return Err("invalid earlier charge fixture width".into());
        }
        let key: [f64; 8] = data[7..15].try_into()?;
        let raw: [[f64; 4]; 4] =
            std::array::from_fn(|r| std::array::from_fn(|c| data[19 + 4 * r + c]));
        let frequency = data[51];
        let supply_dc: [f64; 4] = data[52..56].try_into()?;
        let native = std::array::from_fn(|excitation| NativeRow {
            polarity: if key[0] > 0. {
                MosPolarity::Nmos
            } else {
                MosPolarity::Pmos
            },
            temperature: key[1] + 273.15,
            squares: [key[2], key[3]],
            voltage: [key[4], key[5], key[6], key[7]],
            excitation,
            frequency,
            dc: supply_dc,
            ac: std::array::from_fn(|r| {
                [
                    data[56 + 4 * r + excitation],
                    -raw[r][excitation] * std::f64::consts::TAU * frequency,
                ]
            }),
        });
        Ok(Self {
            case: ChargeCase::parse(&data[..7])?,
            native,
            charge: data[15..19].try_into()?,
            capacitance: NativeCapRow {
                key,
                raw,
                derivative: std::array::from_fn(|r| std::array::from_fn(|c| data[35 + 4 * r + c])),
            },
        })
    }

    fn verify(&self) -> TestResult {
        let native = &self.native[0];
        let artifact = self.case.compile(native.polarity, 1, native.squares)?;
        let prepared = artifact.prepare(&values(&artifact), Temp::uniform(native.temperature))?;
        let (coordinates, _) = native.coordinates();
        let point = sample(&artifact, &prepared, &coordinates)?;
        let label = format!(
            "CAPMOD={} XPART={} {:?} T={} geometry={:?} bias={:?}",
            self.case.capmod,
            self.case.xpart,
            native.polarity,
            native.temperature,
            self.case.geometry,
            native.voltage
        );
        for (row, charge) in self.charge.into_iter().enumerate() {
            close(
                &format!("{label} Q[{row}]"),
                point.charge[row],
                charge,
                1e-8,
                1e-22,
            );
        }
        // Verify the exact derivative of independent native OP charge, not
        // the potentially inconsistent upstream AC derivative formula.
        for r in 0..4 {
            close(
                &format!("{label} DC[{r}]"),
                point.current[r],
                -native.dc[r],
                1e-7,
                1e-12,
            );
            for c in 0..4 {
                close(
                    &format!("{label} C[{r},{c}]"),
                    point.capacitance[r * 4 + c],
                    self.capacitance.derivative[r][c],
                    3e-6,
                    1e-22,
                );
            }
        }
        // C's DC conductance retains a known body-clamp derivative defect.
        // On the unclamped branch, compare raw AC corrected only by the
        // independently measured native charge derivative.
        let normalized_body = if native.polarity == MosPolarity::Nmos {
            native.voltage[3] - native.voltage[0].min(native.voltage[2])
        } else {
            native.voltage[0].max(native.voltage[2]) - native.voltage[3]
        };
        if normalized_body < 0. {
            for excitation in &self.native {
                let (_, ac) = excitation.coordinates();
                check_native_ac(excitation, &self.capacitance, &point, &ac);
            }
        }
        Ok(())
    }
}

#[test]
fn earlier_charge_models_match_native_dc_ac_and_independent_charge_derivatives() -> TestResult {
    let rows = include_str!("fixtures/bsim3v33-earlier-ngspice47.txt")
        .lines()
        .filter(|line| !line.starts_with('#'));
    let mut count = 0;
    for row in rows {
        EarlierChargeRow::parse(row)?.verify()?;
        count += 1;
    }
    assert_eq!(count, 576);
    Ok(())
}

#[test]
fn earlier_charge_models_match_native_transient() -> TestResult {
    let mut count = 0;
    for fields in witness_rows(include_str!(
        "fixtures/bsim3v33-earlier-transient-ngspice47.txt"
    )) {
        let fields = fields?;
        check_transient(ChargeCase::parse(&fields[..7])?, &fields[7..])?;
        count += 1;
    }
    assert_eq!(count, 504);
    Ok(())
}

#[test]
fn earlier_charge_models_match_native_noise() -> TestResult {
    let mut count = 0;
    for fields in witness_rows(include_str!(
        "fixtures/bsim3v33-earlier-noise-ngspice47.txt"
    )) {
        let fields = fields?;
        check_noise(ChargeCase::parse(&fields[..7])?, &fields[7..])?;
        count += 1;
    }
    assert_eq!(count, 1728);
    Ok(())
}

struct NqsCorrection {
    key: [f64; 7],
    rate: f64,
    drain_fraction: f64,
    gmbs: f64,
    delta: [f64; 4],
}

impl NqsCorrection {
    fn parse(line: &str) -> TestResult<Self> {
        let fields = line
            .split_whitespace()
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [key @ .., rate, drain_fraction, gmbs, d, g, s, b] = fields.as_slice() else {
            return Err("invalid NQS correction witness".into());
        };
        Ok(Self {
            key: key.try_into()?,
            rate: *rate,
            drain_fraction: *drain_fraction,
            gmbs: *gmbs,
            delta: [*d, *g, *s, *b],
        })
    }

    fn ac_delta(&self, nqs: bool, acnqs: bool, omega: f64) -> [[f64; 2]; 4] {
        let x = omega / self.rate;
        let h_real = 1. / x.mul_add(x, 1.);
        let h_imag = -x * h_real;
        let [drain, gate, source, bulk] = self.delta;
        if acnqs {
            let filtered = |delta| [-omega * h_imag * delta, omega * h_real * delta];
            let [dr, di] = filtered(drain);
            let [sr, si] = filtered(source);
            // Native b3acld.c reverses the imaginary body transconductance
            // sign in both drain/source stamps. Restore the gauge-invariant
            // channel gradient using the independent native gmbs observation.
            let body = if self.key[6].to_bits() == 3_f64.to_bits() {
                2. * self.gmbs * h_imag * (self.key[0] * (self.key[2] - self.key[4])).signum()
            } else {
                0.
            };
            [
                [dr, di + body],
                [-dr - sr, omega.mul_add(-bulk, -di - si)],
                [sr, si - body],
                [0., omega * bulk],
            ]
        } else if nqs {
            let equilibrium_delta = -(gate + bulk);
            [self.drain_fraction, -1., 1. - self.drain_fraction, 0.].map(|p| {
                let gain = p * self.rate * equilibrium_delta;
                [gain * x * x * h_real, -gain * h_imag]
            })
        } else {
            self.delta.map(|v| [0., omega * v])
        }
    }
}

#[test]
fn native_nqs_ac_witnesses() -> TestResult {
    let corrections = include_str!("fixtures/bsim3v33-nqs-correction-ngspice47.txt")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(NqsCorrection::parse)
        .collect::<TestResult<Vec<_>>>()?;
    assert_eq!(corrections.len(), 16);
    let mut count = 0;
    for line in include_str!("fixtures/bsim3v33-nqs-ac-ngspice47.txt")
        .lines()
        .filter(|line| !line.starts_with('#'))
    {
        let fields = line
            .split_whitespace()
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [
            nqs,
            acnqs,
            sign,
            temp,
            drain,
            gate,
            source,
            bulk,
            excitation,
            frequency,
            rest @ ..,
        ] = fields.as_slice()
        else {
            return Err("invalid NQS AC witness".into());
        };
        let nqs = fixture_integer(*nqs, 0..=1)?;
        let acnqs = fixture_integer(*acnqs, 0..=1)?;
        let column = usize::try_from(fixture_integer(*excitation, 0..=3)?)?;
        let polarity = if *sign > 0. {
            MosPolarity::Nmos
        } else {
            MosPolarity::Pmos
        };
        let mut context = model_with_parameters(
            polarity,
            1,
            3,
            [("nqsmod", Integer(nqs)), ("acnqsmod", Integer(acnqs))],
        )?
        .at_temperature(*temp + 273.15)?;
        let physical = context.prepare_instance(&instance([0., 0.], 2.)?)?;
        let voltage = [*drain, *gate, *source, *bulk];
        let omega = std::f64::consts::TAU * frequency;
        let correction = corrections
            .iter()
            .find(|c| {
                c.key.map(f64::to_bits)
                    == [*sign, *temp, *drain, *gate, *source, *bulk, *excitation].map(f64::to_bits)
            })
            .ok_or("missing independent charge correction")?;
        if nqs == 1 {
            let augmented = physical.nqs_point(voltage, 0., 1e-12)?;
            close(
                "native relaxation pole",
                augmented.conductance[4][4] / augmented.capacitance[4][4],
                correction.rate,
                1e-6,
                1e-6,
            );
            close(
                "native physical drain partition",
                augmented.conductance[0][4] / augmented.conductance[4][4],
                correction.drain_fraction,
                1e-6,
                1e-10,
            );
        }
        let response = physical.ac_admittance(voltage, omega, 1e-12)?;
        let delta = correction.ac_delta(nqs == 1, acnqs == 1, omega);
        for (row, expected) in rest.as_chunks::<2>().0.iter().enumerate() {
            for (part, actual) in [response.real[row][column], response.imaginary[row][column]]
                .into_iter()
                .enumerate()
            {
                close(
                    &format!(
                        "NQS {nqs}/{acnqs}, sign {sign}, Vd {drain}, f {frequency}, excitation {excitation}, row {row}, part {part}"
                    ),
                    actual,
                    -expected[part] + delta[row][part],
                    1e-6,
                    1e-11,
                );
            }
        }
        count += 1;
    }
    assert_eq!(count, 192);
    Ok(())
}

#[test]
fn augmented_nqs_derivatives_conserve_and_match_finite_differences() -> TestResult {
    for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
        let sign = if polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        for capmod in 0..=3 {
            for xpart in [0., 0.5, 1.] {
                let mut context = model_with_parameters(
                    polarity,
                    1,
                    capmod,
                    [("nqsmod", Integer(1)), ("xpart", Real(xpart))],
                )?;
                let physical = context.prepare_instance(&instance([0., 0.], 2.)?)?;
                for drain in [-0.8_f64, 0.8] {
                    let voltage = [drain, 1.8, 0., drain.min(0.) - 0.35].map(|v| sign * v);
                    let state = -sign * 1.8e-6;
                    let point = physical.nqs_point(voltage, state, 1e-12)?;
                    for (values, derivatives, abs) in [
                        (&point.current, &point.conductance, 1e-13),
                        (&point.charge, &point.capacitance, 1e-23),
                    ] {
                        close(
                            "terminal conservation",
                            values[..4].iter().sum(),
                            0.,
                            0.,
                            abs,
                        );
                        for col in 0..5 {
                            let sum: f64 = derivatives[..4].iter().map(|row| row[col]).sum();
                            let norm: f64 = derivatives[..4].iter().map(|row| row[col].abs()).sum();
                            close(
                                "Jacobian conservation",
                                sum,
                                0.,
                                0.,
                                1e-12_f64.mul_add(norm, abs),
                            );
                        }
                        for row in derivatives {
                            let sum: f64 = row[..4].iter().sum();
                            let norm: f64 = row[..4].iter().map(|v| v.abs()).sum();
                            close(
                                "reference invariance",
                                sum,
                                0.,
                                0.,
                                1e-12_f64.mul_add(norm, abs),
                            );
                        }
                    }
                    for col in 0..5 {
                        let (mut plus, mut minus) = (voltage, voltage);
                        let step = if col == 4 { 1e-9 } else { 1e-5 };
                        let (mut zp, mut zm) = (state, state);
                        if col == 4 {
                            zp += step;
                            zm -= step;
                        } else {
                            plus[col] += step;
                            minus[col] -= step;
                        }
                        let p = physical.nqs_point(plus, zp, 1e-12)?;
                        let m = physical.nqs_point(minus, zm, 1e-12)?;
                        for row in 0..5 {
                            close(
                                "augmented dF",
                                point.conductance[row][col],
                                (p.current[row] - m.current[row]) / (2. * step),
                                2e-5,
                                1e-10,
                            );
                            close(
                                "augmented dQ",
                                point.capacitance[row][col],
                                (p.charge[row] - m.charge[row]) / (2. * step),
                                2e-5,
                                1e-21,
                            );
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[derive(Debug)]
struct NqsTransient {
    capmod: i32,
    xpart: f64,
    acnqs: i32,
    sign: f64,
    temperature: f64,
    time: f64,
    voltage: [f64; 4],
    rate: [f64; 4],
    state: f64,
    supply: [f64; 4],
}

impl NqsTransient {
    fn parse(fields: &[f64]) -> TestResult<Self> {
        let [
            capmod,
            xpart,
            acnqs,
            sign,
            temperature,
            time,
            d,
            g,
            s,
            b,
            dr,
            gr,
            sr,
            br,
            state,
            id,
            ig,
            is,
            ib,
        ] = *fields
        else {
            return Err("invalid NQS transient fixture".into());
        };
        Ok(Self {
            capmod: fixture_integer(capmod, 0..=3)?,
            xpart,
            acnqs: fixture_integer(acnqs, 0..=1)?,
            sign,
            temperature,
            time,
            voltage: [d, g, s, b],
            rate: [dr, gr, sr, br],
            state,
            supply: [id, ig, is, ib],
        })
    }

    fn prepare(&self) -> TestResult<model_compact_intrinsic::bsim3v33::PreparedInstance> {
        let polarity = if self.sign > 0. {
            MosPolarity::Nmos
        } else {
            MosPolarity::Pmos
        };
        let mut context = model_with_parameters(
            polarity,
            1,
            self.capmod,
            [
                ("nqsmod", Integer(1)),
                ("acnqsmod", Integer(self.acnqs)),
                ("xpart", Real(self.xpart)),
            ],
        )?
        .at_temperature(self.temperature + 273.15)?;
        Ok(context.prepare_instance(&instance([0., 0.], 2.)?)?)
    }

    fn voltage_at(&self, time: f64) -> [f64; 4] {
        std::array::from_fn(|i| self.rate[i].mul_add(time - self.time, self.voltage[i]))
    }

    fn check(
        &self,
        physical: &model_compact_intrinsic::bsim3v33::PreparedInstance,
        state: f64,
    ) -> TestResult {
        close(
            &format!("native state trajectory {self:?}"),
            state,
            self.state,
            4e-4,
            2e-10,
        );
        let point = physical.nqs_point(self.voltage, state, 1e-12)?;
        for (row, reference) in self.supply.into_iter().enumerate() {
            let current = point.capacitance[row][..4]
                .iter()
                .zip(self.rate)
                .fold(point.current[row], |sum, (cap, rate)| {
                    cap.mul_add(rate, sum)
                });
            close(
                &format!("native NQS current {self:?} row={row}"),
                current,
                -reference,
                4e-4,
                2e-9,
            );
        }
        Ok(())
    }
}

#[test]
fn native_nqs_transient_state_trajectories() -> TestResult {
    let rows = witness_rows(include_str!(
        "fixtures/bsim3v33-nqs-transient-ngspice47.txt"
    ))
    .map(|fields| NqsTransient::parse(&fields?))
    .collect::<TestResult<Vec<_>>>()?;
    assert_eq!(rows.len(), 672);
    for ramp in rows.as_chunks::<7>().0 {
        let initial = &ramp[0];
        let physical = initial.prepare()?;
        let mut time = 0.;
        let mut state = 0.;
        let first = physical.nqs_point(initial.voltage_at(0.), 0., 1e-12)?;
        let mut previous_q = first.charge[4];
        let mut previous_f = first.current[4];
        for witness in ramp {
            loop {
                if time >= witness.time {
                    break;
                }
                let next = (time + 0.25e-12_f64).min(witness.time);
                if next <= time {
                    return Err("unrepresentable transient reference step".into());
                }
                let half_step = (next - time) * 0.5;
                let point = physical.nqs_point(initial.voltage_at(next), 0., 1e-12)?;
                let g = point.conductance[4][4];
                let c = point.capacitance[4][4];
                // F/Q are affine in the deficit coordinate. Integrate the
                // constitutive state independently using a trapezoid step.
                state = half_step.mul_add(-previous_f, previous_q - point.charge[4])
                    / half_step.mul_add(g, c);
                previous_q = c.mul_add(state, point.charge[4]);
                previous_f = g * state;
                time = next;
            }
            witness.check(&physical, state)?;
        }
    }
    Ok(())
}

fn artifact_ac(
    artifact: &Artifact<Bsim3V33Kernel>,
    candidate: &Prepared<Bsim3V33Kernel>,
    voltage: &[f64],
    omega: f64,
) -> TestResult<(Vec<f64>, Vec<f64>)> {
    let n = voltage.len();
    let mut real = vec![0.; n * n];
    let mut imaginary = vec![0.; n * n];
    artifact.evaluate_ac(
        candidate,
        voltage,
        omega,
        &mut model_kernel_api::ac::AcPoint {
            real: &mut real,
            imaginary: &mut imaginary,
        },
    )?;
    Ok((real, imaginary))
}

fn compare_nqs_abi_ac(
    artifact: &Artifact<Bsim3V33Kernel>,
    candidate: &Prepared<Bsim3V33Kernel>,
    voltage: &[f64],
    physical: &model_compact_intrinsic::bsim3v33::PreparedInstance,
    omega: f64,
) -> TestResult {
    let metadata = artifact.metadata(candidate)?;
    let rows = metadata.intrinsic_rows;
    let [drain, _, source, _] = rows;
    let series = physical.setup();
    let expected = physical.ac_admittance(rows.map(|r| voltage[r]), omega, 1e-12)?;
    let (real, imaginary) = artifact_ac(artifact, candidate, voltage, omega)?;
    let n = voltage.len();
    let entry = |r, c| -> [f64; 2] { [real[r * n + c], imaginary[r * n + c]] };
    for (i, row) in rows.into_iter().enumerate() {
        for (j, col) in rows.into_iter().enumerate() {
            let [mut re, mut im] = entry(row, col);
            if let Some(state) = metadata.deficit_row {
                let [left_real, left_imag] = entry(row, state);
                let [right_real, right_imag] = entry(state, col);
                let [pole_real, pole_imag] = entry(state, state);
                let den = pole_real.mul_add(pole_real, pole_imag * pole_imag);
                let product_real = left_real.mul_add(right_real, -left_imag * right_imag);
                let product_imag = left_real.mul_add(right_imag, left_imag * right_real);
                re -= product_real.mul_add(pole_real, product_imag * pole_imag) / den;
                im -= product_imag.mul_add(pole_real, -product_real * pole_imag) / den;
            }
            // The two series branches are separate physical contributions.
            if i == j && row == drain && drain != 0 {
                re = series.multiplier.mul_add(-series.drain_conductance, re);
            }
            if i == j && row == source && source != 2 {
                re = series.multiplier.mul_add(-series.source_conductance, re);
            }
            close("prepared AC real", re, expected.real[i][j], 1e-10, 1e-12);
            close(
                "prepared AC imaginary",
                im,
                expected.imaginary[i][j],
                1e-10,
                1e-12,
            );
        }
    }
    Ok(())
}

#[test]
fn prepared_nqs_modes_have_exact_state_layout_and_frequency_contract() -> TestResult {
    use model_kernel_api::{Binding, EquationKind};
    for (nqs, acnqs) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
        for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
            let sign = if polarity == MosPolarity::Nmos {
                1.
            } else {
                -1.
            };
            for squares in [[0., 0.], [2., 0.], [0., 3.], [2., 3.]] {
                let mut context = model_with_parameters(
                    polarity,
                    1,
                    3,
                    [("nqsmod", Integer(nqs)), ("acnqsmod", Integer(acnqs))],
                )?;
                let template = instance(squares, 2.)?;
                let physical = context.clone().prepare_instance(&template)?;
                let (compiled, candidate) = artifact(
                    &mut context,
                    &template,
                    1e-12,
                    [43; 16],
                    ChargeRequirement::Dynamic,
                )?;
                let meta = compiled.metadata(&candidate)?;
                assert_eq!(compiled.descriptor().charge, Capability::Computed);
                assert_eq!(compiled.ac_capability(), Capability::Computed);
                assert_eq!(meta.charge_mode.transient_nqs(), nqs == 1);
                assert_eq!(meta.charge_mode.ac_nqs(), acnqs == 1);
                let series_width = 4 + usize::from(squares[0] > 0.) + usize::from(squares[1] > 0.);
                assert_eq!(meta.deficit_row, (nqs == 1).then_some(series_width));
                assert_eq!(
                    compiled.descriptor().equations.len(),
                    series_width + usize::from(nqs == 1)
                );
                if let Some(row) = meta.deficit_row {
                    assert_eq!(
                        compiled.descriptor().equations[row].kind,
                        EquationKind::Internal
                    );
                    assert_eq!(
                        compiled.descriptor().equations[row].binding,
                        Binding::Hidden
                    );
                }
                for drain in [-0.8_f64, 0.8] {
                    let mut voltage = vec![drain, 1.8, 0., drain.min(0.) - 0.35];
                    if squares[0] > 0. {
                        voltage.push(drain - 0.01);
                    }
                    if squares[1] > 0. {
                        voltage.push(0.01);
                    }
                    for v in &mut voltage {
                        *v *= sign;
                    }
                    if nqs == 1 {
                        voltage.push(-sign * 1.8e-6);
                    }
                    jacobian(&compiled, &candidate, &voltage)?;
                    if let Some(row) = meta.deficit_row {
                        voltage[row] = 0.;
                    }
                    for omega in [0., 1e6, 1e10, 1e14] {
                        compare_nqs_abi_ac(&compiled, &candidate, &voltage, &physical, omega)?;
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn nqs_dynamic_admission_rejects_disabled_storage() -> TestResult {
    for (capmod, xpart) in [(4, 0.), (3, -1.)] {
        let mut context = model_with_parameters(
            MosPolarity::Nmos,
            1,
            capmod,
            [("nqsmod", Integer(1)), ("xpart", Real(xpart))],
        )?;
        let before = context.clone();
        assert!(
            artifact(
                &mut context,
                &instance([0., 0.], 1.)?,
                1e-12,
                [42; 16],
                ChargeRequirement::Dynamic
            )
            .is_err()
        );
        assert_eq!(context, before);
    }
    Ok(())
}

#[test]
fn nqs_weak_inversion_preserves_mobile_charge_and_gauge() -> TestResult {
    for (polarity, sign) in [(MosPolarity::Nmos, 1.), (MosPolarity::Pmos, -1.)] {
        for capmod in 0..=3 {
            for xpart in [0., 0.5, 1.] {
                // The default threshold, unlike the usual 0.6 V witness
                // model, exercises very small mobile charge under depletion.
                let source = BoundParameters::bind(
                    ModelVariant::Bsim3V33,
                    ParameterScope::Model,
                    [
                        ("capmod", Integer(capmod)),
                        ("nqsmod", Integer(1)),
                        ("xpart", Real(xpart)),
                    ],
                )?;
                let mut context = ModelSetup::new(
                    ModelDefaults::prepare(
                        &source,
                        polarity,
                        300.15,
                        SelectedVersion::select(None)?,
                    )?,
                    300.15,
                )?;
                let (compiled, candidate) = artifact(
                    &mut context,
                    &instance_geometry([0., 0.], 2., [1e-6, 10e-6])?,
                    1e-12,
                    [44; 16],
                    ChargeRequirement::Dynamic,
                )?;
                for drain in [-0.1_f64, 0.1, -0.8, 0.8] {
                    for gate in [-0.8, 0.2, 0.7, 1.1, 1.6, 2.4] {
                        let bias = [drain, gate, 0., drain.min(0.) - 0.4, 0.].map(|v| sign * v);
                        let point = sample(&compiled, &candidate, &bias)?;
                        let norm: f64 = point.capacitance[20..24].iter().map(|v| v.abs()).sum();
                        // Differentiate the state storage at zero deficit so
                        // the finite difference also retains tiny channel charge.
                        for col in 0..4 {
                            let mut plus = bias;
                            let mut minus = bias;
                            let step = 1e-5;
                            plus[col] += step;
                            minus[col] -= step;
                            let numerical = (sample(&compiled, &candidate, &plus)?.charge[4]
                                - sample(&compiled, &candidate, &minus)?.charge[4])
                                / (2. * step);
                            close(
                                &format!(
                                    "mobile charge derivative {polarity:?} capmod={capmod} xpart={xpart} bias={bias:?} col={col} norm={norm:e}"
                                ),
                                point.capacitance[20 + col],
                                numerical,
                                3e-4,
                                norm * 1e-7,
                            );
                        }
                        let mut shifted = bias;
                        for v in &mut shifted[..4] {
                            *v += 0.4;
                        }
                        close(
                            "mobile charge gauge",
                            sample(&compiled, &candidate, &shifted)?.charge[4],
                            point.charge[4],
                            1e-10,
                            0.,
                        );
                        let mut loaded = bias;
                        loaded[4] = -sign * 1.8e-6;
                        sample(&compiled, &candidate, &loaded)?;
                    }
                }
            }
        }
    }
    Ok(())
}

fn v32_defaults(
    schema: ModelVariant,
    version: &str,
    polarity: MosPolarity,
    sign: f64,
    nqs: i32,
    extra: impl IntoIterator<Item = (&'static str, ParameterValue)>,
) -> TestResult<ModelDefaults> {
    let model = BoundParameters::bind(
        schema,
        ParameterScope::Model,
        [
            ("version", Text(version.into())),
            ("vth0", Real(sign * 0.6)),
            ("tox", Real(8e-9)),
            ("lmlt", Real(1.2)),
            ("rsh", Real(25.)),
            ("cj", Real(1e-3)),
            ("cjsw", Real(2e-10)),
            ("cjswg", Real(3e-10)),
            ("tcj", Real(0.001)),
            ("tcjsw", Real(0.002)),
            ("tcjswg", Real(0.003)),
            ("capmod", Integer(3)),
            ("nqsmod", Integer(nqs)),
            ("noimod", Integer(1)),
        ]
        .into_iter()
        .chain(extra),
    )?;
    Ok(ModelDefaults::prepare_v32(&model, polarity, 300.15)?)
}

fn v32_instance(
    schema: ModelVariant,
    length: f64,
    drain_squares: f64,
) -> TestResult<BoundParameters> {
    Ok(BoundParameters::bind(
        schema,
        ParameterScope::Instance,
        [
            ("l", Real(length)),
            ("w", Real(5e-6)),
            ("m", Real(2.)),
            ("ad", Real(2e-12)),
            ("as", Real(3e-12)),
            ("pd", Real(7e-6)),
            ("ps", Real(9e-6)),
            ("nrd", Real(drain_squares)),
            ("nrs", Real(3.)),
        ],
    )?)
}

fn check_v32_noise_sources(
    artifact: &Artifact<Bsim3V33Kernel>,
    candidate: &Prepared<Bsim3V33Kernel>,
    voltage: &[f64],
    physical: &model_compact_intrinsic::bsim3v33::PreparedInstance,
) -> TestResult {
    use model_compact_intrinsic::bsim3v33::Bias;
    assert_eq!(artifact.descriptor().noise, Capability::Computed);
    let [drain, gate, source, bulk] = artifact.metadata(candidate)?.intrinsic_rows;
    let sign = f64::from(physical.setup().polarity);
    let expected = physical.noise(
        Bias {
            vds: sign * (voltage[drain] - voltage[source]),
            vgs: sign * (voltage[gate] - voltage[source]),
            vbs: sign * (voltage[bulk] - voltage[source]),
        },
        1e-12,
    )?;
    let observed = artifact.noise_observations(candidate, voltage)?;
    assert_eq!(observed, expected);
    let mut sources = Sources::default();
    artifact.evaluate_noise(candidate, voltage, 1000., &mut sources)?;
    let thermal = 4. * 1.380_648_52e-23 * physical.temperature_k();
    let [a, b, c] = expected.flicker_factors;
    let flicker =
        expected.flicker_numerator / (1000_f64.powf(expected.flicker_exponent) * a * b * c);
    let densities = [
        thermal * expected.drain_conductance,
        thermal * expected.source_conductance,
        thermal * expected.channel,
        flicker,
    ];
    for ((name, density, rows), (expected_name, expected_density, expected_rows)) in
        sources.0.iter().zip([
            ("rd", densities[0], [0, drain]),
            ("rs", densities[1], [2, source]),
            ("id", densities[2], [drain, source]),
            ("1overf", densities[3], [drain, source]),
        ])
    {
        assert_eq!(name, expected_name);
        assert_eq!(rows, &expected_rows);
        close(name, *density, expected_density, 1e-14, 1e-40);
    }
    assert_eq!(sources.0.len(), 4);
    Ok(())
}

#[test]
fn v32_artifacts_preserve_accepted_geometry_and_temperature() -> TestResult {
    use model_compact_intrinsic::{
        Bsim3Revision,
        bsim3v32::{OccurrenceState, Revision},
    };
    use model_kernel_bsim::bsim3v33::artifact_v32;

    for (version, revision) in [
        ("3.2", Revision::V320),
        ("3.2.2", Revision::V322),
        ("3.2.3", Revision::V323),
        ("3.2.4", Revision::V324),
    ] {
        for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
            let sign = if polarity == MosPolarity::Nmos {
                1.
            } else {
                -1.
            };
            for nqs in [0, 1] {
                let schema = ModelVariant::from_level_version(49, Some(version))?;
                let defaults = v32_defaults(schema, version, polarity, sign, nqs, [])?;
                let source = |length, squares| v32_instance(schema, length, squares);
                let original = OccurrenceState::from_bound(source(1e-6, 2.)?)?;
                let accepted = original.next_setup(&defaults)?.next_setup(&defaults)?;
                let mut context = ModelSetup::new(defaults, 300.15)?
                    .at_temperature(350.15)?
                    .at_temperature(350.15)?;
                let before = context.clone();
                assert!(
                    artifact_v32(
                        &mut context,
                        &original,
                        1e-12,
                        [61; 16],
                        ChargeRequirement::Dynamic
                    )
                    .is_err()
                );
                assert_eq!(context, before);
                let (compiled, candidate) = artifact_v32(
                    &mut context,
                    &accepted,
                    1e-12,
                    [62; 16],
                    ChargeRequirement::Dynamic,
                )?;
                let metadata = compiled.metadata(&candidate)?;
                assert_eq!(metadata.revision, Bsim3Revision::V32(revision));
                assert_eq!(
                    compiled.descriptor().family,
                    metadata.revision.artifact_family()
                );
                assert_eq!(metadata.deficit_row, (nqs == 1).then_some(6));
                assert!(!metadata.charge_mode.ac_nqs());
                let mut voltage = vec![
                    sign * 0.8,
                    sign * 1.8,
                    0.,
                    -sign * 0.35,
                    sign * 0.79,
                    sign * 0.01,
                ];
                if nqs == 1 {
                    voltage.push(0.);
                }
                let original_values = values(&compiled);
                let original_sample = sample(&compiled, &candidate, &voltage)?;
                let repeated = compiled.prepare(&original_values, Temp::uniform(350.15))?;
                assert_eq!(original_sample, sample(&compiled, &repeated, &voltage)?);
                let physical = before.clone().prepare_v32_instance(&accepted)?;
                compare_nqs_abi_ac(&compiled, &candidate, &voltage, &physical, 1e10)?;
                check_v32_noise_sources(&compiled, &candidate, &voltage, &physical)?;

                let mut edited = original_values.clone();
                edit(&compiled, &mut edited, "l", 1.5e-6)?;
                let modified = compiled.prepare(&edited, Temp::uniform(375.15))?;
                let edited_state = accepted.with_candidate_source(source(1.5e-6, 2.)?)?;
                close(
                    "candidate geometry",
                    edited_state.length(),
                    1.5e-6 * 1.2 * 1.2,
                    1e-15,
                    0.,
                );
                let edited_physical = before
                    .candidate_at_temperature(375.15)?
                    .prepare_v32_instance(&edited_state)?;
                compare_nqs_abi_ac(&compiled, &modified, &voltage, &edited_physical, 1e10)?;
                assert_ne!(original_sample, sample(&compiled, &modified, &voltage)?);
                let repeated = compiled.prepare(&original_values, Temp::uniform(350.15))?;
                assert_eq!(original_sample, sample(&compiled, &repeated, &voltage)?);
                edit(&compiled, &mut edited, "nrd", 0.)?;
                assert!(matches!(
                    compiled.prepare(&edited, Temp::uniform(350.15)),
                    Err(Error::Unsupported(_))
                ));
            }
        }
    }
    Ok(())
}

#[test]
fn v32_dynamic_taylor_reconstructs_all_native_charge_modes() -> TestResult {
    use model_compact_intrinsic::bsim3v32::OccurrenceState;
    use model_kernel_bsim::bsim3v33::artifact_v32;
    let mut witnesses = 0;
    for version in ["3.2", "3.2.2", "3.2.3", "3.2.4"] {
        let schema = ModelVariant::from_level_version(8, Some(version))?;
        for capmod in 0..=3 {
            for xpart in [0., 0.5, 1.] {
                for (polarity, sign) in [(MosPolarity::Nmos, 1.), (MosPolarity::Pmos, -1.)] {
                    for nqs in [0, 1] {
                        let defaults = v32_defaults(
                            schema,
                            version,
                            polarity,
                            sign,
                            nqs,
                            [("capmod", Integer(capmod)), ("xpart", Real(xpart))],
                        )?;
                        let occurrence =
                            OccurrenceState::from_bound(v32_instance(schema, 1e-6, 2.)?)?
                                .next_setup(&defaults)?;
                        let mut context = ModelSetup::new(defaults, 350.15)?;
                        let (artifact, prepared) = artifact_v32(
                            &mut context,
                            &occurrence,
                            1e-12,
                            [63; 16],
                            ChargeRequirement::Dynamic,
                        )?;
                        assert_eq!(
                            artifact.descriptor().taylor,
                            TaylorCapability::Computed {
                                max_order: MAX_ORDER
                            }
                        );
                        for drain in [-0.8_f64, 0.8] {
                            let mut voltage =
                                vec![drain, 1.8, 0., drain.min(0.) - 0.35, drain - 0.01, 0.01];
                            if nqs == 1 {
                                voltage.push(-1.8e-6);
                            }
                            for value in &mut voltage {
                                *value *= sign;
                            }
                            let label = format!(
                                "{version} CAPMOD={capmod} XPART={xpart} {polarity:?} NQS={nqs} VDS={drain}"
                            );
                            check_dynamic_germ(&artifact, &prepared, &voltage, &label, 12)?;
                            if nqs == 1 && xpart.to_bits() == 0.5_f64.to_bits() {
                                check_dynamic_germ(
                                    &artifact, &prepared, &voltage, &label, MAX_ORDER,
                                )?;
                            }
                            witnesses += 1;
                        }
                    }
                }
            }
        }
    }
    assert_eq!(witnesses, 384);
    Ok(())
}

#[test]
fn typed_native_asks_match_ngspice() -> TestResult {
    use model_kernel_bsim::bsim3v33::OperatingAsk;
    let mut lines = include_str!("fixtures/bsim3v33-asks-ngspice47.txt").lines();
    let asks = lines
        .next()
        .ok_or("missing header")?
        .split_whitespace()
        .skip(11)
        .take(27)
        .map(|name| OperatingAsk::from_keyword(name).ok_or("unknown ask"))
        .collect::<Result<Vec<_>, _>>()?;
    assert_eq!(asks.len(), 27);
    let mut count = 0;
    for line in lines {
        let row = line
            .split_whitespace()
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        check_typed_ask_row(&asks, &row)?;
        count += 1;
    }
    assert_eq!(count, 384);
    Ok(())
}

fn prepare_typed_ask_witness(
    sign: f64,
    temperature: f64,
    capmod: f64,
    xpart: f64,
    nqs: f64,
    acnqs: f64,
) -> TestResult<model_kernel_bsim::bsim3v33::Compiled> {
    let polarity = if sign > 0. {
        MosPolarity::Nmos
    } else {
        MosPolarity::Pmos
    };
    let selector = |value: f64| {
        (0..=3)
            .find(|&n| f64::from(n).to_bits() == value.to_bits())
            .ok_or("invalid selector")
    };
    let mut context =
        model_with_parameters(polarity, 1, selector(capmod)?, [("xpart", Real(xpart))])?
            .at_temperature(temperature + 273.15)?;
    let template = bind_instance([
        ("l", Real(1e-6)),
        ("w", Real(5e-6)),
        ("m", Real(3.)),
        ("ad", Real(2e-12)),
        ("as", Real(3e-12)),
        ("pd", Real(7e-6)),
        ("ps", Real(9e-6)),
        ("nrd", Real(0.)),
        ("nrs", Real(0.)),
        ("nqsmod", Integer(selector(nqs)?)),
        ("acnqsmod", Integer(selector(acnqs)?)),
    ])?;
    Ok(artifact(
        &mut context,
        &template,
        1e-12,
        [18; 16],
        ChargeRequirement::Dynamic,
    )?)
}

fn check_typed_ask_row(
    asks: &[model_kernel_bsim::bsim3v33::OperatingAsk],
    row: &[f64],
) -> TestResult {
    use model_kernel_bsim::bsim3v33::OperatingAsk;
    let [
        sign,
        temperature,
        capmod,
        xpart,
        nqs,
        acnqs,
        d,
        g,
        s,
        b,
        values @ ..,
    ] = row
    else {
        return Err("invalid witness".into());
    };
    let (artifact, candidate) =
        prepare_typed_ask_witness(*sign, *temperature, *capmod, *xpart, *nqs, *acnqs)?;
    assert_eq!(values.len(), 34);
    let metadata = artifact.metadata(&candidate)?;
    close(
        "temperature",
        metadata.temperature_k,
        temperature + 273.15,
        0.,
        1e-12,
    );
    close(
        "nominal temperature",
        metadata.nominal_temperature_k,
        300.15,
        0.,
        1e-12,
    );
    close("length", metadata.geometry.drawn_length, 1e-6, 0., 1e-20);
    close("width", metadata.geometry.drawn_width, 5e-6, 0., 1e-20);
    let mut coordinates = vec![*d, *g, *s, *b];
    if metadata.deficit_row.is_some() {
        coordinates.push(0.);
    }
    let mut buffer = PointBuffer::new(artifact.descriptor())?;
    let mut out = buffer.point();
    let observed = artifact.evaluate_observed(&candidate, &coordinates, &mut out)?;
    assert_eq!(
        observed.intrinsic.voltage.map(f64::to_bits),
        [*d, *g, *s, *b].map(f64::to_bits)
    );
    for (ask, expected) in asks.iter().zip(values) {
        let actual = observed.ask(*ask).ok_or("missing native ask")?;
        // The upstream source-column readbacks use an erroneous
        // body-potential derivative. The independent physical charge
        // difference witnesses in the final columns are authoritative.
        let (reference, relative, absolute) = match *ask {
            OperatingAsk::GateSourceCapacitance => (values[31], 3e-5, 1e-22),
            OperatingAsk::DrainSourceCapacitance => (values[32], 3e-5, 1e-22),
            OperatingAsk::BulkSourceCapacitance => (values[33], 3e-5, 1e-22),
            _ => (*expected, 3e-7, 1e-24),
        };
        close(
            &format!(
                "{}: {sign} {temperature} {capmod} {xpart} {nqs} {acnqs} {d}",
                ask.keyword()
            ),
            actual,
            reference,
            relative,
            absolute,
        );
    }
    for (actual, expected) in observed
        .external_current
        .iter()
        .zip(&values[asks.len()..31])
    {
        close("physical terminal current", *actual, *expected, 2e-7, 2e-16);
    }
    assert_eq!(
        observed.intrinsic.current.map(f64::to_bits),
        std::array::from_fn(|i| out.current[i].to_bits())
    );
    assert_eq!(
        observed
            .intrinsic
            .charge
            .ok_or("storage")?
            .map(f64::to_bits),
        std::array::from_fn(|i| out.charge[i].to_bits())
    );
    assert_eq!(observed.deficit.is_some(), metadata.deficit_row.is_some());
    Ok(())
}

fn sensitivity_reference(
    polarity: MosPolarity,
    capmod: i32,
    nqs: i32,
    name: &str,
    scope: Option<ParameterScope>,
    value: f64,
    voltage: &[f64],
) -> TestResult<Sample> {
    let mut extra = vec![("nqsmod", Integer(nqs)), ("xpart", Real(0.))];
    if scope == Some(ParameterScope::Model) {
        let spec = ModelVariant::Bsim3V33
            .parameter(ParameterScope::Model, name)
            .ok_or("model parameter")?;
        extra.push((spec.name, Real(value)));
    }
    let (a, _) = artifact(
        &mut model_with_parameters(polarity, 1, capmod, extra)?,
        &instance([2., 3.], 2.)?,
        1e-12,
        [99; 16],
        ChargeRequirement::Dynamic,
    )?;
    let mut slots = values(&a);
    if scope == Some(ParameterScope::Instance) {
        edit(&a, &mut slots, name, value)?;
    }
    let t = if scope.is_none() { value } else { 335. };
    let p = a.prepare(&slots, Temp::uniform(t))?;
    sample(&a, &p, voltage)
}

#[test]
fn exact_parameter_abi_tracks_independent_prepared_points() -> TestResult {
    use model_kernel_api::taylor::arithmetic::Scalar;
    use model_kernel_bsim::bsim3v33::{OperatingAsk, ParameterDirection};
    for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
        let sign = if polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        for capmod in 0..=3 {
            for nqs in [0, 1] {
                let (a, _) = artifact(
                    &mut model_with_parameters(
                        polarity,
                        1,
                        capmod,
                        [("nqsmod", Integer(nqs)), ("xpart", Real(0.))],
                    )?,
                    &instance([2., 3.], 2.)?,
                    1e-12,
                    [98; 16],
                    ChargeRequirement::Dynamic,
                )?;
                let candidate = a.prepare(&values(&a), Temp::uniform(335.))?;
                for drain in [-0.8_f64, 0.8] {
                    let mut voltage =
                        vec![drain, 1.8, 0., drain.min(0.) - 0.35, drain - 0.01, 0.01];
                    if nqs == 1 {
                        voltage.push(-1.8e-6);
                    }
                    for v in &mut voltage {
                        *v *= sign;
                    }
                    for (scope, name, raw) in [
                        (Some(ParameterScope::Model), "vth0", sign * 0.6),
                        (Some(ParameterScope::Model), "tox", 8e-9),
                        (Some(ParameterScope::Model), "rsh", 25.),
                        (Some(ParameterScope::Instance), "l", 1e-6),
                        (Some(ParameterScope::Instance), "m", 2.),
                        (Some(ParameterScope::Instance), "nrd", 2.),
                        (Some(ParameterScope::Instance), "ad", 2e-12),
                        (None, "temperature", 335.),
                    ] {
                        let direction = match scope {
                            Some(scope) => {
                                let slot = ModelVariant::Bsim3V33
                                    .parameter(scope, name)
                                    .ok_or("sensitivity slot")?
                                    .slot;
                                if scope == ParameterScope::Model {
                                    ParameterDirection::Model(slot)
                                } else {
                                    ParameterDirection::Instance(slot)
                                }
                            }
                            None => ParameterDirection::Temperature,
                        };
                        let mut buffer = PointBuffer::new(a.descriptor())?;
                        let mut out = buffer.point();
                        let result = a.evaluate_parameter(&candidate, direction, &voltage, &mut out)
                            .map_err(|error| format!("{polarity:?} capmod={capmod} nqs={nqs} drain={drain} {name}: {error}"))?;
                        assert!(
                            result
                                .observations
                                .ask(OperatingAsk::DrainCurrent)
                                .ok_or("drain ask")?
                                .is_finite()
                        );
                        let h = raw.abs() * 2e-5;
                        let plus = sensitivity_reference(
                            polarity,
                            capmod,
                            nqs,
                            name,
                            scope,
                            raw + h,
                            &voltage,
                        )?;
                        let minus = sensitivity_reference(
                            polarity,
                            capmod,
                            nqs,
                            name,
                            scope,
                            raw - h,
                            &voltage,
                        )?;
                        for (kind, actual, high, low) in [
                            ("F", &*out.current, &plus.current, &minus.current),
                            (
                                "branch",
                                &*out.residual.values,
                                &plus.components,
                                &minus.components,
                            ),
                            ("Q", &*out.charge, &plus.charge, &minus.charge),
                            (
                                "J",
                                &*out.conductance,
                                &plus.conductance,
                                &minus.conductance,
                            ),
                            (
                                "C",
                                &*out.capacitance,
                                &plus.capacitance,
                                &minus.capacitance,
                            ),
                        ] {
                            assert_eq!(actual.len(), high.len());
                            assert_eq!(actual.len(), low.len());
                            for (i, ((a, p), m)) in actual.iter().zip(high).zip(low).enumerate() {
                                let expected = (p - m) / (2. * h);
                                let label = format!(
                                    "{polarity:?} capmod={capmod} nqs={nqs} drain={drain} {name} {kind}[{i}]"
                                );
                                let numerical_floor =
                                    128. * f64::EPSILON * p.abs().max(m.abs()) / (2. * h);
                                close(&label, *a, expected, 8e-5, numerical_floor);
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
fn parameter_asks_and_currents_match_ngspice_perturbations() -> TestResult {
    use model_kernel_bsim::bsim3v33::{OperatingAsk, ParameterDirection};
    let mut lines = include_str!("fixtures/bsim3v33-sensitivity-ngspice47.txt").lines();
    let asks = lines
        .next()
        .ok_or("missing header")?
        .split_whitespace()
        .filter_map(|word| word.strip_prefix("ask_"))
        .map(|name| OperatingAsk::from_keyword(name).ok_or("unknown ask"))
        .collect::<Result<Vec<_>, _>>()?;
    assert_eq!(asks.len(), 15);
    let mut count = 0;
    for line in lines {
        let row: Vec<_> = line.split_whitespace().collect();
        let [
            sign,
            temperature,
            capmod,
            d,
            g,
            s,
            b,
            scope,
            name,
            raw,
            h,
            reference @ ..,
        ] = row.as_slice()
        else {
            return Err("invalid parameter witness".into());
        };
        let sign: f64 = sign.parse()?;
        let temp: f64 = temperature.parse()?;
        let capmod: i32 = capmod.parse()?;
        let voltage = [d.parse()?, g.parse()?, s.parse()?, b.parse()?];
        let raw: f64 = raw.parse()?;
        let h: f64 = h.parse()?;
        let polarity = if sign > 0. {
            MosPolarity::Nmos
        } else {
            MosPolarity::Pmos
        };
        let mut context = model(polarity, 1, capmod)?.at_temperature(temp + 273.15)?;
        let (a, candidate) = artifact(
            &mut context,
            &instance([0., 0.], 2.)?,
            1e-12,
            [100; 16],
            ChargeRequirement::QuasiStatic,
        )?;
        let direction = match *scope {
            "temperature" => ParameterDirection::Temperature,
            "model" => ParameterDirection::Model(
                ModelVariant::Bsim3V33
                    .parameter(ParameterScope::Model, name)
                    .ok_or("model slot")?
                    .slot,
            ),
            "instance" => ParameterDirection::Instance(
                ModelVariant::Bsim3V33
                    .parameter(ParameterScope::Instance, name)
                    .ok_or("instance slot")?
                    .slot,
            ),
            _ => return Err("unknown scope".into()),
        };
        let mut buffer = PointBuffer::new(a.descriptor())?;
        let mut out = buffer.point();
        let sensitivity = a.evaluate_parameter(&candidate, direction, &voltage, &mut out)?;
        let observed = &sensitivity.observations;
        let actual = asks
            .iter()
            .map(|&ask| {
                observed
                    .ask(ask)
                    .ok_or("missing ask")
                    .map(|v| v.coefficient(1))
            })
            .collect::<Result<Vec<_>, _>>()?
            .into_iter()
            .chain(out.current.iter().copied());
        let reference = reference
            .iter()
            .map(|s| s.parse::<f64>())
            .collect::<Result<Vec<_>, _>>()?;
        let width = asks.len() + 4;
        assert_eq!(reference.len(), 2 * width);
        for (i, (a, (&low, &high))) in actual
            .zip(reference[..width].iter().zip(&reference[width..]))
            .enumerate()
        {
            let expected = (high - low) / (2. * h);
            // ngspice solves an independent constrained circuit to obtain
            // these asks. Account for the measured point scale in the
            // cancellation error of the centered verification difference.
            let floor = 1e-7 * low.abs().max(high.abs()) / raw.abs();
            close(
                &format!("{sign} {capmod} {voltage:?} {name} field {i}"),
                a,
                expected,
                3e-4,
                floor,
            );
        }
        count += 1;
    }
    assert_eq!(count, 128);
    Ok(())
}

fn boundary_candidate(
    name: &'static str,
    value: f64,
    polarity: MosPolarity,
    capmod: i32,
) -> TestResult<(
    std::sync::Arc<Artifact<Bsim3V33Kernel>>,
    Prepared<Bsim3V33Kernel>,
)> {
    let (a, _) = artifact(
        &mut model_with_parameters(
            polarity,
            1,
            capmod,
            [
                ("paramchk", Integer(0)),
                ("a2", Real(0.7)),
                ("prwg", Real(0.4)),
                ("prwb", Real(0.2)),
                (name, Real(value)),
            ],
        )?,
        &instance([2., 3.], 2.)?,
        1e-12,
        [101; 16],
        ChargeRequirement::Dynamic,
    )?;
    let p = a.prepare(&values(&a), Temp::uniform(335.))?;
    Ok((a, p))
}

#[test]
fn parameter_germs_at_zero_follow_the_positive_source_direction() -> TestResult {
    use model_kernel_bsim::bsim3v33::ParameterDirection;
    for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
        let sign = if polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        for capmod in 0..=3 {
            for (name, h) in [("a1", 1e-5), ("alpha0", 1e-9), ("rdsw", 1e-3)] {
                let (a, p) = boundary_candidate(name, 0., polarity, capmod)?;
                let (a1, p1) = boundary_candidate(name, h, polarity, capmod)?;
                let (a2, p2) = boundary_candidate(name, h * 0.5, polarity, capmod)?;
                let slot = ModelVariant::Bsim3V33
                    .parameter(ParameterScope::Model, name)
                    .ok_or("boundary slot")?
                    .slot;
                for d in [-0.8_f64, 0.8] {
                    let voltage = [d, 1.8, 0., d.min(0.) - 0.35, d - 0.01, 0.01].map(|v| sign * v);
                    let mut buf = PointBuffer::new(a.descriptor())?;
                    let mut out = buf.point();
                    a.evaluate_parameter(&p, ParameterDirection::Model(slot), &voltage, &mut out)?;
                    let zero = sample(&a, &p, &voltage)?;
                    let high = sample(&a1, &p1, &voltage)?;
                    let mid = sample(&a2, &p2, &voltage)?;
                    for (actual, base, full, half) in [
                        (&*out.current, &zero.current, &high.current, &mid.current),
                        (
                            &*out.residual.values,
                            &zero.components,
                            &high.components,
                            &mid.components,
                        ),
                        (&*out.charge, &zero.charge, &high.charge, &mid.charge),
                        (
                            &*out.conductance,
                            &zero.conductance,
                            &high.conductance,
                            &mid.conductance,
                        ),
                        (
                            &*out.capacitance,
                            &zero.capacitance,
                            &high.capacitance,
                            &mid.capacitance,
                        ),
                    ] {
                        assert_eq!(actual.len(), base.len());
                        assert_eq!(actual.len(), full.len());
                        assert_eq!(actual.len(), half.len());
                        for (i, (((x, b), f), m)) in
                            actual.iter().zip(base).zip(full).zip(half).enumerate()
                        {
                            let expected = (4. * (m - b) - (f - b)) / h;
                            let floor = 512. * f64::EPSILON * f.abs().max(m.abs()).max(b.abs()) / h;
                            close(
                                &format!("{polarity:?} capmod={capmod} {name} d={d} index={i}"),
                                *x,
                                expected,
                                3e-4,
                                floor,
                            );
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn discontinuous_parameter_enable_switches_are_not_derivatives() -> TestResult {
    use model_kernel_bsim::bsim3v33::ParameterDirection;
    for (name, value) in [("beta0", 0.), ("pscbe2", 0.), ("ngate", 1e18)] {
        let (a, p) = boundary_candidate(name, value, MosPolarity::Nmos, 3)?;
        let slot = ModelVariant::Bsim3V33
            .parameter(ParameterScope::Model, name)
            .ok_or("boundary slot")?
            .slot;
        let voltage = [1.5, 1.8, 0., -0.35, 1.49, 0.01];
        let mut buf = PointBuffer::new(a.descriptor())?;
        let mut out = buf.point();
        let result = a.evaluate_parameter(&p, ParameterDirection::Model(slot), &voltage, &mut out);
        assert!(
            matches!(result, Err(Error::Domain(ref message)) if message.contains("discontinuous")),
            "{name}: {result:?}"
        );
    }
    Ok(())
}

#[path = "bsim3v33/sensitivity_contract.rs"]
mod sensitivity_contract;
