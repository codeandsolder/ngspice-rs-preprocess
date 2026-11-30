use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity, ParameterScope, ParameterValue,
    bsim3v33::{ModelDefaults, ModelSetup, SelectedVersion, bind_instance},
};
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
    let mut buffer = PointBuffer::new(bias.len())?;
    let mut out = buffer.point();
    artifact.evaluate(candidate, bias, &mut out)?;
    Ok(Sample {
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
        sample(&artifact, &artifact.prepare(&initial, 300.15)?, &bias)?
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
    let b = artifact.prepare(&candidate, 360.)?;
    assert_ne!(sample(&artifact, &b, &bias)?, expected);
    assert_eq!(sample(&artifact, &a, &bias)?, expected);
    let repeated = artifact.prepare(&initial, 300.15)?;
    assert_eq!(sample(&artifact, &repeated, &bias)?, expected);
    edit(&artifact, &mut candidate, "nrd", 0.)?;
    assert!(matches!(
        artifact.prepare(&candidate, 300.15),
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
                let candidate = artifact.prepare(&values(&artifact), 340.)?;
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
                        let prepared = artifact.prepare(&slots, temperature)?;
                        let meta = artifact.metadata(&prepared)?;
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
                            let width = voltage.len();
                            let mut coefficients = vec![0.; width * (MAX_ORDER + 1)];
                            coefficients[..width].copy_from_slice(&voltage);
                            for (i, k) in (1_u32..).take(width).enumerate() {
                                coefficients[width + i] = 0.002 * f64::from(k);
                                coefficients[2 * width + i] = -0.0001 * f64::from(k);
                            }
                            let mut buffer = TaylorBuffer::new(width, MAX_ORDER)?;
                            let mut out = buffer.point();
                            let context = format!(
                                "CAPMOD={capmod} XPART={partition} {polarity:?} squares={squares:?} temperature={temperature} drain={drain}"
                            );
                            artifact
                                .evaluate_taylor(
                                    &prepared,
                                    TaylorInput {
                                        order: MAX_ORDER,
                                        coefficients: &coefficients,
                                    },
                                    &mut out,
                                )
                                .map_err(|error| format!("{context}: {error}"))?;
                            assert!(out.guards.records().iter().any(|g| g.site == 18));
                            let scalar = sample(&artifact, &prepared, &voltage)?;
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
                                    close(&context, a, b, 2e-8, abs);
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
                            let scalar = sample(&artifact, &prepared, &point)?;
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
                                    close(
                                        &context,
                                        reconstruct(array, stride, i),
                                        expected,
                                        2e-8,
                                        abs,
                                    );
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
                                            out.capacitance
                                                [offset + row * width..offset + (row + 1) * width]
                                                .iter()
                                                .all(|v| *v == 0.)
                                        );
                                    }
                                }
                            }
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
            let prepared = artifact.prepare(&values(&artifact), 325.)?;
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
                let mut time = 0.01_f64;
                for guard in out.guards.records() {
                    let surface = &guard.surface;
                    if let Some(first) = (0..=ORDER).find(|&k| surface.coefficient(k) != 0.) {
                        for k in first + 1..=ORDER {
                            let coefficient = surface.coefficient(k).abs();
                            if coefficient != 0. {
                                let ratio = surface.coefficient(first).abs() / coefficient;
                                let power = u32::try_from(k - first)?;
                                time = time.min((ratio / 32.).powf(1. / f64::from(power)));
                            }
                        }
                    }
                }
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
        let a = artifact.prepare(&initial, 320.)?;
        let b = artifact.prepare(&doubled, 320.)?;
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
            let prepared = artifact.prepare(&values(&artifact), native.temperature)?;
            let (coordinates, ac) = native.coordinates();
            let point = sample(&artifact, &prepared, &coordinates)?;
            check_native_ac(&native, &capacitance, &point, &ac);
        }
    }
    Ok(())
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
        let [cgdl, cgsl, ngate] = self.overlap_doping;
        artifact(
            &mut model_with_parameters(
                polarity,
                noise,
                self.capmod,
                [
                    ("xpart", Real(self.xpart)),
                    ("cgdl", Real(cgdl)),
                    ("cgsl", Real(cgsl)),
                    ("ngate", Real(ngate)),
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
    let prepared = artifact.prepare(&values(&artifact), temperature + 273.15)?;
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
    let candidate = artifact.prepare(&values(&artifact), temperature + 273.15)?;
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
            let candidate = model.prepare(&values(&model), 300.15)?;
            let meta = model.metadata(&candidate)?;
            assert_eq!(meta.polarity, physical.setup().polarity);
            assert_eq!(
                meta.multiplier.to_bits(),
                physical.setup().multiplier.to_bits()
            );
            assert_eq!(meta.vth0.to_bits(), physical.setup().vth0.to_bits());
            assert_eq!(meta.vcrit.to_bits(), physical.critical_voltage().to_bits());
            let width = model.descriptor().equations.len();
            let mut buffer = PointBuffer::new(width)?;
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
                let (_, direct) = physical.terminal_point_observed(terminal, 1e-12)?;
                assert_eq!(observation, direct);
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
        let qs_candidate = qs.prepare(&values(&qs), 330.)?;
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
            let prepared = static_model.prepare(&initial, 330.)?;
            let metadata = static_model.metadata(&prepared)?;
            assert!(!metadata.charge_mode.available());
            assert!(metadata.charge_mode.require().is_err());
            for vds in [-0.8_f64, 0.8] {
                let x = [vds, 1.6, 0., -0.3 + vds.min(0.), vds - 0.01, 0.01].map(|v| sign * v);
                let mut buffer = PointBuffer::new(x.len())?;
                let point = static_model.evaluate_observed(&prepared, &x, &mut buffer.point())?;
                assert!(point.charge.is_none());
                let mut reference = PointBuffer::new(x.len())?;
                let expected = qs.evaluate_observed(&qs_candidate, &x, &mut reference.point())?;
                assert_eq!(point.dc, expected.dc);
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
                    static_model.evaluate_noise(&prepared, &x, 1e3, &mut Sources::default()),
                    Err(Error::Unsupported(_))
                ));
                // Independent voltage perturbations verify the DC Jacobian.
                let h = 1e-5;
                for column in 0..x.len() {
                    let mut plus = x;
                    let mut minus = x;
                    plus[column] += h;
                    minus[column] -= h;
                    let p = sample(&static_model, &prepared, &plus)?;
                    let m = sample(&static_model, &prepared, &minus)?;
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
                let hot = static_model.prepare(&initial, 360.)?;
                let changed = static_model.evaluate_observed(&hot, &x, &mut reference.point())?;
                assert_ne!(changed.dc, point.dc);
                assert_eq!(
                    static_model.evaluate_observed(&prepared, &x, &mut reference.point())?,
                    point
                );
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
                    let candidate = artifact.prepare(&values(&artifact), temperature)?;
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
    let prepared = artifact.prepare(&values(&artifact), 300.15)?;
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
        let prepared = artifact.prepare(&values(&artifact), native.temperature)?;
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
