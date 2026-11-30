use model_compact_intrinsic::{
    MosPolarity,
    ParameterValue::{Integer, Real, RealVector, Text},
};
use model_kernel_api::{
    Artifact, Capability, EquationKind, PointBuffer, Prepared,
    ac::AcPoint,
    noise::{Sink, Source},
    taylor::{MAX_ORDER, TaylorBuffer, TaylorInput},
};
use model_kernel_bsim::bsim3v0::{Bsim3V0Kernel, artifact, source_model};

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn close(actual: f64, expected: f64, relative: f64, absolute: f64) {
    assert!(
        (actual - expected).abs() <= relative.mul_add(actual.abs().max(expected.abs()), absolute),
        "{actual:.17e} != {expected:.17e}"
    );
}

#[test]
fn native_revision_dispatch_and_ordered_source_binding() -> TestResult {
    for level in [8, 49] {
        let assignments = [
            ("version", Text("3.0.1".into())),
            ("k1", Real(0.55)),
            ("k2", Real(-0.02)),
            ("version", Text("3.3.0".into())),
        ];
        let model = source_model(level, MosPolarity::Nmos, 300.15, &assignments)?;
        let (artifact, prepared) = artifact(
            &model,
            &[
                ("ic", RealVector(vec![0.2, 0.6, -0.1])),
                ("ic", RealVector(vec![0.3])),
                ("nqsmod", Integer(1)),
            ],
            300.15,
            0.,
            [1; 16],
        )?;
        assert_eq!(artifact.descriptor().family, "bsim3v0");
        let meta = artifact.metadata(&prepared)?;
        assert_eq!(meta.initial_given, [true; 3]);
        assert_eq!(
            meta.initial_voltages.map(f64::to_bits),
            [0.3_f64, 0.6, -0.1].map(f64::to_bits)
        );
        assert_eq!(meta.deficit_row, Some(4));
        assert_eq!(
            artifact.descriptor().equations[4].kind,
            EquationKind::Internal
        );
    }
    for version in [None, Some("3.1"), Some("3.2"), Some("3.3"), Some("default")] {
        let assignments = version
            .map(|v| vec![("version", Text(v.into()))])
            .unwrap_or_default();
        assert!(source_model(8, MosPolarity::Nmos, 300.15, &assignments).is_err());
    }
    assert!(
        source_model(
            4,
            MosPolarity::Nmos,
            300.15,
            &[("version", Text("3.0".into()))]
        )
        .is_err()
    );
    Ok(())
}

#[derive(Debug, PartialEq)]
struct Sample {
    f: Vec<f64>,
    q: Vec<f64>,
    df: Vec<f64>,
    dq: Vec<f64>,
}
fn sample(
    artifact: &Artifact<Bsim3V0Kernel>,
    prepared: &Prepared<Bsim3V0Kernel>,
    coordinates: &[f64],
) -> TestResult<Sample> {
    let mut buffer = PointBuffer::new(coordinates.len())?;
    let out = &mut buffer.point();
    artifact.evaluate(prepared, coordinates, out)?;
    Ok(Sample {
        f: out.current.to_vec(),
        q: out.charge.to_vec(),
        df: out.conductance.to_vec(),
        dq: out.capacitance.to_vec(),
    })
}
#[derive(Default)]
struct Noise(Vec<String>);
impl Sink for Noise {
    fn push(&mut self, source: Source<'_>) -> model_kernel_api::Result<()> {
        assert!(source.density.is_finite() && source.density >= 0.);
        self.0.push(source.name.into());
        Ok(())
    }
}

fn check_derivatives(
    artifact: &Artifact<Bsim3V0Kernel>,
    prepared: &Prepared<Bsim3V0Kernel>,
    coordinates: &[f64],
) -> TestResult {
    let base = sample(artifact, prepared, coordinates)?;
    let width = coordinates.len();
    let mut germ = coordinates.to_vec();
    let slope: Vec<_> = (0..width)
        .map(|row| f64::from(u32::try_from(row).unwrap_or_default() + 1) * 1e-4)
        .collect();
    germ.extend(&slope);
    germ.resize(width * (MAX_ORDER + 1), 0.);
    let mut buffer = TaylorBuffer::new(width, MAX_ORDER)?;
    let out = &mut buffer.point();
    artifact
        .evaluate_taylor(
            prepared,
            TaylorInput {
                order: MAX_ORDER,
                coefficients: &germ,
            },
            out,
        )
        .map_err(|error| format!("Taylor germ {coordinates:?}: {error}"))?;
    for row in 0..width {
        close(out.current[row], base.f[row], 1e-13, 1e-24);
        close(out.charge[row], base.q[row], 1e-13, 1e-27);
        let df = base.df[row * width..(row + 1) * width]
            .iter()
            .zip(&slope)
            .map(|(d, s)| d * s)
            .sum();
        let dq = base.dq[row * width..(row + 1) * width]
            .iter()
            .zip(&slope)
            .map(|(d, s)| d * s)
            .sum();
        close(out.current[width + row], df, 1e-10, 1e-19);
        close(out.charge[width + row], dq, 1e-10, 1e-26);
    }
    for t in [-0.5_f64, 0.5] {
        let shifted: Vec<_> = coordinates
            .iter()
            .zip(&slope)
            .map(|(&v, &dv)| dv.mul_add(t, v))
            .collect();
        let expected = sample(artifact, prepared, &shifted)?;
        for (series, scalar, stride, absolute) in [
            (&*out.current, &expected.f, width, 1e-20),
            (&*out.charge, &expected.q, width, 1e-26),
            (&*out.conductance, &expected.df, width * width, 1e-16),
            (&*out.capacitance, &expected.dq, width * width, 1e-24),
        ] {
            for (slot, &value) in scalar.iter().enumerate() {
                let evaluated = (0..=MAX_ORDER).rev().fold(0., |acc: f64, degree| {
                    acc.mul_add(t, series[degree * stride + slot])
                });
                close(evaluated, value, 2e-9, absolute);
            }
        }
    }
    let equilibrium = artifact.metadata(prepared)?.deficit_row.map_or_else(
        || coordinates.to_vec(),
        |row| {
            let mut bias = coordinates.to_vec();
            bias[row] = 0.;
            bias
        },
    );
    let equilibrium_point = sample(artifact, prepared, &equilibrium)?;
    let omega = 1e9;
    let mut real = vec![0.; width * width];
    let mut imaginary = real.clone();
    artifact.evaluate_ac(
        prepared,
        coordinates,
        omega,
        &mut AcPoint {
            real: &mut real,
            imaginary: &mut imaginary,
        },
    )?;
    for (index, (r, i)) in real.into_iter().zip(imaginary).enumerate() {
        close(r, equilibrium_point.df[index], 1e-13, 1e-24);
        close(i, omega * equilibrium_point.dq[index], 1e-13, 1e-24);
    }
    Ok(())
}

#[test]
fn all_structures_and_candidates_use_the_same_physical_equations() -> TestResult {
    for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
        let sign = if polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        let model = source_model(
            8,
            polarity,
            300.15,
            &[
                ("version", Text("3.0".into())),
                ("rsh", Real(25.)),
                ("vth0", Real(sign * 0.65)),
                ("k1", Real(0.55)),
                ("k2", Real(-0.02)),
                ("noimod", Integer(2)),
                ("alpha0", Real(1e-8)),
                ("beta0", Real(0.1)),
            ],
        )?;
        for (nqs, squares) in [
            (0, [0., 0.]),
            (1, [2., 0.]),
            (1, [0., 3.]),
            (0, [2., 3.]),
            (1, [2., 3.]),
        ] {
            let template = [
                ("l", Real(8e-7)),
                ("w", Real(2e-6)),
                ("m", Real(3.)),
                ("ad", Real(2e-12)),
                ("as", Real(1e-12)),
                ("nrd", Real(squares[0])),
                ("nrs", Real(squares[1])),
                ("nqsmod", Integer(nqs)),
            ];
            let (artifact, prepared) = artifact(&model, &template, 300.15, 1e-12, [1; 16])?;
            let metadata = artifact.metadata(&prepared)?;
            assert_eq!(artifact.descriptor().charge, Capability::Computed);
            let mut coordinates = vec![0.; artifact.descriptor().equations.len()];
            let [d, g, s, b] = metadata.intrinsic_rows;
            for drain in [0.8, -0.4] {
                coordinates[0] = sign * (drain + 0.02);
                coordinates[2] = sign * (-0.01);
                coordinates[d] = sign * drain;
                coordinates[g] = sign * 1.7;
                coordinates[s] = 0.;
                coordinates[b] = sign * (-0.2);
                if let Some(row) = metadata.deficit_row {
                    coordinates[row] = sign * 1e-6;
                }
                check_derivatives(&artifact, &prepared, &coordinates)?;
                let mut noise = Noise::default();
                artifact.evaluate_noise(&prepared, &coordinates, 1e3, &mut noise)?;
                assert_eq!(noise.0.len(), 2 + usize::from(d != 0) + usize::from(s != 2));
            }
            let original = sample(&artifact, &prepared, &coordinates)?;
            let mut values: Vec<_> = artifact
                .descriptor()
                .parameters
                .iter()
                .map(|p| p.default)
                .collect();
            let slot = |name: &str| {
                artifact
                    .descriptor()
                    .parameters
                    .iter()
                    .position(|p| p.name == name)
                    .ok_or("parameter slot")
            };
            values[slot("l")?] *= 1.2;
            let candidate = artifact.prepare(&values, 330.15)?;
            assert_ne!(sample(&artifact, &candidate, &coordinates)?, original);
            assert_eq!(sample(&artifact, &prepared, &coordinates)?, original);
            values[slot("nrd")?] = if squares[0] > 0. { 0. } else { 2. };
            assert!(artifact.prepare(&values, 330.15).is_err());
        }
    }
    Ok(())
}
