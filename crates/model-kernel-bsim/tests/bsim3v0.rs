use model_compact_intrinsic::{
    MosPolarity,
    ParameterValue::{Integer, Real, RealVector, Text},
};
use model_kernel_api::TemperatureContext as Temp;
use model_kernel_api::{Capability, EquationKind, ac::AcPoint};
use model_kernel_bsim::bsim3v0::{artifact, source_model};
mod bsim3_early_common;
use bsim3_early_common::{
    Noise, TestResult, check_derivatives, check_temperature_context, close, reference_rows, sample,
};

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
        let assignments = version.map_or_else(Vec::new, |v| vec![("version", Text(v.into()))]);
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
            check_temperature_context(&artifact, &values, &coordinates)?;
            let candidate = artifact.prepare(&values, Temp::uniform(330.15))?;
            assert_ne!(sample(&artifact, &candidate, &coordinates)?, original);
            assert_eq!(sample(&artifact, &prepared, &coordinates)?, original);
            values[slot("nrd")?] = if squares[0] > 0. { 0. } else { 2. };
            assert!(artifact.prepare(&values, Temp::uniform(330.15)).is_err());
        }
    }
    Ok(())
}

fn dynamic_artifact(row: &[f64]) -> TestResult<model_kernel_bsim::bsim3v0::Compiled> {
    dynamic_artifact_mode(row, false)
}

fn dynamic_artifact_mode(
    row: &[f64],
    diffusion: bool,
) -> TestResult<model_kernel_bsim::bsim3v0::Compiled> {
    let sign = row[3];
    let polarity = if sign > 0. {
        MosPolarity::Nmos
    } else {
        MosPolarity::Pmos
    };
    let selector = |value: f64| -> TestResult<model_compact_intrinsic::ParameterValue> {
        Ok(Integer(match value {
            0. => 0,
            1. => 1,
            2. => 2,
            _ => return Err("invalid selector".into()),
        }))
    };
    let mut assignments = vec![
        ("version", Text("3.0".into())),
        ("vth0", Real(sign * 0.6)),
        ("k1", Real(0.5)),
        ("k2", Real(-0.02)),
        ("tox", Real(8e-9)),
        ("capmod", selector(row[0])?),
        ("xpart", Real(row[1])),
        ("nqsmod", selector(row[2])?),
        ("js", Real(0.)),
        ("alpha0", Real(0.)),
        ("cgso", Real(3e-10)),
        ("cgdo", Real(2e-10)),
        ("cjsw", Real(1e-10)),
    ];
    if diffusion {
        assignments.push(("elm", Real(0.)));
    }
    let model = source_model(8, polarity, 300.15, &assignments)?;
    Ok(artifact(
        &model,
        &[
            ("l", Real(1e-6)),
            ("w", Real(5e-6)),
            ("m", Real(2.)),
            ("ad", Real(2e-12)),
            ("as", Real(3e-12)),
            ("pd", Real(7e-6)),
            ("ps", Real(9e-6)),
            ("nrd", Real(0.)),
            ("nrs", Real(0.)),
        ],
        row[4] + 273.15,
        0.,
        [2; 16],
    )?)
}

#[test]
fn native_ac_terminal_admittance() -> TestResult {
    for row in reference_rows(include_str!("fixtures/bsim3v0/ac.txt"))? {
        let (artifact, prepared) = dynamic_artifact(&row)?;
        let mut voltage = row[5..9].to_vec();
        let hidden = artifact.metadata(&prepared)?.deficit_row;
        if hidden.is_some() {
            voltage.push(0.);
        }
        let n = voltage.len();
        let mut r = vec![0.; n * n];
        let mut i = r.clone();
        artifact.evaluate_ac(
            &prepared,
            &voltage,
            row[10],
            &mut AcPoint {
                real: &mut r,
                imaginary: &mut i,
            },
        )?;
        let col = (0..4)
            .find(|&col| {
                f64::from(u32::try_from(col).unwrap_or_default()).to_bits() == row[9].to_bits()
            })
            .ok_or("column")?;
        for out in 0..4 {
            let at = out * n + col;
            let (mut real, mut imag) = (r[at], i[at]);
            if let Some(h) = hidden {
                let (ar, ai) = (r[out * n + h], i[out * n + h]);
                let (br, bi) = (r[h * n + col], i[h * n + col]);
                let (cr, ci) = (r[h * n + h], i[h * n + h]);
                let norm = ci.mul_add(ci, cr * cr);
                let (pr, pi) = (ai.mul_add(-bi, ar * br), ai.mul_add(br, ar * bi));
                real -= pi.mul_add(ci, pr * cr) / norm;
                imag -= pr.mul_add(-ci, pi * cr) / norm;
            }
            close(real, -row[11 + 2 * out], 2e-9, 1e-14);
            close(imag, -row[12 + 2 * out], 2e-9, 1e-14);
        }
    }
    Ok(())
}

#[test]
fn native_transient_terminal_currents() -> TestResult {
    let mut largest_native_kcl_error = 0_f64;
    for (diffusion, fixture) in [
        (false, include_str!("fixtures/bsim3v0/transient.txt")),
        (
            true,
            include_str!("fixtures/bsim3v0/transient-diffusion.txt"),
        ),
    ] {
        for row in reference_rows(fixture)? {
            let (artifact, prepared) = dynamic_artifact_mode(&row, diffusion)?;
            let mut voltage = row[6..10].to_vec();
            if artifact.metadata(&prepared)?.deficit_row.is_some() {
                voltage.push(row[14] / model_compact_intrinsic::bsim3v0::NQS_STATE_SCALE);
            }
            let n = voltage.len();
            let point = sample(&artifact, &prepared, &voltage)?;
            let native_imbalance = row[15..19].iter().sum::<f64>().abs();
            if diffusion || n == 4 {
                close(native_imbalance, 0., 0., 1e-14);
            } else {
                largest_native_kcl_error = largest_native_kcl_error.max(native_imbalance);
            }
            for out in 0..4 {
                let current = point.dq[out * n..out * n + 4]
                    .iter()
                    .zip(&row[10..14])
                    .fold(point.f[out], |a, (c, v)| c.mul_add(*v, a));
                let correction = if n == 5 {
                    let forward = row[3] * (voltage[0] - voltage[2]) >= 0.;
                    let dxpart = if forward { 0.4 } else { 0.6 };
                    // The native reverse-mode drift Newton entries retain
                    // mode-selected D/S derivatives, whereas the F/Q
                    // Jacobian is in original terminal order. Native gt*
                    // also lacks the physical polarity chain factor.
                    let gts = row[3] * point.df[4 * n + if forward { 2 } else { 0 }];
                    match out {
                        0 => (0.5 - dxpart) * gts * voltage[2],
                        2 => {
                            row[3]
                                * (1. - dxpart)
                                * (point.df[4 * n + 1] - point.df[4 * n + 3])
                                * voltage[3]
                        }
                        _ => 0.,
                    }
                } else {
                    0.
                };
                // The two native matrix defects are measured in the
                // oracle only, not inserted into the physical kernel.
                // QS native integration error at 0.1 ps is at most
                // 3.82 nA in these trajectories. The direct-C charge
                // derivatives have separate, much tighter witnesses.
                close(
                    current + correction,
                    -row[15 + out],
                    2e-6,
                    if n == 4 { 5e-9 } else { 2e-11 },
                );
            }
        }
    }
    assert!(largest_native_kcl_error > 1e-6);
    Ok(())
}

#[test]
fn native_transient_hidden_state_trajectory() -> TestResult {
    bsim3_early_common::check_hidden_trajectory(
        [
            (false, include_str!("fixtures/bsim3v0/transient.txt")),
            (
                true,
                include_str!("fixtures/bsim3v0/transient-diffusion.txt"),
            ),
        ],
        dynamic_artifact_mode,
        model_compact_intrinsic::bsim3v0::NQS_STATE_SCALE,
    )
}
