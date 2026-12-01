use model_kernel_api::TemperatureContext as Temp;
mod bsim3_early_common;
use bsim3_early_common::{
    Noise, TestResult, check_derivatives, check_temperature_context, close, reference_rows, sample,
};
use model_compact_intrinsic::{
    MosPolarity,
    ParameterValue::{Flag, Integer, Real, RealVector},
};
use model_kernel_api::{Capability, EquationKind};
use model_kernel_bsim::bsim3v31::{artifact, source_model};

#[test]
fn exact_release_selection_and_ordered_initial_conditions() -> TestResult {
    for level in [8, 49] {
        let model = source_model(
            level,
            MosPolarity::Nmos,
            300.15,
            "3.1.0",
            &[
                ("version", Real(3.1)),
                ("version", Real(3.3)),
                ("capmod", Integer(2)),
                ("k1", Real(0.5)),
                ("k2", Real(-0.02)),
            ],
        )?;
        assert_eq!(model.get("version"), Some(3.3));
        let (artifact, prepared) = artifact(
            &model,
            &[
                ("ic", RealVector(vec![0.2, 0.6, -0.1])),
                ("ic", RealVector(vec![0.3])),
                ("off", Flag(true)),
                ("off", Flag(false)),
                ("nqsmod", Integer(1)),
            ],
            300.15,
            0.,
            [3; 16],
        )?;
        assert_eq!(artifact.descriptor().family, "bsim3v31");
        let meta = artifact.metadata(&prepared)?;
        assert_eq!(meta.initial_given, [true; 3]);
        assert_eq!(
            meta.initial_voltages.map(f64::to_bits),
            [0.3_f64, 0.6, -0.1].map(f64::to_bits)
        );
        assert!(!meta.off);
        assert_eq!(meta.deficit_row, Some(4));
        assert_eq!(
            artifact.descriptor().equations[4].kind,
            EquationKind::Internal
        );
    }
    for version in ["3.0", "3.2", "3.3", "3.1default", "default"] {
        assert!(source_model(8, MosPolarity::Nmos, 300.15, version, &[]).is_err());
    }
    assert!(source_model(4, MosPolarity::Nmos, 300.15, "3.1", &[]).is_err());
    Ok(())
}

fn check_candidate_rebinding(
    artifact: &std::sync::Arc<
        model_kernel_api::Artifact<model_kernel_bsim::bsim3v31::Bsim3V31Kernel>,
    >,
    prepared: &model_kernel_api::Prepared<model_kernel_bsim::bsim3v31::Bsim3V31Kernel>,
    coordinates: &[f64],
    drain_squares: f64,
) -> TestResult {
    let original = sample(artifact, prepared, coordinates)?;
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
    check_temperature_context(artifact, &values, coordinates)?;
    let candidate = artifact.prepare(&values, Temp::uniform(330.15))?;
    assert_ne!(sample(artifact, &candidate, coordinates)?, original);
    assert_eq!(sample(artifact, prepared, coordinates)?, original);
    values[slot("nrd")?] = if drain_squares > 0. { 0. } else { 2. };
    assert!(artifact.prepare(&values, Temp::uniform(330.15)).is_err());
    Ok(())
}

#[test]
fn shared_artifact_layout_candidates_and_physical_derivatives() -> TestResult {
    for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
        let sign = if polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        for capmod in 0..=2 {
            for xpart in [0., 0.5, 1., -1.] {
                let model = source_model(
                    8,
                    polarity,
                    300.15,
                    "3.1",
                    &[
                        ("version", Real(3.1)),
                        ("capmod", Integer(capmod)),
                        ("xpart", Real(xpart)),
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
                    let (artifact, prepared) = artifact(&model, &template, 300.15, 1e-12, [4; 16])?;
                    let meta = artifact.metadata(&prepared)?;
                    let active = nqs != 0 && capmod != 0 && xpart >= 0.;
                    assert_eq!(meta.deficit_row.is_some(), active);
                    assert_eq!(artifact.descriptor().charge, Capability::Computed);
                    let mut coordinates = vec![0.; artifact.descriptor().equations.len()];
                    let [d, g, s, b] = meta.intrinsic_rows;
                    for drain in [0.8, -0.4] {
                        coordinates[0] = sign * (drain + 0.02);
                        coordinates[2] = sign * (-0.01);
                        coordinates[d] = sign * drain;
                        coordinates[g] = sign * 1.7;
                        coordinates[s] = 0.;
                        coordinates[b] = sign * (-0.2);
                        if let Some(row) = meta.deficit_row {
                            coordinates[row] = sign * 1e-6;
                        }
                        check_derivatives(&artifact, &prepared, &coordinates)?;
                        let mut noise = Noise::default();
                        artifact.evaluate_noise(&prepared, &coordinates, 1e3, &mut noise)?;
                        assert_eq!(noise.0.len(), 2 + usize::from(d != 0) + usize::from(s != 2));
                        let mut buffer = model_kernel_api::PointBuffer::new(artifact.descriptor())?;
                        let observed = artifact.evaluate_observed(
                            &prepared,
                            &coordinates,
                            &mut buffer.point(),
                        )?;
                        close(
                            observed.bias.vds,
                            sign * (coordinates[d] - coordinates[s]),
                            1e-14,
                            0.,
                        );
                    }
                    check_candidate_rebinding(&artifact, &prepared, &coordinates, squares[0])?;
                }
            }
        }
    }
    Ok(())
}

#[test]
fn unsupported_selectors_and_malformed_initial_conditions_are_rejected() -> TestResult {
    for (name, value) in [("capmod", 3), ("noimod", 5)] {
        let model = source_model(
            8,
            MosPolarity::Nmos,
            300.15,
            "3.1",
            &[(name, Integer(value))],
        )?;
        assert!(artifact(&model, &[], 300.15, 0., [1; 16]).is_err());
    }
    let model = source_model(8, MosPolarity::Nmos, 300.15, "3.1", &[])?;
    for vector in [vec![], vec![0.; 4]] {
        assert!(artifact(&model, &[("ic", RealVector(vector))], 300.15, 0., [1; 16]).is_err());
    }
    Ok(())
}

fn dynamic_artifact(
    row: &[f64],
    diffusion: bool,
) -> TestResult<model_kernel_bsim::bsim3v31::Compiled> {
    let sign = row[3];
    let polarity = if sign > 0. {
        MosPolarity::Nmos
    } else {
        MosPolarity::Pmos
    };
    let selector = |value: f64| -> TestResult<_> {
        Ok(Integer(match value {
            0. => 0,
            1. => 1,
            2. => 2,
            _ => return Err("invalid selector".into()),
        }))
    };
    let mut assignments = vec![
        ("version", Real(3.1)),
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
    let model = source_model(8, polarity, 300.15, "3.1", &assignments)?;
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
    let mut failures = Vec::new();
    let mut count = 0;
    let mut native_capmod0_disagreements = 0;
    let native = reference_rows(include_str!("fixtures/bsim3v31/ac.txt"))?;
    let physical = reference_rows(include_str!("fixtures/bsim3v31/ac-physical.txt"))?;
    assert_eq!(native.len(), physical.len());
    for (row, reference) in native.into_iter().zip(physical) {
        assert_eq!(row[..11], reference[..11]);
        let (artifact, prepared) = dynamic_artifact(&row, false)?;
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
            &mut model_kernel_api::ac::AcPoint {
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
            for (part, actual) in [real, imag].into_iter().enumerate() {
                let slot = 11 + 2 * out + part;
                let expected = -reference[slot];
                // Two independent five-point stencils agree within these
                // derivative-domain absolute tolerances. The charge error
                // scales with angular frequency, not with current.
                let absolute = if part == 0 { 2e-13 } else { row[10] * 2e-23 };
                let tolerance = 2e-8_f64.mul_add(actual.abs().max(expected.abs()), absolute);
                if (actual - expected).abs() > tolerance {
                    failures.push(format!("physical cap={} x={} nqs={} sign={} VDS={} col={col} out={out} omega={} part={part} {actual:.17e} != {expected:.17e}",row[0],row[1],row[2],row[3],row[5]-row[7],row[10]));
                }
                let raw = -row[slot];
                let native_tolerance = 2e-8_f64.mul_add(actual.abs().max(raw.abs()), 1e-14);
                if (actual - raw).abs() > native_tolerance {
                    // b3v1ld CAPMOD=0 overwrites its effective-body derivative,
                    // and the XPART<.5 linear branch puts the body derivative
                    // T11 in cbdb instead of the drain derivative T10.
                    // Qualify physical charge on *all* points independently,
                    // without encoding these legacy Newton stamp defects.
                    if row[0] == 0. && row[2] == 0. && part == 1 {
                        native_capmod0_disagreements += 1;
                    } else {
                        failures.push(format!("unexpected native AC discrepancy: cap={} x={} nqs={} sign={} col={col} out={out} part={part}: {actual:.17e} != {raw:.17e}", row[0],row[1],row[2],row[3]));
                    }
                }
                count += 1;
            }
        }
    }
    assert_eq!(count, 720 * 8);
    assert!(native_capmod0_disagreements > 0);
    eprintln!("native CAPMOD=0 AC stamp disagreements: {native_capmod0_disagreements}");
    assert!(
        failures.is_empty(),
        "{} mismatches:\n{}",
        failures.len(),
        failures
            .iter()
            .take(80)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
    Ok(())
}

#[test]
fn native_transient_terminal_currents() -> TestResult {
    let mut failures = Vec::new();
    let mut count = 0;
    for (diffusion, fixture) in [
        (false, include_str!("fixtures/bsim3v31/transient.txt")),
        (
            true,
            include_str!("fixtures/bsim3v31/transient-diffusion.txt"),
        ),
    ] {
        for row in reference_rows(fixture)? {
            let (artifact, prepared) = dynamic_artifact(&row, diffusion)?;
            let mut voltage = row[6..10].to_vec();
            if artifact.metadata(&prepared)?.deficit_row.is_some() {
                voltage.push(row[14] / model_compact_intrinsic::bsim3v31::NQS_STATE_SCALE);
            }
            let n = voltage.len();
            let point = sample(&artifact, &prepared, &voltage)?;
            for out in 0..4 {
                let actual = point.dq[out * n..out * n + 4]
                    .iter()
                    .zip(&row[10..14])
                    .fold(point.f[out], |a, (c, v)| c.mul_add(*v, a));
                let expected = -row[15 + out];
                let tolerance = 2e-6_f64.mul_add(
                    actual.abs().max(expected.abs()),
                    if n == 4 { 5e-9 } else { 2e-11 },
                );
                if (actual - expected).abs() > tolerance {
                    failures.push(format!("diffusion={diffusion} cap={} x={} nqs={} sign={} temp={} t={} VDS={} out={out} {actual:.17e} != {expected:.17e}; native KCL={:.3e}",row[0],row[1],row[2],row[3],row[4],row[5],voltage[0]-voltage[2],row[15..19].iter().sum::<f64>()));
                }
                count += 1;
            }
        }
    }
    assert_eq!(count, (840 + 336) * 4);
    assert!(
        failures.is_empty(),
        "{} mismatches:\n{}",
        failures.len(),
        failures
            .iter()
            .take(80)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
    Ok(())
}

#[test]
fn native_transient_hidden_state_trajectory() -> TestResult {
    bsim3_early_common::check_hidden_trajectory(
        [
            (false, include_str!("fixtures/bsim3v31/transient.txt")),
            (
                true,
                include_str!("fixtures/bsim3v31/transient-diffusion.txt"),
            ),
        ],
        dynamic_artifact,
        model_compact_intrinsic::bsim3v31::NQS_STATE_SCALE,
    )
}
