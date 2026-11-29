//! Independent contract and ownership tests.

use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Error, Kernel,
    ObservedKernel, Parameter, Point, PointBuffer, Result,
    batch::{BatchOutput, PreparedTile},
    noise::{Injection, Sink, Source},
};

#[derive(Debug)]
struct Linear;

impl Kernel for Linear {
    type Prepared = f64;

    fn prepare(&self, values: &[f64], _: f64) -> Result<f64> {
        values.first().copied().ok_or(Error::Shape("parameter"))
    }

    fn evaluate(&self, conductance: &f64, x: &[f64], out: &mut Point<'_>) -> Result<()> {
        let v = x[0] - x[1];
        let current = conductance * v;
        out.current
            .copy_from_slice(&[current, -current, x[2] - 300.]);
        out.conductance.copy_from_slice(&[
            *conductance,
            -*conductance,
            0.,
            -*conductance,
            *conductance,
            0.,
            0.,
            0.,
            1.,
        ]);
        out.charge.copy_from_slice(&[v, -v, x[2]]);
        out.capacitance
            .copy_from_slice(&[1., -1., 0., -1., 1., 0., 0., 0., 1.]);
        Ok(())
    }

    fn evaluate_noise(
        &self,
        conductance: &f64,
        _: &[f64],
        _: f64,
        sink: &mut dyn Sink,
    ) -> Result<()> {
        sink.push(Source {
            name: "thermal",
            density: *conductance,
            injections: &[
                Injection {
                    row: 0,
                    re: 1.,
                    im: 0.,
                },
                Injection {
                    row: 1,
                    re: -1.,
                    im: 0.,
                },
                Injection {
                    row: 2,
                    re: 2.,
                    im: 1.,
                },
            ],
        })
    }
}

impl ObservedKernel for Linear {
    type Metadata = f64;
    type Observations = f64;

    fn metadata(&self, prepared: &f64) -> f64 {
        *prepared
    }

    fn evaluate_observed(&self, prepared: &f64, x: &[f64], out: &mut Point<'_>) -> Result<f64> {
        self.evaluate(prepared, x, out)?;
        Ok(out.current[0])
    }
}

#[test]
fn observed_evaluation_uses_the_same_validated_contract() -> Result<()> {
    let model = Artifact::new(descriptor(), Linear)?;
    let foreign = Artifact::new(descriptor(), Linear)?;
    let candidate = model.prepare(&[2.], 300.)?;
    let mut buffer = PointBuffer::new(model.layout().shape())?;
    let x = [2., 1., 310.];
    assert_eq!(model.metadata(&candidate)?, 2.);
    assert_eq!(foreign.metadata(&candidate), Err(Error::ForeignArtifact));
    assert_eq!(
        foreign.evaluate_observed(&candidate, &x, &mut buffer.point()),
        Err(Error::ForeignArtifact)
    );
    assert!(matches!(
        model.evaluate_observed(&candidate, &x[..2], &mut buffer.point()),
        Err(Error::Shape(_))
    ));
    assert!(matches!(
        model.evaluate_observed(&candidate, &[f64::NAN, 1., 310.], &mut buffer.point()),
        Err(Error::Domain(_))
    ));
    let mut short = PointBuffer::new(model_kernel_api::layout::OutputShape::dense(2)?)?;
    assert!(matches!(
        model.evaluate_observed(&candidate, &x, &mut short.point()),
        Err(Error::Shape(_))
    ));
    // A finite input can still cause overflow: observations must not escape
    // output validation even when the kernel returned success.
    assert!(matches!(
        model.evaluate_observed(&candidate, &[f64::MAX, 0., 310.], &mut buffer.point()),
        Err(Error::Domain(_))
    ));
    assert_eq!(
        model.evaluate_observed(&candidate, &x, &mut buffer.point())?,
        2.
    );
    Ok(())
}

fn descriptor() -> Descriptor {
    Descriptor {
        family: "linear".into(),
        fingerprint: [1; 16],
        abi: ABI_VERSION,
        jacobians: model_kernel_api::layout::JacobianStructure::DENSE,
        taylor: model_kernel_api::taylor::TaylorCapability::Unavailable,
        equations: [
            ("positive", EquationKind::Electrical),
            ("negative", EquationKind::Electrical),
            ("heat", EquationKind::Thermal),
        ]
        .into_iter()
        .map(|(name, kind)| Equation {
            name: name.into(),
            kind,
            binding: Binding::Terminal,
        })
        .collect(),
        parameters: vec![Parameter {
            name: "conductance".into(),
            default: 2.,
            changes_topology: false,
        }],
        charge: Capability::Computed,
        noise: Capability::Computed,
        trial: model_kernel_api::trial::TrialCapabilities::ENGINE,
    }
}

#[test]
fn independent_candidates_and_contiguous_tile() -> Result<()> {
    let model = Artifact::new(descriptor(), Linear)?;
    let first = model.prepare(&[2.], 300.)?;
    let second = model.prepare(&[3.], 310.)?;
    let foreign = Artifact::new(descriptor(), Linear)?;
    let mut buffer = PointBuffer::new(model_kernel_api::layout::OutputShape::dense(3)?)?;
    let coords = [2., 1., 310.];
    assert_eq!(
        foreign.evaluate(&first, &coords, &mut buffer.point()),
        Err(Error::ForeignArtifact)
    );
    model.evaluate(&first, &coords, &mut buffer.point())?;
    let first_current = buffer.point().current.to_vec();
    model.evaluate(&second, &coords, &mut buffer.point())?;
    assert_eq!(buffer.point().current[0].to_bits(), 3_f64.to_bits());
    model.evaluate(&first, &coords, &mut buffer.point())?;
    assert_eq!(buffer.point().current, first_current);
    let tile = PreparedTile::new(&model, &[(&[2.], 300.), (&[3.], 310.)])?;
    let mut out = BatchOutput::new(model_kernel_api::layout::OutputShape::dense(3)?, 2)?;
    tile.evaluate(&[2., 1., 310., 2., 1., 310.], &mut out)?;
    assert_eq!(out.point(0)?.current, first_current);
    assert_eq!(out.point(1)?.current[0].to_bits(), 3_f64.to_bits());
    assert!(tile.evaluate(&[0.; 5], &mut out).is_err());
    out.current.pop();
    assert!(tile.evaluate(&[0.; 6], &mut out).is_err());
    Ok(())
}

#[test]
fn conservation_rejects_overflow_and_missing_columns() -> Result<()> {
    let mut buffer = PointBuffer::new(model_kernel_api::layout::OutputShape::dense(3)?)?;
    let a = Artifact::new(descriptor(), Linear)?;
    let mut point = buffer.point();
    point.reset(Capability::Computed);
    assert!(point.validate(a.layout()).is_err());
    point.current.copy_from_slice(&[f64::MAX, f64::MAX, 0.]);
    point.conductance.fill(0.);
    point.charge.fill(0.);
    point.capacitance.fill(0.);
    assert_eq!(point.validate(a.layout()), Err(Error::Conservation));
    point.current.copy_from_slice(&[f64::MAX, -f64::MAX, 1.]);
    point.validate(a.layout())?;
    point.conductance[6] = 1.;
    assert_eq!(point.validate(a.layout()), Err(Error::Conservation));
    Ok(())
}

#[derive(Default)]
struct Collector(usize);
impl Sink for Collector {
    fn push(&mut self, source: Source<'_>) -> Result<()> {
        assert_eq!(source.density.to_bits(), 2_f64.to_bits());
        assert_eq!(source.injections.len(), 3);
        self.0 += 1;
        Ok(())
    }
}

#[test]
fn metadata_structural_edits_and_noise() -> Result<()> {
    let mut d = descriptor();
    d.parameters[0].changes_topology = true;
    let model = Artifact::new(d.clone(), Linear)?;
    assert!(model.prepare(&[3.], 300.).is_err());
    assert!(model.prepare(&[2.], 0.).is_err());
    let prepared = model.prepare(&[2.], 300.)?;
    let mut collector = Collector::default();
    model.evaluate_noise(&prepared, &[1., 0., 300.], 1e3, &mut collector)?;
    assert_eq!(collector.0, 1);
    assert!(
        model
            .evaluate_noise(&prepared, &[1., 0., 300.], 0., &mut collector)
            .is_err()
    );
    d.equations[1].name = d.equations[0].name.clone();
    assert!(Artifact::new(d, Linear).is_err());
    Ok(())
}

#[test]
fn explicit_trial_capabilities_and_validation() -> Result<()> {
    use model_kernel_api::trial::{TrialInput, TrialOutcome, TrialPhase, TrialPolicy};

    let model = Artifact::new(descriptor(), Linear)?;
    let prepared = model.prepare(&[2.], 300.)?;
    let proposed = [2., 1., 310.];
    let mut output = [0.; 3];
    let input = TrialInput {
        proposed: &proposed,
        phase: TrialPhase::ColdStart,
    };
    assert_eq!(
        model.linearize_trial(&prepared, input, &mut output)?,
        TrialOutcome::Exact
    );
    assert_eq!(output, proposed);
    let foreign = Artifact::new(descriptor(), Linear)?;
    assert_eq!(
        foreign.linearize_trial(&prepared, input, &mut output),
        Err(Error::ForeignArtifact)
    );
    for phase in [
        TrialPhase::Newton {
            previous: &[0., 0.],
        },
        TrialPhase::Predictor {
            accepted: &[0., 0., 0.],
        },
    ] {
        assert!(
            model
                .linearize_trial(
                    &prepared,
                    TrialInput {
                        proposed: &proposed,
                        phase
                    },
                    &mut output
                )
                .is_err()
        );
    }
    assert!(
        model
            .linearize_trial(
                &prepared,
                TrialInput {
                    proposed: &[0., 0., -1.],
                    phase: TrialPhase::Exact
                },
                &mut output
            )
            .is_err()
    );
    let mut d = descriptor();
    d.trial.initialization = TrialPolicy::Kernel;
    let declared = Artifact::new(d, Linear)?;
    let candidate = declared.prepare(&[2.], 300.)?;
    assert_eq!(
        declared.linearize_trial(&candidate, input, &mut output),
        Err(Error::Unsupported("trial initialization"))
    );

    Ok(())
}

#[test]
fn exact_trial_convergence_policy() -> Result<()> {
    use model_kernel_api::trial::{Convergence, ConvergenceInput, TrialOutcome, TrialSample};
    let model = Artifact::new(descriptor(), Linear)?;
    let prepared = model.prepare(&[2.], 300.)?;
    let proposed = [2., 1., 310.];
    let sample = TrialSample {
        coordinates: &proposed,
        residual: &[2., -2., 10.],
        jacobian: &[0.; 9],
    };
    let mut convergence = ConvergenceInput {
        previous: sample,
        candidate: sample,
        candidate_outcome: TrialOutcome::Exact,
        relative_tolerance: 1e-6,
        absolute_tolerances: &[1e-12; 3],
    };
    assert_eq!(
        model.check_trial_convergence(&prepared, convergence)?,
        Convergence::Satisfied
    );
    assert_eq!(
        convergence.compare_residual(0, f64::MAX, -f64::MAX)?,
        Convergence::Retry
    );
    assert_eq!(
        convergence.compare_residual(0, f64::MAX, f64::MAX)?,
        Convergence::Satisfied
    );
    assert_eq!(
        convergence.compare_residual(0, f64::INFINITY, 0.)?,
        Convergence::Retry
    );
    convergence.candidate_outcome = TrialOutcome::Limited;
    assert_eq!(
        model.check_trial_convergence(&prepared, convergence)?,
        Convergence::Retry
    );
    convergence.absolute_tolerances = &[];
    assert!(
        model
            .check_trial_convergence(&prepared, convergence)
            .is_err()
    );
    Ok(())
}

#[test]
fn physical_taylor_contract_rejects_bad_inputs_and_unavailable_kernels() -> Result<()> {
    use model_kernel_api::taylor::{MAX_ORDER, TaylorBuffer, TaylorCapability, TaylorInput};
    let mut invalid = descriptor();
    invalid.taylor = TaylorCapability::Computed {
        max_order: MAX_ORDER + 1,
    };
    assert!(Artifact::new(invalid, Linear).is_err());
    let mut invalid = descriptor();
    invalid.taylor = TaylorCapability::Computed { max_order: 2 };
    invalid.charge = Capability::Unavailable;
    assert!(Artifact::new(invalid, Linear).is_err());
    assert!(model_kernel_api::layout::OutputShape::dense(0).is_err());
    assert!(model_kernel_api::layout::OutputShape::dense(usize::MAX).is_err());
    assert!(
        TaylorBuffer::new(
            model_kernel_api::layout::OutputShape::dense(1000)?,
            MAX_ORDER
        )
        .is_err()
    );
    let model = Artifact::new(descriptor(), Linear)?;
    let prepared = model.prepare(&[2.], 300.)?;
    let input = TaylorInput {
        order: 1,
        coefficients: &[2., 1., 300., 0.1, 0., -2.],
    };
    let mut out = TaylorBuffer::new(model_kernel_api::layout::OutputShape::dense(3)?, 1)?;
    assert!(matches!(
        model.evaluate_taylor(&prepared, input, &mut out.point()),
        Err(Error::Unsupported(_))
    ));
    let mut available = descriptor();
    available.taylor = TaylorCapability::Computed { max_order: 1 };
    let model = Artifact::new(available, Linear)?;
    let other = model.prepare(&[2.], 300.)?;
    assert_eq!(
        model.evaluate_taylor(&prepared, input, &mut out.point()),
        Err(Error::ForeignArtifact)
    );
    assert!(
        model
            .evaluate_taylor(&other, TaylorInput { order: 2, ..input }, &mut out.point())
            .is_err()
    );
    assert!(
        model
            .evaluate_taylor(
                &other,
                TaylorInput {
                    coefficients: &[0.; 6],
                    ..input
                },
                &mut out.point()
            )
            .is_err()
    );
    assert!(
        model
            .evaluate_taylor(
                &other,
                TaylorInput {
                    coefficients: &[1., 2., 300., f64::NAN, 0., 0.],
                    ..input
                },
                &mut out.point()
            )
            .is_err()
    );
    assert!(
        model
            .evaluate_taylor(
                &other,
                TaylorInput {
                    coefficients: &[1., 2., 300.],
                    ..input
                },
                &mut out.point()
            )
            .is_err()
    );
    // Claiming support without an implementation does not silently use the ordinary point path.
    assert!(matches!(
        model.evaluate_taylor(&other, input, &mut out.point()),
        Err(Error::Unsupported(_))
    ));
    Ok(())
}

#[derive(Debug)]
enum TaylorWitness {
    Valid,
    Incomplete,
    Unbalanced,
    Gauge,
    Storage,
    GuardValid,
    GuardDuplicate,
    GuardInvalid,
    GuardOrder,
    GuardLimit,
    GuardUnbalanced,
    GuardKernelError,
}

impl Kernel for TaylorWitness {
    type Prepared = f64;
    fn prepare(&self, values: &[f64], temperature: f64) -> Result<f64> {
        Linear.prepare(values, temperature)
    }
    fn evaluate(&self, data: &f64, x: &[f64], out: &mut Point<'_>) -> Result<()> {
        Linear.evaluate(data, x, out)
    }
    fn evaluate_taylor(
        &self,
        _: &f64,
        input: model_kernel_api::taylor::TaylorInput<'_>,
        out: &mut model_kernel_api::taylor::TaylorPoint<'_>,
    ) -> Result<()> {
        // A separate degree-one witness; point zero is always valid, and
        // only the higher degree contains the deliberately malformed data.
        out.current.fill(0.);
        out.conductance.fill(0.);
        out.charge.fill(0.);
        out.capacitance.fill(0.);
        match self {
            Self::Valid => {}
            Self::Incomplete => out.current[3] = f64::NAN,
            Self::Unbalanced => out.current[3] = 1.,
            Self::Gauge => out.conductance[9 + 6] = 1.,
            Self::Storage => {
                out.charge[3] = 1.;
                out.charge[4] = -1.;
            }
            Self::GuardValid
            | Self::GuardDuplicate
            | Self::GuardUnbalanced
            | Self::GuardKernelError => {
                use model_kernel_api::taylor::{GuardPredicate, GuardRecorder};
                let mut recorder = GuardRecorder::new(out.guards);
                let lhs = input.coordinate(3, 0)?;
                let rhs = input.coordinate(3, 1)?;
                recorder.select(7, GuardPredicate::Less, lhs, rhs, true);
                recorder.select(8, GuardPredicate::Greater, lhs, rhs, false);
                if matches!(self, Self::GuardDuplicate) {
                    recorder.select(7, GuardPredicate::Greater, lhs, rhs, true);
                }
                if matches!(self, Self::GuardUnbalanced) {
                    out.current[3] = 1.;
                }
                if matches!(self, Self::GuardKernelError) {
                    return Err(Error::Domain("witness kernel failure".into()));
                }
            }
            Self::GuardInvalid => {
                use model_kernel_api::taylor::{GuardPredicate, GuardRecorder};
                GuardRecorder::new(out.guards).select(
                    1,
                    GuardPredicate::Less,
                    f64::INFINITY,
                    0.,
                    true,
                );
            }
            Self::GuardOrder => {
                use model_kernel_api::taylor::{
                    GuardPredicate, GuardRecorder,
                    arithmetic::{Scalar, Series},
                };
                GuardRecorder::new(out.guards).select(
                    1,
                    GuardPredicate::Greater,
                    Series::from_coefficients([0., 0., 1.])?,
                    Series::constant(0.),
                    true,
                );
            }
            Self::GuardLimit => {
                use model_kernel_api::taylor::{GuardPredicate, GuardRecorder};
                let mut recorder = GuardRecorder::new(out.guards);
                for site in 0..=256 {
                    recorder.select(site, GuardPredicate::Greater, 1., 0., true);
                }
            }
        }
        Ok(())
    }
}

#[test]
fn physical_taylor_checks_every_degree_and_known_zero_charge() -> Result<()> {
    use model_kernel_api::taylor::{TaylorBuffer, TaylorCapability, TaylorInput};
    let input = TaylorInput {
        order: 1,
        coefficients: &[2., 1., 300., 0.1, 0., 0.],
    };
    let mut buffer = TaylorBuffer::new(model_kernel_api::layout::OutputShape::dense(3)?, 1)?;
    for witness in [
        TaylorWitness::Valid,
        TaylorWitness::Incomplete,
        TaylorWitness::Unbalanced,
        TaylorWitness::Gauge,
        TaylorWitness::Storage,
        TaylorWitness::GuardValid,
        TaylorWitness::GuardDuplicate,
        TaylorWitness::GuardInvalid,
        TaylorWitness::GuardOrder,
        TaylorWitness::GuardLimit,
        TaylorWitness::GuardUnbalanced,
        TaylorWitness::GuardKernelError,
    ] {
        let expected = match witness {
            TaylorWitness::Valid | TaylorWitness::GuardValid => Ok(()),
            TaylorWitness::Incomplete => Err(Error::Domain(
                "incomplete static residual or Jacobian".into(),
            )),
            TaylorWitness::Unbalanced | TaylorWitness::Gauge | TaylorWitness::GuardUnbalanced => {
                Err(Error::Conservation)
            }
            TaylorWitness::GuardKernelError => Err(Error::Domain("witness kernel failure".into())),
            TaylorWitness::Storage => Err(Error::Domain("nonzero declared-zero storage".into())),
            TaylorWitness::GuardDuplicate => Err(Error::Schema("duplicate physical guard site")),
            TaylorWitness::GuardInvalid | TaylorWitness::GuardOrder => {
                Err(Error::Domain("inconsistent physical guard germ".into()))
            }
            TaylorWitness::GuardLimit => Err(Error::Shape("physical guard site limit")),
        };
        let mut d = descriptor();
        d.charge = Capability::Zero;
        d.taylor = TaylorCapability::Computed { max_order: 1 };
        let a = Artifact::new(d, witness)?;
        let p = a.prepare(&[2.], 300.)?;
        assert_eq!(a.evaluate_taylor(&p, input, &mut buffer.point()), expected);
        if expected.is_err() {
            assert!(buffer.point().guards.records().is_empty());
        }
    }
    Ok(())
}

#[test]
fn executed_guard_trace_is_one_sided_and_reusable_across_tiles() -> Result<()> {
    use model_kernel_api::taylor::{GuardPredicate, TaylorBuffer, TaylorCapability, TaylorInput};
    let mut descriptor = descriptor();
    descriptor.taylor = TaylorCapability::Computed { max_order: 1 };
    descriptor.charge = Capability::Zero;
    let a = Artifact::new(descriptor.clone(), TaylorWitness::GuardValid)?;
    let p = a.prepare(&[2.], 300.)?;
    let tile = PreparedTile::new(&a, &[(&[2.], 300.), (&[3.], 300.)])?;
    let mut buffer = TaylorBuffer::new(model_kernel_api::layout::OutputShape::dense(3)?, 1)?;
    for slope in [-1., 0., 1.] {
        let input = TaylorInput {
            order: 1,
            coefficients: &[2., 2., 300., slope, 0., 0.],
        };
        a.evaluate_taylor(&p, input, &mut buffer.point())?;
        let verify = |out: &mut TaylorBuffer| {
            let point = out.point();
            let guards = point.guards.records();
            assert_eq!(guards.len(), 1);
            let guard = &guards[0];
            assert_eq!(guard.site, 7);
            assert_eq!(guard.predicate, GuardPredicate::Less);
            assert_eq!(guard.selected, slope < 0.);
            assert_eq!(guard.surface.coefficient(0).to_bits(), 0_f64.to_bits());
            assert_eq!(guard.surface.coefficient(1).to_bits(), slope.to_bits());
        };
        verify(&mut buffer);
        tile.evaluate_lane_taylor(1, input, &mut buffer.point())?;
        verify(&mut buffer);
        assert!(
            tile.evaluate_lane_taylor(2, input, &mut buffer.point())
                .is_err()
        );
        assert!(buffer.point().guards.records().is_empty());
    }
    let empty = Artifact::new(descriptor, TaylorWitness::Valid)?;
    let p = empty.prepare(&[2.], 300.)?;
    empty.evaluate_taylor(
        &p,
        TaylorInput {
            order: 1,
            coefficients: &[2., 2., 300., 0., 0., 0.],
        },
        &mut buffer.point(),
    )?;
    assert!(buffer.point().guards.records().is_empty());
    Ok(())
}

/// Mixed electrical, thermal and internal coordinates with independent
/// static/storage structure. Derivatives omitted from either list are
/// physical zeros, not missing outputs.
#[derive(Debug)]
struct PackedWitness;

impl Kernel for PackedWitness {
    type Prepared = ();

    fn prepare(&self, _: &[f64], _: f64) -> Result<()> {
        Ok(())
    }

    fn evaluate(&self, _: &(), x: &[f64], out: &mut Point<'_>) -> Result<()> {
        let v = x[0] - x[2];
        let scale = x[1];
        out.current
            .copy_from_slice(&[v * scale, x[1] + v, -v * scale, x[3] - v]);
        out.conductance.copy_from_slice(&[
            scale, v, -scale, 1., 1., -1., -scale, -v, scale, -1., 1., 1.,
        ]);
        out.charge.copy_from_slice(&[v, 0., -v, x[3]]);
        out.capacitance.copy_from_slice(&[1., -1., -1., 1., 1.]);
        Ok(())
    }
}

fn packed_descriptor() -> Descriptor {
    use model_kernel_api::layout::{JacobianStructure, MatrixStructure};
    let mut d = descriptor();
    d.equations = [
        ("positive", EquationKind::Electrical),
        ("temperature", EquationKind::Thermal),
        ("negative", EquationKind::Electrical),
        ("internal", EquationKind::Internal),
    ]
    .into_iter()
    .map(|(name, kind)| Equation {
        name: name.into(),
        kind,
        binding: Binding::Terminal,
    })
    .collect();
    d.jacobians = JacobianStructure {
        conductance: MatrixStructure::Packed(vec![
            [0, 0],
            [0, 1],
            [0, 2],
            [1, 0],
            [1, 1],
            [1, 2],
            [2, 0],
            [2, 1],
            [2, 2],
            [3, 0],
            [3, 2],
            [3, 3],
        ]),
        capacitance: MatrixStructure::Packed(vec![[0, 0], [0, 2], [2, 0], [2, 2], [3, 3]]),
    };
    d
}

#[test]
fn packed_mixed_domain_conservation_and_tile_storage() -> Result<()> {
    let a = Artifact::new(packed_descriptor(), PackedWitness)?;
    let p = a.prepare(&[2.], 300.)?;
    let x = [2., 300., 1., 0.5];
    let layout = a.layout();
    assert_eq!(layout.shape().width(), 4);
    assert_eq!(layout.conductance().len(), 12);
    assert_eq!(layout.capacitance().len(), 5);
    assert_eq!(layout.conductance().slot(3, 3), Some(11));
    assert_eq!(layout.conductance().slot(0, 3), None);
    assert_eq!(layout.capacitance().slot(1, 1), None);
    for (slot, [row, col]) in layout.conductance().entries().enumerate() {
        assert_eq!(layout.conductance().slot(row, col), Some(slot));
    }
    let mut buffer = PointBuffer::new(layout.shape())?;
    a.evaluate(&p, &x, &mut buffer.point())?;
    let tile = PreparedTile::new(&a, &[(&[2.], 300.), (&[2.], 300.)])?;
    let mut batch = BatchOutput::new(layout.shape(), 2)?;
    tile.evaluate(&x.repeat(2), &mut batch)?;
    for lane in 0..2 {
        let scalar = buffer.point();
        let other = batch.point(lane)?;
        assert_eq!(scalar.current, other.current);
        assert_eq!(scalar.charge, other.charge);
        assert_eq!(scalar.conductance, other.conductance);
        assert_eq!(scalar.capacitance, other.capacitance);
    }
    let point = buffer.point();
    point.conductance[1] = f64::NAN;
    assert!(matches!(point.validate(layout), Err(Error::Domain(_))));
    point.conductance[1] = 2.;
    // A cross-domain derivative participates in electrical KCL by column.
    assert_eq!(point.validate(layout), Err(Error::Conservation));
    point.conductance[1] = 1.;
    point.conductance[9] = 0.;
    // An internal equation must still be electrical-reference invariant.
    assert_eq!(point.validate(layout), Err(Error::Conservation));
    point.conductance[9] = -1.;
    point.validate(layout)?;
    point.current.copy_from_slice(&[f64::MAX, 0., f64::MAX, 0.]);
    assert_eq!(point.validate(layout), Err(Error::Conservation));
    point
        .current
        .copy_from_slice(&[f64::from_bits(1), 0., f64::from_bits(1), 0.]);
    assert_eq!(point.validate(layout), Err(Error::Conservation));
    point
        .current
        .copy_from_slice(&[f64::MAX, 0., -f64::MAX, 0.]);
    point.validate(layout)?;
    assert!(
        a.evaluate(
            &p,
            &x,
            &mut PointBuffer::new(model_kernel_api::layout::OutputShape::dense(4)?)?.point()
        )
        .is_err()
    );
    Ok(())
}

#[test]
fn packed_layout_rejects_unsorted_duplicate_and_out_of_bounds_coordinates() {
    use model_kernel_api::layout::MatrixStructure;
    for invalid in [
        vec![[0, 1], [0, 0]],
        vec![[0, 0], [0, 0]],
        vec![[4, 0]],
        vec![[0, 4]],
    ] {
        let mut d = packed_descriptor();
        d.jacobians.conductance = MatrixStructure::Packed(invalid);
        assert!(matches!(
            Artifact::new(d, PackedWitness),
            Err(Error::Schema(_))
        ));
    }
}

#[test]
fn jacobian_union_preserves_independent_slots_for_every_storage_pair() -> Result<()> {
    use model_kernel_api::layout::{JacobianEntry, JacobianStructure, MatrixStructure};
    let patterns = [
        MatrixStructure::Dense,
        MatrixStructure::Packed(vec![[0, 0], [0, 2], [1, 3], [3, 0]]),
        MatrixStructure::Packed(vec![[0, 2], [1, 1], [3, 3]]),
        MatrixStructure::Packed(Vec::new()),
    ];
    for g in &patterns {
        for c in &patterns {
            let mut d = packed_descriptor();
            d.jacobians = JacobianStructure {
                conductance: g.clone(),
                capacitance: c.clone(),
            };
            let artifact = Artifact::new(d, PackedWitness)?;
            let layout = artifact.layout();
            let expected = (0..4)
                .flat_map(|row| (0..4).map(move |col| [row, col]))
                .filter_map(|position @ [row, col]| {
                    let conductance = layout.conductance().slot(row, col);
                    let capacitance = layout.capacitance().slot(row, col);
                    (conductance.is_some() || capacitance.is_some()).then_some(JacobianEntry {
                        position,
                        conductance,
                        capacitance,
                    })
                })
                .collect::<Vec<_>>();
            assert_eq!(layout.entries().collect::<Vec<_>>(), expected);
        }
    }
    Ok(())
}
