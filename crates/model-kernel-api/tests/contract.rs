//! Independent contract and ownership tests.

use model_kernel_api::TemperatureContext as Temp;
use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Error, Kernel,
    ObservedKernel, Parameter, Point, PointBuffer, Result,
    batch::{BatchOutput, PreparedTile},
    noise::{Injection, Sink, Source},
    residual::{AbsoluteTolerance, Incidence, Layout},
};

#[derive(Debug)]
struct Linear;

impl Kernel for Linear {
    type Prepared = f64;

    fn prepare(&self, values: &[f64], _: model_kernel_api::TemperatureContext) -> Result<f64> {
        values.first().copied().ok_or(Error::Shape("parameter"))
    }

    fn evaluate(&self, conductance: &f64, x: &[f64], out: &mut Point<'_>) -> Result<()> {
        let v = x[0] - x[1];
        let current = conductance * v;
        out.current.copy_from_slice(&[current, -current, x[2]]);
        out.residual.values.copy_from_slice(&[current, x[2], 0.]);
        out.residual.tolerances.copy_from_slice(&[
            AbsoluteTolerance::KCL,
            AbsoluteTolerance::KCL,
            AbsoluteTolerance::Physical { floor: 0. },
        ]);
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
    let model = Artifact::new(descriptor()?, Linear)?;
    let foreign = Artifact::new(descriptor()?, Linear)?;
    let candidate = model.prepare(&[2.], Temp::uniform(300.))?;
    let mut buffer = PointBuffer::new(&descriptor()?)?;
    let x = [2., 1., 10.];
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
        model.evaluate_observed(&candidate, &[f64::NAN, 1., 10.], &mut buffer.point()),
        Err(Error::Domain(_))
    ));
    let mut short = PointBuffer::new(model.descriptor())?;
    let mut short = short.point();
    short.residual.values = &mut [];
    assert!(matches!(
        model.evaluate_observed(&candidate, &x, &mut short),
        Err(Error::Shape(_))
    ));
    // A finite input can still cause overflow: observations must not escape
    // output validation even when the kernel returned success.
    assert!(matches!(
        model.evaluate_observed(&candidate, &[f64::MAX, 0., 10.], &mut buffer.point()),
        Err(Error::Domain(_))
    ));
    assert_eq!(
        model.evaluate_observed(&candidate, &x, &mut buffer.point())?,
        2.
    );
    Ok(())
}

fn descriptor() -> Result<Descriptor> {
    let equations: Vec<_> = [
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
    .collect();
    let residual = Layout::dense(
        &equations,
        vec![
            Incidence::branch(0, 1),
            Incidence::Owned { row: 2 },
            Incidence::Owned { row: 2 },
        ],
        true,
    )?;
    Ok(Descriptor {
        family: "linear".into(),
        fingerprint: [1; 16],
        abi: ABI_VERSION,
        taylor: model_kernel_api::taylor::TaylorCapability::Unavailable,
        equations,
        residual,
        parameters: vec![Parameter {
            name: "conductance".into(),
            default: 2.,
            changes_topology: false,
        }],
        charge: Capability::Computed,
        noise: Capability::Computed,
        trial: model_kernel_api::trial::TrialCapabilities::ENGINE,
    })
}

#[test]
fn independent_candidates_and_contiguous_tile() -> Result<()> {
    let model = Artifact::new(descriptor()?, Linear)?;
    let first = model.prepare(&[2.], Temp::uniform(300.))?;
    let second = model.prepare(&[3.], Temp::uniform(310.))?;
    let foreign = Artifact::new(descriptor()?, Linear)?;
    let mut buffer = PointBuffer::new(&descriptor()?)?;
    let coords = [2., 1., 10.];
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
    let tile = PreparedTile::new(
        &model,
        &[(&[2.], Temp::uniform(300.)), (&[3.], Temp::uniform(310.))],
    )?;
    let mut out = BatchOutput::new(model.descriptor(), 2)?;
    tile.evaluate(&[2., 1., 10., 2., 1., 10.], &mut out)?;
    assert_eq!(out.point(0)?.current, first_current);
    assert_eq!(out.point(1)?.current[0].to_bits(), 3_f64.to_bits());
    assert!(tile.evaluate(&[0.; 5], &mut out).is_err());
    out.current.pop();
    assert!(tile.evaluate(&[0.; 6], &mut out).is_err());
    Ok(())
}

#[test]
fn conservation_rejects_overflow_and_missing_columns() -> Result<()> {
    let mut buffer = PointBuffer::new(&descriptor()?)?;
    let d = descriptor()?;
    let mut point = buffer.point();
    point.reset(Capability::Computed);
    assert!(point.validate(&d).is_err());
    point.current.copy_from_slice(&[f64::MAX, f64::MAX, 0.]);
    point.conductance.fill(0.);
    point.charge.fill(0.);
    point.capacitance.fill(0.);
    assert_eq!(point.validate(&d), Err(Error::Conservation));
    point.current.copy_from_slice(&[f64::MAX, -f64::MAX, 1.]);
    point
        .residual
        .values
        .copy_from_slice(&[f64::MAX, 301., -300.]);
    point.residual.tolerances.copy_from_slice(&[
        AbsoluteTolerance::KCL,
        AbsoluteTolerance::KCL,
        AbsoluteTolerance::Physical { floor: 0. },
    ]);
    point.validate(&d)?;
    point.conductance[6] = 1.;
    assert_eq!(point.validate(&d), Err(Error::Conservation));
    point.conductance[6] = 0.;
    point.residual.values[0] = f64::NAN;
    assert!(matches!(point.validate(&d), Err(Error::Domain(_))));
    point.residual.values[0] = f64::MAX;
    point.residual.tolerances[2] = AbsoluteTolerance::KCL;
    assert!(matches!(point.validate(&d), Err(Error::Domain(_))));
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
    let mut d = descriptor()?;
    d.parameters[0].changes_topology = true;
    let model = Artifact::new(d.clone(), Linear)?;
    assert!(model.prepare(&[3.], Temp::uniform(300.)).is_err());
    assert!(model.prepare(&[2.], Temp::uniform(0.)).is_err());
    let prepared = model.prepare(&[2.], Temp::uniform(300.))?;
    let mut collector = Collector::default();
    model.evaluate_noise(&prepared, &[1., 0., 0.], 1e3, &mut collector)?;
    assert_eq!(collector.0, 1);
    assert!(
        model
            .evaluate_noise(&prepared, &[1., 0., 0.], 0., &mut collector)
            .is_err()
    );
    d.equations[1].name = d.equations[0].name.clone();
    assert!(Artifact::new(d, Linear).is_err());
    Ok(())
}

#[test]
fn explicit_trial_capabilities_and_validation() -> Result<()> {
    use model_kernel_api::trial::{TrialInput, TrialOutcome, TrialPhase, TrialPolicy};

    let model = Artifact::new(descriptor()?, Linear)?;
    let prepared = model.prepare(&[2.], Temp::uniform(300.))?;
    let proposed = [2., 1., 10.];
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
    let foreign = Artifact::new(descriptor()?, Linear)?;
    assert_eq!(
        foreign.linearize_trial(&prepared, input, &mut output),
        Err(Error::ForeignArtifact)
    );
    for phase in [
        TrialPhase::Newton {
            previous: &[0., 0.],
        },
        TrialPhase::Predictor {
            accepted: &[0., 0., -300.],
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
                    proposed: &[0., 0., -301.],
                    phase: TrialPhase::Exact
                },
                &mut output
            )
            .is_err()
    );
    let mut d = descriptor()?;
    d.trial.initialization = TrialPolicy::Kernel;
    let declared = Artifact::new(d, Linear)?;
    let candidate = declared.prepare(&[2.], Temp::uniform(300.))?;
    assert_eq!(
        declared.linearize_trial(&candidate, input, &mut output),
        Err(Error::Unsupported("trial initialization"))
    );

    Ok(())
}

#[test]
fn exact_trial_convergence_policy() -> Result<()> {
    use model_kernel_api::trial::{Convergence, ConvergenceInput, TrialOutcome, TrialSample};
    let model = Artifact::new(descriptor()?, Linear)?;
    let prepared = model.prepare(&[2.], Temp::uniform(300.))?;
    let proposed = [2., 1., 10.];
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
    let mut invalid = descriptor()?;
    invalid.taylor = TaylorCapability::Computed {
        max_order: MAX_ORDER + 1,
    };
    assert!(Artifact::new(invalid, Linear).is_err());
    let mut invalid = descriptor()?;
    invalid.taylor = TaylorCapability::Computed { max_order: 2 };
    invalid.charge = Capability::Unavailable;
    assert!(Artifact::new(invalid, Linear).is_err());
    assert!(TaylorBuffer::new(&descriptor()?, MAX_ORDER + 1).is_err());
    let mut invalid_width = descriptor()?;
    invalid_width.equations.clear();
    assert!(TaylorBuffer::new(&invalid_width, 0).is_err());
    assert!(
        TaylorInput {
            order: 1,
            coefficients: &[]
        }
        .coordinate(usize::MAX, 0)
        .is_err()
    );
    let model = Artifact::new(descriptor()?, Linear)?;
    let prepared = model.prepare(&[2.], Temp::uniform(300.))?;
    let input = TaylorInput {
        order: 1,
        coefficients: &[2., 1., 0., 0.1, 0., -2.],
    };
    let mut out = TaylorBuffer::new(model.descriptor(), 1)?;
    assert!(matches!(
        model.evaluate_taylor(&prepared, input, &mut out.point()),
        Err(Error::Unsupported(_))
    ));
    let mut available = descriptor()?;
    available.taylor = TaylorCapability::Computed { max_order: 1 };
    let model = Artifact::new(available, Linear)?;
    let other = model.prepare(&[2.], Temp::uniform(300.))?;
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
                    coefficients: &[0., 0., -300., 0., 0., 0.],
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
                    coefficients: &[1., 2., 0., f64::NAN, 0., 0.],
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
                    coefficients: &[1., 2., 0.],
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
    fn prepare(
        &self,
        values: &[f64],
        temperature: model_kernel_api::TemperatureContext,
    ) -> Result<f64> {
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
        coefficients: &[2., 1., 0., 0.1, 0., 0.],
    };
    let mut buffer = TaylorBuffer::new(&descriptor()?, 1)?;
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
        let mut d = descriptor()?;
        d.charge = Capability::Zero;
        d.taylor = TaylorCapability::Computed { max_order: 1 };
        let a = Artifact::new(d, witness)?;
        let p = a.prepare(&[2.], Temp::uniform(300.))?;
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
    let mut descriptor = descriptor()?;
    descriptor.taylor = TaylorCapability::Computed { max_order: 1 };
    descriptor.charge = Capability::Zero;
    let a = Artifact::new(descriptor.clone(), TaylorWitness::GuardValid)?;
    let p = a.prepare(&[2.], Temp::uniform(300.))?;
    let tile = PreparedTile::new(
        &a,
        &[(&[2.], Temp::uniform(300.)), (&[3.], Temp::uniform(300.))],
    )?;
    let mut buffer = TaylorBuffer::new(a.descriptor(), 1)?;
    for slope in [-1., 0., 1.] {
        let input = TaylorInput {
            order: 1,
            coefficients: &[2., 2., 0., slope, 0., 0.],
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
    let p = empty.prepare(&[2.], Temp::uniform(300.))?;
    empty.evaluate_taylor(
        &p,
        TaylorInput {
            order: 1,
            coefficients: &[2., 2., 0., 0., 0., 0.],
        },
        &mut buffer.point(),
    )?;
    assert!(buffer.point().guards.records().is_empty());
    Ok(())
}

#[derive(Clone, Copy, Debug)]
enum AcProbe {
    Correct,
    Unavailable,
    Zero,
    Incomplete,
    Nonconserving,
    Nongauge,
}

impl Kernel for AcProbe {
    type Prepared = f64;

    fn prepare(
        &self,
        values: &[f64],
        ambient: model_kernel_api::TemperatureContext,
    ) -> Result<f64> {
        Linear.prepare(values, ambient)
    }

    fn evaluate(&self, prepared: &f64, x: &[f64], out: &mut Point<'_>) -> Result<()> {
        Linear.evaluate(prepared, x, out)
    }
}

impl model_kernel_api::ac::AcKernel for AcProbe {
    fn ac_capability(&self) -> Capability {
        match self {
            Self::Unavailable => Capability::Unavailable,
            Self::Zero => Capability::Zero,
            _ => Capability::Computed,
        }
    }

    fn evaluate_ac(
        &self,
        g: &f64,
        _: &[f64],
        omega: f64,
        out: &mut model_kernel_api::ac::AcPoint<'_>,
    ) -> Result<()> {
        // A frequency response unlike G+jωC, including a thermal row.
        if matches!(self, Self::Unavailable | Self::Zero) {
            return Err(Error::Unsupported("must not execute"));
        }
        if matches!(self, Self::Incomplete) {
            return Ok(());
        }
        let h = g / omega.mul_add(omega, 1.);
        out.real
            .copy_from_slice(&[h, -h, 0., -h, h, 0., 0., 0., 1.]);
        out.imaginary.copy_from_slice(&[
            -h * omega,
            h * omega,
            0.,
            h * omega,
            -h * omega,
            0.,
            0.,
            0.,
            omega,
        ]);
        if matches!(self, Self::Nonconserving) {
            out.imaginary[0] += 1.;
        }
        if matches!(self, Self::Nongauge) {
            out.real[6] += 1.;
        }
        Ok(())
    }
}

#[test]
fn frequency_domain_contract_preserves_identity_capability_and_lane_ownership() -> Result<()> {
    use model_kernel_api::ac::AcPoint;
    let artifact = Artifact::new(descriptor()?, AcProbe::Correct)?;
    let foreign = Artifact::new(descriptor()?, AcProbe::Correct)?;
    let candidate = artifact.prepare(&[2.], Temp::uniform(300.))?;
    let x = [2., 1., 10.];
    let mut real = [0.; 9];
    let mut imaginary = [0.; 9];
    let mut out = AcPoint {
        real: &mut real,
        imaginary: &mut imaginary,
    };
    assert_eq!(
        foreign.evaluate_ac(&candidate, &x, 2., &mut out),
        Err(Error::ForeignArtifact)
    );
    assert!(matches!(
        artifact.evaluate_ac(&candidate, &x[..2], 2., &mut out),
        Err(Error::Shape(_))
    ));
    assert!(matches!(
        artifact.evaluate_ac(&candidate, &x, f64::INFINITY, &mut out),
        Err(Error::Domain(_))
    ));
    assert!(matches!(
        artifact.evaluate_ac(&candidate, &x, -1., &mut out),
        Err(Error::Domain(_))
    ));
    assert!(matches!(
        artifact.evaluate_ac(&candidate, &[f64::NAN, 1., 10.], 2., &mut out),
        Err(Error::Domain(_))
    ));
    assert!(matches!(
        artifact.evaluate_ac(
            &candidate,
            &x,
            2.,
            &mut AcPoint {
                real: &mut [0.; 8],
                imaginary: &mut [0.; 9]
            }
        ),
        Err(Error::Shape(_))
    ));
    artifact.evaluate_ac(&candidate, &x, 2., &mut out)?;
    let expected_real = real;
    let expected_imaginary = imaginary;
    let tile = PreparedTile::from_prepared(&artifact, vec![candidate])?;
    let mut out = AcPoint {
        real: &mut real,
        imaginary: &mut imaginary,
    };
    assert!(matches!(
        tile.evaluate_lane_ac(1, &x, 2., &mut out),
        Err(Error::Shape(_))
    ));
    tile.evaluate_lane_ac(0, &x, 2., &mut out)?;
    assert_eq!(real, expected_real);
    assert_eq!(imaginary, expected_imaginary);
    for (probe, expected) in [
        (
            AcProbe::Unavailable,
            Err(Error::Unsupported("frequency-domain admittance")),
        ),
        (AcProbe::Zero, Ok(())),
        (
            AcProbe::Incomplete,
            Err(Error::Domain("incomplete AC admittance".into())),
        ),
        (AcProbe::Nonconserving, Err(Error::Conservation)),
        (AcProbe::Nongauge, Err(Error::Conservation)),
    ] {
        let model = Artifact::new(descriptor()?, probe)?;
        let prepared = model.prepare(&[2.], Temp::uniform(300.))?;
        real.fill(42.);
        imaginary.fill(42.);
        assert_eq!(
            model.evaluate_ac(
                &prepared,
                &x,
                2.,
                &mut AcPoint {
                    real: &mut real,
                    imaginary: &mut imaginary
                }
            ),
            expected
        );
        if matches!(probe, AcProbe::Zero) {
            assert_eq!(real, [0.; 9]);
            assert_eq!(imaginary, [0.; 9]);
        }
    }
    Ok(())
}

#[derive(Clone, Copy, Debug)]
enum MalformedPoint {
    ScalarShape,
    BatchShape,
    ZeroStorage,
    MissingZeroStorage,
    TaylorShape,
    AcShape,
}

impl Kernel for MalformedPoint {
    type Prepared = f64;

    fn prepare(&self, values: &[f64], temperature: Temp) -> Result<f64> {
        Linear.prepare(values, temperature)
    }

    fn evaluate(&self, data: &f64, x: &[f64], out: &mut Point<'_>) -> Result<()> {
        Linear.evaluate(data, x, out)?;
        match self {
            Self::ScalarShape => out.conductance = &mut [],
            Self::ZeroStorage => out.capacitance[0] = f64::MIN_POSITIVE,
            Self::MissingZeroStorage => out.capacitance[0] = f64::NAN,
            _ => {}
        }
        Ok(())
    }

    fn evaluate_batch(&self, data: &[f64], x: &[f64], out: &mut BatchOutput) -> Result<()> {
        model_kernel_api::batch::evaluate_scalar_tile(self, data, x, out)?;
        if matches!(self, Self::BatchShape) {
            out.capacitance.pop();
        }
        Ok(())
    }

    fn evaluate_taylor(
        &self,
        _: &f64,
        _: model_kernel_api::taylor::TaylorInput<'_>,
        out: &mut model_kernel_api::taylor::TaylorPoint<'_>,
    ) -> Result<()> {
        out.conductance = &mut [];
        Ok(())
    }
}

impl model_kernel_api::ac::AcKernel for MalformedPoint {
    fn ac_capability(&self) -> Capability {
        Capability::Computed
    }

    fn evaluate_ac(
        &self,
        _: &f64,
        _: &[f64],
        _: f64,
        out: &mut model_kernel_api::ac::AcPoint<'_>,
    ) -> Result<()> {
        out.real = &mut [];
        Ok(())
    }
}

#[test]
fn bound_validation_rejects_mutated_shapes_and_incomplete_zero_storage() -> Result<()> {
    use model_kernel_api::{
        ac::AcPoint,
        taylor::{TaylorBuffer, TaylorCapability, TaylorInput},
    };
    let coordinates = [2., 1., 10.];
    for witness in [
        MalformedPoint::ScalarShape,
        MalformedPoint::ZeroStorage,
        MalformedPoint::MissingZeroStorage,
    ] {
        let mut metadata = descriptor()?;
        if !matches!(witness, MalformedPoint::ScalarShape) {
            metadata.charge = Capability::Zero;
        }
        let artifact = Artifact::new(metadata, witness)?;
        let prepared = artifact.prepare(&[2.], Temp::uniform(300.))?;
        let mut out = PointBuffer::new(artifact.descriptor())?;
        let error = match witness {
            MalformedPoint::ScalarShape => Error::Shape("point dimensions"),
            MalformedPoint::ZeroStorage => Error::Domain("nonzero declared-zero storage".into()),
            _ => Error::Domain("incomplete storage or Jacobian".into()),
        };
        assert_eq!(
            artifact.evaluate(&prepared, &coordinates, &mut out.point()),
            Err(error)
        );
    }
    let artifact = Artifact::new(descriptor()?, MalformedPoint::BatchShape)?;
    let tile = PreparedTile::new(&artifact, &[(&[2.], Temp::uniform(300.))])?;
    let mut out = BatchOutput::new(artifact.descriptor(), 1)?;
    assert_eq!(
        tile.evaluate(&coordinates, &mut out),
        Err(Error::Shape("batch buffer dimensions"))
    );
    assert!(matches!(out.point(0), Err(Error::Shape(_))));

    let mut metadata = descriptor()?;
    metadata.taylor = TaylorCapability::Computed { max_order: 1 };
    let artifact = Artifact::new(metadata, MalformedPoint::TaylorShape)?;
    let prepared = artifact.prepare(&[2.], Temp::uniform(300.))?;
    let mut buffer = TaylorBuffer::new(artifact.descriptor(), 1)?;
    assert_eq!(
        artifact.evaluate_taylor(
            &prepared,
            TaylorInput {
                order: 1,
                coefficients: &[2., 1., 10., 0., 0., 0.]
            },
            &mut buffer.point()
        ),
        Err(Error::Shape("Taylor output dimensions"))
    );
    assert!(buffer.point().guards.records().is_empty());

    let artifact = Artifact::new(descriptor()?, MalformedPoint::AcShape)?;
    let prepared = artifact.prepare(&[2.], Temp::uniform(300.))?;
    let mut real = [0.; 9];
    let mut imaginary = [0.; 9];
    assert_eq!(
        artifact.evaluate_ac(
            &prepared,
            &coordinates,
            1.,
            &mut AcPoint {
                real: &mut real,
                imaginary: &mut imaginary
            }
        ),
        Err(Error::Shape("AC point dimensions"))
    );

    let mut metadata = descriptor()?;
    let artifact = Artifact::new(metadata.clone(), Linear)?;
    let prepared = artifact.prepare(&[2.], Temp::uniform(300.))?;
    let mut buffer = PointBuffer::new(&metadata)?;
    artifact.evaluate(&prepared, &coordinates, &mut buffer.point())?;
    metadata.equations[2].kind = EquationKind::Electrical;
    assert_eq!(
        buffer.point().validate(&metadata),
        Err(Error::Schema("physical residual layout domain"))
    );
    Ok(())
}

#[derive(Clone, Copy, Debug)]
enum SparseWitness {
    Valid,
    Incomplete,
    Nonconserving,
    Nongauge,
}

impl Kernel for SparseWitness {
    type Prepared = f64;

    fn prepare(&self, values: &[f64], temperature: Temp) -> Result<f64> {
        Linear.prepare(values, temperature)
    }

    fn evaluate(&self, g: &f64, x: &[f64], out: &mut Point<'_>) -> Result<()> {
        let v = x[0] - x[1];
        let current = g * v;
        out.current.copy_from_slice(&[current, -current, x[2]]);
        out.charge.copy_from_slice(&[v, -v, 0.]);
        out.residual.values.copy_from_slice(&[current, x[2], 0.]);
        out.residual.tolerances.copy_from_slice(&[
            AbsoluteTolerance::KCL,
            AbsoluteTolerance::KCL,
            AbsoluteTolerance::Physical { floor: 0. },
        ]);
        out.conductance.copy_from_slice(&[*g, -*g, -*g, *g, 0., 1.]);
        out.capacitance.copy_from_slice(&[1., -1., -1., 1.]);
        self.corrupt(out.conductance);
        Ok(())
    }

    fn evaluate_taylor(
        &self,
        g: &f64,
        input: model_kernel_api::taylor::TaylorInput<'_>,
        out: &mut model_kernel_api::taylor::TaylorPoint<'_>,
    ) -> Result<()> {
        for (degree, x) in input.coefficients.as_chunks::<3>().0.iter().enumerate() {
            let v = x[0] - x[1];
            let current = g * v;
            out.current[3 * degree..3 * degree + 3].copy_from_slice(&[current, -current, x[2]]);
            out.charge[3 * degree..3 * degree + 3].copy_from_slice(&[v, -v, 0.]);
        }
        out.conductance.fill(0.);
        out.capacitance.fill(0.);
        out.conductance[..6].copy_from_slice(&[*g, -*g, -*g, *g, 0., 1.]);
        out.capacitance[..4].copy_from_slice(&[1., -1., -1., 1.]);
        self.corrupt(&mut out.conductance[6..12]);
        Ok(())
    }
}

impl SparseWitness {
    fn corrupt(self, slots: &mut [f64]) {
        match self {
            Self::Valid => {}
            Self::Incomplete => slots[5] = f64::NAN,
            Self::Nonconserving => slots[0] += 1.,
            Self::Nongauge => slots[4] += 1.,
        }
    }
}

impl model_kernel_api::ac::AcKernel for SparseWitness {
    fn ac_capability(&self) -> Capability {
        Capability::Computed
    }

    fn evaluate_ac(
        &self,
        g: &f64,
        _: &[f64],
        omega: f64,
        out: &mut model_kernel_api::ac::AcPoint<'_>,
    ) -> Result<()> {
        out.real.copy_from_slice(&[*g, -*g, -*g, *g, 0., 1.]);
        out.imaginary
            .copy_from_slice(&[omega, -omega, -omega, omega, 0., 0.]);
        self.corrupt(out.real);
        Ok(())
    }
}

#[test]
fn sparse_storage_and_validation_across_evaluation_modes() -> Result<()> {
    use model_kernel_api::{
        ac::AcPoint,
        derivative::{Pattern, Patterns},
        taylor::{TaylorBuffer, TaylorCapability, TaylorInput},
    };
    let mut metadata = descriptor()?;
    let branch = [(0, 0), (0, 1), (1, 0), (1, 1)];
    let conductance = Pattern::sparse(3, branch.into_iter().chain([(2, 0), (2, 2)]))?;
    metadata.residual = Layout::new(
        &metadata.equations,
        metadata.residual.terms().to_vec(),
        Patterns {
            admittance: Some(conductance.clone()),
            conductance,
            capacitance: Pattern::sparse(3, branch)?,
        },
    )?;
    metadata.taylor = TaylorCapability::Computed { max_order: 1 };
    let coords = [2., 1., 10.];
    for witness in [
        SparseWitness::Valid,
        SparseWitness::Incomplete,
        SparseWitness::Nonconserving,
        SparseWitness::Nongauge,
    ] {
        let artifact = Artifact::new(metadata.clone(), witness)?;
        let candidate = artifact.prepare(&[2.], Temp::uniform(300.))?;
        let mut scalar = PointBuffer::new(&metadata)?;
        let expected = |result: Result<()>| match witness {
            SparseWitness::Valid => assert!(result.is_ok(), "{result:?}"),
            SparseWitness::Incomplete => {
                assert!(matches!(result, Err(Error::Domain(_))), "{result:?}");
            }
            SparseWitness::Nonconserving | SparseWitness::Nongauge => {
                assert_eq!(result, Err(Error::Conservation));
            }
        };
        expected(artifact.evaluate(&candidate, &coords, &mut scalar.point()));
        assert_eq!(scalar.point().conductance.len(), 6);
        assert_eq!(scalar.point().capacitance.len(), 4);
        let tile = PreparedTile::from_prepared(&artifact, vec![candidate])?;
        let mut batch = BatchOutput::new(&metadata, 1)?;
        expected(tile.evaluate(&coords, &mut batch));
        let mut taylor = TaylorBuffer::new(&metadata, 1)?;
        expected(tile.evaluate_lane_taylor(
            0,
            TaylorInput {
                order: 1,
                coefficients: &[2., 1., 10., 0.1, 0., 0.],
            },
            &mut taylor.point(),
        ));
        assert_eq!(taylor.point().conductance.len(), 12);
        assert_eq!(taylor.point().capacitance.len(), 8);
        let mut real = [0.; 6];
        let mut imaginary = [0.; 6];
        expected(tile.evaluate_lane_ac(
            0,
            &coords,
            2.,
            &mut AcPoint {
                real: &mut real,
                imaginary: &mut imaginary,
            },
        ));
        if matches!(witness, SparseWitness::Valid) {
            assert_eq!(scalar.point().conductance, real);
            assert_eq!(batch.point(0)?.conductance, real);
            assert_eq!(taylor.point().conductance[..6], real);
        }
    }
    Ok(())
}
