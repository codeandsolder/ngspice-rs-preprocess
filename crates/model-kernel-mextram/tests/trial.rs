use model_kernel_api::{
    PointBuffer, Result,
    trial::{TrialInput, TrialOutcome, TrialPhase},
};
use model_kernel_mextram::{Layout, Model, Node, Occurrence, Polarity, ThermalMode, artifact};

#[test]
fn polarity_and_thermal_trial_limits_preserve_the_physical_point() -> Result<()> {
    for polarity in [Polarity::Npn, Polarity::Pnp] {
        let model = Model {
            polarity,
            ..Model::default()
        };
        let occurrence = Occurrence {
            substrate: true,
            thermal: ThermalMode::Internal,
            ..Occurrence::default()
        };
        let layout = Layout::new(&model, true, occurrence.thermal)?;
        let artifact = artifact(&model, occurrence, [6; 16])?;
        let instance = artifact.prepare(
            &[1., occurrence.gmin],
            model_kernel_api::TemperatureContext::uniform(300.),
        )?;
        let width = layout.count();
        let thermal = layout
            .node(Node::Thermal)
            .ok_or(model_kernel_api::Error::Shape("thermal row"))?;
        let base = layout
            .node(Node::B2)
            .ok_or(model_kernel_api::Error::Shape("base row"))?;
        let sign = if polarity == Polarity::Npn { 1. } else { -1. };
        let mut previous = vec![0.; width];
        previous[thermal] = 0.;
        let mut proposed = previous.clone();
        proposed[base] = sign * 100.;
        proposed[thermal] = -400.;
        let mut actual = vec![0.; width];
        let outcome = artifact.linearize_trial(
            &instance,
            TrialInput {
                proposed: &proposed,
                phase: TrialPhase::Newton {
                    previous: &previous,
                },
            },
            &mut actual,
        )?;
        assert_eq!(outcome, TrialOutcome::Limited);
        assert!(actual[thermal] > -300. && actual[thermal] < 0.);
        assert!(actual[base] * sign > 0. && actual[base] * sign < 100.);
        let mut buffer = PointBuffer::new(artifact.descriptor())?;
        artifact.evaluate(&instance, &actual, &mut buffer.point())?;
        let outcome = artifact.linearize_trial(
            &instance,
            TrialInput {
                proposed: &previous,
                phase: TrialPhase::Exact,
            },
            &mut actual,
        )?;
        assert_eq!(outcome, TrialOutcome::Exact);
        assert_eq!(actual, previous);
        proposed.clone_from(&previous);
        proposed[base] = sign * 1e-4;
        proposed[thermal] += 0.001;
        let outcome = artifact.linearize_trial(
            &instance,
            TrialInput {
                proposed: &proposed,
                phase: TrialPhase::Predictor {
                    accepted: &previous,
                },
            },
            &mut actual,
        )?;
        assert_eq!(outcome, TrialOutcome::Exact);
        assert_eq!(actual, proposed);
        proposed[thermal] = 0.;
        let outcome = artifact.linearize_trial(
            &instance,
            TrialInput {
                proposed: &proposed,
                phase: TrialPhase::ColdStart,
            },
            &mut actual,
        )?;
        assert_eq!(outcome, TrialOutcome::Initialized);
        assert_eq!(actual[thermal].to_bits(), previous[thermal].to_bits());
    }
    Ok(())
}
