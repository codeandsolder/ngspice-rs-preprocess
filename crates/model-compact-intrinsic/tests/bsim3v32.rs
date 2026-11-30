use model_compact_intrinsic::{
    BoundParameters, Bsim3JunctionTemperature, ModelVariant, MosBottomDensity, MosBottomMeasure,
    MosDepletionShape, MosDepletionTemperatureCoefficients, MosDiffusionGeometry,
    MosJunctionDepletion, MosSidewallRule, ParameterScope, ParameterValue,
    bsim3v32::{DepletionState, Revision},
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

const NOMINAL: MosJunctionDepletion = MosJunctionDepletion {
    bottom: MosBottomDensity::PerSquareMetre(1e-3),
    bottom_shape: MosDepletionShape {
        potential_v: 1.,
        grading: 0.5,
    },
    sidewall_f_per_m: 2e-10,
    sidewall_shape: MosDepletionShape {
        potential_v: 1.,
        grading: 0.33,
    },
    gate_edge_f_per_m: 3e-10,
    gate_edge_shape: MosDepletionShape {
        potential_v: 1.,
        grading: 0.33,
    },
    fallback_f: 0.,
};
const COEFFICIENTS: [MosDepletionTemperatureCoefficients; 3] = [
    MosDepletionTemperatureCoefficients {
        capacitance_per_k: 0.001,
        potential_v_per_k: 0.,
    },
    MosDepletionTemperatureCoefficients {
        capacitance_per_k: 0.002,
        potential_v_per_k: 0.,
    },
    MosDepletionTemperatureCoefficients {
        capacitance_per_k: 0.003,
        potential_v_per_k: 0.,
    },
];

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 2e-12 * expected.abs(),
        "{actual:.17e} != {expected:.17e}"
    );
}

#[test]
fn exact_revisions_and_last_assignment() -> TestResult {
    for (aliases, revision) in [
        (&["3.2", "3.20", "3.2.0"][..], Revision::V320),
        (&["3.22", "3.2.2"][..], Revision::V322),
        (&["3.23", "3.2.3"][..], Revision::V323),
        (&["3.24", "3.2.4"][..], Revision::V324),
    ] {
        for alias in aliases {
            assert_eq!(Revision::select(alias)?, revision);
            let bound = BoundParameters::bind(
                ModelVariant::Bsim3V32,
                ParameterScope::Model,
                [
                    ("version", ParameterValue::Text("3.2.4".to_owned())),
                    ("version", ParameterValue::Text((*alias).to_owned())),
                ],
            )?;
            assert_eq!(Revision::from_bound(&bound)?, revision);
        }
    }
    for version in ["3.2.1", "3.2.5", "3.24garbage", "3.3.0", "3.0", ""] {
        assert!(Revision::select(version).is_err());
    }
    let bound = BoundParameters::bind(ModelVariant::Bsim3V32, ParameterScope::Model, [])?;
    assert_eq!(Revision::from_bound(&bound)?, Revision::V324);
    let wrong = BoundParameters::bind(ModelVariant::Bsim3V33, ParameterScope::Model, [])?;
    assert!(Revision::from_bound(&wrong).is_err());
    Ok(())
}

// Native ngspice 47 AC operating-point asks, from the deck in fixtures.
#[test]
fn junction_temperature_sequence_matches_native() -> TestResult {
    for revision in [
        Revision::V320,
        Revision::V322,
        Revision::V323,
        Revision::V324,
    ] {
        let mut state = DepletionState::new(revision, NOMINAL);
        for (index, temp) in [300.15, 350.15, 300.15].into_iter().enumerate() {
            let result = state.prepare(
                Bsim3JunctionTemperature::new(300.15, temp, 1., 3.)?,
                COEFFICIENTS,
            )?;
            let elevated =
                index == 1 || (index == 2 && revision.accumulates_depletion_temperature());
            let expected = if elevated {
                [1.324_800_029_080_507_6e-14, 1.378_091_158_748_286_1e-14]
            } else {
                [1.233_017_685_400_980_6e-14, 1.282_935_210_360_607_1e-14]
            };
            let components = result.operating.prepare(
                MosDiffusionGeometry {
                    bottom: MosBottomMeasure::AreaM2(10e-12),
                    perimeter_m: 12e-6,
                },
                MosSidewallRule::SplitPerimeter,
                10e-6,
            )?;
            for (voltage, expected) in [-0.2, -0.1].into_iter().zip(expected) {
                let mut capacitance = 0.;
                for component in components {
                    capacitance += component.evaluate(voltage)?.capacitance_f;
                }
                close(capacitance, expected);
            }
            let stored_elevated = index != 0 && revision.accumulates_depletion_temperature();
            let expected_cj = if stored_elevated { 1.05e-3 } else { 1e-3 };
            let MosBottomDensity::PerSquareMetre(cj) = result.next.stored().bottom else {
                return Err("incorrect density units".into());
            };
            close(cj, expected_cj);
            close(
                result.next.stored().sidewall_f_per_m,
                if stored_elevated { 2.2e-10 } else { 2e-10 },
            );
            close(
                result.next.stored().gate_edge_f_per_m,
                if stored_elevated { 3.45e-10 } else { 3e-10 },
            );
            state = result.next;
        }
    }
    Ok(())
}

#[test]
fn rejected_preparation_does_not_advance_and_potentials_do_not_accumulate() -> TestResult {
    let state = DepletionState::new(Revision::V322, NOMINAL);
    let mut coefficients = COEFFICIENTS;
    coefficients[0].potential_v_per_k = 0.001;
    let thermal = Bsim3JunctionTemperature::new(300.15, 350.15, 1., 3.)?;
    let candidate = state.prepare(thermal, coefficients)?;
    assert_eq!(state.stored(), NOMINAL);
    let accepted = candidate.next.prepare(thermal, coefficients)?;
    close(candidate.operating.bottom_shape.potential_v, 0.95);
    close(accepted.operating.bottom_shape.potential_v, 0.95);
    let MosBottomDensity::PerSquareMetre(cj) = accepted.operating.bottom else {
        return Err("incorrect density units".into());
    };
    close(cj, 1.1025e-3);
    coefficients[2].capacitance_per_k = f64::NAN;
    assert!(state.prepare(thermal, coefficients).is_err());
    assert_eq!(state.stored(), NOMINAL);
    Ok(())
}
