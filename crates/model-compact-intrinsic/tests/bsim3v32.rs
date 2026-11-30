use model_compact_intrinsic::{
    BoundParameters, Bsim3JunctionModel, Bsim3JunctionRules, Bsim3KneeReference, ModelVariant,
    MosBottomDensity, MosDepletionShape, MosDepletionTemperatureCoefficients,
    MosDiffusionDimensions, MosDiffusionRule, MosDiffusionTerminal, MosJunctionDepletion,
    MosJunctionOccurrence, MosJunctionSaturation, MosPolarity, MosSaturationFallback,
    MosSeriesResistance, MosSeriesResistanceRule, MosSidewallRule, ParameterScope, ParameterValue,
    bsim3v32::{JunctionState, Revision},
    bsim3v33::ModelDefaults,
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

const MODEL: Bsim3JunctionModel = Bsim3JunctionModel {
    saturation: MosJunctionSaturation {
        bottom: MosBottomDensity::PerSquareMetre(1e-4),
        sidewall_a_per_m: 0.,
        fallback: MosSaturationFallback::ZeroGeometry(1e-14),
    },
    depletion: NOMINAL,
    depletion_temperature: COEFFICIENTS,
    nominal_temperature_k: 300.15,
    emission_coefficient: 1.,
    saturation_temperature_exponent: 3.,
    limiting_current_a: 0.1,
};
const RULES: Bsim3JunctionRules = Bsim3JunctionRules {
    diffusion: MosDiffusionRule::ExplicitPhysical,
    sidewall: MosSidewallRule::SplitPerimeter,
    resistance: MosSeriesResistanceRule::SheetOnly,
    knee_reference: Bsim3KneeReference::Resolved,
};
const fn occurrence(operating_temperature_k: f64) -> MosJunctionOccurrence {
    MosJunctionOccurrence {
        dimensions: MosDiffusionDimensions {
            width_m: 10e-6,
            width_multiplier: 1.,
            width_offset_m: 0.,
            heavy_diffusion_m: 0.,
        },
        terminal: MosDiffusionTerminal {
            area_m2: Some(10e-12),
            perimeter_m: Some(12e-6),
            shared: false,
        },
        gate_width_m: 10e-6,
        series: MosSeriesResistance {
            terminal_resistance: 0.,
            sheet_resistance_ohm_per_square: 0.,
            contact_resistance_ohm: 0.,
            squares: None,
            default_squares: 1.,
            light_path_m: 0.,
        },
        resistance_temperature_per_k: 0.,
        operating_temperature_k,
    }
}

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 2e-12 * expected.abs(),
        "{actual:.17e} != {expected:.17e}"
    );
}

#[test]
fn exact_revisions_and_last_assignment() -> TestResult {
    for (aliases, revision) in [
        (
            &["3.2", "3.20", "3.2.0", "3.2.1", "3.2.5", "3.21", "3.2.4.0"][..],
            Revision::V320,
        ),
        (&["3.22", "3.2.2"][..], Revision::V322),
        (&["3.23", "3.2.3"][..], Revision::V323),
        (&["3.24", "3.2.4", "3.24garbage"][..], Revision::V324),
    ] {
        for alias in aliases {
            assert_eq!(Revision::select(alias)?, revision);
            for level in [8, 49] {
                assert_eq!(
                    ModelVariant::from_level_version(level, Some(alias))?,
                    ModelVariant::Bsim3V32
                );
            }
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
    for version in ["3.3.0", "3.0", ""] {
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
        let version = match revision {
            Revision::V320 => "3.2",
            Revision::V322 => "3.2.2",
            Revision::V323 => "3.2.3",
            Revision::V324 => "3.2.4",
        };
        let bound = BoundParameters::bind(
            ModelVariant::Bsim3V32,
            ParameterScope::Model,
            [
                ("version", ParameterValue::Text(version.to_owned())),
                ("tnom", ParameterValue::Real(27.)),
                ("cj", ParameterValue::Real(1e-3)),
                ("cjsw", ParameterValue::Real(2e-10)),
                ("cjswg", ParameterValue::Real(3e-10)),
                ("tcj", ParameterValue::Real(0.001)),
                ("tcjsw", ParameterValue::Real(0.002)),
                ("tcjswg", ParameterValue::Real(0.003)),
            ],
        )?;
        let mut state = ModelDefaults::prepare_v32(&bound, MosPolarity::Nmos, 300.15)?
            .junction_state()
            .ok_or("v32 junction state")?;
        for (index, temp) in [300.15, 350.15, 300.15].into_iter().enumerate() {
            let result = state.prepare(temp)?;
            let elevated =
                index == 1 || (index == 2 && revision.accumulates_depletion_temperature());
            let expected = if elevated {
                [1.324_800_029_080_507_6e-14, 1.378_091_158_748_286e-14]
            } else {
                [1.233_017_685_400_980_6e-14, 1.282_935_210_360_607_1e-14]
            };
            let terminal = result.operating.prepare(RULES, occurrence(temp))?;
            for (voltage, expected) in [-0.2, -0.1].into_iter().zip(expected) {
                close(terminal.evaluate(voltage)?.capacitance_f, expected);
            }
            // Every terminal shares the same temperature pass without advancing model state.
            assert_eq!(terminal, result.operating.prepare(RULES, occurrence(temp))?);
            assert!(
                result
                    .operating
                    .prepare(RULES, occurrence(temp + 1.))
                    .is_err()
            );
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
    let mut model = MODEL;
    model.depletion_temperature[0].potential_v_per_k = 0.001;
    let state = JunctionState::new(Revision::V322, model);
    let candidate = state.prepare(350.15)?;
    assert_eq!(state.stored(), NOMINAL);
    let accepted = candidate.next.prepare(350.15)?;
    close(
        candidate.operating.depletion().bottom_shape.potential_v,
        0.95,
    );
    close(
        accepted.operating.depletion().bottom_shape.potential_v,
        0.95,
    );
    let MosBottomDensity::PerSquareMetre(cj) = accepted.operating.depletion().bottom else {
        return Err("incorrect density units".into());
    };
    close(cj, 1.1025e-3);
    assert!(state.prepare(f64::NAN).is_err());
    assert_eq!(state.stored(), NOMINAL);
    Ok(())
}

#[test]
fn native_dependent_defaults_and_explicit_zero() -> TestResult {
    let bound = BoundParameters::bind(
        ModelVariant::Bsim3V32,
        ParameterScope::Model,
        [
            ("cjsw", ParameterValue::Real(3e-10)),
            ("pbsw", ParameterValue::Real(0.8)),
            ("mjsw", ParameterValue::Real(0.4)),
            ("cjswg", ParameterValue::Real(0.)),
        ],
    )?;
    let state = ModelDefaults::prepare_v32(&bound, MosPolarity::Nmos, 300.15)?
        .junction_state()
        .ok_or("v32 junction state")?;
    let stored = state.stored();
    assert_eq!(stored.bottom, MosBottomDensity::PerSquareMetre(5e-4));
    assert_eq!(stored.gate_edge_shape, stored.sidewall_shape);
    assert_eq!(stored.gate_edge_f_per_m.to_bits(), 0_f64.to_bits());
    let defaulted = BoundParameters::bind(ModelVariant::Bsim3V32, ParameterScope::Model, [])?;
    let defaulted = ModelDefaults::prepare_v32(&defaulted, MosPolarity::Nmos, 300.15)?
        .junction_state()
        .ok_or("v32 junction state")?
        .stored();
    close(defaulted.gate_edge_f_per_m, defaulted.sidewall_f_per_m);
    Ok(())
}

#[test]
fn native_forward_knee_and_storage_at_all_revisions() -> TestResult {
    for revision in [
        Revision::V320,
        Revision::V322,
        Revision::V323,
        Revision::V324,
    ] {
        let model = Bsim3JunctionModel {
            saturation: MosJunctionSaturation {
                bottom: MosBottomDensity::PerSquareMetre(0.1),
                sidewall_a_per_m: 2e-8,
                ..MODEL.saturation
            },
            limiting_current_a: 1e-5,
            ..MODEL
        };
        let mut state = JunctionState::new(revision, model);
        for (index, temperature) in [300.15, 350.15, 300.15].into_iter().enumerate() {
            let preparation = state.prepare(temperature)?;
            let terminal = preparation
                .operating
                .prepare(RULES, occurrence(temperature))?;
            let (currents, conductance) = if index == 1 {
                (
                    [8.755_663_335_174_663e-5, 1.207_040_564_814_721_2e-4],
                    3.314_742_312_972_549e-4,
                )
            } else {
                (
                    [4.428_766_420_552_45e-5, 8.295_116_978_125_225e-5],
                    3.866_350_557_572_775_7e-4,
                )
            };
            let capacitances =
                if index == 1 || (index == 2 && revision.accumulates_depletion_temperature()) {
                    [1.765_685e-14, 1.831_022e-14]
                } else {
                    [1.646_1e-14, 1.707_32e-14]
                };
            for ((voltage, current), capacitance) in
                [0.5, 0.6].into_iter().zip(currents).zip(capacitances)
            {
                let point = terminal.evaluate(voltage)?;
                close(point.current_a, current);
                close(point.conductance_s, conductance);
                close(point.capacitance_f, capacitance);
            }
            state = preparation.next;
        }
    }
    Ok(())
}
