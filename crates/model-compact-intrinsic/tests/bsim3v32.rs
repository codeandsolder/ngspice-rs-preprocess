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

// Native ngspice 47 output from fixtures/bsim3v32-source-dispatch.cir.
#[test]
fn first_family_and_last_revision_are_independent() -> TestResult {
    use ParameterValue::{Real, Text};
    use model_compact_intrinsic::{
        Bsim3Revision,
        bsim3v32::OccurrenceState,
        bsim3v33::{ModelSetup, SelectedVersion},
    };

    for (first, last, expected_revision) in [
        ("3.2.4", "3.2", Bsim3Revision::V32(Revision::V320)),
        ("3.2", "3.2.4", Bsim3Revision::V32(Revision::V324)),
        ("3.24default", "3.2.4", Bsim3Revision::V33),
        ("3.2.4.0", "3.2.4.0", Bsim3Revision::V32(Revision::V320)),
    ] {
        let variant = ModelVariant::from_level_version(8, Some(first))?;
        let native_v32 = variant == ModelVariant::Bsim3V32;
        let mut fields = vec![
            ("version", Text(first.into())),
            ("version", Text(last.into())),
            ("cj", Real(1e-3)),
            ("cjsw", Real(2e-10)),
            ("cjswg", Real(3e-10)),
            ("tcj", Real(0.001)),
            ("tcjsw", Real(0.002)),
            ("tcjswg", Real(0.003)),
        ];
        if native_v32 {
            fields.push(("lmlt", Real(1.2)));
        }
        let bound = BoundParameters::bind(variant, ParameterScope::Model, fields)?;
        let defaults = if native_v32 {
            ModelDefaults::prepare_v32(&bound, MosPolarity::Nmos, 300.15)?
        } else {
            ModelDefaults::prepare(
                &bound,
                MosPolarity::Nmos,
                300.15,
                SelectedVersion::select(Some(first))?,
            )?
        };
        assert_eq!(defaults.revision(), expected_revision);
        let source = BoundParameters::bind(
            variant,
            ParameterScope::Instance,
            [
                ("l", Real(1e-6)),
                ("w", Real(5e-6)),
                ("ad", Real(10e-12)),
                ("as", Real(10e-12)),
                ("pd", Real(12e-6)),
                ("ps", Real(12e-6)),
                ("nrd", Real(0.)),
                ("nrs", Real(0.)),
            ],
        )?;
        let mut state = if native_v32 {
            Some(OccurrenceState::from_bound(source.clone())?)
        } else {
            None
        };
        let mut setup = ModelSetup::new(defaults, 300.15)?;
        let base_cap = 1.234_483_354_314_281_4e-14;
        let hot_cap = 1.317_526_338_690_379e-14;
        let retains_hot = expected_revision == Bsim3Revision::V32(Revision::V320);
        for (index, (temperature, native_length, expected_cap)) in [
            (300.15, 1.44e-6, base_cap),
            (350.15, 1.728e-6, hot_cap),
            (
                300.15,
                2.0736e-6,
                if retains_hot { hot_cap } else { base_cap },
            ),
        ]
        .into_iter()
        .enumerate()
        {
            if index != 0 {
                setup = setup.at_temperature(temperature)?;
            }
            let prepared = if let Some(accepted) = &mut state {
                *accepted = accepted.next_setup(setup.defaults())?;
                setup.prepare_v32_instance(accepted)?
            } else {
                setup.prepare_instance(&source)?
            };
            close(
                prepared.reported_length(),
                if native_v32 { native_length } else { 1e-6 },
            );
            close(
                prepared.setup().junctions()[0]
                    .evaluate(-0.1)?
                    .capacitance_f,
                expected_cap,
            );
        }
    }
    Ok(())
}

#[test]
fn native_setup_reapplies_omitted_density_defaults_but_retains_given_storage() -> TestResult {
    use ParameterValue::{Real, Text};
    use model_compact_intrinsic::{bsim3v32::OccurrenceState, bsim3v33::ModelSetup};
    let rows = include_str!("fixtures/bsim3v32-setup.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 448);
    let variant = ModelVariant::Bsim3V32;
    for sequence in rows.as_chunks::<7>().0 {
        let header = sequence[0].split_whitespace().collect::<Vec<_>>();
        let mut fields = vec![
            ("version", Text(header[0].into())),
            ("tcj", Real(0.001)),
            ("tcjsw", Real(0.002)),
            ("tcjswg", Real(0.003)),
        ];
        let mask: u8 = header[1].parse()?;
        for (index, field) in [
            ("cj", Real(1e-3)),
            ("cjsw", Real(2e-10)),
            ("cjswg", Real(3e-10)),
        ]
        .into_iter()
        .enumerate()
        {
            if mask & (1 << index) != 0 {
                fields.push(field);
            }
        }
        if header[2] == "1" {
            fields.push(("tnom", Real(27.)));
        }
        let source = BoundParameters::bind(variant, ParameterScope::Model, fields)?;
        let mut setup: Option<ModelSetup> = None;
        let mut occurrences = [(10e-12, 0.), (0., 12e-6), (0., 3e-6)]
            .into_iter()
            .map(|(area, perimeter)| {
                OccurrenceState::from_bound(BoundParameters::bind(
                    variant,
                    ParameterScope::Instance,
                    [
                        ("l", Real(5e-6)),
                        ("w", Real(5e-6)),
                        ("ad", Real(area)),
                        ("as", Real(area)),
                        ("pd", Real(perimeter)),
                        ("ps", Real(perimeter)),
                        ("nrd", Real(0.)),
                        ("nrs", Real(0.)),
                    ],
                )?)
            })
            .collect::<Result<Vec<_>, _>>()?;
        for row in sequence {
            let values = row.split_whitespace().collect::<Vec<_>>();
            let temp = values[4].parse::<f64>()? + 273.15;
            let nominal = values[5].parse::<f64>()? + 273.15;
            let defaults = ModelDefaults::prepare_v32(&source, MosPolarity::Nmos, nominal)?;
            let mut next = if let Some(previous) = &setup {
                // A failed or speculative candidate cannot advance accepted state.
                let saved = previous.clone();
                let _ = previous.candidate_at_temperature(390.15)?;
                assert_eq!(*previous, saved);
                previous.next_v32_setup(defaults, temp)?
            } else {
                ModelSetup::new(defaults, temp)?
            };
            for (occurrence, expected) in occurrences.iter_mut().zip(&values[6..]) {
                *occurrence = occurrence.next_setup(next.defaults())?;
                let prepared = next.prepare_v32_instance(occurrence)?;
                let actual = prepared.setup().junctions()[0]
                    .evaluate(-0.1)?
                    .capacitance_f;
                let reference: f64 = expected.parse()?;
                assert!(
                    (actual - reference).abs() <= 2e-12 * reference.abs(),
                    "{row}: {actual:.17e} != {reference:.17e}"
                );
            }
            setup = Some(next);
        }
    }
    Ok(())
}
