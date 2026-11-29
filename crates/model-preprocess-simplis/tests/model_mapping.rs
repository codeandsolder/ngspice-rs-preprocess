use anyhow::{Context, Result};
use model_prepare_mos::HspiceMosJunctionMode;
use model_preprocess_command::WorkBudget;
use model_preprocess_simplis::source_dialect::{
    DialectContext, ScopedStatement, SourceDialect,
    model_mapping::{Device, DeviceConfiguration, MappingTable, SelectionOrigin},
};

fn statements(input: &str) -> Vec<ScopedStatement> {
    input
        .lines()
        .enumerate()
        .map(|(index, line)| ScopedStatement {
            source: "root.net".into(),
            context: DialectContext::default(),
            first_line: index + 1,
            last_line: index + 1,
            text: line.into(),
        })
        .collect()
}

fn table(input: &str) -> Result<MappingTable> {
    MappingTable::resolve(
        &DeviceConfiguration::default(),
        &statements(input),
        &WorkBudget::default(),
    )
}

#[test]
fn map_key_is_type_and_level_not_instance_name() -> Result<()> {
    let source = statements(
        ".MAP ModelName=d, Level=1, Device=Diode3 REPORT=ON\n.model a D(LEVEL=1 IS=2p)\n.model b D(IS=2p)\n.model c D(LEVEL=3 IS=2p)",
    );
    let mapped = MappingTable::resolve(
        &DeviceConfiguration::default(),
        &source,
        &WorkBudget::default(),
    )?
    .apply(&source, &WorkBudget::default())?;
    let selections = mapped.selections;
    assert_eq!(
        selections
            .iter()
            .map(|s| s.mapping.device)
            .collect::<Vec<_>>(),
        [Device::Diode3, Device::Diode1, Device::Diode3]
    );
    assert_eq!(selections[0].mapping.origin, SelectionOrigin::NetlistMap);
    assert_eq!(selections[0].original, ".model a D(LEVEL=1 IS=2p)");
    assert!(mapped.statements[1].text.contains("LEVEL=3"));
    assert!(mapped.statements[0].text.starts_with('*'));
    Ok(())
}

#[test]
fn level_selection_is_independent_of_lexical_dialect_and_scope() -> Result<()> {
    let mut source = statements(
        ".subckt cell a b\n.model diode D (LEVEL=1 IS={LOG(100)})\n.ends\n.options hspicemodels=1\n.model base D\n",
    );
    source[1].context.language = SourceDialect::Hspice;
    source[1].source = "nested.lib".into();
    let mapped = MappingTable::resolve(
        &DeviceConfiguration::default(),
        &source,
        &WorkBudget::default(),
    )?
    .apply(&source, &WorkBudget::default())?;
    assert_eq!(mapped.selections[0].scope, ["cell"]);
    assert_eq!(mapped.selections[0].source, "nested.lib");
    assert_eq!(mapped.selections[0].context.language, SourceDialect::Hspice);
    assert_eq!(mapped.selections[0].mapping.device, Device::Diode3);
    assert_eq!(mapped.selections[1].mapping.device, Device::Diode3);
    assert!(mapped.statements[1].text.contains("IS={LOG(100)}"));
    Ok(())
}

#[test]
fn precedence_and_request_local_configuration() -> Result<()> {
    let config = DeviceConfiguration::parse(
        "devices.dcf",
        "ModelName=D Level=1 Device=Diode1",
        &WorkBudget::default(),
    )?;
    let source = statements(".options HSPICEMODELS=1\n.model a D LEVEL=1\n");
    let configured = MappingTable::resolve(&config, &source, &WorkBudget::default())?
        .apply(&source, &WorkBudget::default())?;
    assert_eq!(configured.selections[0].mapping.device, Device::Diode1);
    assert_eq!(
        configured.selections[0].mapping.origin,
        SelectionOrigin::DeviceConfiguration
    );
    let source = statements(
        ".options HSPICEMODELS=1\n.map ModelName=D Level=1 Device=Diode3\n.model a D LEVEL=1\n",
    );
    let mapped = MappingTable::resolve(&config, &source, &WorkBudget::default())?
        .apply(&source, &WorkBudget::default())?;
    assert_eq!(
        mapped.selections[0].mapping.origin,
        SelectionOrigin::NetlistMap
    );
    assert_eq!(mapped.selections[0].mapping.device, Device::Diode3);
    let fresh = table("")?.apply(&statements(".model a D LEVEL=1"), &WorkBudget::default())?;
    assert_eq!(fresh.selections[0].mapping.device, Device::Diode1);
    Ok(())
}

#[test]
fn rejects_malformed_ambiguous_and_unqualified_selections() -> Result<()> {
    for source in [
        ".map ModelName=D Level=1 Device=unknown",
        ".map ModelName=D Level=1.5 Device=Diode3",
        ".map ModelName=D Level=99 Device=Diode3",
        ".map ModelName=D Level=1 Device=MOS3",
        ".map ModelName=D Level=1 Device=Diode3\n.map ModelName=D Level=1 Device=Diode1",
        ".map ModelName=D Level=1 Device=Diode3 Device=Diode1",
        ".options HSPICEMODELS=maybe",
    ] {
        assert!(table(source).is_err(), "{source}");
    }
    for card in [
        ".model a D(LEVEL=171)",
        ".model a D(LEVEL=1 LEVEL=3)",
        ".model a NMOS(LEVEL=3 VLEVEL=1)",
        ".model a NMOS(LEVEL=7 VERSION=3.1)",
        ".model a NMOS(LEVEL=7 VERSION=3.3)",
        ".model a NPN(LEVEL=8)",
        ".model a NMOS(LEVEL=1 CGDMAX=2p)",
    ] {
        assert!(
            table("")?
                .apply(&statements(card), &WorkBudget::default())
                .is_err(),
            "{card}"
        );
    }
    Ok(())
}

#[test]
fn opaque_payloads_and_new_level_aliases() -> Result<()> {
    let source = statements(
        ".FILE payload\n.MAP broken\n.ENDF\n.CONTROL\n.MAP broken\n.ENDC\n.map ModelName=NMOS Level=69 Device=MOS3 Letter=M\n.model a NMOS LEVEL=69\n",
    );
    let mapped = MappingTable::resolve(
        &DeviceConfiguration::default(),
        &source,
        &WorkBudget::default(),
    )?
    .apply(&source, &WorkBudget::default())?;
    assert_eq!(mapped.selections.len(), 1);
    assert_eq!(mapped.selections[0].mapping.device, Device::Mos3);
    assert!(
        mapped
            .statements
            .last()
            .context("missing card")?
            .text
            .contains("LEVEL=3")
    );
    assert_eq!(mapped.statements[1].text, ".MAP broken");
    Ok(())
}

#[test]
fn legacy_discrete_mos_signature_and_exact_level_version() -> Result<()> {
    let source = statements(
        ".model legacy NMOS ( LEVEL = 7 CGDMIN=2p )\n.model explicit PMOS (VLEVEL=17 CGDMIN=3p)\n.model bsim NMOS (LEVEL=8 VERSION='3.3')\n",
    );
    let mapped = table("")?.apply(&source, &WorkBudget::default())?;
    assert_eq!(
        mapped.selections[0].mapping.origin,
        SelectionOrigin::LegacyMos17Signature
    );
    assert_eq!(mapped.selections[0].mapping.device, Device::Mos17);
    assert!(mapped.statements[0].text.contains("LEVEL=17"));
    assert!(mapped.statements[1].text.contains("LEVEL=17"));
    assert!(mapped.statements[2].text.contains("VERSION=3.3"));
    Ok(())
}

#[test]
fn full_compatibility_cannot_silently_drop_other_physical_options() -> Result<()> {
    assert!(table(".options HSPICECOMPATIBILITY=1").is_err());
    assert!(table(".options HSPICEMODELS=1\n.options HSPICEMODELS=0").is_err());
    let source = statements(".options TEMP=85 HSPICEMODELS=1 RELTOL=1e-4");
    let mapped = MappingTable::resolve(
        &DeviceConfiguration::default(),
        &source,
        &WorkBudget::default(),
    )?
    .apply(&source, &WorkBudget::default())?;
    assert_eq!(
        mapped.statements[0].text,
        ".options TEMP=85 HSPICEMODELS=1 RELTOL=1e-4"
    );
    Ok(())
}

#[test]
fn global_mapping_cannot_be_applied_from_inactive_or_local_scopes() -> Result<()> {
    for source in [
        ".if {0}\n.map ModelName=D Level=1 Device=Diode3\n.endif",
        ".while {0}\n.opt HSPICEMODELS\n.endwhile",
        ".subckt idle a b\n.options HSPICEMODELS\n.ends",
    ] {
        let error = table(source)
            .err()
            .context("nested global selector accepted")?;
        assert!(
            error
                .to_string()
                .contains("simulation-wide model selection")
        );
    }
    Ok(())
}

#[test]
fn diode_alias_uses_the_selected_kernel_parameter_grammar() -> Result<()> {
    let source = statements(
        ".map ModelName=DTEST Level=69 Device=DIODE1 Letter=D
.model a DTEST (LEVEL 69 IS {local_is} RS 2 T_ABS {local_temp})
",
    );
    let budget = WorkBudget::default();
    let mapped = MappingTable::resolve(&DeviceConfiguration::default(), &source, &budget)?
        .apply(&source, &budget)?;
    assert_eq!(mapped.selections.len(), 1);
    let card = &mapped
        .statements
        .last()
        .context("missing mapped model")?
        .text;
    assert!(card.contains(model_kernel_diode::MODEL_FAMILY), "{card}");
    assert!(card.contains("LEVEL=1 "), "{card}");
    assert!(card.contains("IS={local_is}"), "{card}");
    assert!(card.contains("RS=2"), "{card}");
    assert!(card.contains("T_ABS={local_temp}"), "{card}");
    Ok(())
}

#[test]
fn classic_bjt_implementation_selection_is_not_the_lexical_dialect() -> Result<()> {
    let mut source = statements(
        ".map ModelName=PNP Level=69 Device=BJT Letter=Q\n.model n NPN(IS=3p)\n.model p PNP(LEVEL=69 IS=4p TNOM=29)\n.model v NPN(LEVEL=4 IS=1p)\n",
    );
    source[2].context.language = SourceDialect::Hspice;
    let mapped = MappingTable::resolve(
        &DeviceConfiguration::default(),
        &source,
        &WorkBudget::default(),
    )?
    .apply(&source, &WorkBudget::default())?;
    assert_eq!(
        mapped
            .selections
            .iter()
            .map(|s| s.mapping.device)
            .collect::<Vec<_>>(),
        [
            Device::GummelPoonLegacy,
            Device::GummelPoonLegacy,
            Device::Vbic
        ]
    );
    assert_eq!(
        mapped.selections[1].mapping.origin,
        SelectionOrigin::NetlistMap
    );
    assert!(
        mapped.statements[1]
            .text
            .contains("gummel_poon_legacy_npn (LEVEL=1")
    );
    assert!(
        mapped.statements[2]
            .text
            .contains("gummel_poon_legacy_pnp (LEVEL=1")
    );
    assert!(mapped.statements[3].text.contains("NPN (LEVEL=4"));
    assert!(
        table("")?
            .apply(&statements(".model l LPNP(IS=3p)"), &WorkBudget::default())
            .is_err()
    );
    Ok(())
}

#[test]
fn classic_bjt_thermal_law_follows_the_selected_implementation() -> Result<()> {
    use BjtPolarity::{Npn, Pnp};
    use BjtThermalConvention::{Legacy, Ngspice};
    use model_normalize_ngspice::bjt_card::{BjtPolarity, BjtThermalConvention, ClassicBjtFamily};
    use model_normalize_ngspice::model_card::parse_model_cards;
    let source = statements(
        ".model omitted NPN(IS={local_is} BF=100 TNOM=27)\n\
         .model level1 PNP(LEVEL=1 IS=3p TNOM=50)\n\
         .map ModelName=NPN Level=69 Device=BJT Letter=Q\n\
         .model remapped NPN(LEVEL=69 IS=5p)\n\
         .map ModelName=PNP Level=70 Device=NGSPICE_BJT Letter=Q\n\
         .model explicit_native PNP(LEVEL=70 IS=7p)\n\
         .model vbic NPN(LEVEL=4 IS=9p)",
    );
    let budget = WorkBudget::default();
    let mapped = MappingTable::resolve(&DeviceConfiguration::default(), &source, &budget)?
        .apply(&source, &budget)?;
    let identities = mapped
        .selections
        .iter()
        .map(|selection| selection.mapping.device)
        .collect::<Vec<_>>();
    assert_eq!(
        identities,
        [
            Device::GummelPoonLegacy,
            Device::GummelPoonLegacy,
            Device::GummelPoonLegacy,
            Device::GummelPoonNative,
            Device::Vbic
        ]
    );
    assert_eq!(
        mapped.selections[2].mapping.origin,
        SelectionOrigin::NetlistMap
    );
    assert_eq!(
        mapped.selections[3].mapping.origin,
        SelectionOrigin::NetlistMap
    );
    let text = mapped
        .statements
        .iter()
        .map(|s| s.text.as_str())
        .collect::<Vec<_>>()
        .join("\n");
    let cards = parse_model_cards(text.as_bytes())?;
    for (card, polarity, thermal) in [
        (&cards[0], Npn, Legacy),
        (&cards[1], Pnp, Legacy),
        (&cards[2], Npn, Legacy),
        (&cards[3], Pnp, Ngspice),
    ] {
        assert_eq!(
            ClassicBjtFamily::parse(&card.family),
            Some(ClassicBjtFamily { polarity, thermal })
        );
        assert_eq!(
            card.parameters
                .iter()
                .find(|p| p.name.eq_ignore_ascii_case("LEVEL"))
                .and_then(|p| p.expression.as_deref()),
            Some("1")
        );
    }
    assert_eq!(
        cards[0]
            .parameters
            .iter()
            .find(|p| p.name == "IS")
            .and_then(|p| p.expression.as_deref()),
        Some("{local_is}")
    );
    assert_eq!(
        cards[1]
            .parameters
            .iter()
            .find(|p| p.name == "TNOM")
            .and_then(|p| p.expression.as_deref()),
        Some("50")
    );
    assert!(cards[4].family.eq_ignore_ascii_case("NPN"));
    assert_eq!(cards[4].parameters[0].expression.as_deref(), Some("4"));
    Ok(())
}

#[test]
fn classic_bjt_selection_is_not_a_lexical_dialect_or_lateral_pnp_guess() -> Result<()> {
    let mut source = statements(
        ".subckt part c b e\n.model same PNP(IS={local_is} T_ABS={TEMP} TNOM=27)\n.ends\n.model same NPN(IS=2p)\n",
    );
    source[1].context.language = SourceDialect::Hspice;
    source[1].source = "part.lib".into();
    source[3].context.language = SourceDialect::Pspice;
    let budget = WorkBudget::default();
    let mapped = MappingTable::resolve(&DeviceConfiguration::default(), &source, &budget)?
        .apply(&source, &budget)?;
    assert_eq!(mapped.selections[0].scope, ["part"]);
    assert_eq!(mapped.selections[0].source, "part.lib");
    assert_eq!(mapped.selections[0].context.language, SourceDialect::Hspice);
    assert_eq!(mapped.selections[1].context.language, SourceDialect::Pspice);
    assert!(mapped.statements[1].text.contains("gummel_poon_legacy_pnp"));
    assert!(mapped.statements[3].text.contains("gummel_poon_legacy_npn"));
    for declaration in [
        ".model lateral LPNP(IS=1p)",
        ".model versioned NPN(LEVEL=1 VERSION=2 IS=1p)",
        ".model hicum PNP(LEVEL=8)",
    ] {
        assert!(
            table("")?
                .apply(&statements(declaration), &WorkBudget::default())
                .is_err()
        );
    }
    Ok(())
}

#[test]
fn classic_bjt_selector_preserves_binned_model_names_and_physical_fields() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_model_cards;
    let source = statements(
        ".model q.1 NPN(LEVEL=1 IS=2p BF={beta} TNOM=40)\n.model q.2 NPN(IS=5p BF=150 TNOM=55)\n.model q.3 PNP(LEVEL=1 IS=7p BF=80 TNOM=65)",
    );
    let budget = WorkBudget::default();
    let mapped = MappingTable::resolve(&DeviceConfiguration::default(), &source, &budget)?
        .apply(&source, &budget)?;
    let text = mapped
        .statements
        .iter()
        .map(|statement| statement.text.as_str())
        .collect::<Vec<_>>()
        .join("\n");
    let cards = parse_model_cards(text.as_bytes())?;
    assert_eq!(cards.len(), 3);
    for (card, selection) in cards.iter().zip(&mapped.selections) {
        assert_eq!(card.name, selection.card.name);
        assert!(card.family.starts_with("gummel_poon_legacy_"));
        let fields = |card: &model_normalize_ngspice::model_card::ModelCard| {
            card.parameters
                .iter()
                .filter(|parameter| !parameter.name.eq_ignore_ascii_case("LEVEL"))
                .map(|parameter| (parameter.name.clone(), parameter.expression.clone()))
                .collect::<Vec<_>>()
        };
        assert_eq!(fields(card), fields(&selection.card));
    }
    assert_eq!(cards[0].name, "q.1");
    assert_eq!(cards[1].name, "q.2");
    assert_eq!(cards[2].name, "q.3");
    Ok(())
}

#[test]
fn hspice_bsim3_selection_preserves_exact_release_and_level_defaults() -> Result<()> {
    let mapping = table(".options HSPICEMODELS=1")?;
    for (level, device, acm, capmod, xpart) in [
        (49, Device::Bsim3HspiceJunction, 0, 0, 1),
        (53, Device::Bsim3HspiceBerkeleyJunction, 10, 3, 0),
    ] {
        for (requested, canonical) in [("3.24", "3.24"), ("3.2.4", "3.24"), ("3.3.0", "3.3")] {
            let lines = statements(&format!(
                ".model m NMOS LEVEL={level} VERSION={requested} HSPVER=02.2"
            ));
            let selection = mapping
                .select_card(&lines[0], &[], &WorkBudget::default())?
                .context("selection")?;
            assert_eq!(selection.mapping.device, device);
            assert_eq!(selection.effective_version.as_deref(), Some(canonical));
            let defaults = selection
                .mos_recipe()
                .context("missing physical MOS recipe")?
                .hspice_bsim3_defaults()
                .context("source defaults")?;
            assert_eq!(defaults.acm, acm);
            assert_eq!(defaults.capmod, capmod);
            assert_eq!(defaults.xpart, xpart);
            assert!(selection.lower().is_err());
            assert!(
                MappingTable::select_standalone_hspice(&lines[0], &[], model_preprocess_simplis::source_dialect::model_mapping::ModelTarget::NativeNgspice, &WorkBudget::default())
                    .is_err()
            );
        }
        for suffix in [
            "",
            " VERSION=3.2",
            " VERSION=3.21",
            " VERSION=3.2.3",
            " VERSION=3.4",
        ] {
            let lines = statements(&format!(".model m NMOS LEVEL={level}{suffix}"));
            assert!(
                mapping
                    .select_card(&lines[0], &[], &WorkBudget::default())
                    .is_err()
            );
        }
    }
    Ok(())
}

#[test]
fn hspice_junction_modes_keep_area_selection_separate_from_resistance() -> Result<()> {
    use HspiceMosJunctionMode as Mode;
    let mapping = table(".options HSPICEMODELS=1")?;
    for (level, version, default) in [
        (49, "3.24", Mode::HspiceExplicit),
        (53, "3.3", Mode::BerkeleyExplicit),
        (54, "4.7", Mode::BerkeleyIsolated),
    ] {
        let select = |parameters: &str| -> Result<_> {
            let lines = statements(&format!(
                ".model m NMOS LEVEL={level} VERSION={version} {parameters}"
            ));
            mapping
                .select_card(&lines[0], &[], &WorkBudget::default())?
                .context("model selection")?
                .mos_recipe()
                .context("missing physical MOS recipe")?
                .hspice_mos_junction()
        };
        let defaults = select("")?;
        assert_eq!(defaults.mode, default);
        assert!(!defaults.automatic_bsim3_geometry);
        for (acm, mode) in [
            (0, Mode::HspiceExplicit),
            (1, Mode::HspiceWidthNormalized),
            (2, Mode::HspiceIsolated),
            (3, Mode::HspiceStacked),
            (10, Mode::BerkeleyExplicit),
            (11, Mode::BerkeleyWidthNormalized),
            (12, Mode::BerkeleyIsolated),
            (13, Mode::BerkeleyStacked),
        ] {
            for calcacm in [0, 1] {
                let selected = select(&format!("ACM={acm} CALCACM={calcacm}"))?;
                assert_eq!(selected.mode, mode);
                assert_eq!(
                    selected.automatic_bsim3_geometry,
                    level != 54 && acm == 12 && calcacm == 1
                );
            }
        }
        for unsupported in ["ACM=4", "ACM=12.5", "ACM=12 ACM=12", "CALCACM=2"] {
            assert!(select(unsupported).is_err());
        }
        let mode = "mode";
        assert!(select(&format!("ACM={{{mode}}}")).is_err());
    }
    Ok(())
}

fn berkeley_test_input() -> model_prepare_mos::HspiceBsim3JunctionInput {
    use model_compact_intrinsic::MosDiffusionTerminal;
    use model_prepare_mos::HspiceBsim3JunctionInput;
    HspiceBsim3JunctionInput {
        drawn_width_m: 10e-6,
        gate_width_m: 8e-6,
        diffusion: [
            MosDiffusionTerminal {
                area_m2: Some(12e-12),
                perimeter_m: None,
                shared: true,
            },
            MosDiffusionTerminal::default(),
        ],
        squares: [None, Some(0.)],
        default_squares: [2., 2.],
        operating_temperature_k: 300.15,
    }
}

#[test]
fn hspice_berkeley_junction_binding_separates_geometry_and_series_modes() -> Result<()> {
    use model_compact_intrinsic::PreparedMosJunction;
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use model_prepare_mos::HspiceJunctionSourceOptions;

    fn close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() <= 2e-13 * expected.abs().max(1e-30),
            "{actual:e} != {expected:e}"
        );
    }
    let mapping = table(".options HSPICEMODELS=1")?;
    let input = berkeley_test_input();
    for (level, version) in [(49, "3.24"), (53, "3.3")] {
        for (acm, drain_r, source_r) in
            [(10, 93., 63.), (11, 100., 0.), (12, 18., 0.), (13, 18., 0.)]
        {
            for calcacm in [0, 1] {
                let lines = statements(&format!(
                    ".model m NMOS LEVEL={level} VERSION={version} ACM={acm} CALCACM={calcacm} WMLT=0.8 XW=1u HDIF=2u LD=0.2u LDIF=0.5u RD=90 RS=60 RDC=3 RSC=3 RSH=45 TNOM=27 CJSW=2e-10"
                ));
                let selection = mapping
                    .select_card(&lines[0], &[], &WorkBudget::default())?
                    .context("selection")?;
                let bound = selection
                    .mos_recipe()
                    .context("missing physical MOS recipe")?
                    .bind_hspice_bsim3_junctions(
                        HspiceJunctionSourceOptions {
                            nominal_temperature_k: 298.15,
                            model_scale: 1.,
                            aspec: false,
                            update: 0,
                        },
                        parse_spice_constant,
                    )?;
                let [drain, source] = bound.prepare(input)?;
                assert!(matches!(drain, PreparedMosJunction::BerkeleyBsim3(_)));
                assert!(matches!(source, PreparedMosJunction::BerkeleyBsim3(_)));
                close(drain.resistance_ohm(), drain_r);
                // Width=9um, light path=0.7um, RS=60 and RSC=3.
                let source_r = if acm == 10 {
                    source_r
                } else {
                    60. * 0.7 / 9. + 3.
                };
                close(source.resistance_ohm(), source_r);
                let drain_zero = drain.evaluate(0.)?;
                let source_zero = source.evaluate(0.)?;
                if acm == 12 && calcacm == 1 {
                    close(
                        drain_zero.capacitance_f,
                        24.4e-6f64.mul_add(2e-10, 7.68e-12 * 5.79e-4),
                    );
                    close(
                        source_zero.capacitance_f,
                        24.4e-6f64.mul_add(2e-10, 28.8e-12 * 5.79e-4),
                    );
                    close(source.evaluate(0.3)?.current_a, 0.);
                } else {
                    close(drain_zero.capacitance_f, 12e-12 * 5.79e-4);
                    close(source_zero.capacitance_f, 0.);
                    assert!(source.evaluate(0.3)?.current_a > 0.);
                }
                close(drain.evaluate(0.3)?.current_a, 0.);
                close(drain_zero.charge_c, 0.);
            }
        }
    }
    Ok(())
}

#[test]
fn hspice_berkeley_junction_binding_resolves_local_values_and_rejects_alias_conflicts() -> Result<()>
{
    use model_compact_intrinsic::MosDiffusionTerminal;
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use model_prepare_mos::{HspiceBsim3JunctionInput, HspiceJunctionSourceOptions};

    fn close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() <= 2e-13 * expected.abs().max(1e-30),
            "{actual:e} != {expected:e}"
        );
    }
    let mapping = table(".options HSPICEMODELS=1")?;
    let input = berkeley_test_input();
    let lines = statements(
        ".model m NMOS LEVEL=53 VERSION=3.3 ACM=10 CJ='local_cj' JS=0 PB=0.8 CJSW=1e-10 CJSWG=3e-10",
    );
    let selection = mapping
        .select_card(&lines[0], &[], &WorkBudget::default())?
        .context("selection")?;
    let [drain, _source] = selection
        .mos_recipe()
        .context("missing physical MOS recipe")?
        .bind_hspice_bsim3_junctions(
            HspiceJunctionSourceOptions {
                nominal_temperature_k: 300.15,
                model_scale: 1.,
                aspec: false,
                update: 0,
            },
            |raw| {
                if raw.trim_matches(['\'', '"']) == "local_cj" {
                    Ok(0.002)
                } else {
                    Ok(parse_spice_constant(raw)?)
                }
            },
        )?
        .prepare(HspiceBsim3JunctionInput {
            diffusion: [
                MosDiffusionTerminal {
                    area_m2: Some(2e-12),
                    perimeter_m: Some(10e-6),
                    shared: false,
                },
                MosDiffusionTerminal::default(),
            ],
            ..input
        })?;
    close(
        drain.evaluate(0.)?.capacitance_f,
        8e-6f64.mul_add(3e-10, 2e-6f64.mul_add(1e-10, 2e-12 * 0.002)),
    );
    for suffix in ["ACM=10 PB=0.8 PHIB=0.9", "ACM=10 CJSW=1e-10 CJSW=2e-10"] {
        let lines = statements(&format!(".model m NMOS LEVEL=53 VERSION=3.3 {suffix}"));
        let selection = mapping
            .select_card(&lines[0], &[], &WorkBudget::default())?
            .context("selection")?;
        assert!(
            selection
                .mos_recipe()
                .context("missing physical MOS recipe")?
                .bind_hspice_bsim3_junctions(
                    HspiceJunctionSourceOptions {
                        nominal_temperature_k: 300.15,
                        model_scale: 1.,
                        aspec: false,
                        update: 0
                    },
                    parse_spice_constant
                )
                .is_err()
        );
    }
    Ok(())
}

#[test]
fn hspice_berkeley_junction_binding_converts_explicit_model_units() -> Result<()> {
    use model_compact_intrinsic::MosDiffusionTerminal;
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use model_prepare_mos::{HspiceBsim3JunctionInput, HspiceJunctionSourceOptions};

    let mapping = table(".options HSPICEMODELS=1")?;
    let input = HspiceBsim3JunctionInput {
        drawn_width_m: 10e-6,
        gate_width_m: 8e-6,
        diffusion: [MosDiffusionTerminal::default(); 2],
        squares: [None, Some(0.)],
        default_squares: [2.; 2],
        operating_temperature_k: 325.,
    };
    let prefix = ".model m NMOS LEVEL=53 VERSION=3.3 ACM=12 CALCACM=1 WMLT=0.8 RD=90 RS=60 RDC=3 RSC=3 RSH=45 TNOM=27";
    let bind = |suffix: &str, global_scale: f64| -> Result<_> {
        let lines = statements(&format!("{prefix} {suffix}"));
        let selection = mapping
            .select_card(&lines[0], &[], &WorkBudget::default())?
            .context("selection")?;
        selection
            .mos_recipe()
            .context("missing physical MOS recipe")?
            .bind_hspice_bsim3_junctions(
                HspiceJunctionSourceOptions {
                    nominal_temperature_k: 298.15,
                    model_scale: global_scale,
                    aspec: false,
                    update: 0,
                },
                parse_spice_constant,
            )?
            .prepare(input)
    };
    for (si, scaled) in [
        (
            "XW=1u HDIF=2u LD=0.2u LDIF=0.5u",
            "XW=1 HDIF=2 LD=0.2 LDIF=0.5",
        ),
        (
            "XW=1u HDIF=2u LD=0.2u LDIF=0.5u CJ=2e-3 CJSW=1e-10 JS=1e-4 JSW=2e-8",
            "XW=1 HDIF=2 LD=0.2 LDIF=0.5 CJ=2e-15 CJSW=1e-16 JS=1e-16 JSW=2e-14",
        ),
    ] {
        let physical = bind(si, 1.)?;
        for converted in [
            bind(scaled, 1e-6)?,
            bind(&format!("SCALM=1u {scaled}"), 1.)?,
        ] {
            for (reference, actual) in physical.iter().zip(converted) {
                for voltage in [-0.5, 0., 0.3, 0.7] {
                    let a = reference.evaluate(voltage)?;
                    let b = actual.evaluate(voltage)?;
                    for (left, right) in [
                        (a.current_a, b.current_a),
                        (a.conductance_s, b.conductance_s),
                        (a.capacitance_f, b.capacitance_f),
                        (a.charge_c, b.charge_c),
                        (reference.resistance_ohm(), actual.resistance_ohm()),
                    ] {
                        assert!(
                            (left - right).abs() <= 2e-13 * left.abs().max(1e-30),
                            "{left:e} != {right:e}"
                        );
                    }
                }
            }
        }
    }
    assert!(bind("SCALM=0", 1.).is_err());
    assert!(bind("SCALM=-1", 1.).is_err());
    Ok(())
}

fn linear_reverse_saturation_scale(nominal: f64, temperature: f64, k: f64) -> f64 {
    let eg = |t| 1.16 - 7.02e-4 * t * t / (t + 1108.);
    (2.0f64.mul_add(
        (temperature / nominal).ln(),
        eg(nominal) / (k * nominal) - eg(temperature) / (k * temperature),
    ) / 1.5)
        .exp()
}

#[test]
fn hspice_linear_reverse_junctions_bind_source_laws_and_geometry() -> Result<()> {
    use model_compact_intrinsic::{MosDiffusionTerminal, PreparedMosJunction};
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use model_prepare_mos::{HspiceBsim3JunctionInput, HspiceJunctionSourceOptions};

    const TNOM: f64 = 300.15;
    const TEMP: f64 = 350.15;
    const K: f64 = 8.617_087e-5;
    fn close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() <= 5e-13 * expected.abs().max(actual.abs()).max(1e-30),
            "{actual:e} != {expected:e}"
        );
    }
    let mapping = table(".options HSPICEMODELS=1")?;
    let options = HspiceJunctionSourceOptions {
        nominal_temperature_k: 298.15,
        model_scale: 1.,
        aspec: false,
        update: 0,
    };
    let input = HspiceBsim3JunctionInput {
        drawn_width_m: 10e-6,
        gate_width_m: 2e-6,
        diffusion: [
            MosDiffusionTerminal {
                area_m2: None,
                perimeter_m: None,
                shared: true,
            },
            MosDiffusionTerminal::default(),
        ],
        squares: [None, Some(0.)],
        default_squares: [2.; 2],
        operating_temperature_k: TEMP,
    };
    let scale = linear_reverse_saturation_scale(TNOM, TEMP, K);
    for (level, version) in [(49, "3.24"), (53, "3.3")] {
        for (acm, extent, perim, side, gate, drain_r, source_r) in [
            (0, 0., 0., 0., 0., 93., 63.),
            (1, 7.2e-6, 9e-6, 9e-6, 0., 100., 60. * 0.7 / 9. + 3.),
            (
                2,
                28.8e-12,
                24.4e-6,
                15.4e-6,
                9e-6,
                18.,
                60. * 0.7 / 9. + 3.,
            ),
            (3, 14.4e-12, 3.2e-6, 3.2e-6, 9e-6, 18., 60. * 0.7 / 9. + 3.),
        ] {
            let (js, cj) = if acm == 1 { (2e-8, 2e-10) } else { (0.1, 1e-3) };
            let lines = statements(&format!(
                ".model m NMOS LEVEL={level} VERSION={version} ACM={acm} WMLT=0.8 XW=1u HDIF=2u LD=0.2u LDIF=0.5u RD=90 RS=60 RDC=3 RSC=3 RSH=45 TNOM=27 N=1.5 NJ=0.25 XTI=2 JS={js} JSW=3e-8 IS=5e-14 CJ={cj} CBD=6e-14 CBS=7e-14 CJSW=3e-10 CJGATE=4e-10 CJSWG=1 PHP=0.8 PBSW=0.1 PB=0.9 MJ=0.4 MJSW=0.33 TT=4n VNDS=-0.7 NDS=5 TLEVC=1 CTA=0.001 PTA=0.0007 CTP=0.002 PTP=0.0005 TRD=0.002 TRS=0.001"
            ));
            let selection = mapping
                .select_card(&lines[0], &[], &WorkBudget::default())?
                .context("selection")?;
            let [drain, source] = selection
                .mos_recipe()
                .context("missing physical MOS recipe")?
                .bind_hspice_bsim3_junctions(options, parse_spice_constant)?
                .prepare(input)?;
            assert!(matches!(drain, PreparedMosJunction::LinearReverse(_)));
            assert!(matches!(source, PreparedMosJunction::LinearReverse(_)));
            close(drain.resistance_ohm(), drain_r * 1.1);
            close(source.resistance_ohm(), source_r * 1.05);
            let weighted = 3e-8f64.mul_add(perim, js * extent);
            let isat = if weighted > 0. { weighted } else { 5e-14 } * scale;
            let bottom = if acm == 0 { 6e-14 } else { cj * extent } * 1.05;
            let sidewall = 4e-10f64.mul_add(gate, 3e-10 * side) * 1.1;
            let reverse = drain.evaluate(-2.)?;
            close(reverse.current_a, isat * (-0.7 - 1.3 / 5.));
            close(reverse.conductance_s, isat / 5.);
            let zero = drain.evaluate(0.)?;
            close(
                zero.capacitance_f,
                bottom + sidewall + 4e-9 * isat / (1.5 * K * TEMP),
            );
            let forward = drain.evaluate(0.3)?;
            close(forward.current_a, isat * (0.3 / (1.5 * K * TEMP)).exp_m1());
            close(
                forward.capacitance_f,
                4e-9f64.mul_add(
                    forward.conductance_s,
                    f64::mul_add(
                        sidewall,
                        1. + 0.33 * 0.3 / 0.775,
                        bottom * (1. + 0.4 * 0.3 / 0.865),
                    ),
                ),
            );
            if acm == 0 {
                close(
                    source.evaluate(0.)?.capacitance_f,
                    7e-14f64.mul_add(1.05, 4e-9 * isat / (1.5 * K * TEMP)),
                );
            }
        }
    }
    Ok(())
}

#[test]
fn hspice_linear_reverse_source_options_and_unit_scaling() -> Result<()> {
    use model_compact_intrinsic::MosDiffusionTerminal;
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use model_prepare_mos::{HspiceBsim3JunctionInput, HspiceJunctionSourceOptions};

    let mapping = table(".options HSPICEMODELS=1")?;
    let options = HspiceJunctionSourceOptions {
        nominal_temperature_k: 300.15,
        model_scale: 1.,
        aspec: false,
        update: 0,
    };
    let input = HspiceBsim3JunctionInput {
        drawn_width_m: 10e-6,
        gate_width_m: 8e-6,
        diffusion: [MosDiffusionTerminal::default(); 2],
        squares: [None, Some(0.)],
        default_squares: [2.; 2],
        operating_temperature_k: 340.,
    };
    let bind = |suffix: &str, settings: HspiceJunctionSourceOptions| -> Result<_> {
        let lines = statements(&format!(".model m NMOS LEVEL=49 VERSION=3.24 {suffix}"));
        let selection = mapping
            .select_card(&lines[0], &[], &WorkBudget::default())?
            .context("selection")?;
        selection
            .mos_recipe()
            .context("missing physical MOS recipe")?
            .bind_hspice_bsim3_junctions(settings, parse_spice_constant)?
            .prepare(input)
    };
    let aspec = HspiceJunctionSourceOptions {
        aspec: true,
        update: 1,
        ..options
    };
    let ordinary = bind("ACM=0 CJ=0", options)?;
    let absent = bind("ACM=0 CJ=0", aspec)?;
    assert!(ordinary[0].evaluate(0.2)?.current_a > 0.);
    assert_eq!(absent[0].evaluate(0.2)?.current_a, 0.);
    assert_eq!(absent[0].evaluate(0.)?.capacitance_f, 0.);
    for acm in [1, 11] {
        let fields = format!("ACM={acm} RD=30 RS=40 RSH=5 RDC=3 RSC=4 CJ=0");
        let contact = bind(&fields, aspec)?;
        let old_update = bind(&fields, HspiceJunctionSourceOptions { update: 0, ..aspec })?;
        assert_eq!(contact[0].resistance_ohm(), 43.);
        assert_eq!(contact[1].resistance_ohm(), 44.);
        assert_eq!(old_update[0].resistance_ohm(), 13.);
        assert_eq!(old_update[1].resistance_ohm(), 4.);
        let thermal = bind(&format!("{fields} TRD=0.002 TRS=-0.001"), aspec)?;
        let delta = input.operating_temperature_k - options.nominal_temperature_k;
        assert!(
            43.0f64
                .mul_add(-0.002f64.mul_add(delta, 1.), thermal[0].resistance_ohm())
                .abs()
                < 1e-12
        );
        assert!(
            44.0f64
                .mul_add(-0.001f64.mul_add(-delta, 1.), thermal[1].resistance_ohm())
                .abs()
                < 1e-12
        );
    }
    check_linear_reverse_unit_scaling(bind, options)?;
    for suffix in [
        "ACM=0 TLEV=4",
        "ACM=0 TLEVC=4",
        "ACM=0 N=0",
        "ACM=0 NDS=0",
        "ACM=0 CJ=1e-3 CJA=2e-3",
        "ACM=0 TLEV=2 GAP2=-1",
    ] {
        assert!(bind(suffix, options).is_err(), "{suffix}");
    }
    Ok(())
}

fn check_linear_reverse_unit_scaling(
    bind: impl Fn(
        &str,
        model_prepare_mos::HspiceJunctionSourceOptions,
    ) -> Result<[model_compact_intrinsic::PreparedMosJunction; 2]>,
    options: model_prepare_mos::HspiceJunctionSourceOptions,
) -> Result<()> {
    for (acm, physical_js, physical_cj, scaled_js, scaled_cj) in [
        (1, 2e-8, 2e-10, 2e-14, 2e-16),
        (2, 0.1, 0.001, 1e-13, 1e-15),
        (3, 0.1, 0.001, 1e-13, 1e-15),
    ] {
        let physical = bind(
            &format!(
                "ACM={acm} HDIF=2u XW=1u LD=0.2u LDIF=0.5u JS={physical_js} CJ={physical_cj} JSW=3e-8 CJSW=3e-10 CJGATE=4e-10 TLEV=2 EG=0.75 GAP1=0.000456 GAP2=210 TLEVC=3 RD=90 RS=60 RSH=45"
            ),
            options,
        )?;
        let scaled = bind(
            &format!(
                "ACM={acm} SCALM=1u HDIF=2 XW=1 LD=0.2 LDIF=0.5 JS={scaled_js} CJ={scaled_cj} JSW=3e-14 CJSW=3e-16 CJGATE=4e-16 TLEV=2 EG=0.75 GAP1=0.000456 GAP2=210 TLEVC=3 RD=90 RS=60 RSH=45"
            ),
            options,
        )?;
        for (a, b) in physical.iter().zip(scaled) {
            for bias in [-2., -0.5, 0., 0.4] {
                let a = a.evaluate(bias)?;
                let b = b.evaluate(bias)?;
                for (left, right) in [
                    (a.current_a, b.current_a),
                    (a.conductance_s, b.conductance_s),
                    (a.charge_c, b.charge_c),
                    (a.capacitance_f, b.capacitance_f),
                ] {
                    assert!(
                        (left - right).abs() <= 5e-13 * left.abs().max(right.abs()).max(1e-30),
                        "{left:e} != {right:e}"
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn hspice_bsim4_occurrence_modifiers_preserve_scope_bins_and_revisions() -> Result<()> {
    use model_compact_intrinsic::{Bsim4OccurrenceModifiers, Bsim4PrimaryCoefficients};
    use model_normalize_ngspice::model_card::{instance_fields, parse_spice_constant};

    let mapping = table(".options HSPICEMODELS=1")?;
    let instance = instance_fields(
        "RDC=12 RSC=-8 DELVTO=shift MULU0=1.5 DELK1=-0.5 DELNFCT=0.25",
        3,
    )?;
    for version in ["4.5", "4.6.4", "4.70"] {
        let lines = statements(&format!(
            ".model m PMOS LEVEL=54 VERSION={version} TRD=shift TRS=-0.001"
        ));
        let selection = mapping
            .select_card(&lines[0], &[], &WorkBudget::default())?
            .context("selection")?;
        let modifiers = selection
            .mos_recipe()
            .context("missing physical MOS recipe")?
            .bind_hspice_bsim4_occurrence_modifiers(
                &instance,
                |raw| {
                    if raw == "shift" {
                        Ok(0.002)
                    } else {
                        Ok(parse_spice_constant(raw)?)
                    }
                },
                |raw| {
                    if raw == "shift" {
                        Ok(0.1)
                    } else {
                        Ok(parse_spice_constant(raw)?)
                    }
                },
            )?;
        assert_eq!(modifiers.series.temperature_per_k, [0.002, -0.001]);
        assert_eq!(modifiers.series.contact_per_finger_ohm, [12., -8.]);
        assert_eq!(modifiers.channel.threshold_shift_v, 0.1);
        assert_eq!(modifiers.channel.mobility_multiplier, 1.5);
        assert_eq!(modifiers.channel.subthreshold_factor_shift, 0.25);
        for k1 in [0.4, 0.8] {
            let modified = modifiers.channel.apply(Bsim4PrimaryCoefficients {
                threshold_voltage_v: -0.7,
                mobility_m2_per_vs: 0.04,
                body_effect_sqrt_v: k1,
                subthreshold_factor: 1.,
            })?;
            assert_eq!(modified.resets.body_effect_shift, k1 < 0.5);
            assert!((modified.coefficients.threshold_voltage_v + 0.6).abs() < 1e-15);
        }
        let series = modifiers.series.prepare([3., 4.], 4., 300., [350.; 2])?;
        assert_eq!(series.reset_contact, [false, true]);
        assert!((series.resistance_ohm[0] - 6.6).abs() < 1e-13);
        assert!((series.resistance_ohm[1] - 3.8).abs() < 1e-13);
        for bad in [
            "DELVTO=0.1 DELVT0=0.2",
            "MULU0=1 MULU0=2",
            "RDC",
            "DELK1=missing",
        ] {
            let fields = instance_fields(bad, 3)?;
            assert!(
                selection
                    .mos_recipe()
                    .context("missing physical MOS recipe")?
                    .bind_hspice_bsim4_occurrence_modifiers(
                        &fields,
                        |_| Ok(0.),
                        parse_spice_constant
                    )
                    .is_err(),
                "{bad}"
            );
        }
    }
    let lines = statements(".model m NMOS LEVEL=54 VERSION=4.5");
    let selection = mapping
        .select_card(&lines[0], &[], &WorkBudget::default())?
        .context("selection")?;
    assert_eq!(
        selection
            .mos_recipe()
            .context("missing physical MOS recipe")?
            .bind_hspice_bsim4_occurrence_modifiers(&[], |_| Ok(0.), |_| Ok(0.))?,
        Bsim4OccurrenceModifiers::default()
    );
    for model in [
        ".model m NMOS LEVEL=54",
        ".model m NMOS LEVEL=54 VERSION=4.80",
        ".model m NMOS LEVEL=14 VERSION=4.5",
        ".model m NMOS LEVEL=49 VERSION=3.24",
    ] {
        let lines = statements(model);
        let selection = mapping
            .select_card(&lines[0], &[], &WorkBudget::default())?
            .context("selection")?;
        assert!(
            selection
                .mos_recipe()
                .context("missing physical MOS recipe")
                .and_then(|recipe| recipe.bind_hspice_bsim4_occurrence_modifiers(
                    &[],
                    |_| Ok(0.),
                    |_| Ok(0.)
                ))
                .is_err(),
            "{model}"
        );
    }
    Ok(())
}

#[test]
fn hspice_bsim3_occurrence_geometry_preserves_defaults_scaling_and_sharing() -> Result<()> {
    use model_normalize_ngspice::model_card::{instance_fields, parse_spice_constant};
    use model_prepare_mos::{HspiceBsim3OccurrenceOptions, HspiceJunctionSourceOptions};

    let mapping = table(".options HSPICEMODELS=1")?;
    let source_options = HspiceJunctionSourceOptions {
        nominal_temperature_k: 300.15,
        model_scale: 1.,
        aspec: false,
        update: 0,
    };
    let options = HspiceBsim3OccurrenceOptions {
        element_scale: 1e-6,
        default_width_m: 12e-6,
        default_area_m2: [Some(19e-12), Some(23e-12)],
        default_perimeter_m: [Some(13e-6), Some(17e-6)],
        default_squares: [2., 3.],
        temperature_k: 310.15,
    };
    let close = |actual: f64, expected: f64| {
        assert!(
            (actual - expected).abs() <= expected.abs().mul_add(1e-12, 1e-24),
            "{actual:e} != {expected:e}"
        );
    };
    for (acm, calcacm, explicit_defaults) in [
        (0, 0, true),
        (1, 0, false),
        (2, 0, false),
        (3, 0, false),
        (10, 0, true),
        (11, 0, true),
        (12, 0, true),
        (12, 1, false),
        (13, 0, true),
    ] {
        let source = statements(&format!(
            ".model m NMOS LEVEL=53 VERSION=3.3 ACM={acm} CALCACM={calcacm} HDIF=2u RSH=40 CJ=1e-3 CJSW=1e-10"
        ));
        let bound = mapping
            .select_card(&source[0], &[], &WorkBudget::default())?
            .context("selection")?
            .mos_recipe()
            .context("missing physical MOS recipe")?
            .bind_hspice_bsim3_junctions(source_options, parse_spice_constant)?;
        for (geo, shared) in [
            (0, [false, false]),
            (1, [true, false]),
            (2, [false, true]),
            (3, [true, true]),
        ] {
            let fields = instance_fields(
                &format!("W='local_width' AD=0 PS=7 NRD=0 GEO={geo} DTEMP=15"),
                3,
            )?;
            let input = bound.bind_occurrence_geometry(&fields, options, 9e-6, |raw| {
                if raw.trim_matches(['\'', '"']) == "local_width" {
                    Ok(10.)
                } else {
                    Ok(parse_spice_constant(raw)?)
                }
            })?;
            close(input.drawn_width_m, 10e-6);
            close(input.gate_width_m, 9e-6);
            close(input.operating_temperature_k, 325.15);
            assert_eq!(input.diffusion.map(|terminal| terminal.shared), shared);
            assert_eq!(input.diffusion[0].area_m2, Some(0.));
            close(
                input.diffusion[1]
                    .perimeter_m
                    .context("explicit perimeter")?,
                7e-6,
            );
            assert_eq!(
                input.diffusion[1].area_m2,
                if explicit_defaults {
                    options.default_area_m2[1]
                } else {
                    None
                }
            );
            assert_eq!(
                input.diffusion[0].perimeter_m,
                if explicit_defaults {
                    options.default_perimeter_m[0]
                } else {
                    None
                }
            );
            assert_eq!(input.squares, [Some(0.), None]);
            assert_eq!(input.default_squares, options.default_squares);
            let [drain, source] = bound.prepare(input)?;
            assert!(drain.evaluate(-0.2)?.capacitance_f.is_finite());
            assert!(source.evaluate(-0.2)?.capacitance_f.is_finite());
        }
        let default = bound.bind_occurrence_geometry(&[], options, 10e-6, parse_spice_constant)?;
        close(default.drawn_width_m, options.default_width_m);
        assert_eq!(default.squares, [None; 2]);
        reject_invalid_occurrence_geometry(&bound, options)?;
    }
    Ok(())
}

fn reject_invalid_occurrence_geometry(
    bound: &model_prepare_mos::HspiceBsim3Junctions,
    options: model_prepare_mos::HspiceBsim3OccurrenceOptions,
) -> Result<()> {
    use model_normalize_ngspice::model_card::{instance_fields, parse_spice_constant};
    for invalid in [
        "GEO=4",
        "GEO=0.5",
        "W=0",
        "AD=-1",
        "NRD=-1",
        "DTEMP=-400",
        "PS=1 PS=2",
    ] {
        let fields = instance_fields(invalid, 3)?;
        assert!(
            bound
                .bind_occurrence_geometry(&fields, options, 9e-6, parse_spice_constant)
                .is_err(),
            "{invalid}"
        );
    }
    Ok(())
}

#[test]
fn hspice_bsim4_series_selects_diffusion_before_contacts_and_temperature() -> Result<()> {
    use model_normalize_ngspice::model_card::{instance_fields, parse_spice_constant};
    use model_prepare_mos::{Bsim4SeriesInput, HspiceJunctionSourceOptions};

    let mapping = table(".options HSPICEMODELS=1")?;
    let instance = instance_fields("RDC=12 RSC=-8 MULU0=1.5", 3)?;
    let options = HspiceJunctionSourceOptions {
        nominal_temperature_k: 300.15,
        model_scale: 1.,
        aspec: false,
        update: 1,
    };
    let input = Bsim4SeriesInput {
        drawn_width_m: 4e-6,
        finger_count: 4.,
        squares: [None, Some(0.)],
        default_squares: [2., 3.],
        operating_temperature_k: [350.15; 2],
    };
    // Width=4*2+2=10 um, heavy diffusion=1*2=2 um.
    // Light path=1+1=2 um; RSH=10, RD=100, RS=200.
    for version in ["4.5", "4.6.4", "4.70"] {
        for (acm, nominal) in [
            (0, [20., 200.]),
            (1, [40., 40.]),
            (2, [22., 40.]),
            (3, [22., 40.]),
            (10, [20., 200.]),
            (11, [40., 40.]),
            (12, [7., 8.]),
            (13, [22., 40.]),
        ] {
            for calcacm in [0, 1] {
                let model = statements(&format!(
                    ".model m NMOS LEVEL=54 VERSION={version} ACM={acm} CALCACM={calcacm} \
                     SCALM=1u WMLT=2 XW=2 HDIF=1 LD=1 LDIF=1 RD=100 RS=200 RSH=10 \
                     TRD=0.002 TRS=-0.001 TNOM=27"
                ));
                let selected = mapping
                    .select_card(&model[0], &[], &WorkBudget::default())?
                    .context("selection")?;
                let bound = selected
                    .mos_recipe()
                    .context("missing physical MOS recipe")?
                    .bind_hspice_bsim4_occurrence(
                        &instance,
                        options,
                        parse_spice_constant,
                        parse_spice_constant,
                    )?;
                assert_eq!(bound.uses_native_diffusion(), acm == 12);
                assert_eq!(bound.channel_modifiers().mobility_multiplier, 1.5);
                let mut called = false;
                let series = bound.prepare_series(input, || {
                    called = true;
                    Ok([7., 8.])
                })?;
                assert_eq!(called, acm == 12);
                assert_eq!(series.reset_contact, [false, true]);
                let expected = [(nominal[0] + 3.) * 1.1, nominal[1] * 0.95];
                for (actual, expected) in series.resistance_ohm.into_iter().zip(expected) {
                    assert!(
                        (actual - expected).abs() < 1e-11,
                        "ACM={acm}: {actual} != {expected}"
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn hspice_bsim4_series_preserves_native_ownership_and_aspec_width_reset() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use model_prepare_mos::{Bsim4SeriesInput, HspiceJunctionSourceOptions};

    let mapping = table(".options HSPICEMODELS=1")?;
    let options = HspiceJunctionSourceOptions {
        nominal_temperature_k: 300.,
        model_scale: 1.,
        aspec: true,
        update: 1,
    };
    let input = Bsim4SeriesInput {
        drawn_width_m: 4e-6,
        finger_count: 2.,
        squares: [Some(0.), None],
        default_squares: [2., 3.],
        operating_temperature_k: [300.; 2],
    };
    let bind = |suffix: &str| {
        let model = statements(&format!(".model m NMOS LEVEL=54 VERSION=4.70 {suffix}"));
        mapping
            .select_card(&model[0], &[], &WorkBudget::default())?
            .context("selection")?
            .mos_recipe()
            .context("missing physical MOS recipe")?
            .bind_hspice_bsim4_occurrence(&[], options, parse_spice_constant, parse_spice_constant)
    };
    for acm in [1, 11] {
        let series = bind(&format!("ACM={acm} LDIF=0 RD=100 RS=200 RSH=10"))?
            .prepare_series(input, || anyhow::bail!("unexpected native geometry"))?;
        assert_eq!(series.resistance_ohm, [100., 230.]);
    }
    let series = bind("ACM=3 WMLT=-1 HDIF=1u LDIF=1u RD=100 RS=200 RSH=10")?
        .prepare_series(input, || anyhow::bail!("unexpected native geometry"))?;
    assert_eq!(series.resistance_ohm, [25., 52.5]);
    // Missing ACM defaults to native. Unused chapter-2 geometry must not
    // be evaluated, including in an occurrence with CALCACM=0.
    let native = bind("CALCACM=0 HDIF=unresolved RD=unresolved")?;
    assert!(native.uses_native_diffusion());
    assert_eq!(
        native
            .prepare_series(input, || Ok([5., 6.]))?
            .resistance_ohm,
        [5., 6.]
    );
    assert!(native.prepare_series(input, || Ok([-1., 6.])).is_err());
    Ok(())
}

#[test]
fn hspice_bsim4_native_policy_composes_scaled_layout_and_asymmetric_temperature() -> Result<()> {
    use model_compact_intrinsic::{
        Bsim4DiffusionOverrides, Bsim4DiodeLaw, Bsim4PreparedGeometry, Bsim4PrimaryCoefficients,
    };
    use model_normalize_ngspice::model_card::{instance_fields, parse_spice_constant};
    use model_prepare_mos::{Bsim4PhysicalOccurrenceInput, HspiceJunctionSourceOptions};
    let mapping = table(".options HSPICEMODELS=1")?;
    let instance = instance_fields(
        "MIN=1 GEOMOD=local_mode RDC=12 RSC=8 DELVTO=0.1 MULU0=1.5 DELK1=0.2 DELNFCT=-0.1",
        3,
    )?;
    let options = HspiceJunctionSourceOptions {
        nominal_temperature_k: 300.15,
        model_scale: 1.,
        aspec: false,
        update: 1,
    };
    let bind = |version: &str, scaling: &str| {
        let model = statements(&format!(
            ".model m NMOS LEVEL=54 VERSION={version} ACM=12 CALCACM=0             GEOMOD=unused PERMOD=0 RSH=100 TRD=.002 TRS=-.001 TNOM=27 DIOMOD=2             BVS=1.4 BVD=1.8 XJBVS=.7 IJTHSFWD=2e-8 IJTHSREV=4e-9 NJS=1.1 NJD=1.3 XTIS=3.2             PBS=.8 PBD=.9 MJS=.45 CJSWGS=gatecap {scaling}"
        ));
        mapping
            .select_card(&model[0], &[], &WorkBudget::default())?
            .context("selection")?
            .mos_recipe()
            .context("missing physical MOS recipe")?
            .bind_hspice_bsim4_physical_policy(
                &instance,
                options,
                |value| {
                    if value == "gatecap" {
                        Ok(if scaling.contains("SCALM=1u") {
                            4e-16
                        } else {
                            4e-10
                        })
                    } else {
                        parse_spice_constant(value)
                    }
                },
                |value| {
                    if value == "local_mode" {
                        Ok(0.)
                    } else {
                        parse_spice_constant(value)
                    }
                },
            )
    };
    let input = Bsim4PhysicalOccurrenceInput {
        drawn_width_m: 8e-6,
        junction_width_per_finger_m: 2e-6,
        electrical_gate_width_m: 7e-6,
        fingers: 4.,
        diffusion: [Bsim4DiffusionOverrides::default(); 2],
        shared_diffusion: [false; 2],
        default_squares: [0.; 2],
        operating_temperature_k: [350.15, 280.15],
        channel: Bsim4PrimaryCoefficients {
            threshold_voltage_v: 0.6,
            mobility_m2_per_vs: 0.04,
            body_effect_sqrt_v: 0.5,
            subthreshold_factor: 1.2,
        },
    };
    let close = |actual: f64, expected: f64| {
        assert!(
            (actual - expected).abs() <= 2e-12 * expected.abs().max(1e-30),
            "{actual} != {expected}"
        );
    };
    for version in ["4.5", "4.6.4", "4.70"] {
        let scaled = bind(
            version,
            "SCALM=1u DMCG=.3 DMCI=.2 DMDG=.4 DMCGT=.1 JSS=2e-15 JSWS=3e-16 CJS=1e-15 CJSWS=2e-16",
        )?;
        let si = bind(
            version,
            "DMCG=.3u DMCI=.2u DMDG=.4u DMCGT=.1u JSS=2e-3 JSWS=3e-10 CJS=1e-3 CJSWS=2e-10",
        )?;
        let [drain, source] = scaled
            .berkeley_models()
            .context("Berkeley junction selection")?;
        close(drain.components[0].saturation_density, 2e-3);
        close(source.components[1].saturation_density, 3e-10);
        close(source.components[2].capacitance_density, 4e-10);
        close(drain.components[2].capacitance_density, 2e-10);
        assert!(matches!(
            drain.law,
            Bsim4DiodeLaw::BidirectionalLimited {
                breakdown_voltage_v: 1.8,
                ..
            }
        ));
        let prepared = scaled.prepare(input)?;
        let other = si.prepare(input)?;
        let Bsim4PreparedGeometry::Native(diffusion) = prepared.geometry else {
            anyhow::bail!("native geometry expected")
        };
        close(diffusion.junctions[0].area_m2, 2.4e-12);
        close(
            diffusion.junctions[0].sidewall_lengths()?.sidewall_m,
            6.4e-6,
        );
        close(diffusion.junctions[1].area_m2, 1.6e-12);
        close(
            diffusion.junctions[1].sidewall_lengths()?.sidewall_m,
            1.6e-6,
        );
        for nominal in diffusion.nominal_resistance_ohm {
            close(nominal, 2.5);
        }
        close(prepared.series.resistance_ohm[0], (2.5 + 3.) * 1.1);
        close(prepared.series.resistance_ohm[1], (2.5 + 2.) * 1.02);
        close(prepared.channel.coefficients.threshold_voltage_v, 0.7);
        close(prepared.channel.coefficients.mobility_m2_per_vs, 0.06);
        close(prepared.channel.coefficients.body_effect_sqrt_v, 0.7);
        close(prepared.channel.coefficients.subthreshold_factor, 1.1);
        for (junction, reference) in prepared.junctions.iter().zip(other.junctions) {
            for voltage in [-2., -0.1, 0., 0.4, 0.8] {
                let actual = junction.evaluate(voltage)?;
                let expected = reference.evaluate(voltage)?;
                close(actual.current_a, expected.current_a);
                close(actual.conductance_s, expected.conductance_s);
                close(actual.charge_c, expected.charge_c);
                close(actual.capacitance_f, expected.capacitance_f);
            }
        }
        let explicit = scaled.prepare(Bsim4PhysicalOccurrenceInput {
            diffusion: [
                Bsim4DiffusionOverrides {
                    area_m2: Some(0.),
                    perimeter_m: Some(0.),
                    squares: Some(0.),
                },
                Bsim4DiffusionOverrides::default(),
            ],
            ..input
        })?;
        let Bsim4PreparedGeometry::Native(explicit_diffusion) = explicit.geometry else {
            anyhow::bail!("native geometry expected")
        };
        close(explicit_diffusion.nominal_resistance_ohm[0], 0.);
        close(explicit.series.resistance_ohm[0], 3.3);
        assert_eq!(explicit_diffusion.junctions[1], diffusion.junctions[1]);
    }
    Ok(())
}

#[test]
fn hspice_bsim4_chapter2_junction_and_extrinsic_laws_compose_for_every_release() -> Result<()> {
    use model_compact_intrinsic::{
        Bsim4DiffusionOverrides, Bsim4PreparedGeometry, Bsim4PrimaryCoefficients, MosBottomMeasure,
        PreparedBsim4PhysicalJunction,
    };
    use model_normalize_ngspice::model_card::{instance_fields, parse_spice_constant};
    use model_prepare_mos::{Bsim4PhysicalOccurrenceInput, HspiceJunctionSourceOptions};

    const TNOM: f64 = 300.15;
    const K: f64 = 8.617_087e-5;
    let mapping = table(".options HSPICEMODELS=1")?;
    let instance = instance_fields(
        "RDC=12 RSC=8 DELVTO=0.1 MULU0=1.5 DELK1=0.2 DELNFCT=-0.1",
        3,
    )?;
    let options = HspiceJunctionSourceOptions {
        nominal_temperature_k: TNOM,
        model_scale: 1.,
        aspec: false,
        update: 0,
    };
    let input = Bsim4PhysicalOccurrenceInput {
        drawn_width_m: 10e-6,
        junction_width_per_finger_m: 2e-6,
        electrical_gate_width_m: 7e-6,
        fingers: 4.,
        diffusion: [
            Bsim4DiffusionOverrides::default(),
            Bsim4DiffusionOverrides {
                squares: Some(0.),
                ..Default::default()
            },
        ],
        shared_diffusion: [true, false],
        default_squares: [2.; 2],
        operating_temperature_k: [350.15, TNOM],
        channel: Bsim4PrimaryCoefficients {
            threshold_voltage_v: 0.6,
            mobility_m2_per_vs: 0.04,
            body_effect_sqrt_v: 0.5,
            subthreshold_factor: 1.2,
        },
    };
    let close = |actual: f64, expected: f64| {
        assert!(
            (actual - expected).abs() <= 2e-12 * expected.abs().max(actual.abs()).max(1e-30),
            "{actual:e} != {expected:e}"
        );
    };
    for version in ["4.5", "4.6.4", "4.70"] {
        for (acm, extent, perimeter, side, gate, drain_r, source_r) in [
            (0, 0., 0., 0., 0., 93., 62.),
            (1, 7.2e-6, 9e-6, 9e-6, 0., 100., 60. * 0.7 / 9. + 2.),
            (
                2,
                28.8e-12,
                24.4e-6,
                15.4e-6,
                9e-6,
                18.,
                60. * 0.7 / 9. + 2.,
            ),
            (3, 14.4e-12, 3.2e-6, 3.2e-6, 9e-6, 18., 60. * 0.7 / 9. + 2.),
        ] {
            let (js, cj) = if acm == 1 { (2e-8, 2e-10) } else { (0.1, 1e-3) };
            let lines = statements(&format!(
                ".model m NMOS LEVEL=54 VERSION={version} ACM={acm} WMLT=0.8 XW=1u HDIF=2u LD=0.2u LDIF=0.5u RD=90 RS=60 RSH=45 TNOM=27 N=1.5 XTI=2 JS={js} JSW=3e-8 IS=5e-14 CJ={cj} CBD=6e-14 CBS=7e-14 CJSW=3e-10 CJGATE=4e-10 PB=0.9 MJ=0.4 MJSW=0.33 TT=4n VNDS=-0.7 NDS=5 TLEVC=1 CTA=0.001 PTA=0.0007 CTP=0.002 PTP=0.0005 TRD=0.002 TRS=0.001"
            ));
            let selection = mapping
                .select_card(&lines[0], &[], &WorkBudget::default())?
                .context("selection")?;
            let policy = selection
                .mos_recipe()
                .context("missing physical MOS recipe")?
                .bind_hspice_bsim4_physical_policy(
                    &instance,
                    options,
                    parse_spice_constant,
                    parse_spice_constant,
                )?;
            assert!(policy.berkeley_models().is_none());
            let prepared = policy.prepare(input)?;
            let Bsim4PreparedGeometry::LinearReverse(geometry) = prepared.geometry else {
                anyhow::bail!("chapter-2 geometry expected")
            };
            let actual_extent = match geometry[0].bottom {
                MosBottomMeasure::AreaM2(area) => {
                    assert_ne!(acm, 1);
                    area
                }
                MosBottomMeasure::WidthM(width) => {
                    assert_eq!(acm, 1);
                    width
                }
            };
            close(actual_extent, extent);
            close(geometry[0].perimeter_m, perimeter);
            close(prepared.series.resistance_ohm[0], drain_r * 1.1);
            close(prepared.series.resistance_ohm[1], source_r);
            close(prepared.channel.coefficients.threshold_voltage_v, 0.7);
            close(prepared.channel.coefficients.mobility_m2_per_vs, 0.06);
            close(prepared.channel.coefficients.body_effect_sqrt_v, 0.7);
            close(prepared.channel.coefficients.subthreshold_factor, 1.1);
            let [drain, source] = prepared.junctions;
            assert!(matches!(
                drain,
                PreparedBsim4PhysicalJunction::LinearReverse(_)
            ));
            assert!(matches!(
                source,
                PreparedBsim4PhysicalJunction::LinearReverse(_)
            ));
            let temp = input.operating_temperature_k[0];
            let weighted = 3e-8f64.mul_add(perimeter, js * extent);
            let isat = if weighted > 0. { weighted } else { 5e-14 }
                * linear_reverse_saturation_scale(TNOM, temp, K);
            let bottom = if acm == 0 { 6e-14 } else { cj * extent } * 1.05;
            let sidewall = 4e-10f64.mul_add(gate, 3e-10 * side) * 1.1;
            let reverse = drain.evaluate(-2.)?;
            close(reverse.current_a, isat * (-0.7 - 1.3 / 5.));
            close(reverse.conductance_s, isat / 5.);
            close(
                drain.evaluate(0.)?.capacitance_f,
                bottom + sidewall + 4e-9 * isat / (1.5 * K * temp),
            );
            let forward = drain.evaluate(0.3)?;
            close(forward.current_a, isat * (0.3 / (1.5 * K * temp)).exp_m1());
            close(
                forward.capacitance_f,
                4e-9f64.mul_add(
                    forward.conductance_s,
                    sidewall * (1. + 0.33 * 0.3 / 0.875) + bottom * (1. + 0.4 * 0.3 / 0.865),
                ),
            );
            if acm == 0 {
                close(
                    source.evaluate(0.)?.capacitance_f,
                    7e-14 + 4e-9 * 5e-14 / (1.5 * K * TNOM),
                );
            }
            for junction in [drain, source] {
                for voltage in [-2., -0.3, 0.1, 0.5] {
                    let step = 1e-6;
                    let actual = junction.evaluate(voltage)?;
                    let plus = junction.evaluate(voltage + step)?;
                    let minus = junction.evaluate(voltage - step)?;
                    for (derivative, numeric) in [
                        (
                            actual.conductance_s,
                            (plus.current_a - minus.current_a) / (2. * step),
                        ),
                        (
                            actual.capacitance_f,
                            (plus.charge_c - minus.charge_c) / (2. * step),
                        ),
                    ] {
                        assert!((derivative - numeric).abs() <= 1e-5 * derivative.abs().max(1e-25));
                    }
                }
            }
        }
        // Do not apply an area-density default to a width-normalized model.
        let lines = statements(&format!(".model m NMOS LEVEL=54 VERSION={version} ACM=1"));
        let selection = mapping
            .select_card(&lines[0], &[], &WorkBudget::default())?
            .context("selection")?;
        assert!(
            selection
                .mos_recipe()
                .context("missing physical MOS recipe")?
                .bind_hspice_bsim4_physical_policy(
                    &[],
                    options,
                    parse_spice_constant,
                    parse_spice_constant,
                )
                .is_err()
        );
    }
    Ok(())
}

fn check_legacy_bsim4_terminal(
    junction: &model_compact_intrinsic::PreparedBsim4PhysicalJunction,
    [area, perimeter, gate]: [f64; 3],
    [js, jsw, jswg]: [f64; 3],
    [cj, cjsw, cjswg]: [f64; 3],
    [temperature, emission, exponent]: [f64; 3],
    old_revision: bool,
) -> Result<()> {
    const TNOM: f64 = 300.15;
    const K: f64 = 8.617_087e-5;
    let close = |actual: f64, expected: f64| {
        assert!(
            (actual - expected).abs() <= 2e-11 * expected.abs().max(actual.abs()).max(1e-30),
            "{actual:e} != {expected:e}"
        );
    };
    let side = perimeter - gate;
    let bandgap = |t: f64| 1.16 - 7.02e-4 * t * t / (t + 1108.);
    let log_scale = (bandgap(TNOM) / (K * TNOM) - bandgap(temperature) / (K * temperature)
        + exponent * (temperature / TNOM).ln())
        / emission;
    let isat = if area == 0. && perimeter == 0. {
        if old_revision { 1e-14 } else { 0. }
    } else {
        js.mul_add(area, jsw.mul_add(side, jswg * gate)) * log_scale.exp()
    };
    let thermal = K * temperature * emission;
    let components = [
        (cj * area, 0.9, 0.45),
        (cjsw * side, 0.8, 0.35),
        (cjswg * gate, 0.7, 0.25),
    ];
    for voltage in [-0.5_f64, -0.02, 0., 0.1, 0.4] {
        let point = junction.evaluate(voltage)?;
        close(point.current_a, isat * (voltage / thermal).exp_m1());
        close(
            point.conductance_s,
            isat / thermal * (voltage / thermal).exp(),
        );
        let mut charge = 0.;
        let mut capacitance = 0.;
        for (c0, p, m) in components {
            if voltage < 0. {
                let x = 1. - voltage / p;
                capacitance += c0 * x.powf(-m);
                charge += c0 * p * (1. - x.powf(1. - m)) / (1. - m);
            } else {
                capacitance += c0 * (1. + m * voltage / p);
                charge += c0 * voltage * (1. + 0.5 * m * voltage / p);
            }
        }
        close(point.charge_c, charge);
        close(point.capacitance_f, capacitance);
    }
    Ok(())
}

#[test]
fn legacy_bsim4_berkeley_modes_preserve_explicit_geometry_and_split_perimeter() -> Result<()> {
    use model_compact_intrinsic::{
        Bsim4DiffusionOverrides, Bsim4PreparedGeometry, Bsim4PrimaryCoefficients,
    };
    use model_normalize_ngspice::model_card::{instance_fields, parse_spice_constant};
    use model_prepare_mos::{Bsim4PhysicalOccurrenceInput, HspiceJunctionSourceOptions};

    let mapping = table(".options HSPICEMODELS=1")?;
    let instance = instance_fields("RDC=12 RSC=8", 3)?;
    let options = HspiceJunctionSourceOptions {
        nominal_temperature_k: 300.15,
        model_scale: 1.,
        aspec: false,
        update: 1,
    };
    let input = Bsim4PhysicalOccurrenceInput {
        drawn_width_m: 4e-6,
        junction_width_per_finger_m: 2e-6,
        electrical_gate_width_m: 7e-6,
        fingers: 4.,
        diffusion: [Bsim4DiffusionOverrides::default(); 2],
        shared_diffusion: [true, false],
        default_squares: [2., 3.],
        operating_temperature_k: [350.15, 280.15],
        channel: Bsim4PrimaryCoefficients {
            threshold_voltage_v: 0.6,
            mobility_m2_per_vs: 0.04,
            body_effect_sqrt_v: 0.5,
            subthreshold_factor: 1.2,
        },
    };
    for version in ["4.5", "4.6.4", "4.70"] {
        for (acm, nominal) in [(10, [20., 200.]), (11, [40., 40.]), (13, [22., 40.])] {
            for calcacm in [0, 1] {
                let lines = statements(&format!(
                    ".model m NMOS LEVEL=54 VERSION={version} ACM={acm} CALCACM={calcacm} WMLT=2 XW=2u HDIF=1u LD=1u LDIF=1u RD=100 RS=200 RSH=10 TRD=.002 TRS=-.001 TNOM=27 DIOMOD=1 PERMOD=1 JSD=2e-3 JSS=1e-3 JSWD=3e-10 JSWS=2e-10 JSWGD=4e-10 JSWGS=5e-10 CJD=2e-3 CJS=1e-3 CJSWD=3e-10 CJSWS=2e-10 CJSWGD=4e-10 CJSWGS=5e-10 PBD=.9 PBS=.9 PBSWD=.8 PBSWS=.8 PBSWGD=.7 PBSWGS=.7 MJD=.45 MJS=.45 MJSWD=.35 MJSWS=.35 MJSWGD=.25 MJSWGS=.25 NJD=1.2 NJS=1.1 XTID=2.5 XTIS=3.2"
                ));
                let policy = mapping
                    .select_card(&lines[0], &[], &WorkBudget::default())?
                    .context("selection")?
                    .mos_recipe()
                    .context("missing physical MOS recipe")?
                    .bind_hspice_bsim4_physical_policy(
                        &instance,
                        options,
                        parse_spice_constant,
                        parse_spice_constant,
                    )?;
                for (area, perim) in [
                    (None, None),
                    (Some(0.), Some(0.)),
                    (Some(0.), Some(3e-6)),
                    (Some(3e-12), Some(7e-6)),
                    (Some(4e-12), Some(12e-6)),
                ] {
                    let prepared = policy.prepare(Bsim4PhysicalOccurrenceInput {
                        diffusion: [
                            Bsim4DiffusionOverrides {
                                area_m2: area,
                                perimeter_m: perim,
                                squares: None,
                            },
                            Bsim4DiffusionOverrides {
                                area_m2: area,
                                perimeter_m: perim,
                                squares: Some(0.),
                            },
                        ],
                        ..input
                    })?;
                    let Bsim4PreparedGeometry::LegacyBerkeley(geometry) = prepared.geometry else {
                        anyhow::bail!("legacy geometry expected")
                    };
                    let area = area.unwrap_or_default();
                    let perimeter = perim.unwrap_or_default();
                    let edge = perimeter.min(input.electrical_gate_width_m);
                    for part in geometry {
                        assert_eq!(part.area_m2, area);
                        let lengths = part.sidewall_lengths()?;
                        assert_eq!(lengths.gate_edge_m, edge);
                        assert_eq!(lengths.sidewall_m, perimeter - edge);
                    }
                    let expected = [(nominal[0] + 3.) * 1.1, (nominal[1] + 2.) * 1.02];
                    for (actual, expected) in
                        prepared.series.resistance_ohm.into_iter().zip(expected)
                    {
                        assert!((actual - expected).abs() < 1e-11);
                    }
                    for (index, junction) in prepared.junctions.iter().enumerate() {
                        let density = if index == 0 {
                            [2e-3, 3e-10, 4e-10]
                        } else {
                            [1e-3, 2e-10, 5e-10]
                        };
                        check_legacy_bsim4_terminal(
                            junction,
                            [area, perimeter, edge],
                            density,
                            density,
                            [
                                input.operating_temperature_k[index],
                                [1.2, 1.1][index],
                                [2.5, 3.2][index],
                            ],
                            version == "4.5",
                        )?;
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn hspice_bsim4_area_density_defaults_are_physical_and_preserve_explicit_cj() -> Result<()> {
    use model_compact_intrinsic::{Bsim4DiffusionOverrides, Bsim4PrimaryCoefficients};
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use model_prepare_mos::{Bsim4PhysicalOccurrenceInput, HspiceJunctionSourceOptions};
    let mapping = table(".options HSPICEMODELS=1")?;
    let input = Bsim4PhysicalOccurrenceInput {
        drawn_width_m: 4e-6,
        junction_width_per_finger_m: 2e-6,
        electrical_gate_width_m: 4e-6,
        fingers: 2.,
        diffusion: [3e-12, 5e-12].map(|area| Bsim4DiffusionOverrides {
            area_m2: Some(area),
            perimeter_m: Some(0.),
            squares: None,
        }),
        shared_diffusion: [false; 2],
        default_squares: [0.; 2],
        operating_temperature_k: [300.15; 2],
        channel: Bsim4PrimaryCoefficients {
            threshold_voltage_v: 0.6,
            mobility_m2_per_vs: 0.04,
            body_effect_sqrt_v: 0.5,
            subthreshold_factor: 1.2,
        },
    };
    // X-2005.09 table 8 (CJ, PB), table 114 (level-54 NSUB).
    // Independent area-density formula in SI, including the cm^-3 conversion.
    let abrupt = |doping_cm3: f64, potential: f64| {
        (1.035_94e-10 * 1.602_176_634e-19 * 1e6 * doping_cm3 / (2. * potential)).sqrt()
    };
    for version in ["4.5", "4.6.4", "4.70"] {
        for acm in [0, 2, 3] {
            for aspec in [false, true] {
                let options = HspiceJunctionSourceOptions {
                    nominal_temperature_k: 300.15,
                    model_scale: 1.,
                    aspec,
                    update: 1,
                };
                let expected = |doping, potential| {
                    if aspec {
                        579.11e-6
                    } else {
                        abrupt(doping, potential)
                    }
                };
                for (parameters, density) in [
                    ("", expected(6e16, 0.8)),
                    ("NSUB=8e16 PB=.9", expected(8e16, 0.9)),
                    ("SCALM=1u NSUB=8e16 PB=.9", expected(8e16, 0.9)),
                    ("SCALM=1u CJ=2e-15 NSUB=unused", 2e-3),
                    ("CJ=0 NSUB=unused", 0.),
                ] {
                    let model = statements(&format!(
                        ".model m NMOS LEVEL=54 VERSION={version} ACM={acm} TNOM=27 {parameters}"
                    ));
                    let policy = mapping
                        .select_card(&model[0], &[], &WorkBudget::default())?
                        .context("selection")?
                        .mos_recipe()
                        .context("missing physical MOS recipe")?
                        .bind_hspice_bsim4_physical_policy(
                            &[],
                            options,
                            parse_spice_constant,
                            parse_spice_constant,
                        )?;
                    let prepared = policy.prepare(input)?;
                    for (junction, area) in prepared.junctions.iter().zip([3e-12, 5e-12]) {
                        let actual = junction.evaluate(0.)?.capacitance_f;
                        let expected = density * area;
                        assert!(
                            (actual - expected).abs() <= 2e-12 * expected.max(1e-30),
                            "{version} ACM={acm} ASPEC={aspec} {parameters}: {actual:e} != {expected:e}"
                        );
                    }
                }
            }
        }
    }
    Ok(())
}
