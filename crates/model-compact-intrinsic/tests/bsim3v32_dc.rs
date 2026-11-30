use model_compact_intrinsic::{
    BoundParameters, Bsim3Revision, ModelVariant, MosPolarity, ParameterScope, ParameterType,
    ParameterValue::{Integer, Real, RealVector, Text},
    bsim3v32::{OccurrenceState, Revision},
    bsim3v33::{Bias, ChargeMode, ModelDefaults, ModelSetup},
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn close(actual: f64, expected: f64, relative: f64, absolute: f64, row: &str, name: &str) {
    let tolerance = relative.mul_add(actual.abs().max(expected.abs()), absolute);
    assert!(
        (actual - expected).abs() <= tolerance,
        "{name}: {actual:.17e} != {expected:.17e}; {row}"
    );
}

#[test]
fn revision_specific_model_and_instance_schema() -> TestResult {
    for version in ["3.2", "3.2.2", "3.2.3", "3.2.4"] {
        let model = BoundParameters::bind(
            ModelVariant::Bsim3V32,
            ParameterScope::Model,
            [
                ("version", Text(version.to_owned())),
                ("lmlt", Real(1.25)),
                ("nch", Real(2e23)),
                ("nqsmod", Integer(8)),
            ],
        )?;
        let defaults = ModelDefaults::prepare_v32(&model, MosPolarity::Nmos, 300.15)?;
        assert_eq!(
            defaults.revision(),
            Bsim3Revision::V32(Revision::select(version)?)
        );
        assert_eq!(defaults.get("lmlt"), Some(1.25));
        assert!(defaults.is_given("lmlt"));
        assert_eq!(defaults.get("acnqsmod"), None);
        assert_eq!(defaults.get("lintnoi"), None);
        close(
            defaults.get("nch").ok_or("nch")?,
            2e17,
            1e-14,
            0.,
            version,
            "nch",
        );
        assert_eq!(defaults.get("nqsmod"), Some(0.));
        assert_eq!(defaults.warnings.len(), 1);
        for spec in ModelVariant::Bsim3V32.parameters(ParameterScope::Model) {
            if matches!(spec.kind, ParameterType::Real | ParameterType::Integer) {
                assert!(
                    defaults.get(spec.name).is_some(),
                    "unrepresented {}",
                    spec.name
                );
            }
        }
        let mut setup = ModelSetup::new(defaults, 300.15)?;
        let occurrence = BoundParameters::bind(
            ModelVariant::Bsim3V32,
            ParameterScope::Instance,
            [
                ("l", Real(2e-6)),
                ("w", Real(5e-6)),
                ("ic", RealVector(vec![0.4, 0.8, -0.1])),
            ],
        )?;
        assert!(setup.prepare_instance(&occurrence).is_err());
        let state = OccurrenceState::from_bound(occurrence)?;
        assert!(setup.prepare_v32_instance(&state).is_err());
        let next = state.next_setup(setup.defaults())?;
        let instance = setup.prepare_v32_instance(&next)?;
        close(
            instance.setup().length,
            2.5e-6,
            1e-14,
            0.,
            version,
            "scaled length",
        );
        assert_eq!(
            [
                instance.setup().ic_vds,
                instance.setup().ic_vgs,
                instance.setup().ic_vbs
            ],
            [0.4, 0.8, -0.1]
        );
        assert_eq!(instance.charge_mode(), ChargeMode::QuasiStatic);
        let wrong = BoundParameters::bind(ModelVariant::Bsim3V33, ParameterScope::Instance, [])?;
        assert!(setup.prepare_instance(&wrong).is_err());
    }
    Ok(())
}

fn prepare_case(
    version: &str,
    sign: f64,
    temp: f64,
    case: usize,
) -> Result<model_compact_intrinsic::bsim3v33::PreparedInstance, Box<dyn std::error::Error>> {
    let &(length, width, lmlt, mobility, rdsw, lint, shift) = [
        (1e-6, 5e-6, 1., 1, 0., 0., 0.),
        (0.6e-6, 2e-6, 1.2, 2, 150., 1e-8, 0.02),
        (2e-6, 8e-6, 0.8, 3, 80., 2e-8, -0.02),
    ]
    .get(case)
    .ok_or("case index")?;
    let model = BoundParameters::bind(
        ModelVariant::Bsim3V32,
        ParameterScope::Model,
        [
            ("version", Text(version.to_owned())),
            ("vth0", Real(sign * 0.6)),
            ("k1", Real(0.5)),
            ("k2", Real(-0.02)),
            ("tox", Real(8e-9)),
            ("mobmod", Integer(mobility)),
            ("rdsw", Real(rdsw)),
            ("lmlt", Real(lmlt)),
            ("lint", Real(lint)),
            ("wint", Real(10e-9)),
            ("dlc", Real(20e-9)),
            ("dwc", Real(15e-9)),
            ("lvth0", Real(0.03)),
            ("wvth0", Real(-0.02)),
            ("pvth0", Real(0.004)),
            ("alpha0", Real(1e-8)),
            ("beta0", Real(0.1)),
            ("js", Real(1e-4)),
            ("jsw", Real(2e-9)),
            ("ijth", Real(1e-5)),
        ],
    )?;
    let polarity = if sign > 0. {
        MosPolarity::Nmos
    } else {
        MosPolarity::Pmos
    };
    let defaults = ModelDefaults::prepare_v32(&model, polarity, 300.15)?;
    let mut setup = ModelSetup::new(defaults, temp + 273.15)?;
    let instance = BoundParameters::bind(
        ModelVariant::Bsim3V32,
        ParameterScope::Instance,
        [
            ("l", Real(length)),
            ("w", Real(width)),
            ("ad", Real(2e-12)),
            ("as", Real(3e-12)),
            ("pd", Real(7e-6)),
            ("ps", Real(9e-6)),
            ("nrd", Real(0.)),
            ("nrs", Real(0.)),
            ("m", Real(2.)),
            ("delvto", Real(shift * sign)),
            ("mulu0", Real(0.9)),
        ],
    )?;
    let initial = OccurrenceState::from_bound(instance)?;
    let analysis = initial.next_setup(setup.defaults())?;
    Ok(setup.prepare_v32_instance(&analysis)?)
}

#[test]
fn native_revision_dc_operating_points() -> TestResult {
    let mut count = 0;
    for row in include_str!("fixtures/bsim3v32-dc.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
    {
        let mut fields = row.split_whitespace();
        let version = fields.next().ok_or("version")?;
        let sign: f64 = fields.next().ok_or("sign")?.parse()?;
        let temp: f64 = fields.next().ok_or("temp")?.parse()?;
        let case: usize = fields.next().ok_or("case")?.parse()?;
        let numbers = fields
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [
            vds,
            vgs,
            vbs,
            id,
            gm,
            gds,
            body_transconductance,
            von,
            vdsat,
            ibd,
            ibs,
            gbd,
            source_junction_slope,
            drain_terminal,
            gate_terminal,
            source_terminal,
            bulk_terminal,
            native_l,
        ] = numbers.as_slice()
        else {
            return Err(format!("invalid DC row: {row}").into());
        };
        let prepared = prepare_case(version, sign, temp, case)?;
        close(
            prepared.reported_length(),
            *native_l,
            1e-13,
            0.,
            row,
            "length",
        );
        let p = prepared.evaluate(
            Bias {
                vds: *vds,
                vgs: *vgs,
                vbs: *vbs,
            },
            1e-12,
        )?;
        assert!(p.charge.is_some());
        let dc = p.dc;
        for (name, actual, expected) in [
            ("gm", 2. * dc.gm, *gm),
            ("gds", 2. * dc.gds, *gds),
            ("gmbs", 2. * dc.gmbs, *body_transconductance),
            ("von", dc.von, *von),
            ("vdsat", dc.vdsat, *vdsat),
            ("ibd", 2. * dc.cbd, *ibd),
            ("ibs", 2. * dc.cbs, *ibs),
            ("gbd", 2. * dc.gbd, *gbd),
            ("gbs", 2. * dc.gbs, *source_junction_slope),
        ] {
            close(actual, expected, 3e-8, 1e-17, row, name);
        }
        let voltages = [sign * vds, sign * vgs, 0., sign * vbs];
        let terminal = prepared.terminal_point(voltages, 1e-12)?;
        for (actual, expected) in terminal.current.into_iter().zip([
            *drain_terminal,
            *gate_terminal,
            *source_terminal,
            *bulk_terminal,
        ]) {
            close(actual, expected, 3e-8, 5e-17, row, "terminal current");
        }
        close(
            terminal.current[0],
            *id,
            3e-8,
            5e-17,
            row,
            "drain current ask",
        );
        count += 1;
    }
    assert_eq!(count, 576);
    Ok(())
}

#[test]
fn native_setup_history_is_separate_from_temperature_and_candidate_preparation() -> TestResult {
    let source = BoundParameters::bind(
        ModelVariant::Bsim3V32,
        ParameterScope::Model,
        [
            ("version", Text("3.2.4".to_owned())),
            ("lmlt", Real(1.2)),
            ("vth0", Real(0.6)),
            ("k1", Real(0.5)),
            ("k2", Real(-0.02)),
            ("tox", Real(8e-9)),
        ],
    )?;
    let defaults = ModelDefaults::prepare_v32(&source, MosPolarity::Nmos, 300.15)?;
    let raw = OccurrenceState::from_bound(BoundParameters::bind(
        ModelVariant::Bsim3V32,
        ParameterScope::Instance,
        [("l", Real(0.6e-6)), ("w", Real(2e-6))],
    )?)?;
    let mut setup = ModelSetup::new(defaults, 300.15)?;
    let mut accepted = raw.clone();
    for (temperature, native_length, current) in [
        (300.15, 8.64e-7, 9.723_642_920_615_673e-5),
        (300.15, 1.0368e-6, 8.351_903_965_841_036e-5),
        (358.15, 1.24416e-6, 5.623_408_561_149_712e-5),
        (358.15, 1.492_992e-6, 4.795_226_686_706_947e-5),
    ] {
        setup = setup.at_temperature(temperature)?;
        let candidate = accepted.next_setup(setup.defaults())?;
        let prepared = setup.prepare_v32_instance(&candidate)?;
        close(
            prepared.reported_length(),
            native_length,
            1e-14,
            0.,
            "setup sequence",
            "LMLT",
        );
        close(
            prepared.terminal_point([0.9, 1.5, 0., 0.], 1e-12)?.current[0],
            current,
            3e-8,
            5e-17,
            "setup sequence",
            "drain current",
        );
        assert_eq!(
            prepared.setup().length.to_bits(),
            candidate.length().to_bits()
        );
        if accepted.length().to_bits() != raw.length().to_bits() {
            let before = setup.prepare_v32_instance(&accepted)?;
            assert_eq!(before.setup().length.to_bits(), accepted.length().to_bits());
        }
        let repeat = setup.prepare_v32_instance(&candidate)?;
        assert_eq!(
            repeat.setup().length.to_bits(),
            prepared.setup().length.to_bits()
        );
        accepted = candidate;
    }
    let reset = raw.next_setup(setup.defaults())?;
    close(reset.length(), 7.2e-7, 1e-14, 0., "reset", "LMLT");
    Ok(())
}

#[test]
fn omitted_length_resets_before_each_native_setup() -> TestResult {
    let source = BoundParameters::bind(
        ModelVariant::Bsim3V32,
        ParameterScope::Model,
        [("version", Text("3.2.4".to_owned())), ("lmlt", Real(1.2))],
    )?;
    let defaults = ModelDefaults::prepare_v32(&source, MosPolarity::Nmos, 300.15)?;
    let mut setup = ModelSetup::new(defaults, 300.15)?;
    let mut omitted = OccurrenceState::from_bound(BoundParameters::bind(
        ModelVariant::Bsim3V32,
        ParameterScope::Instance,
        [("w", Real(2e-6))],
    )?)?;
    let mut given = OccurrenceState::from_bound(BoundParameters::bind(
        ModelVariant::Bsim3V32,
        ParameterScope::Instance,
        [("w", Real(2e-6)), ("l", Real(5e-6))],
    )?)?;
    for native_given in [7.2e-6, 8.64e-6, 1.0368e-5] {
        omitted = omitted.next_setup(setup.defaults())?;
        given = given.next_setup(setup.defaults())?;
        close(
            setup.prepare_v32_instance(&omitted)?.reported_length(),
            7.2e-6,
            1e-14,
            0.,
            "default LMLT sequence",
            "L",
        );
        close(
            setup.prepare_v32_instance(&given)?.reported_length(),
            native_given,
            1e-14,
            0.,
            "explicit LMLT sequence",
            "L",
        );
    }
    Ok(())
}
