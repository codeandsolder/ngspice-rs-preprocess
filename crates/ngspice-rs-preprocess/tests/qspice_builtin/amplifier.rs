//! Source amplifier occurrence binding and qualified material defaults.
use super::{linker, near, prepare_library};
use anyhow::{Context, Result, bail, ensure};
use model_normalize_ngspice::{
    linked_source::RootKind,
    qspice::{
        Feature, Unsupported,
        builtin_device::{AmplifierCurrentLimit, AmplifierDriveLaw, BuiltinPort, builtin_devices},
    },
};
use model_preprocess_command::WorkBudget;
use std::fs;

fn complementary(law: AmplifierDriveLaw) -> Result<([Option<AmplifierCurrentLimit>; 2], f64)> {
    match law {
        AmplifierDriveLaw::Complementary { limits, crossover } => Ok((limits, crossover)),
        AmplifierDriveLaw::PoleLimited { .. } => bail!("expected ordinary complementary law"),
    }
}

#[test]
fn amplifier_material_binds_independent_occurrences_and_aliases() -> Result<()> {
    use model_normalize_ngspice::qspice::builtin_device::{AmplifierKind, AmplifierParameter as P};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    fs::write(
        &root,
        "\u{feff}.subckt amp dd ss out inn inp mp mm inn2 inp2 en g=.01 limit=.005\nÃG dd ss out inn inp mp mm inn2 inp2 en ¥ ¥ ¥ ¥ ¥ ¥ MULTGMAMP GM={g} IOUT=2m ISRC={limit} ISRCKNEE=.1 VCROSS=.1 VDSAT=.7 VDSAT1=.2 VOS1=.01 VOS2=-.02 VINLOW=0 VINLOWKNEE=-.2 VOUTMIN=0 ROUT=-100 IC=.25 FT=10k CAPINCM=2p CAPINNM=3p EN=1n IN=5p M=3 TEMP=85\n.ends amp\n",
    )?;
    let linked = linker().link(&root)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected one amplifier");
    };
    let recipe = device.amplifier_recipe(&budget)?;
    for (gm, limit, cross, knee) in [
        (0.01, 0.005, 0.00001, 0.001),
        (-0.02, 0.0001, 0.000001, 0.0001),
        (0.005, -0.003, 0.000005, 0.0005),
    ] {
        let bound = recipe.resolve(
            &mut |name: &str| match name {
                "g" => Ok(gm),
                "limit" => Ok(limit),
                _ => bail!("unexpected parameter {name}"),
            },
            &budget,
        )?;
        assert_eq!(
            bound.layout.kind,
            AmplifierKind::MultiplyingTransconductance
        );
        assert_eq!(bound.layout.inverting, &BuiltinPort::Node("inn".into()));
        assert_eq!(bound.layout.noninverting, &BuiltinPort::Node("inp".into()));
        assert_eq!(
            bound.layout.multiply_positive,
            &BuiltinPort::Node("mp".into())
        );
        assert_eq!(
            bound.layout.multiply_negative,
            &BuiltinPort::Node("mm".into())
        );
        assert_eq!(
            bound.layout.inverting_secondary,
            &BuiltinPort::Node("inn2".into())
        );
        assert_eq!(
            bound.layout.noninverting_secondary,
            &BuiltinPort::Node("inp2".into())
        );
        assert_eq!(bound.layout.enable, &BuiltinPort::Node("en".into()));
        assert!(
            bound
                .layout
                .reserved
                .iter()
                .all(|port| *port == BuiltinPort::Unassigned)
        );
        let settings = bound.parameters.multgm_settings()?;
        near(settings.drive.transconductance * settings.polarity, gm);
        let (limits, crossover) = complementary(settings.drive.law)?;
        near(crossover, cross);
        near(settings.drive.compliance[0], 0.2);
        near(settings.drive.compliance[1], 0.2);
        for branch in limits {
            let branch = branch.context("missing measured current limit")?;
            near(branch.maximum, limit.abs());
            near(branch.knee, knee);
        }
        let low = settings
            .control
            .input_low
            .context("missing explicit zero input limit")?;
        assert_eq!(low.offset, 0.);
        near(low.knee, 0.2);
        assert!(settings.control.input_high.is_none());
        assert_eq!(settings.control.output_low, Some(0.));
        assert_eq!(settings.control.initial, Some(0.25));
        assert_eq!(settings.control.threshold, None);
        near(settings.control.input_offset, 0.01);
        near(settings.control.multiply_offset, -0.02);
        near(settings.drive.leakage(1e-8)?, -0.005 + 1e-11);
        assert!(settings.drive.leakage(-1.).is_err());
        near(bound.parameters.attributes()[&P::Bandwidth], 10_000.);
        near(bound.parameters.attributes()[&P::CapInputCommon], 2e-12);
        near(
            bound.parameters.attributes()[&P::CapInputDifferential],
            3e-12,
        );
        near(bound.parameters.attributes()[&P::VoltageNoise], 1e-9);
        near(bound.parameters.attributes()[&P::CurrentNoise], 5e-12);
        assert_eq!(bound.parameters.attributes()[&P::Multiplicity], 3.);
        assert_eq!(bound.parameters.attributes()[&P::Temperature], 85.);
    }
    assert!(prepare_library(&root).is_err());
    Ok(())
}

#[test]
fn amplifier_measured_defaults_keep_absent_and_explicit_zero_distinct() -> Result<()> {
    use model_normalize_ngspice::qspice::builtin_device::{AmplifierKind, AmplifierParameter as P};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    let cases = [
        ("GM=.01", [0.5, 0.5], 0.00001, false),
        ("GM=.01 VDSAT=-.2 VCROSS=0", [0.2, 0.2], 0.00001, false),
        (
            "GM=.01 VDSAT1=.2 VDSAT=.4 VCROSS=.1",
            [0.4, 0.4],
            0.0005,
            false,
        ),
        (
            "GM=.01 VDSAT1=.2 VDSAT2=.1 VCROSS=-.1",
            [0.2, 0.1],
            0.0005,
            false,
        ),
        ("GM=.01 ISNK=.005 ISNKKNEE=0", [0.5, 0.5], 0., true),
    ];
    for (attributes, compliance, cross, sink_limited) in cases {
        fs::write(
            &root,
            format!("\u{feff}ÃG dd 0 out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ MULTGMAMP {attributes}\n"),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected one amplifier");
        };
        let bound = device.amplifier_recipe(&budget)?;
        let bound = bound.resolve(
            &mut |name: &str| bail!("unexpected parameter {name}"),
            &budget,
        )?;
        let settings = bound.parameters.multgm_settings()?;
        assert_eq!(settings.drive.compliance, compliance);
        let (limits, crossover) = complementary(settings.drive.law)?;
        near(crossover, cross);
        assert!(limits[0].is_none());
        assert_eq!(limits[1].is_some(), sink_limited);
        assert_eq!(bound.layout.multiply_positive, &BuiltinPort::Unassigned);
        assert_eq!(bound.layout.multiply_negative, &BuiltinPort::Unassigned);
        assert!(settings.control.input_low.is_none());
        assert!(settings.control.input_high.is_none());
    }
    fs::write(
        &root,
        "\u{feff}ÃG dd 0 out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ RROPAMP AVOL=1000 GBW=100k RLOAD=1k PHI=60 CMILLER=10p SLEW=1Meg ZX=20\n",
    )?;
    let linked = linker().link(&root)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected one amplifier");
    };
    let recipe = device.amplifier_recipe(&budget)?;
    let bound = recipe.resolve(
        &mut |name: &str| bail!("unexpected parameter {name}"),
        &budget,
    )?;
    assert_eq!(bound.layout.kind, AmplifierKind::RailToRailOpAmp);
    assert_eq!(bound.parameters.attributes()[&P::OpenLoopGain], 1000.);
    assert_eq!(bound.parameters.attributes()[&P::GainBandwidth], 100_000.);
    assert_eq!(bound.parameters.attributes()[&P::PhaseMargin], 60.);
    near(bound.parameters.attributes()[&P::CapMiller], 10e-12);
    assert!(bound.parameters.multgm_settings().is_err());
    assert!(prepare_library(&root).is_err());
    Ok(())
}

#[test]
fn amplifier_invalid_material_and_grammar_keep_source_diagnostics() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    for (ports, selector, attributes) in [
        ("dd ss out inn inp", "MULTGMAMP", "GM=0"),
        ("dd ss out inn inp", "MULTGMAMP", ""),
        ("dd ss out inn inp", "MULTGMAMP", "GM=missing"),
        ("dd ss out inn inp", "MULTGMAMP", "GM=1 GAIN=3"),
        ("dd ss out inn inp", "MULTGMAMP", "GM=1 AVOL=2"),
        ("dd ss out inn inp", "RROPAMP", "GBW=1 2"),
        ("dd ss out ¥ inp", "MULTGMAMP", "GM=1"),
    ] {
        fs::write(
            &root,
            format!("\u{feff}ÃG {ports} ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ {selector} {attributes}\n"),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected one amplifier");
        };
        let error = device
            .amplifier_recipe(&budget)
            .and_then(|recipe| {
                recipe
                    .resolve(&mut |name: &str| bail!("unknown parameter {name}"), &budget)
                    .map(|_| ())
            })
            .err()
            .context("invalid amplifier accepted")?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .context("missing physical source diagnostic")?;
        assert_eq!(diagnostic.path, root.canonicalize()?);
        assert_eq!(diagnostic.line, 1);
        assert_eq!(diagnostic.feature, Feature::ModelLaw);
    }
    Ok(())
}

#[test]
fn amplifier_explicit_zero_limits_distinguish_disabled_and_unlimited_branches() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    let cases = [
        ("ISRC=0", [None, None]),
        ("ISRC=0 ISNK=0", [None, None]),
        ("ISRC=.005", [Some(0.005), Some(0.005)]),
        ("ISRC=.005 ISNK=0", [Some(0.005), Some(0.)]),
        ("ISRC=0 ISNK=.005", [Some(0.), Some(0.005)]),
        ("ISNK=.005", [None, Some(0.005)]),
    ];
    for (attributes, expected) in cases {
        fs::write(
            &root,
            format!(
                "\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ MULTGMAMP GM=.01 {attributes}\n"
            ),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected amplifier");
        };
        let recipe = device.amplifier_recipe(&budget)?;
        let bound = recipe.resolve(
            &mut |name: &str| bail!("unexpected parameter {name}"),
            &budget,
        )?;
        let settings = bound.parameters.multgm_settings()?;
        let (limits, crossover) = complementary(settings.drive.law)?;
        assert_eq!(
            limits.map(|limit| limit.map(|limit| limit.maximum)),
            expected
        );
        if expected.contains(&Some(0.)) {
            assert_eq!(crossover, 0.);
        }
    }
    Ok(())
}

#[test]
fn amplifier_input_network_distinguishes_direct_and_buffered_capacitances() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    for (attributes, buffered, rail, differential, output) in [
        ("", false, 0., 0., [0., 0.]),
        (
            "CAPINCM=2n CAPINNM=3n FT=0",
            false,
            0.5e-9,
            2.5e-9,
            [0., 0.],
        ),
        (
            "CAPINCM=2n CAPINNM=3n FT=-100k",
            false,
            0.5e-9,
            2.5e-9,
            [0., 0.],
        ),
        ("CAPINCM=2n CAPINNM=.5n FT=100k", true, 0.5e-9, 0., [0., 0.]),
        (
            "CAPINCM=2u CAPINNM=3u FT=100k CAPVDD=4n CAPVSS=5n",
            true,
            0.5e-6,
            2.5e-6,
            [4e-9, 5e-9],
        ),
        (
            "CAPINNM=3n FT=100k CAPVDD=-4n CAPVSS=-5n",
            true,
            0.,
            3e-9,
            [0., 0.],
        ),
    ] {
        fs::write(
            &root,
            format!(
                "\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ MULTGMAMP GM=.01 {attributes}\n"
            ),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected amplifier");
        };
        let recipe = device.amplifier_recipe(&budget)?;
        let bound = recipe.resolve(
            &mut |name: &str| bail!("unexpected parameter {name}"),
            &budget,
        )?;
        let settings = bound.parameters.multgm_settings()?;
        near(settings.input_network.rail, rail);
        near(settings.input_network.differential, differential);
        assert_eq!(settings.input_network.ft_pole.is_some(), buffered);
        if let Some(cap) = settings.input_network.ft_pole {
            near(cap, 1. / (std::f64::consts::TAU * 100_000.));
        }
        for (actual, expected) in settings.output_capacitance.into_iter().zip(output) {
            near(actual, expected);
        }
    }
    for attributes in [
        "CAPINCM=2n",
        "CAPINCM=2n CAPINNM=.49n",
        "CAPINCM=-2n CAPINNM=3n",
        "CAPINNM=-3n",
    ] {
        fs::write(
            &root,
            format!(
                "\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ MULTGMAMP GM=.01 {attributes}\n"
            ),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected amplifier");
        };
        let recipe = device.amplifier_recipe(&budget)?;
        let error = recipe
            .resolve(
                &mut |name: &str| bail!("unexpected parameter {name}"),
                &budget,
            )
            .err()
            .context("invalid input capacitance accepted")?;
        assert_eq!(
            error
                .downcast_ref::<Unsupported>()
                .context("missing physical diagnostic")?
                .feature,
            Feature::ModelLaw
        );
    }
    Ok(())
}

#[test]
fn rropamp_stage_material_and_phase_compensation_match_reference() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    let cases = [
        ("", 1e6, 5e6, 2000., 10_000., 100., 1e-12, None),
        (
            "AVOL=-1 GBW=0 RLOAD=-1 ROUT=0 ZX=-1 CMILLER=0",
            1e6,
            5e6,
            2000.,
            10_000.,
            100.,
            1e-12,
            None,
        ),
        (
            "AVOL=1000 GBW=100k RLOAD=1k PHI=90",
            1000.,
            1e5,
            1000.,
            10_000.,
            100.,
            1e-12,
            Some(0.0001858802989),
        ),
        (
            "AVOL=1000 GBW=100k RLOAD=1k PHI=60",
            1000.,
            1e5,
            1000.,
            10_000.,
            100.,
            1e-12,
            Some(0.1039957538),
        ),
        (
            "AVOL=1000 GBW=100k RLOAD=1k PHI=45",
            1000.,
            1e5,
            1000.,
            10_000.,
            100.,
            1e-12,
            Some(0.1529059112),
        ),
        (
            "AVOL=1000 GBW=100k RLOAD=1k PHI=-80",
            1000.,
            1e5,
            1000.,
            10_000.,
            100.,
            1e-12,
            Some(0.3979082263),
        ),
        (
            "AVOL=1000 GBW=100k RLOAD=1k PHI=120",
            1000.,
            1e5,
            1000.,
            10_000.,
            100.,
            1e-12,
            None,
        ),
        (
            "AVOL=20 GBW=1k RLOAD=10k ROUT=500 ZX=10 CMILLER=1n PHI=60",
            20.,
            1e3,
            10_000.,
            500.,
            10.,
            1e-9,
            Some(0.113414681),
        ),
        (
            "AVOL=2000 GBW=100k RLOAD=10k ROUT=10k ZX=1k CMILLER=10n PHI=0",
            2000.,
            1e5,
            10_000.,
            10_000.,
            1000.,
            1e-8,
            Some(0.02541971378),
        ),
    ];
    for (attributes, avol, bandwidth, load, rout, zx, miller, reference_phase) in cases {
        fs::write(
            &root,
            format!("\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ RROPAMP {attributes}\n"),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected amplifier");
        };
        let recipe = device.amplifier_recipe(&budget)?;
        let bound = recipe.resolve(
            &mut |name: &str| bail!("unexpected parameter {name}"),
            &budget,
        )?;
        let settings = bound.parameters.rropamp_settings()?;
        near(settings.miller_capacitance, miller);
        near(settings.output_stage.passive_shunt, 0.5 / rout);
        let gl = 1. / load + 1. / rout;
        let gm2 = 1. / zx - gl;
        near(settings.output_stage.transconductance, gm2);
        near(
            settings.input_stage.transconductance,
            std::f64::consts::TAU * bandwidth * miller / (zx * gm2),
        );
        near(
            settings.input_stage.passive_shunt * 2.,
            settings.input_stage.transconductance * gm2 / (avol * gl),
        );
        near(settings.output_capacitance[0], 0.);
        near(settings.output_capacitance[1], 0.01 * miller);
        match (settings.phase_time, reference_phase) {
            (Some(time), Some(reference)) => {
                let normalized = time * std::f64::consts::TAU * bandwidth;
                // The independent source computes the phase scale to
                // finite precision; the reconstructed transfer differs
                // by less than 8e-8 over the measured frequency range.
                assert!((normalized - reference).abs() <= 1e-7 * reference);
            }
            (None, None) => {}
            _ => bail!("unexpected phase topology for {attributes}"),
        }
    }
    fs::write(
        &root,
        "\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ RROPAMP FT=100k GM=.01 CAPINCM=2n CAPINNM=3n CAPVDD=4p CAPVSS=0\n",
    )?;
    let linked = linker().link(&root)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected amplifier");
    };
    let recipe = device.amplifier_recipe(&budget)?;
    let bound = recipe.resolve(
        &mut |name: &str| bail!("unexpected parameter {name}"),
        &budget,
    )?;
    let settings = bound.parameters.rropamp_settings()?;
    near(settings.input_network.rail, 0.5e-9);
    near(settings.input_network.differential, 2.5e-9);
    near(
        settings
            .input_network
            .ft_pole
            .context("missing input pole")?,
        1. / (std::f64::consts::TAU * 1e5),
    );
    near(settings.output_capacitance[0], 4e-12);
    assert_eq!(settings.output_capacitance[1], 0.);
    Ok(())
}

#[test]
fn amplifier_noise_amplitudes_and_signed_corners_bind_per_occurrence() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    for (selector, required) in [("MULTGMAMP", "GM=.01"), ("RROPAMP", "AVOL=1000")] {
        fs::write(
            &root,
            format!(
                "\u{feff}.subckt amp dd ss out inn inp e=1n i=1p c=1k\nÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ {selector} {required} EN={{e}} ENK={{c}} IN={{i}} INK=-1k INF=2p M=3 TEMP=85\n.ends amp\n"
            ),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected amplifier");
        };
        let recipe = device.amplifier_recipe(&budget)?;
        for (en, inoise, corner) in [(1e-9, 1e-12, 1000.), (-1e-9, -1e-12, -1000.), (0., 0., 0.)] {
            let bound = recipe.resolve(
                &mut |name: &str| match name {
                    "e" => Ok(en),
                    "i" => Ok(inoise),
                    "c" => Ok(corner),
                    _ => bail!("unexpected parameter {name}"),
                },
                &budget,
            )?;
            let noise = bound.parameters.noise();
            near(noise.voltage, en.max(0.));
            near(noise.current, inoise.max(0.));
            assert_eq!(noise.voltage_corner, corner);
            assert_eq!(noise.current_corner, -1000.);
            near(noise.common_current, 2e-12);
        }
    }
    Ok(())
}

#[test]
fn rropamp_slew_and_output_limits_share_the_complementary_driver_material() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    fs::write(
        &root,
        "\u{feff}.subckt amp dd ss out inn inp sr=10k\nÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ RROPAMP AVOL=1000 GBW=100k RLOAD=1k ROUT=10k SLEW={sr} VDSAT1=.2 VDSAT2=.8 VCROSS=.1 ISRC=.001 ISNK=.0005 ISRCKNEE=.02 ISNKKNEE=.03 VOS1=.001 VOS2=.1 IC=.25 UVLO=6 REF=1.5 VOUTMAX=4 VOUTMIN=1\n.ends amp\n",
    )?;
    let linked = linker().link(&root)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected amplifier");
    };
    let recipe = device.amplifier_recipe(&budget)?;
    for slew in [1000., 10_000., 100_000., 0., -1000.] {
        let bound = recipe.resolve(
            &mut |name: &str| {
                ensure!(name == "sr", "unexpected parameter {name}");
                Ok(slew)
            },
            &budget,
        )?;
        let settings = bound.parameters.rropamp_settings()?;
        let first = settings.input_stage;
        let second = settings.output_stage;
        near(first.compliance[0], 0.05);
        near(first.compliance[1], 0.2);
        near(second.compliance[0], 0.2);
        near(second.compliance[1], 0.8);
        let gm1 = std::f64::consts::TAU * 1e-7 / (100. * 0.0089);
        near(first.transconductance, gm1);
        near(second.transconductance, 0.0089);
        near(
            first.leakage(1e-8)?,
            gm1 * 0.0089 / (1000. * 0.0011) * 0.5 + 1e-11,
        );
        near(second.leakage(1e-8)?, 0.00005 + 1e-11);
        let effective_slew = if slew > 0. { slew } else { 5e6 };
        let maximum = 1e-12 * effective_slew / (100. * 0.0089);
        let knee = maximum.min(gm1 * 0.1);
        let (limits, crossover) = complementary(first.law)?;
        for limit in limits {
            let limit = limit.context("missing slew current limit")?;
            near(limit.maximum, maximum);
            near(limit.knee, knee);
        }
        near(crossover, (gm1 * 0.001).min(0.01 * knee));
        let (limits, crossover) = complementary(second.law)?;
        let source = limits[0].context("missing output source limit")?;
        let sink = limits[1].context("missing output sink limit")?;
        near(source.maximum, 0.001);
        near(sink.maximum, 0.0005);
        near(source.knee, 0.0089 * 0.02);
        near(sink.knee, 0.0089 * 0.03);
        near(crossover, 0.01 * source.knee);
        let control = settings.control;
        near(control.input_offset, -0.001);
        near(control.multiply_offset, 0.1);
        assert_eq!(control.initial, Some(0.25));
        assert_eq!(control.threshold, Some(1.5));
        assert_eq!(control.minimum_supply, 6.);
        assert_eq!(control.output_low, Some(1.));
        assert_eq!(control.output_high, Some(4.));
    }
    Ok(())
}

#[test]
fn rropamp_negative_derived_gain_preserves_pole_limited_stage_and_phase() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    let budget = WorkBudget::default();
    for (zx, phase, normalized_time) in [
        (501., None, None),
        (501., Some(90.), Some(0.0314085457833)),
        (550., Some(45.), Some(0.153535591968)),
        (1000., Some(60.), Some(0.104130888494)),
        (2000., Some(-55.), Some(0.397908226285)),
        (2000., Some(120.), None),
    ] {
        for slew in ["", "SLEW=0", "SLEW=-10k", "SLEW=5Meg", "SLEW=10k"] {
            let phase = phase.map_or_else(String::new, |value| format!("PHI={value}"));
            fs::write(
                &root,
                format!(
                    "\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ RROPAMP AVOL=1000 GBW=100k RLOAD=1k ROUT=1k ZX={zx} {phase} {slew}\n"
                ),
            )?;
            let linked = linker().link(&root)?;
            let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
            let [device] = devices.as_slice() else {
                bail!("expected amplifier");
            };
            let recipe = device.amplifier_recipe(&budget)?;
            let bound = recipe.resolve(
                &mut |name: &str| bail!("unexpected parameter {name}"),
                &budget,
            )?;
            let settings = bound.parameters.rropamp_settings()?;
            assert_eq!(settings.polarity, -1.);
            let magnitude = 0.002 - 1. / zx;
            let gm1 = std::f64::consts::TAU * 1e-7 / (zx * magnitude);
            near(settings.input_stage.transconductance, gm1);
            near(settings.output_stage.transconductance, magnitude);
            near(
                settings.input_stage.passive_shunt * 2.,
                gm1 * magnitude / 2.,
            );
            let AmplifierDriveLaw::PoleLimited {
                pole,
                negative_cutoff,
            } = settings.input_stage.law
            else {
                bail!("expected signed pole limiter");
            };
            let effective_slew = if slew == "SLEW=10k" { 10_000. } else { 5e6 };
            near(pole, 1e-12 * effective_slew / (zx * magnitude));
            near(negative_cutoff, 0.01 * pole);
            let (limits, crossover) = complementary(settings.output_stage.law)?;
            assert_eq!(limits, [None, None]);
            near(crossover, magnitude * 0.001);
            match (settings.phase_time, normalized_time) {
                (Some(time), Some(reference)) => {
                    let normalized = time * std::f64::consts::TAU * 100_000.;
                    assert!((normalized - reference).abs() <= 1e-7 * reference);
                }
                (None, None) => {}
                _ => bail!("unexpected negative-gain phase topology"),
            }
        }
    }
    fs::write(
        &root,
        "\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ RROPAMP RLOAD=1k ROUT=1k ZX=500\n",
    )?;
    let linked = linker().link(&root)?;
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected amplifier");
    };
    let recipe = device.amplifier_recipe(&budget)?;
    let bound = recipe.resolve(
        &mut |name: &str| bail!("unexpected parameter {name}"),
        &budget,
    )?;
    assert!(bound.parameters.rropamp_settings().is_err());
    Ok(())
}

#[test]
fn amplifier_event_tolerance_is_optional_and_bound_per_occurrence() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    let budget = WorkBudget::default();
    for (selector, required) in [("MULTGMAMP", "GM=.01"), ("RROPAMP", "AVOL=1000")] {
        fs::write(
            &root,
            format!(
                "\u{feff}.subckt amp dd ss out inn inp en t=1n\nÃG dd ss out inn inp ¥ ¥ ¥ ¥ en ¥ ¥ ¥ ¥ ¥ ¥ {selector} {required} TTOL={{t}} REF=2.5 UVLO=2.5\n.ends amp\n"
            ),
        )?;
        let linked = linker().link(&root)?;
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected amplifier");
        };
        let recipe = device.amplifier_recipe(&budget)?;
        for (t, expected) in [
            (1e-9, Some(1e-9)),
            (100e-9, Some(100e-9)),
            (0., None),
            (-1e-6, None),
        ] {
            let bound = recipe.resolve(
                &mut |name: &str| {
                    ensure!(name == "t", "unexpected parameter {name}");
                    Ok(t)
                },
                &budget,
            )?;
            let control = if selector == "MULTGMAMP" {
                bound.parameters.multgm_settings()?.control
            } else {
                bound.parameters.rropamp_settings()?.control
            };
            assert_eq!(control.time_tolerance, expected);
            assert_eq!(control.threshold, Some(2.5));
            assert_eq!(control.minimum_supply, 2.5);
        }
    }
    Ok(())
}

#[test]
fn amplifier_secondary_selection_and_upper_limit_are_family_specific() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    let budget = WorkBudget::default();
    for (selector, required, crossed) in [
        ("MULTGMAMP", "GM=.01", false),
        ("RROPAMP", "AVOL=1000", true),
    ] {
        fs::write(
            &root,
            format!(
                "\u{feff}ÃG dd ss out inn inp ¥ ¥ inn2 inp2 ¥ ¥ ¥ ¥ ¥ ¥ ¥ {selector} {required} VINLOW=0 VINHIGH=.1 VINHIGHKNEE=.02\n"
            ),
        )?;
        let linked = linker().link(&root)?;
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected amplifier");
        };
        let bound = device.amplifier_recipe(&budget)?.resolve(
            &mut |name: &str| bail!("unexpected parameter {name}"),
            &budget,
        )?;
        let [
            [positive, secondary_positive],
            [negative, secondary_negative],
        ] = bound.layout.differential_candidates();
        assert_eq!(positive, &BuiltinPort::Node("inp".into()));
        assert_eq!(negative, &BuiltinPort::Node("inn".into()));
        assert_eq!(
            secondary_positive,
            &BuiltinPort::Node(if crossed { "inn2" } else { "inp2" }.into())
        );
        assert_eq!(
            secondary_negative,
            &BuiltinPort::Node(if crossed { "inp2" } else { "inn2" }.into())
        );
        let control = if crossed {
            bound.parameters.rropamp_settings()?.control
        } else {
            bound.parameters.multgm_settings()?.control
        };
        assert_eq!(control.input_low.context("missing lower limit")?.offset, 0.);
        if crossed {
            assert!(control.input_high.is_none());
        } else {
            let high = control.input_high.context("missing upper limit")?;
            near(high.offset, 0.1);
            near(high.knee, 0.02);
        }
    }
    Ok(())
}

#[test]
fn numeric_amplifier_occurrence_preparation_does_not_require_a_declaration() -> Result<()> {
    use model_normalize_ngspice::qspice::builtin_device::{
        AmplifierKind as K, AmplifierMaterial, AmplifierParameter as P, AmplifierParameters,
    };
    use std::collections::BTreeMap;
    let attributes = BTreeMap::from([
        (P::Transconductance, -0.02),
        (P::OutputResistance, -100.),
        (P::SourceLimit, 0.001),
        (P::SinkLimit, 0.),
        (P::InputOffset, 0.05),
        (P::VoltageNoise, 1e-9),
    ]);
    let numeric = AmplifierParameters::new(K::MultiplyingTransconductance, attributes.clone())?;
    for &key in attributes.keys() {
        assert_eq!(
            P::from_name(key.name(), K::MultiplyingTransconductance)?,
            key
        );
    }
    assert_eq!(
        P::from_name("IOUT", K::MultiplyingTransconductance)?,
        P::SourceLimit
    );
    assert_eq!(
        P::from_name("VDSAT1", K::MultiplyingTransconductance)?,
        P::SourceCompliance
    );
    let AmplifierMaterial::Multiplying(material) = numeric.prepare()? else {
        bail!("wrong amplifier topology");
    };
    assert_eq!(material.polarity, -1.);
    assert_eq!(material.drive.transconductance, 0.02);
    assert_eq!(numeric.noise().voltage, 1e-9);
    assert!(
        AmplifierParameters::new(
            K::MultiplyingTransconductance,
            BTreeMap::from([(P::PhaseMargin, 60.)])
        )
        .is_err()
    );
    assert!(
        AmplifierParameters::new(
            K::RailToRailOpAmp,
            BTreeMap::from([(P::OpenLoopGain, f64::NAN)])
        )
        .is_err()
    );
    let miller = AmplifierParameters::new(K::RailToRailOpAmp, BTreeMap::new())?;
    assert!(matches!(miller.prepare()?, AmplifierMaterial::Miller(_)));
    Ok(())
}
