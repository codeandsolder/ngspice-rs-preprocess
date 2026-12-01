//! Independent circuit-law witnesses for the QSPICE source adapter.
use anyhow::{Context, Result, bail, ensure};
use model_normalize_ngspice::qspice::{Feature, Unsupported};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, Options, PreparedBundle, Provenance, Request, SourceInput, prepare,
};
use std::{fs, path::Path, process::Command};

fn prepare_file(
    path: &Path,
    format: InputFormat,
    search_paths: Vec<std::path::PathBuf>,
) -> Result<PreparedBundle> {
    prepare(
        &Request {
            format,
            input: SourceInput::File(path.to_owned()),
            libraries: Vec::new(),
            search_paths,
        },
        &Options::default(),
        &Cancellation::default(),
    )
}

#[test]
fn whole_file_nested_section_and_physical_provenance() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("deck.cir");
    let models = dir.path().join("models");
    fs::create_dir(&models)?;
    let part = models.join("part.lib");
    fs::write(
        &part,
        b".lib slow\nRbad a b 9k\n.endl slow\n.lib fast\n.lib nested.lib\n.endl fast\n",
    )?;
    fs::write(models.join("nested.lib"), b".subckt coil a b\r\nL1 a b 1m\r\n+ Rpar = 0\r\n+ Rser=0 ; ideal winding\r\n.ends coil\r\n.end\r\n")?;
    fs::write(&root, b"* QSPICE circuit\n.lib models\\part.lib fast\nV1 a 0 1\nX1 a b coil\nR1 b 0 10\n.libpath models\n.op\n.end\n")?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(!text.contains("Rbad"));
    assert!(!text.contains("Rpar"));
    assert!(!text.contains("Rser"));
    assert!(text.contains("ideal winding"));
    assert!(text.contains("L1 a b 1m"));
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        bail!("missing source map");
    };
    assert_eq!(lines.len(), text.lines().count());
    let nested = models.join("nested.lib").canonicalize()?;
    for (line, origin) in text.lines().zip(lines) {
        if line.contains("L1 a b") {
            assert_eq!(origin.source, nested);
            assert_eq!(origin.line, 2);
        }
        if line.contains("ideal winding") {
            assert_eq!(origin.source, nested);
            assert_eq!(origin.line, 4);
        }
    }
    assert!(prepare_file(&root, InputFormat::NativeDeck, Vec::new()).is_err());
    Ok(())
}

#[test]
fn diagnostics_preserve_original_resource_and_line() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("deck.cir");
    let part = dir.path().join("part.lib");
    fs::write(&root, b"Title\n.lib part.lib\n.end\n")?;
    for (content, feature) in [
        (
            &b"* comment\nL1 a b 1u Rpar=1k Rser=\n"[..],
            Feature::PassiveParasitics,
        ),
        (
            &b"* comment\n.model d1 D(Ron=1 Vfwd=0.3)\n"[..],
            Feature::ModelLaw,
        ),
        (
            &b"* comment\n.model sw1 SW(Ron=1 Vh=-0.3)\n"[..],
            Feature::ModelLaw,
        ),
        (
            &b"* comment\n\xa5dev a b model\n"[..],
            Feature::SpecialDevice,
        ),
        (
            "* comment\n¥dev a b model\n".as_bytes(),
            Feature::SpecialDevice,
        ),
        (&b"* comment\n.libpath models\n"[..], Feature::Directive),
        (
            &b"* comment\n* undefined \x81\n"[..],
            Feature::SourceEncoding,
        ),
        (&b"* comment\n.tran -1m\n"[..], Feature::TransientTiming),
    ] {
        fs::write(&part, content)?;
        let error = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())
            .err()
            .context("unsupported input accepted")?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .with_context(|| format!("missing structured diagnostic: {error:#}"))?;
        assert_eq!(diagnostic.feature, feature);
        assert_eq!(diagnostic.path, part.canonicalize()?);
        assert_eq!(diagnostic.line, 2);
    }
    let schematic = dir.path().join("project.qsch");
    fs::write(&schematic, b"not a circuit deck")?;
    let error = prepare_file(&schematic, InputFormat::QspiceDeck, Vec::new())
        .err()
        .context("schematic accepted")?;
    assert_eq!(
        error
            .downcast_ref::<Unsupported>()
            .context("missing resource diagnostic")?
            .feature,
        Feature::NonTextResource
    );
    Ok(())
}

#[test]
fn root_search_order_and_legacy_encoding() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("deck.cir");
    let first = dir.path().join("first dir");
    let second = dir.path().join("second");
    fs::create_dir(&first)?;
    fs::create_dir(&second)?;
    fs::write(
        first.join("part.lib"),
        b"* legacy \x95\n.model d\x95x D(IS=1e-18)\n",
    )?;
    fs::write(second.join("part.lib"), b".model wrong D\n")?;
    fs::write(&root, b"* legacy title \x95\n.lib part.lib\nV1 a 0 1\nD1 a 0 d\x95x\n.libpath \"first dir\"\n.libpath second\n.op\n.end\n")?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(text.starts_with("* legacy title •\n"));
    assert!(text.contains(".model d•x D(IS=1e-18)"));
    assert!(text.contains("D1 a 0 d•x"));
    assert!(!text.contains(".model wrong"));
    assert!(!text.lines().any(|line| line.starts_with(".libpath")));
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        bail!("missing source map");
    };
    assert_eq!(lines.len(), text.lines().count());
    fs::write(
        dir.path().join("part.lib"),
        b"\xef\xbb\xbf.model d\xe2\x80\xa2x D(IS=2e-18)\n",
    )?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(text.contains(".model d•x D(IS=2e-18)"));
    Ok(())
}

fn reference(dir: &Path, circuit: &str, control: &str) -> Result<Vec<Vec<f64>>> {
    let source = dir.join("source.cir");
    fs::write(&source, circuit)?;
    let bundle = prepare_file(&source, InputFormat::QspiceDeck, Vec::new())?;
    native_reference(dir, std::str::from_utf8(&bundle.primary.bytes)?, control)
}

fn native_reference(dir: &Path, deck: &str, control: &str) -> Result<Vec<Vec<f64>>> {
    let deck = deck.strip_suffix(".end\n").context("missing end")?;
    fs::write(
        dir.join("reference.cir"),
        format!(
            "{deck}.control\nset numdgt=17\nset wr_singlescale\n{control}\nquit\n.endc\n.end\n"
        ),
    )?;
    let output = Command::new("ngspice")
        .current_dir(dir)
        .args(["-b", "-n", "reference.cir"])
        .output()?;
    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    ensure!(
        output.status.success() && !log.to_ascii_lowercase().contains("error:"),
        "{log}"
    );
    fs::read_to_string(dir.join("witness.dat"))?
        .lines()
        .map(|line| {
            line.split_ascii_whitespace()
                .map(|field| Ok(field.parse::<f64>()?))
                .collect()
        })
        .collect()
}

#[test]
fn explicit_global_ideal_inductor_damping_preserves_scope_and_options() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(
        dir.path().join("coil.lib"),
        ".subckt coil a b Lval=1m\nLw a b {Lval}\n.ends coil\n",
    )?;
    fs::write(
        &root,
        "Title\n.lib coil.lib\nV1 a 0 AC 1\nX1 a b coil Lval=2m\nR1 b 0 10\n.option GMIN=1n\n+ LFT=0\n.ac lin 3 100 300\n.end\n",
    )?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    ensure!(!text.to_ascii_lowercase().contains("lft="), "{text}");
    ensure!(
        text.contains("GMIN=1n") && text.contains("Lw a b {Lval}"),
        "{text}"
    );
    // The prepared winding carries an independent bias-only resistance;
    // ngspice has no such coefficient. This explicit native circuit is the
    // independent AC witness (zero DC drive) rather than an ABI parser test.
    ensure!(text.contains("pn_bias_rseries_gmin=1"), "{text}");
    let rows = native_reference(
        dir.path(),
        "Title\nV1 a 0 AC 1\nLw a b 2m\nR1 b 0 10\n.option GMIN=1n\n.ac lin 3 100 300\n.end\n",
        "run\nwrdata witness.dat v(b)",
    )?;
    assert_eq!(rows.len(), 3);
    for row in rows {
        let [frequency, real, imaginary] = row.as_slice() else {
            bail!("invalid AC trace");
        };
        let x = std::f64::consts::TAU * frequency * 0.002 / 10.;
        let denominator = x.mul_add(x, 1.);
        ensure!((real - 1. / denominator).abs() < 1e-10, "{row:?}");
        ensure!((imaginary + x / denominator).abs() < 1e-10, "{row:?}");
    }
    Ok(())
}

#[test]
fn damping_option_does_not_override_written_shunt_or_timing_scope() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    for options in [".option LFT={frequency}", ".option LFT", ".option LFT=-1"] {
        fs::write(&root, format!("Title\nL1 a 0 1m\n{options}\n.end\n"))?;
        let error = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())
            .err()
            .context("unqualified LFT accepted")?;
        assert_eq!(
            error
                .downcast_ref::<Unsupported>()
                .context("missing diagnostic")?
                .feature,
            Feature::PassiveParasitics
        );
    }
    fs::write(&root, "Title\nL1 a 0 1m Rpar=1k\n.option LFT=0\n.end\n")?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    ensure!(
        text.contains("pn_rparallel=1k"),
        "explicit shunt lost: {text}"
    );
    ensure!(!text.to_ascii_lowercase().contains("lft="), "{text}");
    fs::write(
        &root,
        "Title\nL1 a 0 1m\n.option LFT=0 MAXSTEP=1u\n.tran 1m\n.end\n",
    )?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    ensure!(
        !text.contains("LFT=") && !text.contains("MAXSTEP="),
        "{text}"
    );
    ensure!(text.contains(".tran 1u 1m 0 1u"), "{text}");
    Ok(())
}

#[test]
fn damping_options_preserve_precedence_and_reject_unbound_losses() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    for (device, option) in [
        ("L1 a 0 1m", ".option LFT={1-1}"),
        ("L1 a 0 1m Rpar=0", ".option LFT=1k"),
        ("L1 a 0 1m", ".option LFT=0\n.option LFT=-0"),
    ] {
        fs::write(&root, format!("Title\n{device}\n{option}\n.end\n"))?;
        let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
        let text = std::str::from_utf8(&bundle.primary.bytes)?;
        ensure!(text.contains("L1 a 0 1m"), "{text}");
        ensure!(!text.to_ascii_lowercase().contains("lft="), "{text}");
    }
    for (device, option) in [
        ("L1 a 0 1m", ".option LFT=0\n.option LFT=1k"),
        ("L1 a 0 1m Q=10", ".option LFT=0"),
        ("L1 a 0 1m Qser=10", ".option LFT=0"),
    ] {
        fs::write(&root, format!("Title\n{device}\n{option}\n.end\n"))?;
        let error = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())
            .err()
            .context("unqualified loss law accepted")?;
        assert_eq!(
            error
                .downcast_ref::<Unsupported>()
                .context("missing diagnostic")?
                .feature,
            Feature::PassiveParasitics
        );
    }
    let lib = dir.path().join("source.lib");
    fs::write(
        &lib,
        ".option LFT=0\n.subckt coil a b\nL1 a b 1m\n.ends coil\n",
    )?;
    let error = prepare_file(&lib, InputFormat::QspiceLibrary, Vec::new())
        .err()
        .context("deck-wide option discarded from standalone library")?;
    assert_eq!(
        error
            .downcast_ref::<Unsupported>()
            .context("missing diagnostic")?
            .feature,
        Feature::PassiveParasitics
    );
    Ok(())
}

#[test]
fn native_reference_matches_dc_ac_and_transient_laws() -> Result<()> {
    let dir = tempfile::tempdir()?;
    fs::write(
        dir.path().join("divider.lib"),
        b".subckt divider a b\nR1 a b 1k\nR2 b 0 1k\n.ends divider\n",
    )?;
    let rows = reference(
        dir.path(),
        "* divider\n.lib divider.lib\nV1 a 0 2\nX1 a b divider\n.dc V1 0 2 0.5\n.end\n",
        "run\nwrdata witness.dat v(b)",
    )?;
    assert_eq!(rows.len(), 5);
    for row in rows {
        let [voltage, output] = row.as_slice() else {
            bail!("invalid DC trace");
        };
        ensure!((output - voltage * 0.5).abs() < 1e-10, "DC: {row:?}");
    }
    let source = dir.path().join("winding.cir");
    fs::write(
        &source,
        "* RL lowpass\nV1 a 0 AC 1\nL1 a b 1m Rpar=0 Rser=0\nR1 b 0 10\n.ac lin 9 100 8100\n.end\n",
    )?;
    let bundle = prepare_file(&source, InputFormat::QspiceDeck, Vec::new())?;
    let prepared = std::str::from_utf8(&bundle.primary.bytes)?;
    ensure!(
        prepared.contains("L1 a b 1m pn_bias_rseries_gmin=1"),
        "{prepared}"
    );
    // The independent C reference has zero DC drive, so its ideal winding
    // is electrically equivalent for this AC measurement. The prepared
    // coefficient itself is exercised by the measured-deck replay example.
    let rows = native_reference(
        dir.path(),
        "* RL lowpass\nV1 a 0 AC 1\nL1 a b 1m\nR1 b 0 10\n.ac lin 9 100 8100\n.end\n",
        "run\nwrdata witness.dat v(b)",
    )?;
    assert_eq!(rows.len(), 9);
    for row in rows {
        let [frequency, real, imag] = row.as_slice() else {
            bail!("invalid AC trace");
        };
        let x = std::f64::consts::TAU * frequency * 0.001 / 10.;
        let denominator = x.mul_add(x, 1.);
        ensure!(
            (real - 1. / denominator).abs() < 1e-10 && (imag + x / denominator).abs() < 1e-10,
            "AC: {row:?}"
        );
    }
    let rows = reference(
        dir.path(),
        "* RC step\nV1 a 0 1\nR1 a b 1k\nC1 b 0 1u Rser=0\n.tran 5m 4m 0 2u UIC\n.end\n",
        "run\nwrdata witness.dat v(b)",
    )?;
    ensure!(rows.len() > 100, "missing transient samples");
    for row in &rows {
        let [time, output] = row.as_slice() else {
            bail!("invalid transient trace");
        };
        let expected = -(-time / 0.001).exp_m1();
        ensure!(
            (output - expected).abs() < 2e-4,
            "transient: {row:?}, expected {expected}"
        );
    }
    let last = rows.last().context("missing end time")?;
    ensure!(
        (last[0] - 0.005).abs() < 1e-12,
        "wrong QSPICE stop time: {last:?}"
    );
    Ok(())
}

#[test]
fn numeric_spelling_preserves_names_and_laws() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("deck.cir");
    fs::write(&root, b"* 3k4 title\n.param gain={1mho+2mho}\nV1 3k4 0 1\nR1 3k4 out 3k4\nR2 out 0 1k7\nC1 out 0 10\xb5\nD1 out 0 1k5\n.model 1k5 D(IS=1f5)\nB1 result 0 V={V(3k4)*2k5 + gain + 1e-3mho}\nE1 linear 0 out 0 1mho\n.dc V1 0 1 0.5\n.end\n")?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    for expected in [
        "* 3k4 title",
        ".param gain={1+2}",
        "V1 3k4 0 1",
        "R1 3k4 out 3.4k",
        "R2 out 0 1.7k",
        "C1 out 0 10u",
        "D1 out 0 1k5",
        ".model 1k5 D(IS=1.5f)",
        "V(3k4)*2.5k + gain + 1e-3",
        "E1 linear 0 out 0 1",
    ] {
        ensure!(text.contains(expected), "missing {expected:?} in {text}");
    }
    let rows = reference(
        dir.path(),
        "* numeric witness\n.param gain={1mho+2mho}\nV1 3k4 0 1\nR1 3k4 out 3k4\nR2 out 0 1k7\nB1 result 0 V={V(3k4)*2k5 + gain + 1e-3mho}\nE1 linear 0 out 0 1mho\n.dc V1 0 1 0.5\n.end\n",
        "run\nwrdata witness.dat v(out) v(result) v(linear)",
    )?;
    assert_eq!(rows.len(), 3);
    for row in rows {
        let [input, divider, result, linear] = row.as_slice() else {
            bail!("unexpected numeric witness shape");
        };
        ensure!((divider - input / 3.).abs() < 1e-10, "{row:?}");
        ensure!(
            (result - input.mul_add(2500., 3.001)).abs() < 1e-9,
            "{row:?}"
        );
        ensure!((linear - divider).abs() < 1e-10, "{row:?}");
    }
    Ok(())
}

#[test]
fn numeric_spelling_covers_continuations_and_analysis_values() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("deck.cir");
    fs::write(&root, b"Title\nV1 a 0 PULSE(0 1 1u5 1n 1n 2u5 1m)\nR1 a b 2Meg8\nC1 b 0 1n\n+ Rser=0mho\n.tran 0 1m5 0 1u5 UIC\n.end\n")?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    ensure!(text.contains("PULSE(0 1 1.5u 1n 1n 2.5u 1m)"), "{text}");
    ensure!(text.contains("R1 a b 2.8Meg"), "{text}");
    ensure!(text.contains("1.5m 0 1.5u UIC"), "{text}");
    ensure!(!text.contains("Rser"), "{text}");
    fs::write(&root, b"Title\nR1 a b 1.2k3\n.end\n")?;
    let error = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())
        .err()
        .context("ambiguous literal accepted")?;
    let diagnostic = error
        .downcast_ref::<Unsupported>()
        .context("missing numeric diagnostic")?;
    assert_eq!(diagnostic.feature, Feature::NumericLiteral);
    assert_eq!(diagnostic.line, 2);
    Ok(())
}

#[test]
fn relative_pwl_is_cumulative_and_preserves_value_signs() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let source = "* PWL witness\nV1 a 0 PWL 0 0 1m 0 +1u +1 +2m 1 +1u 0\nI1 0 b PWL(0 0, 1m 0, +1u +1,\n+ +2m 1, +1u 0)\nR1 b 0 1\n.tran 0 4m 0 100n\n.end\n";
    let root = dir.path().join("source.cir");
    fs::write(&root, source)?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let output = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(output.contains("V1 a 0 PWL("));
    assert!(output.contains("+1"));
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        bail!("missing source map");
    };
    assert_eq!(lines.len(), source.lines().count());
    let rows = reference(dir.path(), source, "run\nwrdata witness.dat v(a) v(b)")?;
    let mut count = 0;
    for row in rows {
        let [time, voltage, current] = row.as_slice() else {
            bail!("invalid waveform trace");
        };
        let expected = if *time <= 0.001 {
            0.
        } else if *time < 0.001_001 {
            (*time - 0.001) / 1e-6
        } else if *time < 0.003_001 {
            1.
        } else if *time < 0.003_002 {
            (0.003_002 - *time) / 1e-6
        } else {
            0.
        };
        ensure!(
            (voltage - expected).abs() < 1e-8 && (current - expected).abs() < 1e-8,
            "{row:?}, expected {expected}"
        );
        count += 1;
    }
    ensure!(count > 100, "missing waveform observations");
    Ok(())
}

#[test]
fn unqualified_waveform_laws_are_source_located() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    for card in [
        "V1 a 0 PWL REPEAT FOR 2 0 0 1u 1 ENDREPEAT",
        "V1 a 0 PWL(FILE 3k4.csv)",
        "V1 a 0 PWL(0 0 1u 1 1u 2)",
        "V1 a 0 PWL(0 0 1u 1) TRIGGER=V(a)",
        "V1 a 0 PULSE(0 1 -1u 1n 1n 1u 2u)",
        "V1 a 0 PULSE(0 1 0 0 0 1u 2u)",
        "V1 a 0 PULSE(0 1 0 1n 1n 1u 2u 3)",
        "V1 a 0 1 Rser=1",
    ] {
        fs::write(&root, format!("Title\n{card}\n.end\n"))?;
        let error = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())
            .err()
            .with_context(|| format!("unsupported waveform accepted: {card}"))?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .with_context(|| format!("missing typed diagnostic for {card}: {error:#}"))?;
        assert_eq!(diagnostic.feature, Feature::Waveform);
        assert_eq!(diagnostic.line, 2);
    }
    Ok(())
}

#[test]
fn bare_parameter_references_bind_per_occurrence() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let source = "* Scoped bare parameters\n.subckt divider a b resistance=1k\nR1 a b resistance\nR2 b 0 base\n.ends divider\nV1 a 0 3\nX1 a b divider resistance=base\nX2 a c divider resistance=other\n.param base=2k other=4k\nE1 output 0 b c gain\n.param gain=3\n.op\n.end\n";
    let root = dir.path().join("source.cir");
    fs::write(&root, source)?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    for expected in [
        "R1 a b {resistance}",
        "R2 b 0 {base}",
        "X1 a b divider resistance={base}",
        "X2 a c divider resistance={other}",
        "E1 output 0 b c {gain}",
    ] {
        ensure!(text.contains(expected), "missing {expected:?} in {text}");
    }
    let rows = reference(
        dir.path(),
        source,
        "run\nwrdata witness.dat v(b) v(c) v(output)",
    )?;
    assert_eq!(rows.len(), 1);
    let [_, first, second, difference] = rows[0].as_slice() else {
        bail!("invalid OP trace");
    };
    ensure!((first - 1.5).abs() < 1e-10, "{rows:?}");
    ensure!((second - 1.).abs() < 1e-10, "{rows:?}");
    ensure!((difference - 1.5).abs() < 1e-10, "{rows:?}");
    Ok(())
}

#[test]
fn bjt_assertions_use_visible_model_and_preserve_terminals() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    let source = "* Scoped bipolar polarity\n.model polarity NPN(IS=1e-15 BF=100)\n.subckt highside c b e\nQinner c b e 0 polarity PNP\n.model polarity PNP(IS=1e-15 BF=100)\n.ends highside\nQouter c b 0 polarity\n+ NPN ; assert NPN\nQfour c b 0 0 polarity NPN\nV1 c 0 2\nV2 b 0 0.6\n.op\n.end\n";
    fs::write(&root, source)?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(text.contains("Qinner c b e 0 polarity"));
    assert!(text.contains("Qouter c b 0 polarity"));
    assert!(text.contains("Qfour c b 0 0 polarity"));
    assert!(!text.contains("polarity PNP\n.model"));
    assert!(!text.contains("Qfour c b 0 0 polarity NPN"));
    assert!(text.contains("assert NPN"));
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        bail!("missing source map");
    };
    assert_eq!(lines.len(), source.lines().count());
    for malformed in [
        source.replace("0 polarity PNP", "0 polarity NPN"),
        source.replace("+ NPN", "+ PNP"),
        source.replace("Qfour c b 0 0 polarity NPN", "Qfour c b 0 0 absent NPN"),
        source.replace(
            ".model polarity NPN(IS=1e-15 BF=100)",
            ".model polarity NPN\n.model polarity PNP",
        ),
    ] {
        fs::write(&root, malformed)?;
        let error = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())
            .err()
            .context("contradictory or unresolved polarity accepted")?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .with_context(|| format!("{error:#}"))?;
        assert_eq!(diagnostic.feature, Feature::Binding);
    }
    Ok(())
}

#[test]
fn transient_window_defaults_and_symbolic_options() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("deck.cir");
    let source = "* timing\nV1 a 0 1\nR1 a b 1k\nC1 b 0 1u\n.tran 2m UIC\n.end\n";
    fs::write(&root, source)?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let output = std::str::from_utf8(&bundle.primary.bytes)?;
    let tran = output
        .lines()
        .find(|line| line.starts_with(".tran"))
        .context("missing transient")?;
    let fields = tran.split_ascii_whitespace().collect::<Vec<_>>();
    assert_eq!(&fields[2..], ["2m", "0", fields[1], "UIC"]);
    ensure!(
        (fields[1].parse::<f64>()? - 0.002 / 1024.0).abs() < 1e-15,
        "{tran}"
    );

    let source = "* timing\n.param duration=2m window=1m frequency=1000\nV1 a 0 1\nR1 a b 1k\nC1 b 0 1u\n.tran 0 duration window UIC\n.option reltol=1e-5\n+ maxstep=1/frequency/1000\n.option ABSOLUTETIME\n.end\n";
    fs::write(&root, source)?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let output = std::str::from_utf8(&bundle.primary.bytes)?;
    ensure!(output.contains("{window}"), "{output}");
    ensure!(output.contains("{1/frequency/1000}"), "{output}");
    ensure!(output.contains(".option reltol=1e-5"), "{output}");
    ensure!(
        !output.to_ascii_lowercase().contains("maxstep="),
        "{output}"
    );
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        bail!("missing source map");
    };
    assert_eq!(lines.len(), source.lines().count());

    let rows = reference(dir.path(), source, "run\nwrdata witness.dat v(b)")?;
    let first = rows.first().context("no transient samples")?;
    let last = rows.last().context("no transient samples")?;
    ensure!(first[0] >= 0.001 && first[0] <= 0.001_001_1, "{first:?}");
    ensure!((last[0] - 0.002).abs() < 1e-12, "{last:?}");
    for row in rows {
        let [time, voltage] = row.as_slice() else {
            bail!("invalid transient trace");
        };
        ensure!((voltage + (-time / 0.001).exp_m1()).abs() < 2e-4, "{row:?}");
    }
    Ok(())
}

#[test]
fn transient_rejects_unqualified_output_time_and_option_precedence() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("deck.cir");
    for (source, line) in [
        ("Title\n.tran 0 2m 1m\n.end\n", 2),
        ("Title\n.tran 0 2m 0 2u\n.option maxstep=1u\n.end\n", 2),
        ("Title\n.option maxstep=0\n.tran 2m\n.end\n", 2),
        ("Title\n.option maxstep=1u\n.end\n", 2),
    ] {
        fs::write(&root, source)?;
        let error = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())
            .err()
            .context("unqualified timing accepted")?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .with_context(|| format!("missing structured diagnostic: {error:#}"))?;
        assert_eq!(diagnostic.feature, Feature::TransientTiming);
        assert_eq!(diagnostic.line, line);
    }
    Ok(())
}

#[test]
fn conditional_resources_are_not_eagerly_opened() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.cir");
    let library = dir.path().join("part.lib");
    // The inactive branch contains both an unresolvable library and an
    // invalid search directory. Diagnose the selection boundary itself.
    for command in [".if (enabled)", ".if(enabled)", ".IF (0)", ".case enabled"] {
        fs::write(
            &root,
            format!("Title\n{command}\n.lib missing.lib\n.libpath missing\n.end\n"),
        )?;
        let error = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())
            .err()
            .context("conditional graph accepted")?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .with_context(|| format!("{error:#}"))?;
        assert_eq!(diagnostic.feature, Feature::ConditionalTopology);
        assert_eq!(diagnostic.path, root.canonicalize()?);
        assert_eq!(diagnostic.line, 2);
    }
    fs::write(&library, b".lib unselected\n.if (0)\n.lib missing.lib\n.endif\n.endl unselected\n.lib selected\nR1 a b 1k\n.endl selected\n")?;
    fs::write(&root, b"Title\n.lib part.lib selected\n.end\n")?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    assert!(std::str::from_utf8(&bundle.primary.bytes)?.contains("R1 a b 1k"));
    fs::write(&root, b"Title\n.lib part.lib unselected\n.end\n")?;
    let error = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())
        .err()
        .context("selected conditional graph accepted")?;
    let diagnostic = error
        .downcast_ref::<Unsupported>()
        .with_context(|| format!("{error:#}"))?;
    assert_eq!(diagnostic.feature, Feature::ConditionalTopology);
    assert_eq!(diagnostic.path, library.canonicalize()?);
    assert_eq!(diagnostic.line, 2);
    Ok(())
}

#[test]
fn symbolic_waveforms_bind_per_instance_and_preserve_bias() -> Result<()> {
    use model_normalize_ngspice::{
        param_expression::SpiceExpression,
        waveform::{Forcing, PreparedWaveform},
    };
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("deck.cir");
    let source = "* symbolic sources\n.subckt stim a b dt=1u height=2 bias=7\nVlocal a 0 DC {BIAS} AC 2 PWL(0 0 {DT} {HEIGHT},\n+ +{DT} -1 +{DT} {HEIGHT}) ; source law\nIlocal 0 b PULSE(0 {HEIGHT} {DT} 1n 1n {DT} {3*DT})\n.ends stim\nX1 a b stim dt=1u height=3 bias=7\nX2 c d stim dt=2u height=4 bias=9\nR1 a 0 1k\nR2 b 0 1\nR3 c 0 1k\nR4 d 0 1\n.tran 0 9u 0 1n\n.end\n";
    fs::write(&root, source)?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    assert_eq!(bundle.waveforms.len(), 2);
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(text.contains("Vlocal a 0 DC 0 AC 2"));
    assert!(text.contains("Ilocal 0 b DC 0"));
    assert!(text.contains("source law"));
    assert!(!text.contains("PWL("));
    assert!(!text.contains("PULSE("));
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        bail!("missing source map");
    };
    assert_eq!(lines.len(), source.lines().count());
    let json = serde_json::to_string(&bundle.waveforms)?;
    let declarations: Vec<PreparedWaveform> = serde_json::from_str(&json)?;
    assert_eq!(declarations, bundle.waveforms);
    for (dt, height, bias) in [(1e-6, 3., 7.), (2e-6, 4., 9.)] {
        for declaration in &declarations {
            assert_eq!(declaration.scope, ["stim"]);
            let bound = declaration.resolve(|raw| {
                SpiceExpression::parse(raw)?.evaluate(|name| match name {
                    "dt" => Ok(dt),
                    "height" => Ok(height),
                    "bias" => Ok(bias),
                    _ => bail!("unknown symbol {name}"),
                })
            })?;
            let Forcing::PiecewiseLinear { ref knots, repeat } = bound.forcing else {
                bail!("unexpected forcing");
            };
            ensure!(bound.startup()?.abs() < 1e-15);
            if declaration.source == "Vlocal" {
                ensure!((bound.dc - bias).abs() < 1e-15);
                assert!(repeat.is_none());
                assert_eq!(knots.len(), 4);
                for (index, (knot, expected)) in
                    knots.iter().zip([0., height, -1., height]).enumerate()
                {
                    let time = f64::from(u32::try_from(index)?) * dt;
                    ensure!((knot.time - time).abs() < 1e-18);
                    ensure!((knot.left - expected).abs() < 1e-15);
                    assert_eq!(knot.left.to_bits(), knot.right.to_bits());
                }
            } else {
                ensure!(bound.dc.abs() < 1e-15);
                let cycle = repeat.context("missing pulse repetition")?;
                ensure!(3.0f64.mul_add(-dt, cycle.period).abs() < 1e-18);
                ensure!((cycle.origin - dt).abs() < 1e-18);
                assert!(cycle.hold.is_some_and(|value| value.abs() < 1e-15));
                ensure!((knots[1].right - height).abs() < 1e-15);
            }
        }
    }
    let invalid = declarations[0].resolve(|raw| {
        SpiceExpression::parse(raw)?.evaluate(|name| match name {
            "dt" => Ok(0.),
            "height" | "bias" => Ok(1.),
            _ => bail!("unknown symbol {name}"),
        })
    });
    assert!(invalid.is_err(), "nonadvancing relative waveform accepted");
    Ok(())
}

#[test]
fn model_and_subcircuit_scalar_expressions_keep_lexical_binding() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let source = "* scoped model values\n.param base=4k\n.subckt divider a b resistance=base/2\nR1 a b resistance\nR2 b 0 1k\n.ends divider\nV1 a 0 3\nX1 a b divider resistance=base/2\nX2 a c divider\nV2 d 0 1\nV3 e 0 1\n.subckt d1 p n\n.param leakage=2u\n.model dm D(IS=leakage/2)\nD1 p n dm\n.ends\n.subckt d2 p n\n.param leakage=1n\n.model dm D(IS=leakage)\nD1 p n dm\n.ends\nX3 0 d d1\nX4 0 e d2\n.op\n.end\n";
    let root = dir.path().join("source.cir");
    fs::write(&root, source)?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    for expected in ["resistance={base/2}", "IS={leakage/2}", "IS={leakage}"] {
        ensure!(text.contains(expected), "{expected}: {text}");
    }
    let rows = reference(
        dir.path(),
        source,
        "run\nwrdata witness.dat v(b) v(c) i(v2) i(v3)",
    )?;
    assert_eq!(rows.len(), 1);
    let [_, b, c, first, second] = rows[0].as_slice() else {
        bail!("unexpected operating point");
    };
    ensure!((b - 1.).abs() < 1e-12 && (c - 1.).abs() < 1e-12, "{rows:?}");
    // Native ngspice uses a cubic continuation for reverse bias below
    // -3*Vt, not a hard saturation approximation. Include default GMIN.
    let thermal_voltage = 300.15 * 1.380_648_52e-23 / 1.602_176_620_8e-19;
    let reverse_scale = 1. - (3. * thermal_voltage / std::f64::consts::E).powi(3);
    for (current, saturation) in [(first, 1e-6_f64), (second, 1e-9_f64)] {
        let expected = saturation.mul_add(reverse_scale, 1e-12);
        ensure!((current.abs() - expected).abs() < 1e-15, "{rows:?}");
    }
    Ok(())
}

#[test]
fn soft_recovery_and_behavioral_passive_laws_are_explicit() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    for card in [
        ".model dm D(TT=1n)",
        ".model dm D(TT=1n VP=0.01)",
        ".model dm D(TT={tau})",
        ".model dm VDMOS(TT=1n)",
        "R1 a b R=V(a)",
        "B1 a b R=V(a)",
        "C1 a b C=V(a)",
        "C1 a b Q=V(a)*1n",
        "L1 a b FLUX=I(L1)*1m",
    ] {
        fs::write(&root, format!("Title\n{card}\n.end\n"))?;
        let error = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())
            .err()
            .with_context(|| format!("unqualified physical law accepted: {card}"))?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .with_context(|| format!("{card}: {error:#}"))?;
        assert_eq!(diagnostic.feature, Feature::ModelLaw);
        assert_eq!(diagnostic.line, 2);
    }
    for (card, expected) in [
        (".model dm D(VP=0, TT=1n)", "TT=1n"),
        (".model dm D(TT=1n, VP=0)", "TT=1n"),
        (".model dm D(TT=1n\n+ VP=0) ; snap", "snap"),
        (".model dm D(TT=0)", "TT=0"),
        (".model dm D(TT=0, VP=0.01)", "TT=0"),
    ] {
        fs::write(&root, format!("Title\n{card}\n.end\n"))?;
        let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
        let text = std::str::from_utf8(&bundle.primary.bytes)?;
        ensure!(!text.contains("VP=") && text.contains(expected), "{text}");
        // The shared lexer must still recognize the model wrapper after removal.
        model_normalize_ngspice::model_card::parse_model_cards(text.as_bytes())?;
    }
    Ok(())
}

#[test]
fn boolean_xor_is_not_mistaken_for_exponentiation_or_node_identity() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(
        &root,
        b"Title\nV1 node^^name 0 1\nB1 out 0 V=V(node^^name)*2^3\n.end\n",
    )?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(text.contains("node^^name"));
    assert!(text.contains("2^3"));
    for card in [
        ".param state={1^^0}",
        "B1 out 0 V=1^^0",
        "V1 a 0 PWL(0 0 1u {1^^0})",
    ] {
        fs::write(&root, format!("Title\n{card}\n.end\n"))?;
        let error = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())
            .err()
            .context("QSPICE XOR silently accepted")?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .with_context(|| format!("{error:#}"))?;
        assert_eq!(diagnostic.feature, Feature::ExpressionLaw);
        assert_eq!(diagnostic.line, 2);
    }
    Ok(())
}

fn check_passive_thermal_coefficients(
    library: &model_normalize_ngspice::parameter_scope::ModelLibrary,
    card: &[u8],
    fields: &[std::ops::Range<usize>],
) -> Result<()> {
    use model_normalize_ngspice::statement_comma_field_spans;
    let index = fields
        .iter()
        .position(|span| card[span.clone()] == *b"pn_storage_tc")
        .context("missing polynomial")?;
    let raw = &card[fields[index + 2].clone()];
    let raw = raw
        .strip_prefix(b"(")
        .and_then(|value| value.strip_suffix(b")"))
        .context("unparenthesized coefficient vector")?;
    let coefficients = statement_comma_field_spans(std::str::from_utf8(raw)?)?;
    ensure!(coefficients.len() == 2, "{raw:?}");
    for (span, expected) in coefficients.into_iter().zip([0.01, 0.0001]) {
        let actual = library.evaluate_scalar(
            1,
            std::str::from_utf8(&raw[span])?,
            &[(1, "alpha", 0.01), (1, "beta", 0.0001)],
        )?;
        ensure!(
            (actual - expected).abs() < 1e-15,
            "thermal coefficient: {actual}"
        );
    }
    Ok(())
}

#[test]
fn explicit_passive_networks_preserve_topology_and_occurrence_scalars() -> Result<()> {
    use model_normalize_ngspice::{
        linked_source::RootKind, parameter_scope::ModelLibrary, source_statements,
        statement_token_spans,
    };
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(
        &root,
        b"Explicit physical networks\n.option LFT=0\n.subckt cell p n loss=17 shunt=113 copies=2 alpha=.01 beta=.0001 nominal=27\nC1 p n 2u M=copies Rser=loss\n+ Rpar=shunt TC=alpha,beta TNOM=nominal\nL1 p n 3m M={copies} Rpar=shunt Rser=loss Cpar=3n TC1=alpha TC2=beta TEMP=77 TREF=nominal\nC2 p n 1u Rpar=0\n+ Rser=loss\nL2 p n 1m Rpar=0 Rser=0 M=copies\nC3 p n 1u M=0\nC4 p n Capacitance=\n+ 2u\n+ Rser=loss\nL3 p n Inductance=3m Rpar=shunt\n.ends\nX1 p 0 cell\n.end\n",
    )?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let statements = source_statements(
        &bundle.primary.bytes,
        RootKind::Deck,
        &model_preprocess_command::WorkBudget::default(),
    )?;
    for (name, expected) in [
        (
            "C1",
            vec![
                ("pn_rseries", 17.),
                ("pn_rstorage_shunt", 113.),
                ("m", 2.),
                ("pn_storage_tnom", 27.),
            ],
        ),
        (
            "L1",
            vec![
                ("pn_rseries", 17.),
                ("pn_rparallel", 113.),
                ("pn_cparallel", 3e-9),
                ("m", 2.),
                ("temp", 77.),
                ("pn_storage_tnom", 27.),
            ],
        ),
        ("C2", vec![("pn_rseries", 17.)]),
        ("L2", vec![("pn_rseries", 0.), ("m", 2.)]),
        ("C3", vec![("pn_rseries", 0.), ("m", 0.)]),
        ("C4", vec![("pn_rseries", 17.)]),
        ("L3", vec![("pn_rparallel", 113.)]),
    ] {
        let card = statements
            .iter()
            .find(|card| card.text.starts_with(format!("{name} ").as_bytes()))
            .with_context(|| format!("missing {name}: {text}"))?;
        let fields = statement_token_spans(std::str::from_utf8(&card.text)?)?;
        for (key, value) in expected {
            let index = fields
                .iter()
                .position(|span| card.text[span.clone()].eq_ignore_ascii_case(key.as_bytes()))
                .with_context(|| format!("missing {key}: {text}"))?;
            let scalar = std::str::from_utf8(&card.text[fields[index + 2].clone()])?;
            let actual = library.evaluate_scalar(
                1,
                scalar,
                &[
                    (1, "loss", 17.),
                    (1, "shunt", 113.),
                    (1, "copies", 2.),
                    (1, "alpha", 0.01),
                    (1, "beta", 0.0001),
                    (1, "nominal", 27.),
                ],
            )?;
            ensure!(
                (actual - value).abs() <= 1e-14 * value.abs().max(1e-20),
                "{name} {key}: {actual} != {value}"
            );
        }
        if matches!(name, "C1" | "L1") {
            check_passive_thermal_coefficients(&library, &card.text, &fields)?;
        }
        let card = std::str::from_utf8(&card.text)?;
        if name.starts_with('C') {
            ensure!(
                card.contains("pn_report_dc=1") && !card.contains("pn_control="),
                "missing capacitor terminal-current identity: {card}"
            );
            ensure!(
                !card.contains("pn_rparallel="),
                "wrong capacitor topology: {card}"
            );
        }
        if name.starts_with('L') {
            ensure!(
                !card.contains("pn_rstorage_shunt="),
                "wrong winding topology: {card}"
            );
        }
    }
    ensure!(!text.to_ascii_lowercase().contains("lft="), "{text}");
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        bail!("missing source map");
    };
    assert_eq!(lines.len(), text.lines().count());
    Ok(())
}

#[test]
fn malformed_or_unqualified_physical_passive_fields_are_diagnostic() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    for card in [
        "C1 a 0 1u Rpar= Rser=10",
        "C1 a 0 Capacitance=1u Capacitance=2u",
        "C1 a 0 1u Rpar=3 RPAR=4",
        "C1 a 0 1u TC= Rpar=2",
        "L1 a 0 1m Rpar=0 TC=1m noisy=",
        "L1 a 0 1m M=-1",
        "L1 a 0 1m Rpar=0 IC=",
        "C1 a 0 1u IC=0 ic=1",
        "C1 a 0 1u Rpar=2 W=1u",
        "L1 a 0 1m Rpar=0 Q=10",
    ] {
        fs::write(&root, format!("Physical network\n{card}\n.end\n"))?;
        let error = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())
            .err()
            .with_context(|| format!("accepted {card}"))?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .with_context(|| format!("{card}: {error:#}"))?;
        assert_eq!(diagnostic.feature, Feature::PassiveParasitics, "{card}");
        assert_eq!(diagnostic.line, 2);
    }
    Ok(())
}

#[test]
fn winding_damping_uses_nominal_occurrence_value_and_independent_phases() -> Result<()> {
    use model_normalize_ngspice::{parameter_scope::ModelLibrary, statement_token_spans};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    for (option, phases) in [
        (
            "",
            [
                ("pn_gterminal_dc_gmin", 10.),
                ("pn_gterminal_ac_gmin", 1.),
                ("pn_gterminal_tran_gmin", 10.),
                ("pn_gterminal_noise_gmin", 10.),
            ],
        ),
        (
            ".option LFT=37",
            [
                ("pn_gterminal_dc", 1. / 37.),
                ("pn_gterminal_ac", 1. / 37.),
                ("pn_gterminal_tran", 1. / 37.),
                ("pn_gterminal_noise_g", 1. / 37.),
            ],
        ),
    ] {
        fs::write(
            &root,
            format!(
                "Title\n.param winding=1m\nL1 a 0 {{winding}} M=2 TC1=.01 TEMP=77\nL2 b 0 1m Rpar=0\nL3 c 0 1m Rpar=113\n{option}\n.end\n"
            ),
        )?;
        let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
        let text = std::str::from_utf8(&bundle.primary.bytes)?;
        let library = ModelLibrary::parse_source(
            &bundle.primary.bytes,
            model_normalize_ngspice::linked_source::RootKind::Deck,
        )?;
        let winding = text
            .lines()
            .find(|line| line.starts_with("L1 "))
            .context("missing winding")?;
        let fields = statement_token_spans(winding)?;
        for (key, factor) in phases {
            let index = fields
                .iter()
                .position(|span| &winding[span.clone()] == key)
                .with_context(|| format!("missing {key}: {winding}"))?;
            let scalar = &winding[fields[index + 2].clone()];
            for nominal in [-1e-3, 0., 3e-6, 2e-3] {
                let expected = if nominal > 0. {
                    factor / (std::f64::consts::TAU * nominal)
                } else {
                    0.
                };
                let actual = library.evaluate_scalar(0, scalar, &[(0, "winding", nominal)])?;
                ensure!(
                    (actual - expected).abs() <= 1e-12 * expected.abs(),
                    "{key} nominal={nominal}: {actual} != {expected}"
                );
            }
        }
        ensure!(
            winding.contains("pn_control=0")
                && winding.contains("pn_report_dc=1")
                && winding.contains("pn_gterminal_noise=1"),
            "{winding}"
        );
        for line in text
            .lines()
            .filter(|line| line.starts_with("L2 ") || line.starts_with("L3 "))
        {
            ensure!(
                !line.contains("pn_gterminal_"),
                "explicit Rpar overridden: {line}"
            );
        }
    }
    Ok(())
}

#[test]
fn passive_noise_and_temperature_setters_preserve_source_order() -> Result<()> {
    use model_normalize_ngspice::{parameter_scope::ModelLibrary, statement_token_spans};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(
        &root,
        "Title\n.param noiseoff=.5\nC1 a 0 1u Rpar=113 TC=0.01,0.0001 TC1=.02 NOISELESS\nL1 b 0 1m Rser=11 TC1=.02 TC=.01,.0001 NOISELESS={noiseoff} VERBOSE=1\n.end\n",
    )?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(text.contains("pn_storage_tc=(.02 0.0001)"), "{text}");
    assert!(text.contains("pn_storage_tc=(.01 .0001)"), "{text}");
    assert!(!text.to_ascii_lowercase().contains("verbose"), "{text}");
    let library = ModelLibrary::parse_source(
        &bundle.primary.bytes,
        model_normalize_ngspice::linked_source::RootKind::Deck,
    )?;
    let winding = text
        .lines()
        .find(|line| line.starts_with("L1 "))
        .context("missing winding")?;
    let fields = statement_token_spans(winding)?;
    let index = fields
        .iter()
        .position(|span| &winding[span.clone()] == "pn_noiseless")
        .context("missing noise selector")?;
    let scalar = &winding[fields[index + 2].clone()];
    for (value, expected) in [(-1., 0.), (0., 0.), (0.5, 0.), (0.51, 1.), (2., 1.)] {
        let actual = library.evaluate_scalar(0, scalar, &[(0, "noiseoff", value)])?;
        assert_eq!(actual, expected);
    }
    Ok(())
}

#[test]
fn winding_quality_loss_resolves_at_each_occurrence() -> Result<()> {
    use model_normalize_ngspice::{parameter_scope::ModelLibrary, statement_token_spans};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(
        &root,
        "Title\n.param winding=1m loss=.1 shunt=113 freq=1k quality=10 seriesq=20\nL1 a 0 {winding} Rser=loss Rpar=shunt Q=quality Frequency=freq\nL2 b 0 {winding} Rser=loss Rpar=shunt Q=quality Qser=seriesq Frequency=freq\nL3 c 0 {winding} Rser=loss Qser=seriesq Q=quality Frequency=freq\n.option LFT=37\n.end\n",
    )?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let library = ModelLibrary::parse_source(
        &bundle.primary.bytes,
        model_normalize_ngspice::linked_source::RootKind::Deck,
    )?;
    let value = |name: &str, key: &str, overrides: &[(usize, &str, f64)]| -> Result<f64> {
        let card = text
            .lines()
            .find(|line| line.starts_with(name))
            .context("missing winding")?;
        let fields = statement_token_spans(card)?;
        let Some(index) = fields.iter().position(|span| &card[span.clone()] == key) else {
            return Ok(0.);
        };
        library.evaluate_scalar(0, &card[fields[index + 2].clone()], overrides)
    };
    for (l, f, rs, rp, q, qs) in [
        (0.001_f64, 1000., 0.1, 113., 10., 20.),
        (0.003, 2500., 0.5, 500., 2., 4.),
        (0.001, 1000., 17., 10., 10., 20.),
        (0.001, 1000., 0., 0., 10., 20.),
    ] {
        let x = std::f64::consts::TAU * l * f;
        let overrides = [
            (0, "winding", l),
            (0, "freq", f),
            (0, "loss", rs),
            (0, "shunt", rp),
            (0, "quality", q),
            (0, "seriesq", qs),
        ];
        let (g, explicit) = if rs == 0. || x / rs >= q {
            (1. / (q * x) - rs / (x * x), 0.)
        } else {
            (0., rp)
        };
        let r = if rp == 0. || rp / x >= qs {
            x / qs - if rp == 0. { 0. } else { x * x / rp }
        } else {
            rs
        };
        for (name, key, expected) in [
            ("L1 ", "pn_gterminal_ac", g),
            ("L1 ", "pn_rparallel", explicit),
            ("L2 ", "pn_rseries", r),
            ("L2 ", "pn_rparallel", rp),
            (
                "L3 ",
                "pn_gterminal_ac",
                if rs == 0. || x / rs >= q {
                    g
                } else {
                    1. / (std::f64::consts::TAU * 37. * l)
                },
            ),
        ] {
            let actual = value(name, key, &overrides)?;
            ensure!(
                (actual - expected).abs() <= 1e-12 * expected.abs().max(1e-10),
                "{name}{key}: {actual} != {expected}"
            );
        }
    }
    for overrides in [
        [(0, "quality", 0.)],
        [(0, "freq", 0.)],
        [(0, "quality", -1.)],
    ] {
        ensure!(value("L1 ", "pn_gterminal_ac", &overrides).is_err());
    }
    ensure!(value("L2 ", "pn_rseries", &[(0, "quality", 0.)]).is_err());
    for card in [
        "L1 a 0 1m Q=0 Frequency=1k",
        "L1 a 0 1m Qser=-1 Frequency=1k",
        "L1 a 0 1m Q=10 Frequency=0",
        "L1 a 0 1m Q=0 Qser=10 Frequency=1k",
    ] {
        fs::write(&root, format!("Title\n{card}\n.end\n"))?;
        let error = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())
            .err()
            .context("invalid quality setter accepted")?;
        assert_eq!(
            error
                .downcast_ref::<Unsupported>()
                .context("missing diagnostic")?
                .feature,
            Feature::PassiveParasitics
        );
    }
    Ok(())
}

#[test]
fn initial_storage_bias_preserves_aggregate_target_and_report_identity() -> Result<()> {
    use model_normalize_ngspice::{parameter_scope::ModelLibrary, statement_token_spans};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(
        &root,
        "Title\n.param initial=.1 series=17 copies=2\nC1 a 0 1u Rser=series Rpar=113 M=copies IC=initial\nC2 b 0 1u IC=0\nL1 c 0 1m IC=initial M=copies Rpar=0\nL2 d 0 1m Rpar=0\n.end\n",
    )?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let library = ModelLibrary::parse_source(
        &bundle.primary.bytes,
        model_normalize_ngspice::linked_source::RootKind::Deck,
    )?;
    for (name, initial, series, copies, expected) in [
        ("C1 ", -0.1, 0., 4., 2.),
        ("C1 ", 0.2, 17., 0.5, 1.),
        ("C2 ", 0.1, 17., 2., 2.),
        ("L1 ", -0.1, 17., 4., 1.),
    ] {
        let card = text
            .lines()
            .find(|line| line.starts_with(name))
            .context("missing storage card")?;
        let fields = statement_token_spans(card)?;
        let overrides = [
            (0, "initial", initial),
            (0, "series", series),
            (0, "copies", copies),
        ];
        let value = |key: &str| -> Result<f64> {
            let index = fields
                .iter()
                .position(|span| &card[span.clone()] == key)
                .with_context(|| format!("missing {key}: {card}"))?;
            library.evaluate_scalar(0, &card[fields[index + 2].clone()], &overrides)
        };
        assert_eq!(value("ic")?, if name == "C2 " { 0. } else { initial });
        assert_eq!(value("pn_storage_bias_aggregate")?, 1.);
        for phase in ["op", "dc", "ac", "noise", "tran"] {
            assert_eq!(
                value(&format!("pn_bias_{phase}"))?,
                if name.starts_with('C') { 1000. } else { 1e-7 }
            );
        }
        if name.starts_with('C') {
            assert_eq!(value("pn_report_dc")?, 2.);
            assert_eq!(value("pn_report_dc_rstorage_factor")?, 1.);
            assert_eq!(value("pn_report_init")?, expected);
            assert_eq!(value("pn_report_init_rstorage_factor")?, expected - 1.);
            assert_eq!(value("pn_storage_bias_exclude_shunt")?, 1.);
        } else {
            assert_eq!(value("pn_report_dc")?, 1.);
            assert_eq!(value("pn_control")?, 0.);
        }
    }
    let omitted = text
        .lines()
        .find(|line| line.starts_with("L2 "))
        .context("missing omitted initial condition")?;
    ensure!(
        omitted.contains("pn_bias_rseries_gmin=1")
            && ["op", "dc", "ac", "noise", "tran"]
                .iter()
                .all(|phase| !omitted.contains(&format!("pn_bias_{phase}=")))
            && !omitted.contains("ic="),
        "{omitted}"
    );
    Ok(())
}

#[test]
fn nonpositive_capacitor_copies_are_removed_and_noisy_is_not_a_noise_selector() -> Result<()> {
    use model_normalize_ngspice::{parameter_scope::ModelLibrary, statement_token_spans};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(
        &root,
        "Title\n.param copies=2 flag=1\nC1 a 0 1u M=copies Rser=17 Rpar=113 IC=.1 NOISY=flag\nC2 b 0 1u M=-.5 NOISELESS NOISY=0\nL1 c 0 1m M=copies Rser=17 NOISY NOISELESS=flag\n.end\n",
    )?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let library = ModelLibrary::parse_source(
        &bundle.primary.bytes,
        model_normalize_ngspice::linked_source::RootKind::Deck,
    )?;
    let value = |name: &str, key: &str, copies: f64| -> Result<f64> {
        let card = text
            .lines()
            .find(|line| line.starts_with(name))
            .context("missing card")?;
        let fields = statement_token_spans(card)?;
        let index = fields
            .iter()
            .position(|span| &card[span.clone()] == key)
            .context("missing setter")?;
        library.evaluate_scalar(
            0,
            &card[fields[index + 2].clone()],
            &[(0, "copies", copies)],
        )
    };
    for copies in [-2., 0., 0.5, 2.] {
        assert_eq!(value("C1 ", "m", copies)?, copies.max(0.));
        if copies < 0. {
            ensure!(value("L1 ", "m", copies).is_err());
        } else {
            assert_eq!(value("L1 ", "m", copies)?, copies);
        }
    }
    assert_eq!(value("C2 ", "m", 1.)?, 0.);
    assert_eq!(value("C2 ", "pn_noiseless", 1.)?, 1.);
    assert_eq!(value("L1 ", "pn_noiseless", 1.)?, 1.);
    ensure!(!text.to_ascii_lowercase().contains("noisy"), "{text}");
    Ok(())
}

#[test]
fn bias_resistance_uses_resolved_series_loss_and_independent_noise_sites() -> Result<()> {
    use model_normalize_ngspice::{parameter_scope::ModelLibrary, statement_token_spans};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(
        &root,
        b"Title\n.param loss=0 winding=1m quality=20 shunt=113 freq=1k\nL1 a 0 1m Rpar=0\nL2 b 0 1m Rser=loss Rpar=0\nL3 c 0 1m Rser=0 Rpar=0 IC=.1\nL4 d 0 {winding} Rser=loss Rpar=shunt Qser=quality Frequency=freq\nL5 e 0 1m Rser=-1p Rpar=0\nL6 f 0 1m\nC1 g 0 1u Rser=loss Rpar=-113\n.end\n",
    )?;
    let bundle = prepare_file(&root, InputFormat::QspiceDeck, Vec::new())?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let library = ModelLibrary::parse_source(
        &bundle.primary.bytes,
        model_normalize_ngspice::linked_source::RootKind::Deck,
    )?;
    let value = |name: &str, key: &str, overrides: &[(usize, &str, f64)]| -> Result<f64> {
        let card = text
            .lines()
            .find(|line| line.starts_with(name))
            .context("missing card")?;
        let fields = statement_token_spans(card)?;
        let Some(index) = fields.iter().position(|span| &card[span.clone()] == key) else {
            return Ok(0.);
        };
        library.evaluate_scalar(0, &card[fields[index + 2].clone()], overrides)
    };
    let bias = "pn_bias_rseries_gmin";
    for (name, expected) in [
        ("L1 ", 1.),
        ("L2 ", 1.),
        ("L3 ", 0.),
        ("L5 ", 0.),
        ("L6 ", 1.),
        ("C1 ", 0.),
    ] {
        assert_eq!(value(name, bias, &[])?, expected);
    }
    for loss in [-1e-15, 0., 1e-15] {
        assert_eq!(
            value("L2 ", bias, &[(0, "loss", loss)])?,
            if loss == 0. { 1. } else { 0. }
        );
    }
    for (winding, shunt, loss) in [
        (0., 113., 1.),
        (1e-3, 113., 0.),
        (1e-3, 1., 0.),
        (1e-3, 1., 17.),
    ] {
        let overrides = [
            (0, "winding", winding),
            (0, "shunt", shunt),
            (0, "loss", loss),
        ];
        let series = value("L4 ", "pn_rseries", &overrides)?;
        assert_eq!(
            value("L4 ", bias, &overrides)?,
            if series == 0. { 1. } else { 0. }
        );
    }
    for name in ["L1 ", "L2 ", "L3 ", "L4 ", "L5 ", "L6 ", "C1 "] {
        assert_eq!(value(name, "pn_rseries_noise_abs", &[])?, 1.);
        assert_eq!(
            value(name, "pn_rstorage_shunt_noise_abs", &[])?,
            if name.starts_with('C') { 1. } else { 0. }
        );
        assert_eq!(
            value(name, "pn_rparallel_noise_abs", &[])?,
            if name.starts_with('L') { 1. } else { 0. }
        );
    }
    assert_eq!(value("L6 ", "pn_gterminal_noise_abs", &[])?, 1.);
    assert_eq!(value("L1 ", "pn_gterminal_noise_abs", &[])?, 0.);
    Ok(())
}
