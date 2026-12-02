mod classic_bjt_reference;
mod prepared_diode;

use anyhow::{Context, Result, ensure};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, LibraryInput, LibrarySimulator, Options, ParsedLibrary,
    PreparedBundle, Provenance, Request, SourceInput, prepare,
};
use std::{fs, path::Path, process::Command};

fn compile(path: &Path, format: InputFormat) -> Result<PreparedBundle> {
    prepare(
        &Request {
            format,
            input: SourceInput::File(path.to_path_buf()),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )
}

#[test]
fn linked_hspice_resource_spans_and_language_overrides() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.cir");
    fs::write(
        &root,
        ".lib is a title, not a directive\n.inc 'child.lib' $ comment\nV1 a 0 'hs+ps+again'\nV2 1x 0 1\nR1 1x 0 2X\nB3 b 0 V=2.5X/1meg+V(1x)\n.end\n",
    )?;
    fs::write(
        dir.path().join("child.lib"),
        ".lib 'corners.lib' tt\n.inc 'ps.lib'\n.param again='LOG(100)'\n",
    )?;
    fs::write(
        dir.path().join("corners.lib"),
        ".lib ss\n.param hs=999\n.endl ss\n.lib tt\n.param hs='LOG(100)\n+ +PWR(-2,2)' $ discarded\n.endl tt\n",
    )?;
    fs::write(
        dir.path().join("ps.lib"),
        "*#PSPICE\n.param ps={PWR(-2,2)} ; override\n",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    ensure!(
        text.starts_with("* .lib is a title, not a directive\n"),
        "{text}"
    );
    ensure!(
        text.contains(".options TNOM=25") && text.contains(".temp 25"),
        "{text}"
    );
    ensure!(
        !text.contains("999") && !text.contains("discarded"),
        "{text}"
    );
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        anyhow::bail!("expected mapped artifact");
    };
    let span = lines
        .iter()
        .find(|line| line.source.ends_with("corners.lib"))
        .context("missing selected section origin")?;
    assert_eq!((span.line, span.last_line), (5, 6));
    assert_eq!(lines.len(), text.lines().count());
    assert_eq!(lines.iter().filter(|line| line.line == 0).count(), 2);
    let deck = text
        .strip_suffix(".end\n")
        .context("missing deck terminator")?;
    fs::write(
        dir.path().join("test.cir"),
        format!(
            "{deck}.control\nset numdgt=17\nset wr_singlescale\nop\nwrdata op.dat v(a) v(b) i(v2)\nquit\n.endc\n.end\n"
        ),
    )?;
    let run = Command::new("ngspice")
        .current_dir(dir.path())
        .args(["-b", "-n", "test.cir"])
        .output()?;
    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    ensure!(
        run.status.success() && !log.to_ascii_lowercase().contains("error:"),
        "{log}\n{text}"
    );
    let data = fs::read_to_string(dir.path().join("op.dat"))?;
    let actual = data
        .split_ascii_whitespace()
        .skip(1)
        .map(str::parse::<f64>)
        .collect::<std::result::Result<Vec<_>, _>>()?;
    assert_eq!(actual.len(), 3);
    for (value, expected) in actual.into_iter().zip([2. * 100_f64.ln(), 3.5, -0.5e-6]) {
        ensure!((value - expected).abs() < 1e-10, "{value} != {expected}");
    }
    assert!(text.contains("R1 1x 0 2meg"), "{text}");
    assert!(text.contains("V(1x)"), "{text}");
    Ok(())
}

#[test]
fn standalone_library_keeps_neutral_source_and_binds_in_consuming_deck() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let lib = dir.path().join("lib.sp");
    let root = dir.path().join("root.sp");
    let child = dir.path().join("child.sp");
    fs::write(
        &lib,
        ".param gain='LOG(100)'\n.inc child.sp\n.subckt test in out scale=1\nE1 out 0 VCVS in 0 'gain*scale'\n.ends test\n",
    )?;
    fs::write(&child, "*#PSPICE\n.param other={PWR(-2,2)}\n")?;
    fs::write(
        &root,
        "Catalog consumption\n.option parhier=local\nV1 in 0 1\nX1 in out test scale=2\nR1 out 0 1k\n.subckt root_unused p n\nR2 p n 2k\n.ends root_unused\n.end\n",
    )?;
    let bundle = compile(&lib, InputFormat::HspiceLibrary)?;
    let parsed = ParsedLibrary::from_json(&bundle.primary.bytes)?;
    assert_eq!(parsed.simulator(), LibrarySimulator::Hspice);
    assert_eq!(parsed.definitions(), 1);
    assert_eq!(parsed.scoped_statements()[0].text, ".param gain='LOG(100)'");
    let admitted = parsed
        .source_graph()
        .context("missing serialized catalog graph")?;
    assert_eq!(admitted.graph.visits.len(), 2);
    assert_eq!(admitted.graph.scopes.len(), 2);
    assert_eq!(admitted.locations.len(), parsed.scoped_statements().len());
    let mut invalid: serde_json::Value = serde_json::from_slice(&bundle.primary.bytes)?;
    invalid["source_graph"]["locations"][0]["scope"] = serde_json::json!(1000);
    assert!(ParsedLibrary::from_json(&serde_json::to_vec(&invalid)?).is_err());
    let relocated = dir.path().join("relocated");
    fs::create_dir(&relocated)?;
    fs::copy(&lib, relocated.join("lib.sp"))?;
    fs::copy(&child, relocated.join("child.sp"))?;
    let relocated_bundle = compile(&relocated.join("lib.sp"), InputFormat::HspiceLibrary)?;
    let relocated_parsed = ParsedLibrary::from_json(&relocated_bundle.primary.bytes)?;
    assert_eq!(parsed.source_id(), relocated_parsed.source_id());
    let raw_request = Request {
        format: InputFormat::HspiceDeck,
        input: SourceInput::File(root),
        libraries: vec![LibraryInput::Source(SourceInput::File(lib.clone()))],
        search_paths: Vec::new(),
    };
    let raw = prepare(&raw_request, &Options::default(), &Cancellation::default())?;
    fs::remove_file(lib)?;
    fs::remove_file(child)?;
    let cached_request = Request {
        libraries: vec![LibraryInput::Parsed(parsed)],
        ..raw_request
    };
    let cached = prepare(
        &cached_request,
        &Options::default(),
        &Cancellation::default(),
    )?;
    assert_eq!(raw.primary.bytes, cached.primary.bytes);
    let text = std::str::from_utf8(&cached.primary.bytes)?;
    measure_native(dir.path(), text, "op\nwrdata op.dat v(out)")?;
    let actual = values(dir.path(), "op.dat")?[0][1];
    ensure!(
        2.0_f64.mul_add(-100_f64.ln(), actual).abs() < 1e-10,
        "{actual} {text}"
    );
    verify_catalog_origins(&cached.primary.provenance, &raw.primary.provenance)?;
    Ok(())
}

fn listing_graph(
    bundle: &PreparedBundle,
) -> Result<&model_normalize_ngspice::linked_source::SourceGraph> {
    let Provenance::Native {
        source_graph: Some(graph),
        ..
    } = &bundle.primary.provenance
    else {
        anyhow::bail!("missing native source graph");
    };
    Ok(graph)
}

fn check_protected_divider(directory: &Path, bundle: &PreparedBundle) -> Result<()> {
    ngspice_rs_preprocess::bundle::validate(bundle)?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    measure_native(directory, text, "op\nwrdata op.dat v(out) i(v1)")?;
    let result = values(directory, "op.dat")?;
    let row = result.first().context("missing divider operating point")?;
    ensure!(
        (row[1] - 1.).abs() < 1e-10 && (row[2] + 5e-4).abs() < 1e-12,
        "incorrect protected divider {row:?}"
    );
    Ok(())
}

#[test]
fn hspice_listing_region_covers_active_include_rows_without_changing_circuit() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.cir");
    fs::write(
        &root,
        ".protect is just the title\nV1 in 0 2\n.PrOt $ listing only\nR1 in inner 1k\n.lib 'corners.lib' tt\n.unprotect\nRload out 0 2k\n.op\n.end\n",
    )?;
    fs::write(
        dir.path().join("corners.lib"),
        ".lib ss\n.prot\nR2 inner out 99k\n.endl ss\n.lib tt\nR2 inner out 1k\n.endl tt\n",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let graph = listing_graph(&bundle)?;
    assert_eq!(graph.visits.len(), 2);
    assert_eq!(graph.listing_protection.len(), 2);
    assert!(graph.listing_protected(0, 4));
    assert!(graph.listing_protected(1, 6));
    assert!(!graph.listing_protected(0, 2));
    assert!(!graph.listing_protected(0, 7));
    assert!(!graph.listing_protected(1, 3));
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(text.contains("* .PrOt"));
    assert!(text.contains("* .unprotect"));
    assert!(!text.contains("99k"));
    check_protected_divider(dir.path(), &bundle)
}

#[test]
fn hspice_listing_protection_survives_parsed_catalog_and_occurrence_binding() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let lib = dir.path().join("cell.lib");
    let root = dir.path().join("root.cir");
    fs::write(
        &lib,
        ".protect\n.subckt cell in out\nR1 in mid 1k\nR2 mid out 1k\n.ends cell\n.unprot\n",
    )?;
    fs::write(
        &root,
        "Protected catalog\nV1 in 0 2\nX1 in out cell\nRload out 0 2k\n.op\n.end\n",
    )?;
    let compiled = compile(&lib, InputFormat::HspiceLibrary)?;
    let parsed = ParsedLibrary::from_json(&compiled.primary.bytes)?;
    let catalog = parsed.source_graph().context("missing catalog graph")?;
    assert_eq!(catalog.graph.listing_protection.len(), 1);
    assert!(catalog.graph.listing_protected(0, 3));
    assert!(!catalog.graph.listing_protected(0, 6));
    let mut invalid: serde_json::Value = serde_json::from_slice(&compiled.primary.bytes)?;
    invalid["source_graph"]["graph"]["listing_protection"] = serde_json::json!([]);
    assert!(ParsedLibrary::from_json(&serde_json::to_vec(&invalid)?).is_err());
    let request = Request {
        format: InputFormat::HspiceDeck,
        input: SourceInput::File(root),
        libraries: vec![LibraryInput::Source(SourceInput::File(lib.clone()))],
        search_paths: Vec::new(),
    };
    let raw = prepare(&request, &Options::default(), &Cancellation::default())?;
    fs::remove_file(lib)?;
    let cached = prepare(
        &Request {
            libraries: vec![LibraryInput::Parsed(parsed)],
            ..request
        },
        &Options::default(),
        &Cancellation::default(),
    )?;
    assert_eq!(raw.primary.bytes, cached.primary.bytes);
    assert_eq!(listing_graph(&raw)?, listing_graph(&cached)?);
    let graph = listing_graph(&cached)?;
    assert_eq!(graph.visits.len(), 2);
    assert!(graph.listing_protected(1, 3));
    assert!(graph.listing_protected(1, 4));
    assert!(!graph.listing_protected(0, 3));
    check_protected_divider(dir.path(), &cached)
}

#[test]
fn hspice_listing_boundaries_reject_invalid_or_nonbare_directives() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.cir");
    for region in [
        ".prot FREELIB\nR1 in 0 1k\n.unprot",
        ".unprotect\nR1 in 0 1k",
        ".protect\nR1 in 0 1k",
        ".prot\n.protect\nR1 in 0 1k\n.unprot\n.unprotect",
        ".prot\nR1 in 0 1k\n.unprot extra",
    ] {
        fs::write(
            &root,
            format!("Invalid region\nV1 in 0 2\n{region}\n.op\n.end\n"),
        )?;
        let Err(error) = compile(&root, InputFormat::HspiceDeck) else {
            anyhow::bail!("invalid listing protection was admitted: {region}");
        };
        ensure!(
            format!("{error:#}").contains("listing"),
            "{region}: {error:#}"
        );
    }
    Ok(())
}

#[test]
fn unqualified_hspice_semantics_are_errors() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.cir");
    for (card, expected) in [
        ("X1 a b cell m=4", "unknown HSPICE subcircuit"),
        (
            ".subckt cell a b\nXrec a b cell\n.ends cell\nX1 a b cell",
            "recursive HSPICE subcircuit",
        ),
        (".option XMULT_IN_EXP=maybe", "invalid HSPICE XMULT_IN_EXP"),
        (
            ".model mos NMOS LEVEL=49",
            "requires an exact supported VERSION",
        ),
        (
            ".model mos NMOS LEVEL=49 VERSION=3.24",
            "has no qualified native lowering",
        ),
        (
            ".model mos NMOS LEVEL=53 VERSION=3.3 ACM=4",
            "unsupported HSPICE ACM selector",
        ),
        (".temp 25 50", "multiple-temperature"),
        (
            ".tran 1n 10n 2n 8n START=0",
            "invalid or non-progressing transient timing segment",
        ),
        (
            ".dc gain 1 2 1",
            "unknown or unqualified HSPICE sweep target",
        ),
        (
            ".ac lin 1 1k 2k SWEEP gain 1 2",
            "unsupported HSPICE SWEEP coordinate syntax",
        ),
        (".option post=2", "unqualified HSPICE option"),
        ("E1 a 0 PWL(1) b 0 0,0 1,2 2,3", "qualified DELTA/SMOOTH"),
        (
            "G1 a 0 VCCS PWL(1) b 0 DELTA=0.1 0,0 1,1",
            "qualified DELTA/SMOOTH",
        ),
        ("F1 a 0 PWL(1) V1 0,0 1,1", "qualified DELTA/SMOOTH"),
        ("H1 a 0 CCVS PWL(1) V1 0,0 1,1", "qualified DELTA/SMOOTH"),
    ] {
        fs::write(&root, format!("test\n{card}\n.end\n"))?;
        let error = compile(&root, InputFormat::HspiceDeck)
            .err()
            .context("expected rejection: unsupported semantics")?;
        assert!(format!("{error:#}").contains(expected), "{error:#}");
    }
    Ok(())
}

fn numeric_deck(path: &Path, source: &str, script: &str) -> Result<String> {
    let root = path.join("input.sp");
    fs::write(&root, source)?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    measure_native(path, text, script)?;
    Ok(text.to_owned())
}

fn measure_native(path: &Path, text: &str, script: &str) -> Result<()> {
    let deck = text.strip_suffix(".end\n").context("missing terminator")?;
    fs::write(
        path.join("run.cir"),
        format!(
            "{deck}.control\nset numdgt=17\nset num_threads=1\nset wr_singlescale\n{script}\nquit\n.endc\n.end\n"
        ),
    )?;
    let result = Command::new("ngspice")
        .current_dir(path)
        .args(["-b", "-n", "run.cir"])
        .output()?;
    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    ensure!(
        result.status.success() && !log.to_ascii_lowercase().contains("error:"),
        "{log}\n{text}"
    );
    Ok(())
}

fn values(path: &Path, file: &str) -> Result<Vec<Vec<f64>>> {
    fs::read_to_string(path.join(file))?
        .lines()
        .map(|line| {
            line.split_ascii_whitespace()
                .map(str::parse::<f64>)
                .collect::<std::result::Result<Vec<_>, _>>()
                .map_err(Into::into)
        })
        .collect()
}

#[test]
fn documented_hspice_precedence_examples_and_actual_isolation() -> Result<()> {
    // HSPICE User Guide: Simulation and Analysis, B-2008.09, chapter 10,
    // figure 26 and tables 21/22. Independently constructed companion
    // branches exercise call-site actuals and nested inherited symbols.
    for (policy, chain, default, actual) in [
        ("GLOBAL", -3., -1., -1.),
        ("LOCAL", -(1. + 0.5 + 1. / 3.), -0.5, -0.2),
    ] {
        let dir = tempfile::tempdir()?;
        let text = numeric_deck(
            dir.path(),
            &format!(
                r"Hierarchy
.option parhier={policy}
.param Val=1
Vchain n0 0 1
Vdefault n1 0 1
Vactual n2 0 1
X1 n0 0 Sub1
Xd n1 0 Cell
Xa n2 0 Cell Val=5
.subckt Sub1 a b Val=1
R1 a b Val
X2 a b Sub2
.ends Sub1
.subckt Sub2 a b Val=2
R2 a b Val
X3 a b Sub3
.ends Sub2
.subckt Sub3 a b Val=3
R3 a b Val
.ends Sub3
.subckt Cell a b Val=2
R1 a b Val
.ends Cell
.op
.end
"
            ),
            "op\nwrdata op.dat i(vchain) i(vdefault) i(vactual)",
        )?;
        let actual_values = values(dir.path(), "op.dat")?;
        let row = actual_values.first().context("missing OP data")?;
        assert_eq!(row.len(), 4);
        for (&measured, expected) in row[1..].iter().zip([chain, default, actual]) {
            ensure!(
                (measured - expected).abs() < 1e-10,
                "{policy}: {measured} != {expected}\n{text}"
            );
        }
    }
    Ok(())
}

#[test]
fn nested_multiplier_composes_existing_element_values_in_dc_and_ac() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let text = numeric_deck(
        dir.path(),
        r"Nested multiplier
V1 a 0 dc 1 ac 1
.param factor=2
X1 a 0 outer m={factor}
.subckt outer p n
X2 p n inner m=3
.ends outer
.subckt inner p n
R1 p n 12 m=5
C1 p n 2u m=4
.ends inner
.dc V1 0 2 1
.ac lin 2 1000 2000
.end
",
        "dc V1 0 2 1\nwrdata dc.dat i(v1)\nac lin 2 1000 2000\nwrdata ac.dat i(v1)",
    )?;
    for row in values(dir.path(), "dc.dat")? {
        ensure!(
            row[0].mul_add(2.5, row[1]).abs() < 1e-10,
            "DC {row:?}\n{text}"
        );
    }
    for row in values(dir.path(), "ac.dat")? {
        ensure!((row[1] + 2.5).abs() < 1e-10, "AC {row:?}");
        ensure!(
            (std::f64::consts::TAU * row[0])
                .mul_add(48e-6, row[2])
                .abs()
                < 1e-10,
            "AC {row:?}\n{text}"
        );
    }
    Ok(())
}

#[test]
fn nested_multiplier_and_quoted_values_preserve_transient_time_constant() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let text = numeric_deck(
        dir.path(),
        r"Multiplied capacitor transient
V1 src 0 PULSE(0 1 0 1n 1n 10m 20m)
R1 src out 1k
X1 out 0 outer m=2
.subckt outer p n
X2 p n inner m=3
.ends outer
.subckt inner p n cval=1u
C1 p n 'cval/2' m=2
.ends inner
.tran 10u 6m
.end
",
        "tran 10u 6m 0 10u\nwrdata tran.dat v(out)",
    )?;
    let rows = values(dir.path(), "tran.dat")?;
    let row = rows
        .iter()
        .find(|row| row[0] >= 5e-3)
        .context("missing transient data")?;
    let expected = 1. - (-row[0] / 6e-3).exp();
    ensure!(
        (row[1] - expected).abs() < 5e-5,
        "{row:?} != {expected}\n{text}"
    );
    Ok(())
}

#[test]
fn standalone_diode_breakdown_and_area_scaling() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let text = numeric_deck(
        dir.path(),
        r"HSPICE dimensionless junction
V1 a 0 -5
V2 b 0 -5
D1 a 0 junction AREA=1
D2 b 0 junction AREA=7 M=2
.model junction D (IS=1p BV=5 IBV=100u)
.end
",
        "op\nwrdata op.dat i(v1) i(v2)",
    )?;
    let row = &values(dir.path(), "op.dat")?[0];
    ensure!((row[1] - 100e-6).abs() < 2e-7, "{row:?}\n{text}");
    ensure!((row[2] / row[1] - 14.).abs() < 0.002, "{row:?}\n{text}");
    Ok(())
}

#[test]
fn depletion_modes_and_lexical_model_occurrences() -> Result<()> {
    for mode in [1, 2] {
        let dir = tempfile::tempdir()?;
        let text = numeric_deck(
            dir.path(),
            &format!(
                r"HSPICE junction charge
.option parhier=local
V1 a 0 dc 0.2 ac 1
V2 b 0 dc 0.2 ac 1
X1 a 0 outer cap=2n
X2 b 0 outer cap=5n
.subckt outer p n cap=1n
.model junction D (IS=1p CJ='cap' PB=0.8 M=0.5)
.subckt inner q r
D1 q r junction AREA=3 M=2
.ends inner
Xinside p n inner
.ends outer
.option dcap={mode}
.end
"
            ),
            "ac lin 1 1000 1000\nwrdata ac.dat i(v1) i(v2)",
        )?;
        let row = &values(dir.path(), "ac.dat")?[0];
        let factor = if mode == 1 {
            (1.0_f64 - 0.2 / 0.8).powf(-0.5)
        } else {
            1. + 0.5 * 0.2 / 0.8
        };
        for (actual, cap) in [(row[2], 2e-9), (row[4], 5e-9)] {
            let expected = -std::f64::consts::TAU * 1000. * 6. * cap * factor;
            ensure!(
                (actual / expected - 1.).abs() < 1e-5,
                "{row:?} expected {expected}\n{text}"
            );
        }
    }
    Ok(())
}

#[test]
fn transient_start_is_bound_without_reinterpreting_schedules() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use ngspice_rs_preprocess::analysis_plan::{Directive, timing::IntegrationCeiling};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("tran.sp");
    for (source, count, start, cap, uic) in [
        (".tran 1n 10n START=2n UIC", 1, 2e-9, 0.25e-9, true),
        (".tran 1n 10n 2n 0.25n", 1, 2e-9, 0.25e-9, false),
        (".tran 1n 10n 2n 20n START=2n", 2, 2e-9, 0.25e-9, false),
    ] {
        fs::write(
            &root,
            format!(
                "Transient\nV1 a 0 1\nR1 a 0 1k\n{source}\n.option DELMAX=.25n RELTOL=1e-4\n.end\n"
            ),
        )?;
        let bundle = compile(&root, InputFormat::HspiceDeck)?;
        let native = std::str::from_utf8(&bundle.primary.bytes)?;
        ensure!(
            !native
                .lines()
                .any(|line| line.to_ascii_lowercase().starts_with(".tran")),
            "{native}"
        );
        ensure!(
            !native
                .lines()
                .any(|line| line.starts_with(".options")
                    && line.to_ascii_uppercase().contains("DELMAX")),
            "{native}"
        );
        ensure!(
            native.to_ascii_lowercase().contains("reltol=1e-4"),
            "{native}"
        );
        let plan = bundle.analysis_plan.context("missing HSPICE plan")?;
        assert_eq!(plan.entries.len(), 1);
        assert_eq!(plan.entries[0].statement, source);
        let Directive::ScheduledTransient { intent } = &plan.entries[0].directive else {
            anyhow::bail!("missing schedule");
        };
        let timing = intent.bind(parse_spice_constant)?;
        assert_eq!(timing.output.len(), count);
        assert!((timing.start - start).abs() < 1e-22);
        assert_eq!(timing.uic, uic);
        let IntegrationCeiling::Explicit(ceiling) = timing.ceiling else {
            anyhow::bail!("missing explicit integration ceiling");
        };
        assert!((ceiling[0].step - cap).abs() < 1e-22);
    }
    Ok(())
}

#[test]
fn segmented_transient_preserves_continuation_origins_and_candidate_axes() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use model_preprocess_command::WorkBudget;
    use ngspice_rs_preprocess::analysis_plan::{
        Directive, DirectiveOrigin, sweep::SweepTarget, timing::IntegrationCeiling,
    };
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("tran.sp");
    let child = dir.path().join("analysis.sp");
    fs::write(
        &root,
        "Timing\n.param duration=10n\n.param gain=1\nV1 a 0 1\nR1 a 0 1k\n.inc 'analysis.sp'\n.op\n.end\n",
    )?;
    fs::write(
        &child,
        ".tran 1n 'duration'\n+ 2n 30n START=2n SWEEP gain LIN 3 1 3 SWEEP TEMP 25 75 25\n",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let plan = bundle.analysis_plan.context("missing plan")?;
    assert_eq!(plan.entries.len(), 2);
    assert_eq!(plan.native_requests().count(), 1);
    assert_eq!(plan.title.as_deref(), Some("Timing"));
    let entry = &plan.entries[0];
    assert!(
        matches!(&entry.origin, DirectiveOrigin::Source { path, first_line: 1, last_line: 2 } if path == &child)
    );
    assert_eq!(entry.independent_axes.len(), 2);
    assert_eq!(
        entry.independent_axes[0].target,
        SweepTarget::Parameter {
            name: "gain".into()
        }
    );
    assert_eq!(entry.independent_axes[1].target, SweepTarget::Temperature);
    let bound = plan.bind_independent_sweeps(
        0,
        |_, _, raw| parse_spice_constant(raw),
        &WorkBudget::default(),
    )?;
    assert_eq!(bound.count(), 9);
    let Directive::ScheduledTransient { intent } = &entry.directive else {
        anyhow::bail!("missing schedule");
    };
    let timing = intent.bind(|raw| {
        if raw
            .trim_matches(['{', '}', '\''])
            .eq_ignore_ascii_case("duration")
        {
            Ok(10e-9)
        } else {
            parse_spice_constant(raw)
        }
    })?;
    assert_eq!(timing.output.len(), 2);
    assert_eq!(timing.ceiling, IntegrationCeiling::Automatic);
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(
        !native
            .lines()
            .any(|line| matches!(line.split_whitespace().next(), Some(".tran" | ".op")))
    );
    Ok(())
}

#[test]
fn zero_breakdown_sentinel_resolves_in_each_occurrence() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let text = numeric_deck(
        dir.path(),
        r"Instance-specific breakdown
.option parhier=local
V1 a 0 -5
V2 b 0 -5
X1 a 0 junction bv=0.0
X2 b 0 junction bv=5
.subckt junction p n bv=0
.model dm D(IS=1p BV='bv' IBV=100u)
D1 p n dm
.ends junction
.end
",
        "op\nwrdata op.dat i(v1) i(v2)",
    )?;
    let row = &values(dir.path(), "op.dat")?[0];
    ensure!(row[1].abs() < 1e-9, "{row:?}\n{text}");
    ensure!((row[2] - 100e-6).abs() < 2e-7, "{row:?}\n{text}");
    Ok(())
}

#[test]
fn bsim4_occurrence_bins_match_independent_native_reference() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let reference = tempfile::tempdir()?;
    // HSPICE MOS reference J-2014.09, chapter 1: half-open geometry,
    // first matching declaration, per-finger W by default, lexical fallback.
    let source = r"MOS bins
.option parhier=local
.param edge=1u
Vg g 0 dc 1 ac 1
Va a 0 0.8
Vb b 0 0.8
Vc c 0 0.8
Vd d 0 0.8
Ve e 0 0.8
Vf f 0 0.8
X1 a g cell ww=2u ll=edge
X2 b g cell ww=2u ll=0.9u
X3 c g cell ww=6u ll=edge
M4 d g 0 0 n W=2u L=edge NF=2 WNFLAG=0
M5 e g 0 0 n.early L=0.9u W=2u NF=2
M6 f g 0 0 n L=0.9u W=2u NF=2
.subckt cell d g ww=1u ll=1u
.model n.local NMOS LEVEL=54 VERSION=4.7 VTH0=0.6 LMIN=0.5u LMAX=1u WMIN=0.5u WMAX=2u
M1 d g 0 0 n L=ll W=ww NF=2
.ends cell
.model n.early NMOS LEVEL=54 VERSION=4.7.0 VTH0=0.35 LMIN=0.5u LMAX=edge WMIN=0.5u WMAX=2u
.model n.next NMOS LEVEL=54 VERSION=4.7.0 VTH0=0.45 LMIN=edge LMAX=2u WMIN=0.5u WMAX=2u
.model n.wide NMOS LEVEL=54 VERSION=4.7.0 VTH0=0.55 LMIN=0.5u LMAX=2u WMIN=2u WMAX=4u
.model n.overlap NMOS LEVEL=54 VERSION=4.7.0 VTH0=0.8 LMIN=0.5u LMAX=2u WMIN=0.5u WMAX=4u
.end
";
    let script = "dc Vg 0.5 1.5 0.1\nwrdata dc.dat i(va) i(vb) i(vc) i(vd) i(ve) i(vf)\nop\nac lin 2 1k 1meg\nwrdata ac.dat i(va) i(vb) i(vc) i(vd) i(ve) i(vf)";
    let text = numeric_deck(dir.path(), source, script)?;
    let expected = r"Explicit model selection
.options TNOM=25
.temp 25
Vg g 0 dc 1 ac 1
Va a 0 0.8
Vb b 0 0.8
Vc c 0 0.8
Vd d 0 0.8
Ve e 0 0.8
Vf f 0 0.8
Ma a g 0 0 next W=2u L=1u NF=2
Mb b g 0 0 local W=2u L=0.9u NF=2
Mc c g 0 0 wide W=6u L=1u NF=2
Md d g 0 0 wide W=2u L=1u NF=2
Me e g 0 0 early W=2u L=0.9u NF=2
Mf f g 0 0 early W=2u L=0.9u NF=2
.model local NMOS LEVEL=14 VERSION=4.70 VTH0=0.6
.model early NMOS LEVEL=14 VERSION=4.70 VTH0=0.35
.model next NMOS LEVEL=14 VERSION=4.70 VTH0=0.45
.model wide NMOS LEVEL=14 VERSION=4.70 VTH0=0.55
.end
";
    measure_native(reference.path(), expected, script)?;
    for file in ["dc.dat", "ac.dat"] {
        let actual = values(dir.path(), file)?;
        let reference = values(reference.path(), file)?;
        assert_eq!(actual.len(), reference.len());
        for (actual, expected) in actual.iter().zip(reference) {
            assert_eq!(actual.len(), expected.len());
            for (&a, e) in actual.iter().zip(expected) {
                ensure!(
                    (a - e).abs() <= e.abs().mul_add(1e-7, 1e-13),
                    "{file}: {a:e} != {e:e}\n{text}"
                );
            }
        }
    }
    assert!(!text.contains("LMIN") && !text.contains("WMIN"), "{text}");
    Ok(())
}

#[test]
fn bsim4_reference_offsets_and_global_finger_option() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let text = numeric_deck(
        dir.path(),
        r"MOS offset bins
.option WNFLAG=0 DEFL=0.9u DEFW=2u
Vg g 0 1
Vd d 0 0.8
M1 d g 0 0 n NF=2
.model n.low NMOS LEVEL=54 VERSION=4.64 VTH0=0.25 LMIN=0.5u LMAX=1u WMIN=1u WMAX=3u XL=0.1u XLREF=0
.model n.high NMOS LEVEL=54 VERSION=4.64 VTH0=0.6 LMIN=1u LMAX=2u WMIN=1u WMAX=3u XL=0.1u XLREF=0
.end
",
        "op\nwrdata op.dat i(vd)",
    )?;
    let expected = tempfile::tempdir()?;
    measure_native(
        expected.path(),
        r"Selected upper bin
.options TNOM=25
.temp 25
Vg g 0 1
Vd d 0 0.8
M1 d g 0 0 selected L=0.9u W=2u NF=2
.model selected NMOS LEVEL=14 VERSION=4.64 VTH0=0.6 XL=0.1u
.end
",
        "op\nwrdata op.dat i(vd)",
    )?;
    let a = values(dir.path(), "op.dat")?[0][1];
    let e = values(expected.path(), "op.dat")?[0][1];
    ensure!(
        (a - e).abs() <= e.abs().mul_add(1e-7, 1e-13),
        "{a:e} != {e:e}\n{text}"
    );
    Ok(())
}

#[test]
fn bsim4_unqualified_versions_parameters_and_bin_gaps_reject() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("mos.sp");
    for (model, instance, expected) in [
        ("LEVEL=54", "L=1u W=2u", "exact supported VERSION"),
        (
            "LEVEL=54 VERSION=4.6.3",
            "L=1u W=2u",
            "exact supported VERSION",
        ),
        (
            "LEVEL=54 VERSION=4.7 ACM=2",
            "L=1u W=2u",
            "distinct junction kernel",
        ),
        (
            "LEVEL=54 VERSION=4.7 HSPICEONLY=1",
            "L=1u W=2u",
            "unqualified HSPICE BSIM4 model parameter",
        ),
        (
            "LEVEL=54 VERSION=4.7 LMIN=1u LMAX=2u WMIN=1u WMAX=3u",
            "L=2u W=2u",
            "no HSPICE MOS bin",
        ),
        (
            "LEVEL=54 VERSION=4.7 LMIN=1u LMAX=2u WMIN=1u WMAX=3u",
            "L=1u W=2u WNFLAG=2",
            "invalid HSPICE WNFLAG",
        ),
        (
            "LEVEL=54 VERSION=4.7 LMIN=1u LMAX=2u WMIN=1u WMAX=3u",
            "L=1u W=2u HSPICEONLY=3",
            "unqualified HSPICE BSIM4 instance parameter",
        ),
        (
            "LEVEL=54 VERSION=4.7",
            "L=1u W=2u DELVTO=0.1 DELVT0=0.2",
            "duplicate HSPICE MOS instance parameter DELVTO",
        ),
    ] {
        fs::write(
            &root,
            format!(
                "MOS rejection\nV1 d 0 1\nM1 d d 0 0 n {instance}\n.model n.1 NMOS ({model})\n.end\n"
            ),
        )?;
        let error = compile(&root, InputFormat::HspiceDeck)
            .err()
            .context("expected rejection: unqualified MOS semantics")?;
        ensure!(
            format!("{error:#}").contains(expected),
            "{model} {instance}: {error:#}"
        );
    }
    Ok(())
}

#[test]
fn multiplier_and_expression_parameter_have_independent_semantics() -> Result<()> {
    for (option, expected) in [
        ("", -0.002),
        (".option XMULT_IN_EXP=NO", -0.002),
        (".option XMULT_IN_EXP=YES", -0.001),
    ] {
        let dir = tempfile::tempdir()?;
        let source = format!(
            "Independent M semantics\n{option}\nV1 a 0 1\nX1 a 0 cell M=2\n.subckt cell p n M=1\nR1 p n 'M*1k'\n.ends cell\n.end\n"
        );
        let text = numeric_deck(dir.path(), &source, "op\nwrdata op.dat i(v1)")?;
        let rows = values(dir.path(), "op.dat")?;
        let current = rows.first().context("missing operating point")?[1];
        ensure!(
            (current - expected).abs() < 1e-12,
            "{option}: {current} != {expected}\n{text}"
        );
    }
    Ok(())
}

#[test]
fn polynomial_controls_are_not_scalar_parameters() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let text = numeric_deck(
        dir.path(),
        r"Structural controls
.option parhier=local
V1 ctrl 0 2
V2 ctrl2 0 3
X1 ctrl ctrl2 result cell
R1 result 0 1k
.subckt cell a b out a=17 b=19 coefficient=2
E1 out 0 VCVS POLY(2) a 0 b 0 1 coefficient 3 4 5 6
.ends cell
.end
",
        "op\nwrdata op.dat v(result)",
    )?;
    // 1 + 2*2 + 3*3 + 4*2^2 + 5*2*3 + 6*3^2
    let row = &values(dir.path(), "op.dat")?[0];
    ensure!((row[1] - 114.).abs() < 1e-10, "{row:?}\n{text}");
    Ok(())
}

#[test]
fn dc_sweep_binds_declared_targets_and_preserves_execution_policy() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use model_preprocess_command::WorkBudget;
    use ngspice_rs_preprocess::analysis_plan::{
        Directive,
        sweep::{SweepExecution, SweepTarget},
    };
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("sweep.sp");
    fs::write(
        &root,
        concat!(
            "Parameter sweep\n.param vgain=1 np=3 increment=0.5\nV1 a 0 1\nV2 b 0 2\nR1 a 0 1k\n",
            ".dc vgain START=1 STOP=2 STEP=increment SWEEP TEMP LIN 3 25 75\n",
            ".dc V1 0,2,1 V2 1,3,1\n",
            ".dc TEMP POI np 25 -55 25\n",
            ".dc vgain DEC 2 1 100\n",
            ".end\n",
        ),
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let plan = bundle.analysis_plan.context("missing plan")?;
    let parameter = SweepTarget::Parameter {
        name: "vgain".into(),
    };
    let expected = [
        vec![(parameter.clone(), vec![1., 1.5, 2.])],
        vec![
            (SweepTarget::Source { name: "V1".into() }, vec![0., 1., 2.]),
            (SweepTarget::Source { name: "V2".into() }, vec![1., 2., 3.]),
        ],
        vec![(SweepTarget::Temperature, vec![25., -55., 25.])],
        vec![(
            parameter,
            vec![1., 10_f64.sqrt(), 10., 1000_f64.sqrt(), 100.],
        )],
    ];
    let resolve = |raw: &str| match raw.trim_matches(['{', '}']).to_ascii_lowercase().as_str() {
        "np" => Ok(3.),
        "increment" => Ok(0.5),
        _ => parse_spice_constant(raw),
    };
    let work = WorkBudget::default();
    assert_eq!(plan.entries.len(), expected.len());
    for (entry, expected_axes) in plan.entries.iter().zip(expected) {
        let Directive::DcSweep { axes } = &entry.directive else {
            anyhow::bail!("expected DC sweep");
        };
        assert_eq!(axes.len(), expected_axes.len());
        for (axis, (target, values)) in axes.iter().zip(expected_axes) {
            assert_eq!(axis.target, target);
            assert_eq!(axis.execution, SweepExecution::Continuation);
            let bound = axis.bind(resolve, &work)?;
            assert_eq!(bound.len(), values.len());
            for (index, expected) in values.into_iter().enumerate() {
                let actual = bound.value(index).context("missing coordinate")?;
                assert!((actual - expected).abs() <= 1e-12 * expected.abs().max(1.));
            }
        }
    }
    let outer = &plan.entries[0].independent_axes[0];
    assert_eq!(outer.target, SweepTarget::Temperature);
    assert_eq!(outer.execution, SweepExecution::Independent);
    assert_eq!(outer.bind(resolve, &work)?.value(2), Some(75.));
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(
        !native
            .lines()
            .any(|line| line.to_ascii_lowercase().starts_with(".dc "))
    );
    Ok(())
}

#[test]
fn dc_sweep_rejects_unbound_and_ambiguous_names_and_wrong_point_counts() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use model_preprocess_command::WorkBudget;
    use ngspice_rs_preprocess::analysis_plan::Directive;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("sweep.sp");
    for (body, expected) in [
        ("V1 a 0 1\n.dc Vmissing 0 1 1", "unknown or unqualified"),
        (".param v1=1\nV1 a 0 1\n.dc V1 0 1 1", "ambiguous"),
        (
            "V1 a 0 1\n.dc V1 0 1 1 SWEEP missing 0 1 1",
            "unknown or unqualified",
        ),
        (
            ".subckt cell a b x=1\nR1 a b 1k\n.ends cell\n.dc x 0 1 1",
            "unknown or unqualified",
        ),
    ] {
        fs::write(&root, format!("invalid\n{body}\n.end\n"))?;
        let error = compile(&root, InputFormat::HspiceDeck)
            .err()
            .context("expected rejection: invalid sweep target")?;
        assert!(format!("{error:#}").contains(expected), "{error:#}");
    }
    fs::write(
        &root,
        "count mismatch\nV1 a 0 1\n.dc TEMP POI 3 25 50\n.end\n",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let plan = bundle.analysis_plan.context("missing plan")?;
    let Directive::DcSweep { axes } = &plan.entries[0].directive else {
        anyhow::bail!("missing DC sweep");
    };
    let error = axes[0]
        .bind(parse_spice_constant, &WorkBudget::default())
        .err()
        .context("expected rejection: point count mismatch")?;
    assert!(error.to_string().contains("point-list count"));
    Ok(())
}

#[test]
fn bsim4_initial_vector_preserves_all_three_startup_voltages() -> Result<()> {
    // HSPICE User Guide: Simulation and Analysis, B-2008.09, active
    // elements, specifies IC in external VDS, VGS, VBS order. Native
    // ngspice 47 interprets a parenthesized vector differently, so the
    // preparation stage must emit a comma vector of individual scalars.
    let reference = tempfile::tempdir()?;
    let circuit = r"MOS vector initial condition
Vdd supply 0 1
Vg g 0 PULSE(0 1 2n 1n 1n 5n 20n)
R1 supply d 1k
C1 d 0 1p IC=0.15
M1 d g 0 0 selected L=1u W=2u IC=0.15,0.85,-0.05
.model selected NMOS LEVEL=14 VERSION=4.70 VTH0=0.4
.end
";
    let script = "tran 0.1n 12n uic\nwrdata tran.dat v(d) i(vdd)";
    let expected = circuit.replacen('\n', "\n.options TNOM=25\n.temp 25\n", 1);
    measure_native(reference.path(), &expected, script)?;
    let expected = values(reference.path(), "tran.dat")?;
    ensure!(expected.len() > 100, "missing reference trajectory");
    for vector in [
        "0.15,0.85,-0.05",
        "0.15 0.85 -0.05",
        "(0.15,0.85,-0.05)",
        "(0.15),(0.85),(-0.05)",
        "'vd0','vg0','vb0'",
        "('vd0','vg0','vb0')",
    ] {
        let dir = tempfile::tempdir()?;
        let source = circuit
            .replacen('\n', "\n.param vd0=0.15 vg0=0.85 vb0=-0.05\n", 1)
            .replace("LEVEL=14 VERSION=4.70", "LEVEL=54 VERSION=4.7")
            .replace("IC=0.15,0.85,-0.05", &format!("IC={vector}"));
        let text = numeric_deck(dir.path(), &source, script)?;
        let actual = values(dir.path(), "tran.dat")?;
        assert_eq!(actual.len(), expected.len(), "{vector}\n{text}");
        for (actual, expected) in actual.iter().zip(&expected) {
            assert_eq!(actual.len(), expected.len());
            for (&a, &e) in actual.iter().zip(expected) {
                ensure!(
                    (a - e).abs() <= e.abs().mul_add(1e-9, 1e-15),
                    "{vector}: {a:e} != {e:e}\n{text}"
                );
            }
        }
    }
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.cir");
    for vector in ["(0.15,0.85,-0.05,1)", "(0.15,,0.85)", "0.15,,0.85"] {
        let source = circuit
            .replace("LEVEL=14 VERSION=4.70", "LEVEL=54 VERSION=4.7")
            .replace("IC=0.15,0.85,-0.05", &format!("IC={vector}"));
        fs::write(&root, source)?;
        assert!(compile(&root, InputFormat::HspiceDeck).is_err(), "{vector}");
    }
    Ok(())
}

#[test]
fn hspice_parameter_functions_bind_to_each_occurrence() -> Result<()> {
    for (policy, expected) in [
        ("GLOBAL", [15., 12., 12., 12., 7.]),
        ("LOCAL", [15., 29., 41., 29., 16.]),
    ] {
        let dir = tempfile::tempdir()?;
        let text = numeric_deck(
            dir.path(),
            &format!(
                r"Function occurrences
.option parhier={policy}
.param gain=3 f (x)= 'gain*x' g(x)='f(x)+1'
+ rootval='g(4)+2'
.param f(x)='gain*x+0'
Vroot root 0 'rootval'
X1 first fromcaller stage gain=7
X2 second unused stage gain=10
.subckt stage p q gain=5 actual='g(2)'
.param f(x)='gain*x+1'
.param shadow(gain)='gain*2'
V1 p 0 'g(4)+shadow(1)-3'
V2 q 0 'actual'
.ends stage
X3 third ignored stage gain=7
.op
.end
"
            ),
            "op\nwrdata op.dat v(root) v(first) v(second) v(third) v(fromcaller)",
        )?;
        let rows = values(dir.path(), "op.dat")?;
        let row = rows.first().context("missing function OP data")?;
        assert_eq!(row.len(), 6);
        // g(4)+shadow(1)-3 = f(4), with root or occurrence f.
        for (&measured, target) in row[1..].iter().zip(expected) {
            ensure!(
                (measured - target).abs() < 1e-10,
                "{policy}: {measured} != {target}\n{text}"
            );
        }
    }
    Ok(())
}

#[test]
fn hspice_function_actuals_and_runtime_probes_preserve_caller_context() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let text = numeric_deck(
        dir.path(),
        r"Function runtime
.option parhier=local
.param gain=2 f(x)='gain*x'
V1 in 0 dc 1 ac 1 PULSE(0 1 0 1n 1n 10m 20m)
Vmeas in p 0
R1 p 0 1k
X1 p out stage gain=4 av='f(3)'
.subckt stage a b gain=8 av=0
.param fun(x)='f(x)+av'
B1 b 0 V='fun(V(a))'
.ends stage
.op
.ac lin 2 1000 2000
.tran 10u 1m
.end
",
        "op\nwrdata op.dat v(out) v(p)\nac lin 2 1000 2000\nwrdata ac.dat v(out)\ntran 10u 1m 0 10u\nwrdata tran.dat v(out) v(p)",
    )?;
    let rows = values(dir.path(), "op.dat")?;
    ensure!(
        (rows[0][1] - (4.0_f64.mul_add(rows[0][2], 6.))).abs() < 1e-10,
        "{rows:?}\n{text}"
    );
    for row in values(dir.path(), "ac.dat")? {
        ensure!(
            (row[1] - 4.).abs() < 1e-10 && row[2].abs() < 1e-10,
            "{row:?}\n{text}"
        );
    }
    for row in values(dir.path(), "tran.dat")? {
        ensure!(
            (row[1] - (4.0_f64.mul_add(row[2], 6.))).abs() < 1e-8,
            "{row:?}\n{text}"
        );
    }
    Ok(())
}

#[test]
fn hspice_function_malformed_and_cyclic_declarations_are_rejected() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("functions.sp");
    for (source, expected) in [
        (".param f(x,x)='x'", "repeated function formal"),
        (".param f(x)='x'\nV1 a 0 'f(1,2)'", "expects 1 arguments"),
        (
            ".param f(x)='g(x)' g(x)='f(x)'",
            "recursive HSPICE function",
        ),
        (".param f(x)='f(x)'", "recursive HSPICE function"),
    ] {
        fs::write(&root, format!("Function errors\n{source}\n.end\n"))?;
        let error = compile(&root, InputFormat::HspiceDeck)
            .err()
            .context("expected rejection: malformed function")?;
        assert!(format!("{error:#}").contains(expected), "{error:#}");
    }
    Ok(())
}

#[test]
fn hspice_function_geometry_and_model_parameters_match_explicit_native() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let reference = tempfile::tempdir()?;
    let script = "dc Vg 0.5 1.5 0.1\nwrdata dc.dat i(va) i(vb)";
    let text = numeric_deck(
        dir.path(),
        r"Function-based bins
.option parhier=local
.param width(x)='x*1u' length(x)='x*1u'
.param edge=1u threshold(x)='x/10'
Vg g 0 1
Va a 0 0.8
Vb b 0 0.8
X1 a g cell ll=0.9
X2 b g cell ll=1.1
.subckt cell d g ll=1
M1 d g 0 0 n W='width(2)' L='length(ll)'
.model n.a NMOS LEVEL=54 VERSION=4.7 VTH0='threshold(3)' LMIN=0.5u LMAX=edge WMIN=1u WMAX=3u
.model n.b NMOS LEVEL=54 VERSION=4.7 VTH0='threshold(6)' LMIN=edge LMAX=2u WMIN=1u WMAX=3u
.ends cell
.end
",
        script,
    )?;
    measure_native(
        reference.path(),
        r"Explicit bins
.options TNOM=25
.temp 25
Vg g 0 1
Va a 0 0.8
Vb b 0 0.8
Ma a g 0 0 low W=2u L=0.9u
Mb b g 0 0 high W=2u L=1.1u
.model low NMOS LEVEL=14 VERSION=4.70 VTH0=0.3
.model high NMOS LEVEL=14 VERSION=4.70 VTH0=0.6
.end
",
        script,
    )?;
    let actual = values(dir.path(), "dc.dat")?;
    let expected = values(reference.path(), "dc.dat")?;
    assert_eq!(actual.len(), expected.len());
    for (actual, expected) in actual.iter().zip(expected) {
        assert_eq!(actual.len(), expected.len());
        for (&a, e) in actual.iter().zip(expected) {
            ensure!(
                (a - e).abs() <= e.abs().mul_add(1e-7, 1e-13),
                "{a:e} != {e:e}\n{text}"
            );
        }
    }
    Ok(())
}

#[test]
fn hspice_function_linked_continuations_and_scope_isolation() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    fs::write(
        &root,
        r"Linked functions
.option parhier=local
.inc 'functions.lib'
V1 a 0 dc 1 ac 1
X1 a b cell
X2 a c other
.end
",
    )?;
    fs::write(
        dir.path().join("functions.lib"),
        r".subckt cell a b
.param twice (x)='2*x'
+ gain=3
Vsense a n 0
R1 n 0 1k
.param probe(x)='twice(x)+gain*1000*I(Vsense)'
B1 b 0 V='probe (V(a))'
.ends cell
.subckt other a b
.param twice(x)='3*x'
B1 b 0 V='twice(V(a))'
.ends other
",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        anyhow::bail!("missing native source map")
    };
    assert_eq!(lines.len(), text.lines().count());
    assert!(
        text.lines()
            .zip(lines)
            .any(|(line, origin)| line.starts_with(".func ")
                && origin.source.ends_with("functions.lib")
                && (origin.line, origin.last_line) == (2, 3))
    );
    measure_native(
        dir.path(),
        text,
        "op\nwrdata op.dat v(b) v(c)\nac lin 2 1000 2000\nwrdata ac.dat v(b) v(c)",
    )?;
    let op = values(dir.path(), "op.dat")?;
    ensure!(
        (op[0][1] - 5.).abs() < 1e-10 && (op[0][2] - 3.).abs() < 1e-10,
        "{op:?}\n{text}"
    );
    for row in values(dir.path(), "ac.dat")? {
        ensure!(
            (row[1] - 5.).abs() < 1e-10
                && row[2].abs() < 1e-10
                && (row[3] - 3.).abs() < 1e-10
                && row[4].abs() < 1e-10,
            "{row:?}\n{text}"
        );
    }
    fs::write(
        &root,
        r"Invisible function
.option parhier=local
.inc 'functions.lib'
.param outside(x)='twice(x)'
V1 a 0 'outside(2)'
.end
",
    )?;
    let error = compile(&root, InputFormat::HspiceDeck)
        .err()
        .context("expected rejection: local function escapes scope")?;
    assert!(
        format!("{error:#}").contains("not visible in this occurrence"),
        "{error:#}"
    );
    Ok(())
}

#[test]
fn bsim4_lithography_scaling_preserves_occurrence_scope_and_drawn_bin_selection() -> Result<()> {
    let actual = tempfile::tempdir()?;
    let expected = tempfile::tempdir()?;
    let source = r"Model lithography scaling
.option parhier=local
Vg g 0 dc 0.8 ac 1 PULSE(0.3 1 1n 0.5n 0.5n 2n 5n)
Vd d 0 0.7
Ve e 0 0.7
Vf f 0 0.7
Vh h 0 0.7
X1 d g cell f=0.5
X2 e g cell f=0.75
X3 f g cell f=-1
M4 h g 0 0 shrink L=1u W=4u NF=2
.subckt cell d g f=1
M1 d g 0 0 local L=1u W=4u NF=2
.model local NMOS LEVEL=54 VERSION=4.7 VTH0=0.4 XL=0.03u XW=0.05u LMLT='f' WMLT='f'
.ends cell
.model shrink.1 NMOS LEVEL=54 VERSION=4.7 VTH0=0.7 LMIN=0.1u LMAX=0.9u WMIN=0.1u WMAX=4u
.model shrink.2 NMOS LEVEL=54 VERSION=4.7 VTH0=0.4 XL=0.03u XW=0.05u LMIN=0.9u LMAX=2u WMIN=0.1u WMAX=4u LMLT=0.5 WMLT=0.5
.end
";
    let reference = r"Explicit scaled channel dimensions
.options TNOM=25
.temp 25
Vg g 0 dc 0.8 ac 1 PULSE(0.3 1 1n 0.5n 0.5n 2n 5n)
Vd d 0 0.7
Ve e 0 0.7
Vf f 0 0.7
Vh h 0 0.7
Md d g 0 0 model L=0.5u W=2u NF=2
Me e g 0 0 model L=0.75u W=3u NF=2
Mf f g 0 0 model L=1u W=4u NF=2
Mh h g 0 0 model L=0.5u W=2u NF=2
.model model NMOS LEVEL=14 VERSION=4.70 VTH0=0.4 XL=0.03u XW=0.05u
.end
";
    let script = "dc Vg 0.4 1.2 0.1\nwrdata dc.dat i(vd) i(ve) i(vf) i(vh)\nop\nac lin 2 1k 1meg\nwrdata ac.dat i(vd) i(ve) i(vf) i(vh)\ntran 0.1n 10n 0 0.1n\nlinearize i(vd) i(ve) i(vf) i(vh)\nwrdata tran.dat i(vd) i(ve) i(vf) i(vh)";
    for (version, native) in [("4.5", "4.5"), ("4.6.4", "4.64"), ("4.7", "4.70")] {
        let source = source.replace("VERSION=4.7", &format!("VERSION={version}"));
        let reference = reference.replace("VERSION=4.70", &format!("VERSION={native}"));
        let text = numeric_deck(actual.path(), &source, script)?;
        measure_native(expected.path(), &reference, script)?;
        for file in ["dc.dat", "ac.dat", "tran.dat"] {
            let rows = values(actual.path(), file)?;
            let reference_values = values(expected.path(), file)?;
            assert_eq!(rows.len(), reference_values.len());
            for (row, reference) in rows.iter().zip(reference_values) {
                assert_eq!(row.len(), reference.len());
                for (&actual, expected) in row.iter().zip(reference) {
                    ensure!(
                        (actual - expected).abs() <= expected.abs().mul_add(1e-7, 1e-13),
                        "{file}: {actual:e} != {expected:e}\n{text}"
                    );
                }
            }
        }
        assert!(!text.contains("LMLT") && !text.contains("WMLT"), "{text}");
    }
    Ok(())
}

#[test]
fn bsim4_mobility_reset_and_threshold_alias_preserve_occurrence_scope() -> Result<()> {
    let actual = tempfile::tempdir()?;
    let expected = tempfile::tempdir()?;
    let source = r"Occurrence mobility and threshold modifiers
.option parhier=local
Vg g 0 dc 0.8 ac 1 PULSE(0.3 1 1n 0.5n 0.5n 2n 5n)
Vd d 0 0.7
Ve e 0 0.7
Vf f 0 0.7
X1 d g cell u=0.5 dv=0.03
X2 e g cell u=-0.75 dv=-0.02
M3 f g 0 0 n L=1u W=4u NF=2 MULU0=-2 DELVTO=0.01
.subckt cell d g u=1 dv=0
M1 d g 0 0 n L=1u W=4u NF=2 MULU0='u' DELVT0='dv'
.ends cell
.model n NMOS LEVEL=54 VERSION=4.7 VTH0=0.4
.end
";
    let reference = r"Explicit occurrence modifiers
.options TNOM=25
.temp 25
Vg g 0 dc 0.8 ac 1 PULSE(0.3 1 1n 0.5n 0.5n 2n 5n)
Vd d 0 0.7
Ve e 0 0.7
Vf f 0 0.7
Md d g 0 0 model L=1u W=4u NF=2 MULU0=0.5 DELVTO=0.03
Me e g 0 0 model L=1u W=4u NF=2 MULU0=1 DELVTO=-0.02
Mf f g 0 0 model L=1u W=4u NF=2 MULU0=1 DELVTO=0.01
.model model NMOS LEVEL=14 VERSION=4.70 VTH0=0.4
.end
";
    let script = "dc Vg 0.4 1.2 0.1\nwrdata dc.dat i(vd) i(ve) i(vf)\nop\nac lin 2 1k 1meg\nwrdata ac.dat i(vd) i(ve) i(vf)\ntran 0.1n 10n 0 0.1n\nlinearize i(vd) i(ve) i(vf)\nwrdata tran.dat i(vd) i(ve) i(vf)";
    for (version, native) in [("4.5", "4.5"), ("4.6.4", "4.64"), ("4.7", "4.70")] {
        let source = source.replace("VERSION=4.7", &format!("VERSION={version}"));
        let reference = reference.replace("VERSION=4.70", &format!("VERSION={native}"));
        let text = numeric_deck(actual.path(), &source, script)?;
        measure_native(expected.path(), &reference, script)?;
        for file in ["dc.dat", "ac.dat", "tran.dat"] {
            let rows = values(actual.path(), file)?;
            let reference_values = values(expected.path(), file)?;
            assert_eq!(rows.len(), reference_values.len());
            for (row, reference) in rows.iter().zip(reference_values) {
                assert_eq!(row.len(), reference.len());
                for (&actual, expected) in row.iter().zip(reference) {
                    ensure!(
                        (actual - expected).abs() <= expected.abs().mul_add(1e-7, 1e-13),
                        "{file}: {actual:e} != {expected:e}\n{text}"
                    );
                }
            }
        }
        assert!(!text.contains("DELVT0"), "{text}");
    }
    Ok(())
}

#[test]
fn hspice_timing_options_are_bound_as_distinct_source_policies() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use ngspice_rs_preprocess::analysis_plan::{
        Directive, DirectiveOrigin,
        timing::{IntegrationCeiling, SavedOutput, StepControl},
    };
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("timing.sp");
    for (options, expected_output, legacy) in [
        ("", SavedOutput::AcceptedSteps, false),
        (
            ".option INTERP RMIN=1e-3 RMAX=2",
            SavedOutput::LinearInterpolation,
            false,
        ),
        (
            ".option INTERP=0 RUNLVL=0 RMIN=1e-3 RMAX=2",
            SavedOutput::AcceptedSteps,
            true,
        ),
        (
            ".option INTERP=1 RUNLVL=0",
            SavedOutput::LinearInterpolation,
            true,
        ),
    ] {
        fs::write(
            &root,
            format!(
                "Timing policies\nV1 a 0 1\nR1 a 0 1k\n.tran 1n 10n 2n 20n START=2n\n{options}\n.end\n"
            ),
        )?;
        let bundle = compile(&root, InputFormat::HspiceDeck)?;
        let native = std::str::from_utf8(&bundle.primary.bytes)?;
        for line in native
            .lines()
            .filter(|line| line.to_ascii_lowercase().starts_with(".options"))
        {
            for option in ["DELMAX", "INTERP", "RUNLVL", "RMIN", "RMAX"] {
                assert!(!line.to_ascii_uppercase().contains(option), "{native}");
            }
        }
        let plan = bundle.analysis_plan.context("missing timing plan")?;
        let Directive::ScheduledTransient { intent } = &plan.entries[0].directive else {
            anyhow::bail!("missing schedule");
        };
        let timing = intent.bind(parse_spice_constant)?;
        assert_eq!(timing.saved_output, expected_output);
        assert_eq!(timing.ceiling, IntegrationCeiling::Automatic);
        if options.contains("INTERP") {
            let option = intent.options.interp.as_ref().context("lost INTERP")?;
            assert!(
                matches!(&option.origin, DirectiveOrigin::Source {path, first_line: 5, last_line: 5} if path == &root)
            );
        }
        match timing.step_control {
            StepControl::RunLevel {
                level,
                soft_maximum,
            } => {
                assert!(!legacy);
                assert_eq!(level, 3);
                assert!((soft_maximum - 0.9e-9).abs() < 1e-22);
            }
            StepControl::Legacy(bounds) => {
                assert!(legacy);
                assert_eq!(bounds.len(), 2);
                for (segment, step) in bounds.iter().zip([1e-9, 2e-9]) {
                    let rmin = if options.contains("RMIN") { 1e-3 } else { 1e-9 };
                    let rmax = if options.contains("RMAX") { 2. } else { 5. };
                    assert!((segment.minimum / (step * rmin) - 1.).abs() < 1e-12);
                    assert!((segment.maximum / (step * rmax) - 1.).abs() < 1e-12);
                }
            }
        }
    }
    for (tran, options) in [
        (".tran 1n 10n", ".option INTERP=2"),
        (".tran 1n 10n", ".option RUNLVL=7"),
        (".tran 1n 10n", ".option RUNLVL=0 RMIN=2 RMAX=1"),
        (".tran 1n 10n 2n .5n", ".option DELMAX=.25n"),
    ] {
        fs::write(
            &root,
            format!("Invalid timing\nV1 a 0 1\nR1 a 0 1k\n{tran}\n{options}\n.end\n"),
        )?;
        assert!(
            compile(&root, InputFormat::HspiceDeck).is_err(),
            "{tran} {options}"
        );
    }
    Ok(())
}

#[test]
fn occurrence_model_binding_retains_typed_declarations_across_scopes() -> Result<()> {
    use model_preprocess_simplis::source_dialect::model_mapping::Device;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("typed.sp");
    fs::write(
        &root,
        r"Typed model declaration identity
.option parhier=local
.param scale=1 f(x)='scale*x'
Vd diode_node 0 0.6
Vm mos_node 0 0.8
Vg gate 0 1
Xd diode_node dcell
Xm mos_node gate mcell
.subckt dcell p
.param bv=0 isat=1e-14
D1 p 0 shared
.model shared D (IS='f(isat)' BV='bv')
.ends dcell
.subckt mcell d g
M1 d g 0 0 shared L=1u W=2u
.model shared NMOS LEVEL=54 VERSION=4.7 VTH0=0.4
.ends mcell
.op
.end
",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let [diode, mos] = bundle.model_selections.as_slice() else {
        anyhow::bail!("expected exactly two typed model selections");
    };
    assert_eq!(diode.card.name.to_ascii_lowercase(), "shared");
    assert_eq!(mos.card.name.to_ascii_lowercase(), "shared");
    assert_eq!(diode.mapping.device, Device::Diode3);
    assert_eq!(mos.mapping.device, Device::Bsim4);
    assert_eq!(mos.effective_version.as_deref(), Some("4.70"));
    assert_ne!(diode.scope, mos.scope);
    let diode_location = diode.linked.context("missing diode declaration identity")?;
    let mos_location = mos.linked.context("missing MOS declaration identity")?;
    assert_eq!(diode_location.visit, mos_location.visit);
    assert_ne!(diode_location.scope, mos_location.scope);
    let Provenance::Native {
        source_graph: Some(graph),
        ..
    } = &bundle.primary.provenance
    else {
        anyhow::bail!("missing combined source graph");
    };
    assert_eq!(
        graph.scopes[diode_location.scope].name.as_deref(),
        Some("dcell")
    );
    assert_eq!(
        graph.scopes[mos_location.scope].name.as_deref(),
        Some("mcell")
    );
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    measure_native(dir.path(), native, "op\nwrdata actual.dat i(vd) i(vm)")?;
    let reference = tempfile::tempdir()?;
    measure_native(
        reference.path(),
        r"Independent native model cards
.options TNOM=25
.temp 25
Vd diode_node 0 0.6
Vm mos_node 0 0.8
Vg gate 0 1
D1 diode_node 0 dmodel
.model dmodel D (LEVEL=3 IS=1e-14 FC=0 FCS=0)
M1 mos_node gate 0 0 mmodel L=1u W=2u
.model mmodel NMOS LEVEL=14 VERSION=4.70 VTH0=0.4
.op
.end
",
        "op\nwrdata expected.dat i(vd) i(vm)",
    )?;
    let actual = values(dir.path(), "actual.dat")?;
    let expected = values(reference.path(), "expected.dat")?;
    assert_eq!(actual.len(), expected.len());
    for (&a, &e) in actual[0][1..].iter().zip(&expected[0][1..]) {
        ensure!(
            (a - e).abs() <= f64::mul_add(e.abs(), 1e-8, 1e-12),
            "{a:e} != {e:e}\n{native}"
        );
    }
    Ok(())
}

#[test]
fn typed_model_binding_rejects_cross_family_instance_references() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("mismatch.sp");
    for (card, instance, diagnostic) in [
        (
            ".model wrong D(IS=1e-14)",
            "M1 a b 0 0 wrong L=1u W=2u",
            "non-MOS model",
        ),
        (
            ".model wrong NMOS LEVEL=54 VERSION=4.7",
            "D1 a 0 wrong",
            "non-diode model",
        ),
    ] {
        fs::write(
            &root,
            format!("Wrong model family\n{card}\n{instance}\n.end\n"),
        )?;
        let error = compile(&root, InputFormat::HspiceDeck).expect_err("wrong model family");
        ensure!(format!("{error:#}").contains(diagnostic), "{error:#}");
    }
    Ok(())
}

#[test]
fn shared_linker_retains_repeated_resource_visits_and_restores_language() -> Result<()> {
    use model_normalize_ngspice::linked_source::SourceDialect;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    let child_dir = dir.path().join("models");
    fs::create_dir(&child_dir)?;
    let shared = child_dir.join("shared.lib");
    fs::write(&shared, ".param value={PWR(-2,\n+ 2)}\n")?;
    fs::write(child_dir.join("ps.lib"), "*#PSPICE\n.inc shared.lib\n")?;
    fs::write(
        &root,
        "Repeated physical declaration under distinct lexical contexts\n.option parhier=local\n.subckt hs p\n.inc 'models\\shared.lib'$attached comment\nV1 p 0 'value'\n.ends hs\n.subckt ps p\n.inc 'models\\ps.lib'\nV1 p 0 'value'\n.ends ps\nX1 hp hs\nX2 pp ps\n.param restored='PWR(-3,2)'\nV2 r 0 'restored'\n.op\n.end\n",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let Provenance::Native {
        lines,
        source_graph: Some(graph),
    } = &bundle.primary.provenance
    else {
        anyhow::bail!("missing common linked source graph");
    };
    let path = shared.canonicalize()?;
    let mut occurrences = std::collections::BTreeMap::new();
    for origin in lines
        .iter()
        .filter(|origin| origin.source == path && origin.line == 1)
    {
        assert_eq!(origin.last_line, 2);
        let location = origin.linked.context("missing linked occurrence")?;
        if let Some(previous) = occurrences.insert(location.visit, location) {
            assert_eq!(previous, location);
        }
    }
    let locations = occurrences.into_values().collect::<Vec<_>>();
    let [first, second] = locations.as_slice() else {
        anyhow::bail!("expected two resource visits, got {locations:?}");
    };
    assert_ne!(first.visit, second.visit);
    assert_ne!(first.scope, second.scope);
    assert_eq!(graph.visits[first.visit].dialect, SourceDialect::Hspice);
    assert_eq!(graph.visits[second.visit].dialect, SourceDialect::Pspice);
    assert_eq!(graph.scopes[first.scope].name.as_deref(), Some("hs"));
    assert_eq!(graph.scopes[second.scope].name.as_deref(), Some("ps"));
    assert_eq!(graph.visits[first.visit].parent, Some(0));
    assert_ne!(graph.visits[second.visit].parent, Some(0));
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    measure_native(dir.path(), text, "op\nwrdata actual.dat v(hp) v(pp) v(r)")?;
    let observed = values(dir.path(), "actual.dat")?;
    for (a, e) in observed[0][1..].iter().zip([-4., 4., -9.]) {
        ensure!((*a - e).abs() < 1e-12, "{a} != {e}\n{text}");
    }
    Ok(())
}

#[test]
fn shared_linker_rejects_resource_cycles_and_opaque_hspice_payloads() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    let child = dir.path().join("child.lib");
    fs::write(&root, "Resource cycle\n.inc child.lib\n.end\n")?;
    fs::write(&child, ".inc root.sp\n")?;
    let error = compile(&root, InputFormat::HspiceDeck).expect_err("include cycle");
    ensure!(
        format!("{error:#}").contains("recursive ngspice source include"),
        "{error:#}"
    );
    for start in [".control", ".file hidden"] {
        fs::write(&child, format!("{start}\n.inc missing.lib\n"))?;
        let error = compile(&root, InputFormat::HspiceDeck).expect_err("opaque payload");
        let text = format!("{error:#}");
        ensure!(
            text.contains("unsupported standalone SPICE command") && text.contains("child.lib:1"),
            "{text}"
        );
        ensure!(!text.contains("cannot resolve source file"), "{text}");
    }
    Ok(())
}

#[test]
fn pspice_definitions_keep_local_scope_and_ordinary_m_actuals() -> Result<()> {
    for (policy, hs_current) in [("GLOBAL", -0.0001), ("LOCAL", -0.0005)] {
        let dir = tempfile::tempdir()?;
        let root = dir.path().join("root.sp");
        fs::write(
            dir.path().join("ps.lib"),
            r"*#PSPICE
.subckt outer p n params: gain=2
.param rbase=100 local=4
X1 p n inner params: factor={gain} m={local}
.ends outer
.subckt inner p n params: factor=1 m=1
R1 p n {rbase*factor*m}
.ends inner
",
        )?;
        fs::write(
            &root,
            format!(
                r"Mixed hierarchy
.option parhier={policy} xmult_in_exp=no
.param gain=10 rbase=1000
.inc ps.lib
Vps p 0 1
Vhs h 0 1
Xps p 0 outer gain=3
Xhs h 0 hcell
.subckt hcell p n gain=2
R1 p n 'gain*1k'
.ends hcell
.end
"
            ),
        )?;
        let bundle = compile(&root, InputFormat::HspiceDeck)?;
        let text = std::str::from_utf8(&bundle.primary.bytes)?;
        measure_native(dir.path(), text, "op\nwrdata actual.dat i(vps) i(vhs)")?;
        let observed = values(dir.path(), "actual.dat")?;
        // PSpice inner sees the main-circuit RBASE=1000, not its caller's
        // RBASE=100; FACTOR and M actuals evaluate in OUTER. M is an
        // ordinary argument, not an additional physical scaling factor.
        for (a, e) in observed[0][1..].iter().zip([-1. / 12000., hs_current]) {
            ensure!((*a - e).abs() < 1e-12, "{policy}: {a} != {e}\n{text}");
        }
    }
    Ok(())
}

#[test]
fn hspice_laplace_coefficients_preserve_scope_gain_and_polarity() -> Result<()> {
    // HSPICE's positional coefficients ascend in powers of s, whereas
    // native s_xfer vectors descend. "s" here is also a legal scalar
    // parameter, not the physical transform variable.
    let directory = tempfile::tempdir()?;
    let root = directory.path().join("root.sp");
    fs::write(
        &root,
        "Scoped differential filters\n.option parhier=local reltol=1e-7\n.subckt filter p n out gout s=2 tau=1m\nE1 out 0 LAPLACE p n s,0 / 1,'tau' SCALE=2\nG1 gout 0 LAPLACE p n s/1,tau SCALE=2 M=3\n.ends filter\nV1 in ref DC 0 AC 1 PWL(0 0 1u 1 5m 1)\nVref ref 0 2\nX1 in ref out1 gout1 filter s=2 tau=1m\nX2 in ref out2 gout2 filter s=3 tau=2m\nR1 out1 0 1k\nR2 out2 0 1k\nRg1 gout1 0 1\nRg2 gout2 0 1\n.end\n",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        anyhow::bail!("missing native source provenance");
    };
    assert_eq!(text.lines().count(), lines.len());
    assert_eq!(text.matches("s_xfer").count(), 4);
    for line in [4, 5] {
        assert!(lines.iter().filter(|origin| origin.line == line).count() >= 6);
    }
    measure_native(
        directory.path(),
        text,
        "ac lin 5 100 500\nwrdata ac.dat v(out1) v(gout1) v(out2) v(gout2)\ntran 0.1u 5m 0 0.1u\nwrdata tran.dat v(out1) v(gout1) v(out2) v(gout2)",
    )?;
    let ac = values(directory.path(), "ac.dat")?;
    assert_eq!(ac.len(), 5);
    for row in ac {
        let [frequency, re1, im1, gre1, gim1, re2, im2, gre2, gim2] = row.as_slice() else {
            anyhow::bail!("unexpected AC row {row:?}");
        };
        for (tau, gain, re, im, gre, gim) in [
            (0.001, 4., *re1, *im1, *gre1, *gim1),
            (0.002, 6., *re2, *im2, *gre2, *gim2),
        ] {
            let omega = std::f64::consts::TAU * frequency * tau;
            let expected = gain / omega.mul_add(omega, 1.);
            assert!((re - expected).abs() < 1e-8, "{row:?}");
            assert!(expected.mul_add(omega, im).abs() < 1e-8, "{row:?}");
            assert!(3.0f64.mul_add(re, gre).abs() < 1e-8, "{row:?}");
            assert!(3.0f64.mul_add(im, gim).abs() < 1e-8, "{row:?}");
        }
    }
    let transient = values(directory.path(), "tran.dat")?;
    for row in &transient {
        let [time, out1, gout1, out2, gout2] = row.as_slice() else {
            anyhow::bail!("unexpected transient row {row:?}");
        };
        if *time >= 1e-6 {
            for (tau, gain, voltage, current) in [
                (0.001_f64, 4., *out1, *gout1),
                (0.002_f64, 6., *out2, *gout2),
            ] {
                let ramp = 1e-6;
                let fraction = -(-ramp / tau).exp_m1() * tau / ramp;
                let expected = gain * (fraction.mul_add(-(-(time - ramp) / tau).exp(), 1.));
                assert!((voltage - expected).abs() < 2e-4, "{row:?}");
                assert!(3.0f64.mul_add(voltage, current).abs() < 1e-6, "{row:?}");
            }
        }
    }
    assert!(transient.last().context("missing transient samples")?[0] >= 0.004_999);
    Ok(())
}

#[test]
fn foreign_resources_cannot_override_root_analysis_policy() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    let child = dir.path().join("child.lib");
    fs::write(
        &root,
        "Root policy\n.include child.lib\nV1 a 0 1\nR1 a 0 1k\n.op\n.end\n",
    )?;
    for directive in [".temp 100", ".op", ".tran 1n 10n", ".option reltol=1e-3"] {
        fs::write(&child, format!("*#PSPICE\n{directive}\n"))?;
        let err = compile(&root, InputFormat::HspiceDeck).expect_err("foreign global policy");
        let text = format!("{err:#}");
        assert!(text.contains("circuit-wide policy belongs"), "{text}");
        assert!(text.contains("child.lib:2"), "{text}");
    }

    // Ordinary same-language include files remain part of the root deck.
    fs::write(&child, ".temp 50\n.option reltol=1e-5\n")?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(native.contains(".temp 50"), "{native}");
    assert!(!native.contains(".temp 25"), "{native}");

    // Independent catalogs have no authority over the receiving analysis,
    // whether admitted directly or deserialized.
    fs::write(&root, "Catalog policy\nV1 a 0 1\nR1 a 0 1k\n.op\n.end\n")?;
    let library = compile(&child, InputFormat::HspiceLibrary)?;
    let cached = ParsedLibrary::from_json(&library.primary.bytes)?;
    for library in [
        LibraryInput::Source(SourceInput::File(child)),
        LibraryInput::Parsed(cached),
    ] {
        let request = Request {
            format: InputFormat::HspiceDeck,
            input: SourceInput::File(root.clone()),
            libraries: vec![library],
            search_paths: Vec::new(),
        };
        let err = prepare(&request, &Options::default(), &Cancellation::default())
            .expect_err("catalog global policy");
        assert!(format!("{err:#}").contains("catalog resource"), "{err:#}");
    }
    Ok(())
}

#[test]
fn same_named_pspice_and_hspice_junctions_use_independent_physical_variants() -> Result<()> {
    use model_preprocess_simplis::source_dialect::model_mapping::{Device, SelectionOrigin};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    let child = dir.path().join("ps.lib");
    fs::write(
        &child,
        r"*#PSPICE
.subckt ps d m g params: sat=2p
.model diode_base D(IS={sat} N=1.2 BV=5 IBV=1m CJO=2p TT=2n)
.model junction AKO:diode_base D(RS=2)
.model channel NMOS(LEVEL=1 VTO=0.4 KP=100u LAMBDA=0.02)
D1 d 0 junction 2
M1 m g 0 0 channel L=1u W=2u
.ends ps
",
    )?;
    fs::write(
        &root,
        r"Mixed physical junction declarations
.option parhier=local
.inc ps.lib
Vd1 hd 0 DC 0.6 AC 1
Vd2 pd 0 DC 0.6 AC 1
Vm1 hm 0 0.8
Vm2 pm 0 0.8
Vg g 0 1
Xh hd hm g hs
Xp pd pm g ps sat=2p
.subckt hs d m g sat=1p
.model junction D(IS='sat' N=1.2 BV=5 IBV=1m CJO=2p TT=2n RS=2)
.model channel NMOS(LEVEL=54 VERSION=4.7 VTH0=0.4)
D1 d 0 junction AREA=2
M1 m g 0 0 channel L=1u W=2u
.ends hs
.op
.end
",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let selections = &bundle.model_selections;
    assert_eq!(selections.len(), 5);
    for (name, devices) in [
        ("junction", [Device::NativeDiode, Device::Diode3]),
        ("channel", [Device::Mos1, Device::Bsim4]),
    ] {
        let matches = selections
            .iter()
            .filter(|selection| selection.card.name.eq_ignore_ascii_case(name))
            .collect::<Vec<_>>();
        let [ps, hs] = matches.as_slice() else {
            anyhow::bail!("missing mixed typed model {name}");
        };
        assert_eq!([ps.mapping.device, hs.mapping.device], devices);
        assert_eq!(ps.mapping.origin, SelectionOrigin::StandalonePspice);
        assert_eq!(hs.mapping.origin, SelectionOrigin::StandaloneHspice);
        assert_ne!(
            ps.linked.context("missing PSpice location")?.scope,
            hs.linked.context("missing HSPICE location")?.scope
        );
    }
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    let script = "op\nwrdata actual.dat i(vd1) i(vd2) i(vm1) i(vm2)\ndc Vg 0 1.2 0.2\nwrdata dc.dat i(vm1) i(vm2)\nac lin 3 1k 3k\nwrdata ac.dat i(vd1) i(vd2)";
    measure_native(dir.path(), native, script)?;
    let reference = tempfile::tempdir()?;
    measure_native(
        reference.path(),
        r"Independent physical reference
.options TNOM=25
.temp 25
Vd1 hd 0 DC 0.6 AC 1
Vd2 pd 0 DC 0.6 AC 1
Vm1 hm 0 0.8
Vm2 pm 0 0.8
Vg g 0 1
D1 hd 0 hdiode AREA=2
D2 pd 0 pdiode AREA=2
M1 hm g 0 0 hmos L=1u W=2u
M2 pm g 0 0 pmos L=1u W=2u
.model hdiode D(LEVEL=3 IS=1p N=1.2 BV=5 IBV=1m CJ=2p TT=2n RS=2 FC=0 FCS=0 VJ=0.8 PHP=0.8)
.model pdiode D(IS=2p N=1.2 BV=5 IBV=1m CJO=2p TT=2n RS=2 TNOM=27)
.model hmos NMOS(LEVEL=14 VERSION=4.70 VTH0=0.4)
.model pmos NMOS(LEVEL=1 VTO=0.4 KP=100u LAMBDA=0.02 TNOM=27)
.end
",
        script,
    )?;
    compare_reference_outputs(
        dir.path(),
        reference.path(),
        &["actual.dat", "dc.dat", "ac.dat"],
        &format!("mixed junctions\n{native}"),
    )?;
    Ok(())
}

#[test]
fn pspice_transfers_bind_coefficients_without_rebinding_laplace_or_electrical_names() -> Result<()>
{
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    let child = dir.path().join("filters.lib");
    fs::write(
        &child,
        r"*#PSPICE
.subckt filter s gnd out gout tab freq params: gain=2 tau=1m
.param s=99
E1 out gnd LAPLACE {V(s,gnd)} = {gain/(1+s*tau)}
G1 gout gnd LAPLACE {V(s,gnd)} = {gain/(1+s*tau)}
E2 tab gnd TABLE {V(s,gnd)} = (0,0) (2,{2*gain})
E3 freq gnd FREQ {V(s,gnd)} R_I (100,{gain},0) (500,0,{gain})
.ends filter
",
    )?;
    fs::write(
        &root,
        r"Mixed scoped transfer functions
.option parhier=local
.inc filters.lib
V1 input ref DC 1 AC 1
Vref ref 0 2
X1 input ref o1 g1 t1 f1 filter gain=2 tau=1m
X2 input ref o2 g2 t2 f2 filter gain=3 tau=2m
R1 o1 ref 1k
R2 o2 ref 1k
Rg1 g1 ref 1
Rg2 g2 ref 1
Rt1 t1 ref 1k
Rt2 t2 ref 1k
Rf1 f1 ref 1k
Rf2 f2 ref 1k
.end
",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        anyhow::bail!("missing transfer provenance");
    };
    assert_eq!(native.lines().count(), lines.len());
    assert_eq!(native.matches("s_xfer").count(), 4);
    let path = child.canonicalize()?;
    for (line, origin) in native.lines().zip(lines) {
        if line.contains("s_xfer") || line.contains(" xfer ") {
            assert_eq!(origin.source, path);
            assert!((4..=7).contains(&origin.line));
        }
    }
    measure_native(
        dir.path(),
        native,
        "op\nwrdata op.dat v(t1,ref) v(t2,ref)\nac lin 3 100 500\nwrdata ac.dat v(o1,ref) v(g1,ref) v(f1,ref) v(o2,ref) v(g2,ref) v(f2,ref)",
    )?;
    // The C XSPICE s_xfer reference initializes its output to zero in
    // OP even for a nonzero constant input; qualify TABLE in OP and the
    // dynamic kernels in AC instead of mistaking that behavior for the
    // rational function's steady-state gain.
    let op = values(dir.path(), "op.dat")?;
    for (&actual, expected) in op[0][1..].iter().zip([2., 3.]) {
        ensure!((actual - expected).abs() <= 1e-8, "{op:?}\n{native}");
    }
    let ac = values(dir.path(), "ac.dat")?;
    assert_eq!(ac.len(), 3);
    for row in ac {
        let frequency = row[0];
        for (index, gain, tau) in [(1, 2., 0.001), (7, 3., 0.002)] {
            let omega = std::f64::consts::TAU * frequency * tau;
            let re = gain / omega.mul_add(omega, 1.);
            let im = -re * omega;
            let fraction = (frequency - 100.) / 400.;
            let (freq_re, freq_im) = (gain * (1. - fraction), gain * fraction);
            for (&actual, expected) in row[index..index + 6]
                .iter()
                .zip([re, im, -re, -im, freq_re, freq_im])
            {
                ensure!((actual - expected).abs() <= 1e-8, "{row:?}\n{native}");
            }
        }
    }
    Ok(())
}

#[test]
#[expect(
    clippy::literal_string_with_formatting_args,
    reason = "SPICE model expressions use literal braced parameter names, not Rust interpolation"
)]
fn pspice_passive_models_bind_declared_values_and_initialization_per_occurrence() -> Result<()> {
    use model_preprocess_simplis::source_dialect::model_mapping::Device;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    fs::write(
        dir.path().join("passives.lib"),
        r"*#PSPICE
.subckt cell r c l n params: factor=1
.param RM=99
.model RM RES(R={factor} TC1=0.001 T_MEASURED=0 T_ABS=25)
.model CM CAP(C={factor} TC1=0.001 T_MEASURED=0 T_ABS=25)
.model LM IND(L={factor} TC1=0.001 T_MEASURED=0 T_ABS=25)
R1 r n RM 1k
C1 c n CM 1n IC={factor*0.1}
L1 l n LM 1m IC={factor*0.2}
.ends cell
",
    )?;
    fs::write(
        &root,
        r"Mixed passive declarations
.option parhier=global
.param RM=9
.inc passives.lib
Vr1 r1 0 DC 1 AC 1
Vr2 r2 0 DC 1 AC 1
Vc1 c1 0 AC 1
Vc2 c2 0 AC 1
Il1 0 l1 AC 1
Il2 0 l2 AC 1
X1 r1 c1 l1 0 cell factor=2
X2 r2 c2 l2 0 cell factor=3
.end
",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    let kinds = bundle
        .model_selections
        .iter()
        .map(|selection| selection.mapping.device)
        .collect::<Vec<_>>();
    assert_eq!(
        kinds,
        [
            Device::Resistor,
            Device::NativeCapacitor,
            Device::NativeInductor
        ]
    );
    measure_native(
        dir.path(),
        native,
        "op\nwrdata op.dat i(vr1) i(vr2)\nac lin 2 1k 3k\nwrdata ac.dat i(vr1) i(vc1) v(l1) i(vr2) i(vc2) v(l2)",
    )?;
    let op = values(dir.path(), "op.dat")?;
    for (&actual, factor) in op[0][1..].iter().zip([2., 3.]) {
        ensure!(
            (actual + 1. / (1000. * factor * 1.025)).abs() < 1e-12,
            "{op:?}\n{native}"
        );
    }
    for row in values(dir.path(), "ac.dat")? {
        let omega = row[0] * std::f64::consts::TAU;
        for (index, factor) in [(1, 2. * 1.025), (7, 3. * 1.025)] {
            let expected = [
                -1. / (1000. * factor),
                0.,
                0.,
                -omega * 1e-9 * factor,
                0.,
                omega * 1e-3 * factor,
            ];
            for (&actual, expected) in row[index..index + 6].iter().zip(expected) {
                ensure!(
                    (actual - expected).abs() <= f64::mul_add(expected.abs(), 1e-8, 1e-12),
                    "{row:?}\n{native}"
                );
            }
        }
    }
    verify_pspice_passive_initialization(&bundle)?;
    Ok(())
}

#[test]
fn pspice_continuous_switch_model_and_source_identity_bind_together() -> Result<()> {
    use model_preprocess_simplis::source_dialect::model_mapping::Device;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    let child = dir.path().join("switch.lib");
    fs::write(
        &child,
        r"*#PSPICE
.subckt cell supply out ctrl n params: r=10
.model SM VSWITCH(VON=1 VOFF=0 RON={r} ROFF=1k)
S1 supply out ctrl n SM
.ends cell
",
    )?;
    fs::write(
        &root,
        r"Mixed switch occurrence
.option parhier=local
.inc switch.lib
V1 supply 0 1
Vc ctrl 0 0.5
X1 supply a ctrl 0 cell r=10
X2 supply b ctrl 0 cell r=40
R1 a 0 100
R2 b 0 100
.end
",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    assert_eq!(
        bundle.model_selections[0].mapping.device,
        Device::PspiceContinuousVoltageSwitch
    );
    let [identity] = bundle.device_identities.as_slice() else {
        anyhow::bail!("expected one original switch declaration");
    };
    assert_eq!(identity.source, child.canonicalize()?.to_string_lossy());
    assert_eq!(identity.scope, ["cell"]);
    assert_eq!(identity.declared, "S1");
    assert_eq!(
        native
            .lines()
            .filter(|line| line.starts_with(&identity.linked))
            .count(),
        2
    );
    measure_native(dir.path(), native, "op\nwrdata op.dat v(a) v(b)")?;
    let op = values(dir.path(), "op.dat")?;
    for (&actual, expected) in op[0][1..].iter().zip([0.5, 1. / 3.]) {
        ensure!((actual - expected).abs() < 1e-8, "{op:?}\n{native}");
    }
    Ok(())
}

// This independent C-ngspice oracle consumes the electrical circuit, not
// the prepared expression ABI. The hierarchy pass has already hoisted
// occurrence-specific scalar bindings to root scope. Resolve only the
// prepared phase operations in those bindings, retaining the native
// circuit and every independent numerical assertion.
fn project_root_phase_bindings(
    native: &str,
    library: &model_normalize_ngspice::parameter_scope::ModelLibrary,
) -> Result<String> {
    use model_normalize_ngspice::model_card::parse_assignments;
    use std::fmt::Write as _;
    let mut deck = String::new();
    let mut depth = 0_usize;
    for line in native.lines() {
        let directive = line.split_ascii_whitespace().next().unwrap_or("");
        if directive.eq_ignore_ascii_case(".subckt") {
            depth += 1;
        } else if directive.eq_ignore_ascii_case(".ends") {
            depth = depth.checked_sub(1).context("unbalanced oracle scope")?;
        }
        if directive.eq_ignore_ascii_case(".param")
            && (line.contains("ltspice_substitute(") || line.contains("ltspice_phase_select("))
        {
            ensure!(
                depth == 0,
                "oracle phase binding has not been hoisted to root scope"
            );
            for field in parse_assignments(&line[directive.len()..])? {
                let expression = field.expression.context("missing oracle scalar")?;
                let value = library.evaluate_scalar(0, &expression, &[])?;
                writeln!(deck, ".param {}={value:.17e}", field.name)?;
            }
        } else {
            writeln!(deck, "{line}")?;
        }
    }
    ensure!(depth == 0, "unbalanced oracle scope");
    Ok(deck)
}

#[test]
fn oracle_projection_preserves_static_phase_rounding() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    let native = "oracle\n.param raw=1.234567890123456\n.param rounded={ltspice_substitute(raw)}\nV1 a 0 {rounded}\n.end\n";
    let library = ModelLibrary::parse_source(native.as_bytes(), RootKind::Deck)?;
    let projected = project_root_phase_bindings(native, &library)?;
    assert!(!projected.contains("ltspice_substitute("));
    assert!(projected.contains(".param raw=1.234567890123456"));
    let dir = tempfile::tempdir()?;
    measure_native(dir.path(), &projected, "op\nwrdata phase.dat v(a)")?;
    let actual = values(dir.path(), "phase.dat")?;
    ensure!(
        (actual[0][1] - 1.234_567_890_123_46).abs() <= 2e-15,
        "{actual:?}"
    );
    Ok(())
}

#[test]
fn ltspice_resources_preserve_occurrence_waveforms_and_single_series_lowering() -> Result<()> {
    use model_normalize_ngspice::NormalizationPass;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    let child = dir.path().join("lt.lib");
    fs::write(
        &child,
        r"*#LTSPICE
.subckt cell p n w o params: factor=1
.param local={limit(factor,10,1)}
R1 p n {1k*local} noiseless
L1 p o {local*1m} Rser={local*10}
Vwave w n DC {local+10} PULSE({local} {2*local} 1u 0 0 2u 5u 2)
.ends cell
",
    )?;
    fs::write(
        dir.path().join("ps.lib"),
        "*#PSPICE\n.param ps_gain={PWR(-2,2)}\nEps table_out 0 TABLE {V(p1)} = (0,0) (2,{ps_gain+2}) (3,9)\nRps table_out 0 1k\nEstep step_out 0 VALUE={STP(V(p1))}\nRstep step_out 0 1k\n",
    )?;
    fs::write(
        &root,
        r"Mixed LTspice waveform and series topology
.option parhier=global
.param factor=9
.func u(x) {42}
.func lt_intrinsic_limit(x,a,b) {99}
Vroot rootval 0 'u(1)+lt_intrinsic_limit(1,2,3)'
Rroot rootval 0 1k
.inc lt.lib
.inc ps.lib
V1 p1 0 DC 1 AC 1
V2 p2 0 DC 1 AC 1
X1 p1 0 w1 o1 cell factor=2
X2 p2 0 w2 o2 cell factor=4
Rload1 o1 0 100
Rload2 o2 0 100
Rw1 w1 0 1k
Rw2 w2 0 1k
.end
",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(
        bundle
            .normalization
            .contains(&NormalizationPass::LtspiceSourceWaveforms)
    );
    assert!(
        bundle
            .normalization
            .contains(&NormalizationPass::LtspiceSeriesParasitics)
    );
    assert!(
        bundle
            .normalization
            .contains(&NormalizationPass::PspiceSource)
    );
    let (op_deck, ac_deck) = ltspice_reference_decks(&bundle, &child, native)?;
    measure_native(
        dir.path(),
        &op_deck,
        "op\nwrdata op.dat v(o1) v(o2) v(w1) v(w2) v(table_out) v(rootval) v(step_out)",
    )?;
    measure_native(
        dir.path(),
        &ac_deck,
        "ac lin 2 100 1000\nwrdata ac.dat v(o1) v(o2)",
    )?;
    let op = values(dir.path(), "op.dat")?;
    for (&actual, expected) in
        op[0][1..]
            .iter()
            .zip([100. / 120., 100. / 140., 12., 14., 3., 141., 1.])
    {
        ensure!((actual - expected).abs() <= 1e-8, "{op:?}\n{native}");
    }
    for row in values(dir.path(), "ac.dat")? {
        let omega = row[0] * std::f64::consts::TAU;
        for (index, factor) in [(1, 2.), (3, 4.)] {
            let re = 10.0_f64.mul_add(factor, 100.);
            let im = omega * factor * 1e-3;
            let scale = 100. / re.mul_add(re, im * im);
            for (&actual, expected) in row[index..index + 2].iter().zip([scale * re, -scale * im]) {
                ensure!((actual - expected).abs() <= 1e-8, "{row:?}\n{native}");
            }
        }
    }
    Ok(())
}

#[test]
fn ltspice_current_read_policy_remains_local_to_resource() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    fs::write(
        dir.path().join("lt.lib"),
        "*#LTSPICE\n.subckt cell p n o\nL1 p n 1m Rser=2\nB1 o n V=I(L1)\n.ends cell\n",
    )?;
    fs::write(
        &root,
        "Mixed current policy\n.inc lt.lib\nV1 p 0 1\nX1 p 0 out cell\nBroot r 0 V=I(V1)\n.end\n",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    let folded = native.to_ascii_lowercase();
    assert_eq!(
        folded.matches("branch_or_sampled_current(i(l1))").count(),
        1,
        "{native}"
    );
    assert!(folded.contains("broot r 0 v=i(v1)"), "{native}");
    assert!(folded.contains("pn_rseries=2"), "{native}");
    Ok(())
}

#[test]
fn ltspice_deferred_diode_identity_survives_nested_resource_overrides() -> Result<()> {
    use model_normalize_ngspice::{
        linked_source::RootKind, linked_source::SourceDialect, parameter_scope::ModelLibrary,
    };
    use model_preprocess_simplis::source_dialect::model_mapping::Device;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    let child = dir.path().join("lt.lib");
    fs::write(
        &child,
        r"*#LTSPICE
.subckt foreign p n params: sel=1
.model same D(Ron=2 Roff=100 Vfwd=1 LEVEL=2 LEVEL={sel})
D1 p n same
.ends foreign
",
    )?;
    fs::write(
        &root,
        r"Three diode occurrences
.option parhier=global
.param sel=99
.inc lt.lib
X1 a 0 foreign sel=1
X2 b 0 foreign sel=2
.model same D(IS=1p)
D3 c 0 same
.end
",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    assert_eq!(bundle.model_selections.len(), 2);
    let lt = bundle
        .model_selections
        .iter()
        .find(|selection| selection.context.language == SourceDialect::Ltspice)
        .context("missing LTspice selection")?;
    assert_eq!(lt.mapping.device, Device::LtspiceDiode);
    assert_eq!(lt.scope, ["foreign"]);
    assert_eq!(lt.declared_level, None);
    assert_eq!(
        lt.card
            .parameters
            .iter()
            .filter(|field| field.name.eq_ignore_ascii_case("level"))
            .count(),
        2
    );
    assert_eq!(
        lt.linked
            .context("missing model declaration location")?
            .scope,
        1
    );
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let mut levels = Vec::new();
    for model in &library.models {
        if model.card.family.eq_ignore_ascii_case("ltspice_diode") {
            let setters = model
                .card
                .parameters
                .iter()
                .filter(|field| field.name.eq_ignore_ascii_case("level"))
                .collect::<Vec<_>>();
            assert_eq!(setters.len(), 2);
            let expression = setters[1]
                .expression
                .as_deref()
                .context("missing bound LEVEL setter")?;
            levels.push(library.evaluate_scalar(0, expression, &[])?);
        }
    }
    levels.sort_by(f64::total_cmp);
    assert_eq!(levels, [1., 2.], "{native}");
    assert_eq!(native.matches("ltspice_diode").count(), 2);
    assert!(
        native
            .lines()
            .any(|line| line.starts_with(".model ") && line.contains("LEVEL=3")),
        "{native}"
    );
    Ok(())
}

#[test]
fn pspice_ekv_model_is_bound_by_source_identity_in_each_occurrence() -> Result<()> {
    use model_normalize_ngspice::{
        linked_source::{RootKind, SourceDialect},
        parameter_scope::ModelLibrary,
    };
    use model_preprocess_simplis::source_dialect::model_mapping::Device;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    fs::write(
        dir.path().join("ekv.lib"),
        r"*#PSPICE
.subckt cell d g s b params: gain=1
.model same NMOS(LEVEL=5 KP={gain*50u} VTO=0.6)
M1 d g s b same L=2u W=10u
.ends cell
",
    )?;
    fs::write(
        &root,
        r"Mixed EKV model identity
.option parhier=global
.param gain=90
.inc ekv.lib
.model same D(IS=1p)
D1 a 0 same
X1 d1 g 0 0 cell gain=2
X2 d2 g 0 0 cell gain=4
.end
",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let selection = bundle
        .model_selections
        .iter()
        .find(|selection| selection.context.language == SourceDialect::Pspice)
        .context("missing PSpice model selection")?;
    assert_eq!(selection.mapping.device, Device::PspiceEkv26);
    assert_eq!(selection.effective_version.as_deref(), Some("2.6"));
    assert_eq!(selection.declared_level, Some(5));
    assert_eq!(selection.scope, ["cell"]);
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let mut gains = Vec::new();
    for index in 0..library.models.len() {
        if let Some(model) = library.resolve_ekv(
            index,
            &[],
            model_kernel_ekv::pspice::CircuitDefaults::default(),
        )? {
            let bound = model.bind([])?;
            gains.push(bound.device.channel.kp);
            assert!((bound.device.channel.nominal_temperature - 300.15).abs() < 1e-12);
        }
    }
    gains.sort_by(f64::total_cmp);
    assert_eq!(gains.len(), 2);
    for (actual, expected) in gains.into_iter().zip([100e-6, 200e-6]) {
        assert!((actual - expected).abs() < 1e-18);
    }
    Ok(())
}

#[test]
fn simetrix_occurrence_actuals_keep_source_order_and_root_visibility() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    // These are the measured SIMetrix runtime-parameter cases, admitted
    // under an HSPICE root with the opposite (global) parameter policy.
    for (name, fixture, expected) in [
        (
            "duplicate",
            include_str!("fixtures/runtime-parameters/duplicate-actual.net"),
            2.5,
        ),
        (
            "forward",
            include_str!("fixtures/runtime-parameters/forward-actual.net"),
            10. / 11.,
        ),
        (
            "self",
            include_str!("fixtures/runtime-parameters/actual-self.net"),
            10. / 11.,
        ),
        (
            "nested",
            include_str!("fixtures/runtime-parameters/nested-global-shadow.net"),
            10. / 6.,
        ),
    ] {
        let foreign = fixture
            .lines()
            .filter(|line| !matches!(line.trim(), ".op" | ".end"))
            .collect::<Vec<_>>()
            .join("\n");
        fs::write(
            dir.path().join("sim.lib"),
            format!("*#SIMETRIX\n{foreign}\n"),
        )?;
        fs::write(
            &root,
            "Mixed SIMetrix hierarchy\n.option parhier=global\n.inc sim.lib\n.end\n",
        )?;
        let bundle = compile(&root, InputFormat::HspiceDeck)?;
        let text = std::str::from_utf8(&bundle.primary.bytes)?;
        measure_native(dir.path(), text, "op\nwrdata actual.dat v(x)")?;
        let observed = values(dir.path(), "actual.dat")?;
        ensure!(
            (observed[0][1] - expected).abs() < 1e-8,
            "{name}: {observed:?} != {expected}\n{text}"
        );
    }
    Ok(())
}

#[test]
fn simetrix_runtime_intrinsics_preserve_resource_context_and_root_temperature() -> Result<()> {
    use model_normalize_ngspice::NormalizationPass;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    for (name, fixture, reference) in [
        (
            "constants",
            include_str!("fixtures/runtime-builtins/constant-parameter.net"),
            include_str!("fixtures/runtime-builtins/constant-parameter.csv"),
        ),
        (
            "statistics",
            include_str!("fixtures/runtime-builtins/gauss-nominal.net"),
            include_str!("fixtures/runtime-builtins/gauss-nominal.csv"),
        ),
        (
            "unevaluated",
            include_str!("fixtures/runtime-builtins/gauss-undefined.net"),
            include_str!("fixtures/runtime-builtins/gauss-undefined.csv"),
        ),
        (
            "limit",
            include_str!("fixtures/runtime-builtins/limit-order.net"),
            include_str!("fixtures/runtime-builtins/limit-order.csv"),
        ),
        (
            "lncosh",
            include_str!("fixtures/runtime-builtins/lncosh-range.net"),
            include_str!("fixtures/runtime-builtins/lncosh-range.csv"),
        ),
        (
            "temperature",
            include_str!("fixtures/runtime-builtins/temp-expression.net"),
            include_str!("fixtures/runtime-builtins/temp-expression.csv"),
        ),
        (
            "formal",
            include_str!("fixtures/runtime-builtins/formal-shadow.net"),
            include_str!("fixtures/runtime-builtins/formal-shadow.csv"),
        ),
        (
            "reserved function",
            include_str!("fixtures/runtime-builtins/function-reservation.net"),
            include_str!("fixtures/runtime-builtins/function-reservation.csv"),
        ),
    ] {
        let foreign = fixture
            .lines()
            .filter(|line| !matches!(line.trim(), ".op" | ".end") && !line.starts_with(".temp "))
            .collect::<Vec<_>>()
            .join("\n");
        fs::write(
            dir.path().join("sim.lib"),
            format!("*#SIMETRIX\n{foreign}\n"),
        )?;
        fs::write(
            &root,
            "Mixed SIMetrix runtime\n.temp 85\n.param sr_simetrix_analysis_temp=12\n.func sr_simetrix_lncosh(x) {x+1}\nVroot root_probe 0 'sr_simetrix_lncosh(sr_simetrix_analysis_temp)'\n.inc sim.lib\n.end\n",
        )?;
        let bundle = compile(&root, InputFormat::HspiceDeck)?;
        assert!(
            bundle
                .normalization
                .contains(&NormalizationPass::SimetrixIntrinsics),
            "{name}"
        );
        let mut reference = reference.lines();
        let probes = reference
            .next()
            .context("missing reference header")?
            .split(',')
            .skip(1)
            .collect::<Vec<_>>()
            .join(" ");
        let expected = reference
            .next()
            .context("missing reference values")?
            .split(',')
            .skip(1)
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let text = std::str::from_utf8(&bundle.primary.bytes)?;
        measure_native(
            dir.path(),
            text,
            &format!("op\nwrdata actual.dat {probes} v(root_probe)"),
        )?;
        let observed = values(dir.path(), "actual.dat")?;
        ensure!(observed[0].len() == expected.len() + 2, "{name}");
        for (&actual, expected) in observed[0][1..]
            .iter()
            .zip(expected.into_iter().chain([13.]))
        {
            ensure!(
                (actual - expected).abs() <= f64::mul_add(expected.abs(), 1e-9, 1e-10),
                "{name}: {actual} != {expected}\n{text}"
            );
        }
    }
    Ok(())
}

#[test]
fn simetrix_diode_model_identity_and_absolute_temperature_survive_binding() -> Result<()> {
    use model_kernel_diode::{Instance, MODEL_FAMILY, compile_simetrix};
    use model_normalize_ngspice::linked_source::SourceDialect;
    use model_preprocess_simplis::source_dialect::model_mapping::Device;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    fs::write(
        dir.path().join("sim.lib"),
        "*#SIMETRIX\n.subckt cell p n params: tt=27\n.model same D(IS=1e-15 T_ABS={tt})\nD1 p n same\n.ends\n",
    )?;
    fs::write(
        &root,
        "Mixed diode physics\n.temp 85\n.param tt=100\n.inc sim.lib\n.model same D(IS=1e-15)\nD1 a 0 same\nX1 p 0 cell tt=27\nX2 q 0 cell tt=50\n.end\n",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    assert!(bundle.model_selections.iter().any(
        |s| s.context.language == SourceDialect::Simetrix && s.mapping.device == Device::Diode1
    ));
    assert!(
        bundle
            .model_selections
            .iter()
            .any(|s| s.context.language == SourceDialect::Hspice
                && s.mapping.device == Device::Diode3)
    );
    let library = prepared_diode::linked_library(&bundle)?;
    let mut temperatures_and_currents = Vec::new();
    for model in library
        .models
        .iter()
        .filter(|model| model.card.family.eq_ignore_ascii_case(MODEL_FAMILY))
    {
        let fields = model
            .card
            .parameters
            .iter()
            .map(|field| {
                Ok((
                    field.name.as_str(),
                    library.evaluate_scalar(
                        model.scope,
                        field.expression.as_deref().context("missing model value")?,
                        &[],
                    )?,
                ))
            })
            .collect::<Result<Vec<_>>>()?;
        let bound = compile_simetrix(fields)?.bind(Instance {
            analysis_temperature: 358.15,
            ..Instance::default()
        })?;
        temperatures_and_currents.push((bound.temperature(), bound.evaluate(0.65)?.current));
    }
    temperatures_and_currents.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert_eq!(temperatures_and_currents.len(), 2);
    for ((temperature, current), (expected_temperature, expected_current)) in
        temperatures_and_currents
            .into_iter()
            .zip([(300.15, 8.210_590_332e-5), (323.15, 0.000_363_349_064)])
    {
        ensure!(
            (temperature - expected_temperature).abs() < 1e-10,
            "temperature {temperature}"
        );
        ensure!(
            (current - expected_current).abs() < expected_current * 1e-5,
            "current {current} != {expected_current}"
        );
    }
    Ok(())
}

#[test]
fn simetrix_native_model_temperature_is_bound_at_declaration_not_use() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    fs::write(
        dir.path().join("sim.lib"),
        r"*#SIMETRIX
.subckt cell p q n params: tt=27
.model same RES(TC1=0.01 T_ABS={tt})
R1 p n same 1k
R2 q n same 1k TEMP=37
.ends
",
    )?;
    fs::write(
        &root,
        r"Mixed model absolute temperature
.option parhier=global
.temp 85
.param tt=100
.inc sim.lib
V1 p1 0 1
V2 q1 0 1
V3 p2 0 1
V4 q2 0 1
X1 p1 q1 0 cell tt=27
X2 p2 q2 0 cell tt=47
.end
",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    measure_native(
        dir.path(),
        text,
        "op\nwrdata actual.dat i(v1) i(v2) i(v3) i(v4)",
    )?;
    let observed = values(dir.path(), "actual.dat")?;
    for (&actual, resistance) in observed[0][1..].iter().zip([1000., 1100., 1200., 1100.]) {
        ensure!(
            (actual + 1. / resistance).abs() < 1e-12,
            "{observed:?}\n{text}"
        );
    }
    Ok(())
}

#[test]
fn simetrix_legacy_bjt_reference_survives_mixed_resource_binding() -> Result<()> {
    use model_preprocess_simplis::source_dialect::model_mapping::Device;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    let fixtures = Path::new("tests/fixtures/runtime-builtins");
    for name in ["global-model", "instance-model", "instance-precedence"] {
        let fixture = fs::read_to_string(fixtures.join(format!("{name}.net")))?;
        let foreign = fixture
            .lines()
            .filter(|line| !matches!(line.trim(), ".op" | ".end") && !line.starts_with(".temp "))
            .collect::<Vec<_>>()
            .join("\n");
        fs::write(
            dir.path().join("sim.lib"),
            format!("*#SIMETRIX\n{foreign}\n"),
        )?;
        fs::write(
            &root,
            "Mixed SIMetrix BJT temperature\n.temp 85\n.inc sim.lib\n.end\n",
        )?;
        let bundle = compile(&root, InputFormat::HspiceDeck)?;
        assert!(
            bundle
                .model_selections
                .iter()
                .all(|selection| selection.mapping.device == Device::GummelPoonLegacy)
        );
        classic_bjt_reference::measured_classic_bjt_temperatures(
            &bundle, fixtures, name, 1e-10, 1e-7,
        )?;
    }
    Ok(())
}

#[test]
fn simetrix_jfet_temperature_reference_survives_mixed_resource_binding() -> Result<()> {
    use model_preprocess_simplis::source_dialect::model_mapping::Device;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    let fixtures = Path::new("tests/fixtures/jfet-temperature");
    for temperature in [27, 65, 85] {
        let fixture = fs::read_to_string(fixtures.join(format!("temp-{temperature}.net")))?;
        let foreign = fixture
            .lines()
            .filter(|line| {
                let command = line.trim().to_ascii_lowercase();
                !matches!(command.as_str(), ".op" | ".end") && !command.starts_with(".temp ")
            })
            .collect::<Vec<_>>()
            .join("\n");
        fs::write(
            dir.path().join("sim.lib"),
            format!("*#SIMETRIX\n{foreign}\n"),
        )?;
        fs::write(
            &root,
            format!("Mixed SIMetrix JFET\n.temp {temperature}\n.inc sim.lib\n.end\n"),
        )?;
        let bundle = compile(&root, InputFormat::HspiceDeck)?;
        assert_eq!(bundle.model_selections.len(), 8);
        assert!(
            bundle
                .model_selections
                .iter()
                .all(|selection| selection.mapping.device == Device::Jfet1)
        );
        let reference = fs::read_to_string(fixtures.join(format!("temp-{temperature}.csv")))?;
        let mut rows = reference.lines();
        let probes = rows
            .next()
            .context("missing reference header")?
            .split(',')
            .skip(1)
            .collect::<Vec<_>>()
            .join(" ");
        let expected = rows
            .next()
            .context("missing reference values")?
            .split(',')
            .skip(1)
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let text = std::str::from_utf8(&bundle.primary.bytes)?;
        measure_native(dir.path(), text, &format!("op\nwrdata actual.dat {probes}"))?;
        let observed = values(dir.path(), "actual.dat")?;
        assert_eq!(observed[0].len(), expected.len() + 1);
        for (&actual, expected) in observed[0][1..].iter().zip(expected) {
            ensure!(
                (actual - expected).abs() <= f64::mul_add(expected.abs(), 1e-3, 1e-13),
                "{temperature} C: {actual} != {expected}\n{text}"
            );
        }
    }
    Ok(())
}

#[test]
fn reverse_root_composition_preserves_temperature_and_analysis_policy() -> Result<()> {
    use ngspice_rs_preprocess::analysis_plan::AnalysisDialect;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    fs::write(
        dir.path().join("hs.lib"),
        r"*#HSPICE
.subckt hs d sat=1p
.model junction D(IS='sat' N=1.2 BV=5 IBV=1m CJO=2p TT=2n RS=2)
D1 d 0 junction AREA=2
.ends hs
",
    )?;
    fs::write(
        dir.path().join("ps.lib"),
        r"*#PSPICE
.subckt ps d params: sat=2p
.model junction D(IS={sat} N=1.2 BV=5 IBV=1m CJO=2p TT=2n RS=2)
D1 d 0 junction 2
.ends ps
",
    )?;
    fs::write(
        dir.path().join("sim.lib"),
        "*#SIMETRIX\n.param ambient=TEMP\n",
    )?;
    for (format, dialect) in [
        (InputFormat::PspiceDeck, AnalysisDialect::Pspice),
        (InputFormat::LtspiceDeck, AnalysisDialect::Ltspice),
    ] {
        for (root_policy, temperature, hs_nom, ps_nom) in [
            ("", 27, 25, 27),
            (".temp 85\n", 85, 25, 27),
            (".temp 85\n.option TNOM=40\n", 85, 40, 40),
        ] {
            fs::write(
                &root,
                format!(
                    r"Mixed foreign root
{root_policy}.inc hs.lib
.inc ps.lib
.inc sim.lib
Vd1 hd 0 DC 0.6 AC 1
Vd2 pd 0 DC 0.6 AC 1
Vt ambient_probe 0 {{ambient}}
Xh hd hs
Xp pd ps sat=2p
.op
.ac lin 3 1k 3k
.end
"
                ),
            )?;
            let bundle = compile(&root, format)?;
            verify_foreign_root_policy(&bundle, dialect)?;
            let native = std::str::from_utf8(&bundle.primary.bytes)?;
            let script = "op\nwrdata actual.dat i(vd1) i(vd2) v(ambient_probe)\ndc Vd1 0.1 0.7 0.1\nwrdata dc.dat i(vd1) i(vd2)\nac lin 3 1k 3k\nwrdata ac.dat i(vd1) i(vd2)";
            measure_native(dir.path(), native, script)?;
            let reference = tempfile::tempdir()?;
            measure_native(
                reference.path(),
                &format!(
                    r"Independent root and model temperatures
.temp {temperature}
Vd1 hd 0 DC 0.6 AC 1
Vd2 pd 0 DC 0.6 AC 1
Vt ambient_probe 0 {temperature}
D1 hd 0 hdiode AREA=2
D2 pd 0 pdiode AREA=2
.model hdiode D(LEVEL=3 IS=1p N=1.2 BV=5 IBV=1m CJ=2p TT=2n RS=2 FC=0 FCS=0 VJ=0.8 PHP=0.8 TNOM={hs_nom})
.model pdiode D(IS=2p N=1.2 BV=5 IBV=1m CJO=2p TT=2n RS=2 TNOM={ps_nom})
.end
"
                ),
                script,
            )?;
            compare_reference_outputs(
                dir.path(),
                reference.path(),
                &["actual.dat", "dc.dat", "ac.dat"],
                &format!("{format:?}\n{native}"),
            )?;
        }
    }
    Ok(())
}

#[test]
fn reverse_root_rejects_foreign_global_policy_before_capture() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    let child = dir.path().join("hs.lib");
    fs::write(
        &root,
        "Foreign global policy\n.inc hs.lib\nV1 a 0 1\nR1 a 0 1k\n.op\n.end\n",
    )?;
    for format in [InputFormat::PspiceDeck, InputFormat::LtspiceDeck] {
        for directive in [
            ".temp 100",
            ".op",
            ".tran 1n 10n",
            ".option reltol=1e-3",
            ".step param p list 1 2",
        ] {
            fs::write(&child, format!("*#HSPICE\n{directive}\n"))?;
            let err = compile(&root, format).expect_err("foreign global policy");
            let text = format!("{err:#}");
            assert!(text.contains("circuit-wide policy belongs"), "{text}");
            assert!(text.contains("hs.lib:2"), "{text}");
        }
    }
    Ok(())
}

#[test]
fn mixed_sim_temperature_sweep_does_not_freeze_static_temperature() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    fs::write(
        dir.path().join("sim.lib"),
        "*#SIMETRIX\n.param ambient=TEMP\n",
    )?;
    for (format, sweep) in [
        (InputFormat::HspiceDeck, ".dc TEMP 25 85 60"),
        (
            InputFormat::HspiceDeck,
            ".ac lin 2 1k 2k SWEEP TEMP 25 85 60",
        ),
        (InputFormat::PspiceDeck, ".temp 25 85"),
        (InputFormat::LtspiceDeck, ".step temp list 25 85"),
    ] {
        fs::write(
            &root,
            format!(
                "Mixed temperature sweep\n.inc sim.lib\n{sweep}\nV1 a 0 {{ambient}}\nR1 a 0 1k\n.op\n.end\n"
            ),
        )?;
        let err = compile(&root, format).expect_err("unbound temperature sweep");
        let text = format!("{err:#}");
        assert!(
            text.contains("static temperature requires binding"),
            "{text}"
        );
    }
    Ok(())
}

#[test]
fn mixed_simetrix_mos_series_network_preserves_scope_and_multiplicity() -> Result<()> {
    let dir = tempfile::tempdir()?;
    fs::write(
        dir.path().join("sim.lib"),
        r"*#SIMETRIX
.subckt a d g b params: series=5
.model local NMOS(VLEVEL=3 TO=0.75 KP=200u RD=1 RS=.5 RG={2*series} RB={3*series} CGSO=66p CGDO=66p)
M1 d g 0 b local L=2u W=3u M=2
.ends a
.subckt b d g b
.model local NMOS(LEVEL=1 VTO=0.6 KP=180u RG=40 RB=50 CGSO=100p CGDO=100p)
M1 d g 0 b local L=2u W=3u
.ends b
",
    )?;
    let root = dir.path().join("root.sp");
    fs::write(
        &root,
        r"Mixed gate and bulk network
.inc sim.lib
Vd1 d1 0 DC 2
Vd2 d2 0 DC 2
Vg1 g1 0 DC 1.5 AC 1
Vg2 g2 0 DC 1.5 AC 1
Vb1 b1 0 DC -0.5 AC 1
Vb2 b2 0 DC -0.5 AC 1
X1 d1 g1 b1 a series=10
X2 d2 g2 b2 b
.end
",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let actual = std::str::from_utf8(&bundle.primary.bytes)?;
    let reference = tempfile::tempdir()?;
    let script = "op\nwrdata op.dat i(vd1) i(vd2)\nac dec 3 1k 100meg\nwrdata ac.dat i(vg1) i(vg2) i(vb1) i(vb2)";
    measure_native(dir.path(), actual, script)?;
    measure_native(
        reference.path(),
        r"Explicit parallel equivalent
.temp 25
Vd1 d1 0 DC 2
Vd2 d2 0 DC 2
Vg1 g1 0 DC 1.5 AC 1
Vg2 g2 0 DC 1.5 AC 1
Vb1 b1 0 DC -0.5 AC 1
Vb2 b2 0 DC -0.5 AC 1
Rg1 g1 ga 10
Rb1 b1 ba 15
Rg2 g2 gb 40
Rb2 b2 bb 50
.model ma NMOS(LEVEL=3 VTO=0.75 KP=200u RD=1 RS=.5 TNOM=27 CGSO=66p CGDO=66p)
.model mb NMOS(LEVEL=1 VTO=0.6 KP=180u TNOM=27 CGSO=100p CGDO=100p)
Ma d1 ga 0 ba ma L=2u W=3u M=2
Mb d2 gb 0 bb mb L=2u W=3u
.end
",
        script,
    )?;
    for file in ["op.dat", "ac.dat"] {
        let observed = values(dir.path(), file)?;
        let expected = values(reference.path(), file)?;
        assert_eq!(observed.len(), expected.len());
        for (row, reference) in observed.iter().zip(expected) {
            assert_eq!(row.len(), reference.len());
            for (&a, e) in row.iter().zip(reference) {
                ensure!(
                    (a - e).abs() <= f64::mul_add(e.abs(), 1e-8, 1e-12),
                    "{file}: {a:e} != {e:e}\n{actual}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn reverse_root_model_sweeps_reprepare_immutable_source_declarations() -> Result<()> {
    use ngspice_rs_preprocess::{ModelSweepCoordinate, ModelSweepRecipe};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    let child = dir.path().join("sim.lib");
    let source = r"*#SIMETRIX
.model global NMOS(LEVEL=1 VTO=.6 KP=180u CGSO=100p CGDO=100p)
.subckt cell d g
M1 d g 0 0 global L=2u W=3u
.ends cell
.subckt local d g
.model global NMOS(LEVEL=1 VTO=.6 KP=180u RG=40 CGSO=100p CGDO=100p)
M1 d g 0 0 global L=2u W=3u
.ends local
";
    let electrical = "Vd1 d1 0 2\nVd2 d2 0 2\nVg1 g1 0 DC 1.5 AC 1\nVg2 g2 0 DC 1.5 AC 1\nX1 d1 g1 cell\nX2 d2 g2 local\n";
    for format in [InputFormat::PspiceDeck, InputFormat::LtspiceDeck] {
        fs::write(&child, source)?;
        fs::write(
            &root,
            format!(
                "Mixed model sweep\n.inc sim.lib\n{electrical}.step NMOS global(RG) LIST 0 120\n.op\n.end\n"
            ),
        )?;
        let nominal = compile(&root, format)?;
        let recipe = nominal
            .model_sweep_recipe
            .as_ref()
            .context("missing model sweep recipe")?;
        assert_eq!(recipe.bindings().len(), 1);
        let selection = &nominal.model_selections[recipe.bindings()[0].selection];
        assert_eq!(selection.scope, [] as [String; 0]);
        assert_eq!(selection.card.name, "global");
        assert_eq!(nominal.model_bindings.len(), 2);
        let recipe: ModelSweepRecipe = serde_json::from_slice(&serde_json::to_vec(recipe)?)?;
        // A candidate never reads the root or any admitted resource again.
        fs::remove_file(&root)?;
        fs::remove_file(&child)?;
        let options = Options::default();
        let cancellation = Cancellation::default();
        let mut first = None;
        let script =
            "op\nwrdata op.dat i(vd1) i(vd2)\nac dec 3 1k 100meg\nwrdata ac.dat i(vg1) i(vg2)";
        let reference = tempfile::tempdir()?;
        for rg in [0., 120., 0.] {
            let bundle = recipe.prepare_candidate(
                &[ModelSweepCoordinate {
                    binding: 0,
                    value: rg,
                }],
                &options,
                &cancellation,
            )?;
            let actual = std::str::from_utf8(&bundle.primary.bytes)?;
            if rg == 0. {
                if let Some(first) = &first {
                    assert_eq!(&bundle.primary.bytes, first);
                } else {
                    first = Some(bundle.primary.bytes.clone());
                }
            }
            // Independent, explicit native topology. The local model of the
            // same name must retain its own resistance for every candidate.
            let (gate, network) = if rg == 0. {
                ("g1", String::new())
            } else {
                ("ga", format!("Rg1 g1 ga {rg}\n"))
            };
            measure_native(dir.path(), actual, script)?;
            measure_native(
                reference.path(),
                &format!(
                    r"Independent model candidate
.temp 27
Vd1 d1 0 2
Vd2 d2 0 2
Vg1 g1 0 DC 1.5 AC 1
Vg2 g2 0 DC 1.5 AC 1
{network}Rg2 g2 gb 40
.model ma NMOS(LEVEL=1 VTO=.6 KP=180u CGSO=100p CGDO=100p TNOM=27)
M1 d1 {gate} 0 0 ma L=2u W=3u
M2 d2 gb 0 0 ma L=2u W=3u
.end
"
                ),
                script,
            )?;
            compare_reference_outputs(
                dir.path(),
                reference.path(),
                &["op.dat", "ac.dat"],
                &format!("{format:?} {rg}\n{actual}"),
            )?;
        }
        verify_invalid_sweep_coordinates(&recipe, &options, &cancellation);
    }
    Ok(())
}

#[test]
fn reverse_root_model_sweeps_bind_declared_family_and_root_scope() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    fs::write(
        dir.path().join("hs.lib"),
        "*#HSPICE\n.subckt cell a b\n.model local D(IS=1p)\nD1 a b local\n.ends cell\n",
    )?;
    for (sweep, valid) in [
        (".step RES RMOD(R) LIST 1 2", true),
        (".step D RMOD(IS) LIST 1p 2p", false),
        (".step RES missing(R) LIST 1 2", false),
        (".step D local(IS) LIST 1p 2p", false),
    ] {
        fs::write(
            &root,
            format!(
                "Mixed model sweep\n.inc hs.lib\nV1 a 0 1\nX1 a 0 cell\n.model RMOD RES(R=1)\nR1 a 0 RMOD 1k\n{sweep}\n.op\n.end\n"
            ),
        )?;
        let result = compile(&root, InputFormat::PspiceDeck);
        if valid {
            let nominal = result?;
            let recipe = nominal
                .model_sweep_recipe
                .context("missing model sweep recipe")?;
            let candidate = recipe.prepare_candidate(
                &[ngspice_rs_preprocess::ModelSweepCoordinate {
                    binding: 0,
                    value: 2.,
                }],
                &Options::default(),
                &Cancellation::default(),
            )?;
            assert!(candidate.model_selections.iter().any(|selection| {
                selection.card.name.eq_ignore_ascii_case("RMOD")
                    && selection.card.parameters.iter().any(|field| {
                        field.name.eq_ignore_ascii_case("R")
                            && field.expression.as_deref() == Some("2")
                    })
            }));
        } else {
            let error = result.expect_err("unknown or non-root source model");
            assert!(
                format!("{error:#}").contains("unknown root source model"),
                "{error:#}"
            );
        }
    }
    Ok(())
}

#[test]
fn level17_resource_models_bind_physical_occurrences_before_emission() -> Result<()> {
    use model_preprocess_simplis::source_dialect::model_mapping::Device;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    fs::write(
        dir.path().join("sim.lib"),
        r"*#SIMETRIX
.subckt cell d g params: gain=1 tempval=27 copies=1
.model local NMOS(LEVEL=17 VTO=2 KP={gain*.1} RD=.5 RS=.2 RG=10 TC1RD=.01 TC2RD=.0001 CGDMIN=2n CGDMAX=3n XG1CGD=.3 XG2CGD=.8 VTCGD=1)
M1 d g 0 0 local M={copies} TEMP={tempval}
.ends cell
.subckt other d g
.model local PMOS(LEVEL=7 VTO=-2 KP=.1 RD=.5 RS=.2 RG=10 CGDMIN=2n CGDMAX=3n XG1CGD=.3 XG2CGD=.8 VTCGD=1)
M1 d g 0 0 local M=3
.ends other
",
    )?;
    let electrical = "Vsw x 0 1\nBdp xp 0 V=-V(x)\nVs1 x d1 0\nVs2 x d2 0\nVs3 xp d3 0\nVg1 g1 0 DC 4 AC 1 PWL(0 0 10u 5)\nVg2 g2 0 DC 4 AC 1 PWL(0 0 10u 5)\nVg3 g3 0 DC -4 AC 1 PWL(0 0 10u -5)\n";
    fs::write(
        &root,
        format!(
            "Discrete mixed deck\n.temp 25\n.inc sim.lib\n{electrical}X1 d1 g1 cell gain=1 tempval=27 copies=1\nX2 d2 g2 cell gain=2 tempval=75 copies=3\nX3 d3 g3 other\n.end\n"
        ),
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    assert_eq!(bundle.model_selections.len(), 2);
    assert!(
        bundle
            .model_selections
            .iter()
            .all(|selection| selection.mapping.device == Device::Mos17)
    );
    assert_eq!(bundle.model_bindings.len(), 3);
    let restored: Vec<ngspice_rs_preprocess::ModelBinding> =
        serde_json::from_slice(&serde_json::to_vec(&bundle.model_bindings)?)?;
    assert_eq!(bundle.model_bindings, restored);
    for (binding, (instance, definition)) in
        bundle
            .model_bindings
            .iter()
            .zip([("X1", "cell"), ("X2", "cell"), ("X3", "other")])
    {
        assert_eq!(
            binding.kind,
            ngspice_rs_preprocess::ModelBindingKind::ProjectedMos
        );
        assert_eq!(binding.instance_path, [instance]);
        assert_eq!(
            bundle.model_selections[binding.selection].scope,
            [definition]
        );
    }
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    for binding in &bundle.model_bindings {
        assert!(native.contains(&format!(".model {} ", binding.alias)));
        assert!(native.contains(&format!(".model {}_RD ", binding.alias)));
    }
    let reference = tempfile::tempdir()?;
    let explicit = format!(
        r"* Standalone source with independently resolved coefficients
.temp 25
{electrical}M1 d1 g1 0 0 n1 M=1 TEMP=27
M2 d2 g2 0 0 n2 M=3 TEMP=75
M3 d3 g3 0 0 p3 M=3
.model n1 NMOS(LEVEL=17 VTO=2 KP=.1 RD=.5 RS=.2 RG=10 TC1RD=.01 TC2RD=.0001 CGDMIN=2n CGDMAX=3n XG1CGD=.3 XG2CGD=.8 VTCGD=1 TNOM=27)
.model n2 NMOS(LEVEL=17 VTO=2 KP=.2 RD=.5 RS=.2 RG=10 TC1RD=.01 TC2RD=.0001 CGDMIN=2n CGDMAX=3n XG1CGD=.3 XG2CGD=.8 VTCGD=1 TNOM=27)
.model p3 PMOS(LEVEL=17 VTO=-2 KP=.1 RD=.5 RS=.2 RG=10 CGDMIN=2n CGDMAX=3n XG1CGD=.3 XG2CGD=.8 VTCGD=1 TNOM=27)
.end
"
    );
    let translated = model_translate_simplis::translate_simplis_deck(explicit.as_bytes())?;
    let script = "dc Vsw 0 5 .25\nwrdata dc.dat i(vs1) i(vs2) i(vs3)\nac dec 3 1k 1meg\nwrdata ac.dat i(vg1) i(vg2) i(vg3)\ntran 100n 10u 0 20n\nlinearize i(vg1) i(vg2) i(vg3)\nwrdata tran.dat i(vg1) i(vg2) i(vg3)";
    measure_native(dir.path(), native, script)?;
    measure_native(
        reference.path(),
        std::str::from_utf8(&translated.bytes)?,
        script,
    )?;
    for file in ["dc.dat", "ac.dat", "tran.dat"] {
        let observed = values(dir.path(), file)?;
        let expected = values(reference.path(), file)?;
        assert_eq!(observed.len(), expected.len(), "{file}");
        for (row, reference) in observed.iter().zip(expected) {
            assert_eq!(row.len(), reference.len(), "{file}");
            for (&a, e) in row.iter().zip(reference) {
                let tolerance = if file == "tran.dat" {
                    f64::mul_add(e.abs(), 2e-3, 2e-8)
                } else {
                    f64::mul_add(e.abs(), 1e-7, 1e-11)
                };
                ensure!(
                    (a - e).abs() <= tolerance,
                    "{file}: {a:e} != {e:e}\n{native}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn static_mos_projection_detects_transitive_sweep_dependencies() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    for (model, geometry) in [
        ("LEVEL=17 KP={local} VTO=2", ""),
        ("LEVEL=3 KP=.1 RG={local} VTO=2", "L=1u W=2u"),
    ] {
        fs::write(
            dir.path().join("sim.lib"),
            format!(
                "*#SIMETRIX
.subckt cell d g params: gain=1 vary=5
.param local={{gain*.1}}
.model mod NMOS({model})
M1 d g 0 0 mod {geometry}
.ends cell
"
            ),
        )?;
        for (format, sweep) in [
            (InputFormat::HspiceDeck, ".dc vary 1 3 1"),
            (InputFormat::PspiceDeck, ".step param vary list 1 2 3"),
            (InputFormat::LtspiceDeck, ".step param vary list 1 2 3"),
        ] {
            for (gain, should_fail) in [("{vary}", true), ("2", false)] {
                fs::write(
                    &root,
                    format!(
                        "Mixed fixed model
.param vary=1
.inc sim.lib
Vd d 0 1
Vg g 0 4
X1 d g cell gain={gain}
{sweep}
.end
"
                    ),
                )?;
                let result = compile(&root, format);
                if should_fail {
                    let error = result.expect_err("swept parameter changes static physical model");
                    assert!(
                        format!("{error:#}").contains(
                            "static physical projection depends on swept root parameter vary"
                        ),
                        "{error:#}"
                    );
                } else {
                    result?;
                }
            }
        }
    }
    Ok(())
}

#[test]
fn hspice_static_model_decisions_do_not_freeze_swept_root_parameters() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    for (model, instance, swept, reject) in [
        ("D(IS=1p BV={vary})", "D1 a 0 mod", "vary", true),
        ("D(IS={vary} BV=3)", "D1 a 0 mod", "vary", false),
        (
            "NMOS LEVEL=54 VERSION=4.7",
            "M1 a g 0 0 mod L={vary*1u} W=2u",
            "vary",
            false,
        ),
        (
            "NMOS LEVEL=54 VERSION=4.7 LMIN=.1u LMAX=10u WMIN=.1u WMAX=10u",
            "M1 a g 0 0 mod L={vary*1u} W=2u",
            "vary",
            true,
        ),
    ] {
        let name = if model.contains("LMIN") {
            "mod.1"
        } else {
            "mod"
        };
        fs::write(
            &root,
            format!(
                "Static model selection\n.param vary=1\n.model {name} {model}\nVd a 0 1\nVg g 0 1\n{instance}\n.dc {swept} 1 3 1\n.end\n"
            ),
        )?;
        let result = compile(&root, InputFormat::HspiceDeck);
        if reject {
            let error = result.expect_err("sweep would freeze a static model decision");
            assert!(
                format!("{error:#}")
                    .contains("static physical projection depends on swept root parameter vary"),
                "{error:#}"
            );
        } else {
            result?;
        }
    }
    Ok(())
}

#[test]
fn pspice_mextram_preserves_typed_source_identity_in_mixed_deck() -> Result<()> {
    use model_preprocess_simplis::source_dialect::model_mapping::Device;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.sp");
    fs::write(
        dir.path().join("bjt.lib"),
        "*#PSPICE\n.subckt cell c b e\n.model same NPN(LEVEL=2 TREF=27)\nQ1 c b e same\n.ends cell\n",
    )?;
    fs::write(
        &root,
        "Mixed MEXTRAM model identity\n.inc bjt.lib\nX1 c1 b 0 cell\nX2 c2 b 0 cell\n.end\n",
    )?;
    let bundle = compile(&root, InputFormat::HspiceDeck)?;
    let selection = bundle
        .model_selections
        .iter()
        .find(|selection| selection.mapping.device == Device::PspiceMextram50412p1)
        .context("missing typed MEXTRAM selection")?;
    assert_eq!(selection.declared_level, Some(2));
    assert_eq!(selection.effective_version.as_deref(), Some("504.12.1"));
    assert_eq!(selection.scope, ["cell"]);
    assert!(std::str::from_utf8(&bundle.primary.bytes)?.contains("pspice_mextram50412p1_npn"));
    Ok(())
}

#[test]
fn mixed_file_waveforms_are_admitted_once_and_replayed_without_files() -> Result<()> {
    use ngspice_rs_preprocess::{ModelSweepCoordinate, ModelSweepRecipe};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.cir");
    let child = dir.path().join("child");
    fs::create_dir(&child)?;
    let waveform = child.join("wave.lib");
    let data = dir.path().join("wave data.txt");
    let sim = dir.path().join("sim.lib");
    fs::write(&data, "(0,100%)\n(+1u,3)\n(+0,9)\n(+1u,2)\n* end\n")?;
    fs::write(child.join("wave data.txt"), "0 7 1u 9")?;
    fs::write(
        &sim,
        "*#SIMETRIX\n.model global NMOS(LEVEL=1 VTO=.6 KP=180u RG=40)\n.subckt mcell d g\nM1 d g 0 0 global L=2u W=3u\n.ends mcell\n",
    )?;
    fs::write(
        &root,
        "Mixed file replay\n.inc sim.lib\n.inc child/wave.lib\nVd d 0 2\nXm d a mcell\nX1 a cell gain=2\nX2 b cell gain=4\n.step NMOS global(RG) LIST 0 120\n.op\n.end\n",
    )?;
    let prefix = "*#LTSPICE\n.subckt cell p params: gain=1\nVdrive p 0 DC {gain*3} PWL VALUE_SCALE_FACTOR={gain} REPEAT FOR 2 ";
    let suffix = " ENDREPEAT (+1u {gain}) AC 1\n.ends cell\n";
    fs::write(&waveform, format!("{prefix}FILE=\"wave data.txt\"{suffix}"))?;
    let nominal = compile(&root, InputFormat::LtspiceDeck)?;
    let Provenance::Native {
        source_graph: Some(graph),
        ..
    } = &nominal.primary.provenance
    else {
        anyhow::bail!("missing graph");
    };
    graph.validate()?;
    let [visit] = graph.data_sources.as_slice() else {
        anyhow::bail!("missing single data admission");
    };
    assert_eq!(visit.path, data.canonicalize()?);
    assert_eq!(visit.reference.path, waveform.canonicalize()?);
    assert_eq!(visit.reference.line, 3);
    assert_eq!(nominal.waveforms.len(), 2);
    let recipe = nominal
        .model_sweep_recipe
        .as_ref()
        .context("missing model sweep recipe")?;
    let recipe: ModelSweepRecipe = serde_json::from_slice(&serde_json::to_vec(recipe)?)?;
    fs::write(&waveform, format!("{prefix}(0 1 +1u 3 +0 9 +1u 2){suffix}"))?;
    let inline = compile(&root, InputFormat::LtspiceDeck)?;
    assert_eq!(inline.waveforms, nominal.waveforms);
    assert_eq!(inline.primary.bytes, nominal.primary.bytes);
    fs::remove_file(&data)?;
    fs::remove_file(&waveform)?;
    fs::remove_file(&sim)?;
    fs::remove_file(&root)?;
    let replay = recipe.prepare_candidate(
        &[ModelSweepCoordinate {
            binding: 0,
            value: 120.,
        }],
        &Options::default(),
        &Cancellation::default(),
    )?;
    assert_eq!(replay.waveforms, nominal.waveforms);
    let Provenance::Native {
        source_graph: Some(replayed),
        ..
    } = &replay.primary.provenance
    else {
        anyhow::bail!("missing replay graph");
    };
    assert_eq!(replayed.data_sources, graph.data_sources);
    Ok(())
}

#[test]
fn catalog_file_waveform_uses_receiving_simulation_root_and_remapped_scope() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.cir");
    let child = dir.path().join("child");
    fs::create_dir(&child)?;
    let catalog = child.join("waves.lib");
    let data = dir.path().join("wave.txt");
    fs::write(&data, "0 1 1u 3\n")?;
    fs::write(child.join("wave.txt"), "0 7 1u 9\n")?;
    fs::write(
        &catalog,
        "*#LTSPICE\n.subckt wave p params: gain=2\nV1 p 0 PWL VALUE_SCALE_FACTOR={gain} FILE=wave.txt\n.ends wave\n",
    )?;
    fs::write(
        &root,
        "Catalog data waveform\nX1 a wave\nX2 b wave gain=4\n.end\n",
    )?;
    let library = compile(&catalog, InputFormat::HspiceLibrary)?;
    let parsed = ParsedLibrary::from_json(&library.primary.bytes)?;
    let request = Request {
        format: InputFormat::HspiceDeck,
        input: SourceInput::File(root),
        libraries: vec![LibraryInput::Source(SourceInput::File(catalog.clone()))],
        search_paths: Vec::new(),
    };
    let options = Options::default();
    let cancellation = Cancellation::default();
    let direct = prepare(&request, &options, &cancellation)?;
    let catalog_path = catalog.canonicalize()?;
    fs::remove_file(catalog)?;
    let cached = prepare(
        &Request {
            libraries: vec![LibraryInput::Parsed(parsed)],
            ..request
        },
        &options,
        &cancellation,
    )?;
    assert_eq!(direct.primary.bytes, cached.primary.bytes);
    assert_eq!(direct.waveforms, cached.waveforms);
    assert_eq!(cached.waveforms.len(), 2);
    let Provenance::Native {
        source_graph: Some(graph),
        ..
    } = &cached.primary.provenance
    else {
        anyhow::bail!("missing graph");
    };
    graph.validate()?;
    let [visit] = graph.data_sources.as_slice() else {
        anyhow::bail!("missing single catalog data reference");
    };
    assert_eq!(visit.path, data.canonicalize()?);
    assert_eq!(visit.reference.path, catalog_path);
    assert_eq!(visit.reference.line, 3);
    assert_eq!(
        graph.scopes[visit.reference.scope].name.as_deref(),
        Some("wave")
    );
    assert!(visit.reference.visit > 0);
    Ok(())
}

fn verify_catalog_origins(cached: &Provenance, raw: &Provenance) -> Result<()> {
    let Provenance::Native {
        lines,
        source_graph: Some(graph),
    } = cached
    else {
        anyhow::bail!("missing native spans and catalog graph");
    };
    let Provenance::Native {
        lines: raw_lines,
        source_graph: Some(raw_graph),
    } = raw
    else {
        anyhow::bail!("missing raw catalog graph");
    };
    assert_eq!(lines, raw_lines);
    assert_eq!(graph, raw_graph);
    assert_eq!(graph.visits.len(), 3);
    assert_eq!(graph.scopes.len(), 3);
    let child_origin = lines
        .iter()
        .find(|line| line.source.ends_with("child.sp") && line.line == 2)
        .context("missing child physical origin")?;
    let child_location = child_origin.linked.context("missing child location")?;
    let child_visit = &graph.visits[child_location.visit];
    assert_eq!(child_visit.parent, Some(1));
    assert_eq!(child_location.scope, 0);
    let model_scope = graph
        .scopes
        .iter()
        .position(|scope| scope.name.as_deref() == Some("test"))
        .context("missing catalog lexical scope")?;
    assert_eq!(model_scope, 2);
    assert_eq!(graph.scopes[model_scope].parent, Some(0));
    assert_eq!(
        graph.scopes[model_scope]
            .declaration
            .as_ref()
            .context("missing catalog scope declaration")?
            .visit,
        1
    );
    Ok(())
}

fn compare_reference_outputs(
    actual: &Path,
    reference: &Path,
    files: &[&str],
    context: &str,
) -> Result<()> {
    for &file in files {
        let observed = values(actual, file)?;
        let expected = values(reference, file)?;
        assert_eq!(observed.len(), expected.len());
        for (row, reference) in observed.iter().zip(expected) {
            assert_eq!(row.len(), reference.len());
            for (&a, e) in row.iter().zip(reference) {
                ensure!(
                    (a - e).abs() <= f64::mul_add(e.abs(), 1e-8, 1e-12),
                    "{file}: {a:e} != {e:e}\n{context}"
                );
            }
        }
    }
    Ok(())
}

fn verify_pspice_passive_initialization(bundle: &PreparedBundle) -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    let policy = bundle
        .initial_conditions
        .as_ref()
        .context("missing PSpice initialization")?;
    assert_eq!(policy.devices.len(), 4);
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let mut coordinates = std::collections::BTreeMap::<String, Vec<f64>>::new();
    for device in &policy.devices {
        assert_eq!(device.scope.len(), 1);
        assert_eq!(device.mode.as_deref(), Some("2"));
        let target = device.target.as_deref().context("missing explicit IC")?;
        coordinates
            .entry(device.scope[0].clone())
            .or_default()
            .push(library.evaluate_scalar(0, target, &[])?);
    }
    assert_eq!(coordinates.len(), 2);
    let mut groups = coordinates.into_values().collect::<Vec<_>>();
    groups.sort_by(|left, right| left[0].total_cmp(&right[0]));
    for (actual, expected) in groups.iter().flatten().zip([0.2, 0.4, 0.3, 0.6]) {
        ensure!((actual - expected).abs() < 1e-12, "{groups:?}");
    }
    Ok(())
}

fn ltspice_reference_decks(
    bundle: &PreparedBundle,
    child: &Path,
    native: &str,
) -> Result<(String, String)> {
    use model_normalize_ngspice::{
        linked_source::{RootKind, SourceDialect},
        parameter_scope::ModelLibrary,
    };
    let Provenance::Native {
        lines,
        source_graph: Some(graph),
    } = &bundle.primary.provenance
    else {
        anyhow::bail!("missing source graph");
    };
    assert_eq!(native.lines().count(), lines.len());
    let path = child.canonicalize()?;
    // The occurrence-dependent LTspice passive contract now preserves the
    // original device instead of generating a series resistor in the producer.
    // Check every bound coefficient, including phase-specific leakage and
    // port-current policy, before constructing independent C-ngspice witnesses.
    assert!(!native.contains("R__L1_RSER"));
    let parasitics = native
        .lines()
        .zip(lines)
        .filter(|(line, _)| line.starts_with("L1 p o "))
        .collect::<Vec<_>>();
    assert_eq!(parasitics.len(), 2, "{native}");
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let oracle = project_root_phase_bindings(native, &library)?;
    let mut ac_deck = oracle.clone();
    let mut op_deck = oracle;
    let mut physical = Vec::new();
    for (line, origin) in parasitics {
        assert_eq!(origin.source, path);
        assert_eq!(origin.line, 5);
        let location = origin.linked.context("missing parasitic source location")?;
        assert_eq!(graph.visits[location.visit].dialect, SourceDialect::Ltspice);
        let spans = model_normalize_ngspice::statement_token_spans(line)?;
        let inductance = library.evaluate_scalar(0, &line[spans[3].clone()], &[])?;
        let fields =
            model_normalize_ngspice::model_card::parse_assignments(&line[spans[4].start..])?;
        let coefficients = fields
            .iter()
            .map(|field| {
                Ok((
                    field.name.as_str(),
                    library.evaluate_scalar(
                        0,
                        field
                            .expression
                            .as_deref()
                            .context("missing passive coefficient")?,
                        &[],
                    )?,
                ))
            })
            .collect::<Result<std::collections::BTreeMap<_, _>>>()?;
        let resistance = coefficients["pn_rseries"];
        let leak = coefficients["pn_gterminal_positive_nominal_inverse_dc"];
        assert_eq!(
            coefficients,
            std::collections::BTreeMap::from([
                ("pn_rseries", resistance),
                ("pn_gterminal_positive_nominal_inverse_dc", 1e-12),
                ("pn_gterminal_positive_nominal_inverse_tran", 1e-12),
                ("pn_report_dc", 1.),
                ("pn_report_ac_rparallel_factor", 0.),
                ("pn_control", 0.),
            ])
        );
        physical.push((inductance, resistance));
        // Test-only realization of this fixture's explicit series RL and
        // DC terminal leakage. C ngspice cannot consume pn_* contracts.
        let series = format!("Roracle p internal {resistance}\nL1 internal o {inductance}");
        ac_deck = ac_deck.replace(line, &series);
        op_deck = op_deck.replace(line, &format!("{series}\nRleak p o {}", inductance / leak));
    }
    physical.sort_by(|left, right| left.0.total_cmp(&right.0));
    assert_eq!(physical, [(2e-3, 20.), (4e-3, 40.)]);
    let mut resolved = Vec::new();
    for waveform in &bundle.waveforms {
        assert_eq!(waveform.scope.len(), 1);
        assert!(native.contains(&format!(".subckt {}", waveform.scope[0])));
        assert_eq!(waveform.source.to_ascii_lowercase(), "vwave");
        let value = waveform.resolve(|expression| library.evaluate_scalar(0, expression, &[]))?;
        resolved.push((value.startup()?, value.dc));
    }
    resolved.sort_by(|left, right| left.0.total_cmp(&right.0));
    assert_eq!(resolved, [(2., 12.), (4., 14.)]);
    Ok((op_deck, ac_deck))
}

fn verify_invalid_sweep_coordinates(
    recipe: &ngspice_rs_preprocess::ModelSweepRecipe,
    options: &Options,
    cancellation: &Cancellation,
) {
    use ngspice_rs_preprocess::ModelSweepCoordinate;
    for coordinates in [
        vec![ModelSweepCoordinate {
            binding: 1,
            value: 0.,
        }],
        vec![ModelSweepCoordinate {
            binding: 0,
            value: f64::NAN,
        }],
        vec![
            ModelSweepCoordinate {
                binding: 0,
                value: 0.,
            },
            ModelSweepCoordinate {
                binding: 0,
                value: 1.,
            },
        ],
    ] {
        assert!(
            recipe
                .prepare_candidate(&coordinates, options, cancellation)
                .is_err()
        );
    }
}

fn verify_foreign_root_policy(
    bundle: &PreparedBundle,
    dialect: ngspice_rs_preprocess::analysis_plan::AnalysisDialect,
) -> Result<()> {
    use model_preprocess_simplis::source_dialect::model_mapping::Device;
    let plan = bundle
        .analysis_plan
        .as_ref()
        .context("missing root analysis plan")?;
    assert_eq!(plan.dialect, dialect);
    assert!(
        plan.entries
            .iter()
            .any(|entry| entry.command == ".AC" && entry.dialect == dialect)
    );
    assert_eq!(bundle.model_selections.len(), 2);
    assert!(
        bundle
            .model_selections
            .iter()
            .any(|selection| selection.mapping.device == Device::Diode3)
    );
    assert!(
        bundle
            .model_selections
            .iter()
            .any(|selection| selection.mapping.device == Device::NativeDiode)
    );
    Ok(())
}
