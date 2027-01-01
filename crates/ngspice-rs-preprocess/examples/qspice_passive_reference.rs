//! Compare actual prepared QSPICE decks with independently constructed
//! native discrete networks and measured QSPICE physical-network witnesses.
use anyhow::{Context, Result, ensure};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, ModelTarget, Options, Request, SourceInput, prepare,
};
use std::{collections::BTreeMap, fs, path::Path, process::Command};

#[path = "qspice_passive_reference/vendor.rs"]
mod vendor;

type Sample = [f64; 2];
type Trace = Vec<BTreeMap<String, Sample>>;

fn sample(text: &str) -> Result<Sample> {
    let (real, imaginary) = text.split_once(',').unwrap_or((text, "0"));
    let value = [real.parse::<f64>()?, imaginary.parse::<f64>()?];
    ensure!(value.iter().all(|v| v.is_finite()), "nonfinite raw sample");
    Ok(value)
}

fn raw(path: &Path) -> Result<Trace> {
    let content = fs::read_to_string(path)?;
    let (header, values) = content
        .split_once("Values:\n")
        .context("missing raw values")?;
    let (_, variables) = header
        .split_once("Variables:\n")
        .context("missing raw variables")?;
    let names = variables
        .lines()
        .filter(|line| !line.trim().is_empty())
        .map(|line| {
            line.split_whitespace()
                .nth(1)
                .map(str::to_ascii_lowercase)
                .context("missing vector name")
        })
        .collect::<Result<Vec<_>>>()?;
    ensure!(!names.is_empty(), "empty vector table");
    let values = values
        .split("\nTitle:")
        .next()
        .context("missing first plot")?;
    let fields = values.split_whitespace().collect::<Vec<_>>();
    let rows = fields.chunks_exact(names.len() + 1);
    ensure!(rows.remainder().is_empty(), "incomplete raw row");
    rows.enumerate()
        .map(|(index, row)| {
            let (point, samples) = row.split_first().context("missing point index")?;
            ensure!(point.parse::<usize>()? == index, "incorrect point index");
            names
                .iter()
                .cloned()
                .zip(samples.iter().map(|value| sample(value)))
                .map(|(name, value)| Ok((name, value?)))
                .collect()
        })
        .collect()
}

fn run(command: &mut Command) -> Result<()> {
    let output = command.output().context("run reference solver")?;
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    ensure!(
        output.status.success()
            && !stdout.to_ascii_lowercase().contains("error:")
            && !stderr.to_ascii_lowercase().contains("error:"),
        "{command:?}: {stdout}\n{stderr}"
    );
    Ok(())
}

struct Witness<'a> {
    label: &'a str,
    source: &'a str,
    reference: &'a str,
    analysis: &'a str,
    vectors: &'a [&'a str],
}

fn traces(witness: &Witness<'_>, solver: &Path, reference_solver: &Path) -> Result<(Trace, Trace)> {
    let directory = tempfile::tempdir()?;
    let dir = directory.path();
    let source = dir.join("source.cir");
    fs::write(
        &source,
        format!(
            "{} source\n{}\n{}\n.end\n",
            witness.label, witness.source, witness.analysis
        ),
    )?;
    let bundle = prepare(
        &Request {
            format: InputFormat::QspiceDeck,
            input: SourceInput::File(source),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    for artifact in bundle.artifacts() {
        fs::write(dir.join(&artifact.filename), &artifact.bytes)?;
    }
    run(Command::new(solver).current_dir(dir).args([
        "simulate",
        "--format",
        "ascii",
        "--output",
        "actual.raw",
        &bundle.primary.filename,
    ]))?;
    fs::write(
        dir.join("reference.cir"),
        format!(
            "{} discrete reference\n{}\n{}\n.control\nset num_threads=1\nset filetype=ascii\nrun\nwrite reference.raw\nquit\n.endc\n.end\n",
            witness.label, witness.reference, witness.analysis
        ),
    )?;
    run(Command::new(reference_solver)
        .current_dir(dir)
        .args(["-b", "-n", "reference.cir"]))?;
    Ok((
        raw(&dir.join("actual.raw"))?,
        raw(&dir.join("reference.raw"))?,
    ))
}

fn distance(actual: Sample, expected: Sample) -> f64 {
    (actual[0] - expected[0]).hypot(actual[1] - expected[1])
}

fn check(witness: &Witness<'_>, solver: &Path, reference: &Path) -> Result<()> {
    let (actual, expected) = traces(witness, solver, reference)?;
    ensure!(
        !actual.is_empty() && actual.len() == expected.len(),
        "{}: mismatched point counts",
        witness.label
    );
    let mut maximum = 0_f64;
    for (a, b) in actual.iter().zip(&expected) {
        for &name in witness.vectors {
            let a = *a
                .get(name)
                .with_context(|| format!("missing actual {name}"))?;
            let b = *b
                .get(name)
                .with_context(|| format!("missing reference {name}"))?;
            let error = distance(a, b);
            let tolerance = 1e-8f64.mul_add(a[0].hypot(a[1]).max(b[0].hypot(b[1])), 1e-12);
            ensure!(
                error <= tolerance,
                "{} {name}: {a:?} != {b:?}",
                witness.label
            );
            maximum = maximum.max(error);
        }
        if witness.label == "capacitor" {
            let terminal = *a
                .get("i(c.x1.c1)")
                .context("missing original capacitor current")?;
            let [real, imaginary] = *a.get("i(vdrive)").context("missing drive current")?;
            ensure!(
                distance(terminal, [-real, -imaginary]) <= 1e-12,
                "capacitor port current identity"
            );
        } else if witness.label == "inductor" {
            let terminal = *a.get("i(l.x1.l1)").context("missing winding current")?;
            let [real, imaginary] = *a.get("i(vdrive)").context("missing drive current")?;
            ensure!(
                distance(terminal, [-real, -imaginary]) <= 1e-12,
                "winding port current identity"
            );
            let observed = *a.get("v(sense)").context("missing winding control")?;
            let primary = *b
                .get("i(lstore)")
                .context("missing reference winding current")?;
            ensure!(
                distance(observed, primary) <= 1e-10,
                "winding control-current identity"
            );
        } else if witness.label == "zero-copy removal" {
            let absent = *a
                .get("i(c.x1.c1)")
                .context("missing removed capacitor identity")?;
            ensure!(
                distance(absent, [0.; 2]) <= 1e-12,
                "removed capacitor must contribute no current"
            );
        }
    }
    println!(
        "{}: {} points, maximum error {maximum:e}",
        witness.label,
        actual.len()
    );
    Ok(())
}

const CAP: &str = "Vdrive p 0 DC 1 AC 1\n.subckt cell p n loss=17 shunt=113 copies=2 alpha=.01 beta=.0001 ref=27\nC1 p n Capacitance=2u Rser=loss Rpar=shunt M=copies TC=alpha,beta TNOM=ref TEMP=77\n.ends\nX1 p 0 cell";
const CAP_REF: &str =
    "Vdrive p 0 DC 1 AC 1\nRseries p inner 8.5\nRshunt inner 0 56.5\nCstore inner 0 7u";
const IND: &str = "Vdrive p 0 DC 1 AC 1\n.subckt cell p n sense loss=17 shunt=113 copies=2 alpha=.01 beta=.0001 ref=27\nL1 p n Inductance=3m Rser=loss Rpar=shunt Cpar=3n M=copies TC1=alpha TC2=beta TNOM=ref TEMP=77\nB1 sense n v=i(L1)\n.ends\nX1 p 0 sense cell";
const IND_REF: &str = "Vdrive p 0 DC 1 AC 1\nRseries p inner 8.5\nLstore inner 0 2.625m\nRshunt p 0 56.5\nCshunt p 0 6n";
const COUPLED: &str = "Vdrive p 0 AC 1\nL1 p 0 3m Rser=17 Rpar=113 Cpar=3n\nL2 q 0 12m Rser=9 Rpar=300 Cpar=7n\nK1 L1 L2 .7\nRload q 0 100";
const COUPLED_REF: &str = "Vdrive p 0 AC 1\nRser1 p a 17\nL1 a 0 3m\nRpar1 p 0 113\nCpar1 p 0 3n\nRser2 q b 9\nL2 b 0 12m\nRpar2 q 0 300\nCpar2 q 0 7n\nK1 L1 L2 .7\nRload q 0 100";
const ZERO: &str = "Vdrive p 0 DC 1 AC 1\n.subckt cell p n copies=0 loss=0 shunt=0\nC1 p n 2u Rser=loss Rpar=shunt M=copies\n.ends\nX1 p 0 cell copies=0 loss=17 shunt=113\nX2 p 0 cell copies=2\nRload p 0 100";
const ZERO_REF: &str = "Vdrive p 0 DC 1 AC 1\nC1 p 0 4u\nRload p 0 100";
const DC: &str = ".dc Vdrive .1 1 .1";
const AC: &str = ".ac lin 7 100 6100";

fn transient(solver: &Path, reference: &Path) -> Result<()> {
    let witness = Witness {
        label: "capacitor transient",
        source: "Vdrive src 0 1\nRdrive src p 10\nC1 p 0 2u Rser=17 Rpar=113 M=2",
        reference: "Vdrive src 0 1\nRdrive src p 10\nRser p inner 8.5\nRpar inner 0 56.5\nCstore inner 0 4u",
        analysis: ".tran 1u 500u 0 1u UIC",
        vectors: &[],
    };
    let (actual, expected) = traces(&witness, solver, reference)?;
    let rs = 18.5;
    let rp = 56.5;
    let tau = rs * rp / (rs + rp) * 4e-6;
    for (engine, rows) in [
        ("prepared solver", actual),
        ("discrete reference", expected),
    ] {
        let mut maximum = 0_f64;
        let mut compared = 0;
        for row in &rows {
            let [t, _] = *row.get("time").context("missing time")?;
            if t < 5e-6 {
                continue;
            }
            let vc = -rp / (rs + rp) * (-t / tau).exp_m1();
            let expected = 1. - (1. - vc) * 10. / rs;
            let [actual, _] = *row.get("v(p)").context("missing port voltage")?;
            let error = (actual - expected).abs();
            ensure!(
                error <= 2e-4f64.mul_add(actual.abs().max(expected.abs()), 2e-6),
                "{engine} at {t}: {actual} != {expected}"
            );
            maximum = maximum.max(error);
            compared += 1;
        }
        ensure!(compared > 100, "incomplete transient trace");
        println!(
            "{engine}: {} samples, maximum analytic error {maximum:e} V",
            rows.len()
        );
    }
    Ok(())
}

const USAGE: &str = "usage: qspice_passive_reference SPICE_RS NGSPICE [CASE_PREFIX]";

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let solver = fs::canonicalize(args.next().context(USAGE)?)?;
    let reference = fs::canonicalize(args.next().context(USAGE)?)?;
    let prefix = args
        .next()
        .map(|value| {
            value
                .into_string()
                .map_err(|_| anyhow::anyhow!("case prefix must be UTF-8"))
        })
        .transpose()?;
    ensure!(args.next().is_none(), "{USAGE}");
    if let Some(prefix) = prefix.as_deref() {
        ensure!(!prefix.is_empty(), "case prefix must not be empty");
        return vendor::check(&solver, Some(prefix));
    }
    for (label, source, reference_deck) in [("capacitor", CAP, CAP_REF), ("inductor", IND, IND_REF)]
    {
        for (analysis, vectors) in [
            (DC, &["v(p)", "i(vdrive)"][..]),
            (AC, &["frequency", "v(p)", "i(vdrive)"][..]),
        ] {
            check(
                &Witness {
                    label,
                    source,
                    reference: reference_deck,
                    analysis,
                    vectors,
                },
                &solver,
                &reference,
            )?;
        }
    }
    check(
        &Witness {
            label: "coupled windings",
            source: COUPLED,
            reference: COUPLED_REF,
            analysis: AC,
            vectors: &["frequency", "v(q)", "i(vdrive)"],
        },
        &solver,
        &reference,
    )?;
    check(
        &Witness {
            label: "zero-copy removal",
            source: ZERO,
            reference: ZERO_REF,
            analysis: AC,
            vectors: &["frequency", "i(vdrive)"],
        },
        &solver,
        &reference,
    )?;
    transient(&solver, &reference)?;
    vendor::check(&solver, None)
}
